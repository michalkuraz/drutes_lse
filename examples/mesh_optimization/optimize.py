"""Minimize the number of land triangles subject to six hourly gauge constraints."""
import csv
from concurrent.futures import Future, ThreadPoolExecutor, as_completed
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from shapely.geometry import shape

from evolution import evolve, mesh_spec
from geometry import Basin, mesh_arrays, write_geometry
from landscape import Landscape
from progress import Progress


HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "synthetic_catchment"
if not BASE.exists():
    BASE = HERE.parent / "sumava_pear_fine"  # historical repository input directory
HISTORY = BASE / "server-results-20261204/verified/analysis/station_hourly.csv"
LIMITS = dict(hourly_max_pct=1., peak_pct=1., volume_pct=0.5, peak_shift_h=1)
CONVERGENCE = dict(peak_pct=1., peak_abs_m3s=0.25, peak_shift_min=15.)


def write_rows(path, records):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


def load_forcing(path, days, cells):
    with path.open() as f:
        if f.readline().strip() != "day,element,rain_mm,tmean_c,pet_mm":
            raise ValueError("Unexpected forcing variables")
        nday, ncell = map(int, f.readline().split(","))
        if nday != 61 or ncell != cells:
            raise ValueError("Unexpected reference forcing dimensions")
        data = np.loadtxt(f, delimiter=",", max_rows=days*cells).reshape(days, cells, 5)
    if not np.all(data[:,:,0] == np.arange(1, days+1)[:,None]) or not np.all(data[:,:,1] == np.arange(1,cells+1)):
        raise ValueError("Forcing day or cell ordering changed")
    if not np.isfinite(data).all():
        raise ValueError("Nonfinite weather")
    return data[:,:,2:]


def write_weather(path, weather, weights=None):
    n = weather.shape[1] if weights is None else weights.shape[0]
    ids = np.arange(1,n+1)
    if weights is not None:
        areas = weights.sum(axis=1).A1
    with path.open("w") as out:
        print("day,element,rain_mm,tmean_c,pet_mm", file=out)
        print(f"{len(weather)},{n}", file=out)
        for day, fields in enumerate(weather,1):
            if weights is not None:
                fields = (weights @ fields)/areas[:,None]
            np.savetxt(out, np.column_stack((np.full(n,day), ids, fields)), delimiter=",",
                       fmt=["%d","%d","%.15g","%.15g","%.15g"])


def run(executable, case, label, *args):
    log = case/(label+".log")
    with log.open("w") as stream:
        result = subprocess.run([executable,*args], cwd=case, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{label} exited {result.returncode}. {log}\n{log.read_text()[-2000:]}")


def profile_matrix(path, ids, hours):
    values = np.loadtxt(path, delimiter=",", skiprows=1).reshape(hours,len(ids),3)
    if not (np.all(values[:,:,0] == np.arange(1,hours+1)[:,None]) and
            np.all(values[:,:,1] == ids) and np.isfinite(values[:,:,2]).all()):
        raise ValueError(f"Incomplete or unordered profile output in {path}")
    return values[:,:,2]


def check_reference(actual, stations):
    from datetime import datetime, timedelta
    start = datetime(2001,6,1)
    with HISTORY.open() as f:
        history = {}
        for row in csv.DictReader(f):
            key = row["station"], datetime.fromisoformat(row["hour_ending"])
            if key in history:
                raise ValueError(f"Duplicate station-hour: {key}")
            history[key] = [float(row["drutes_m3s"]), float(row["mrm_m3s"])]
    for i, station in enumerate(stations):
        expected = np.array([history[station["station"], start+timedelta(hours=h)]
                             for h in range(1,len(actual)+1)])
        for series in expected.T:
            np.testing.assert_allclose(actual[:,i], series, rtol=2e-10, atol=1e-10)


def metrics(reference, current, stations, limits=LIMITS):
    results = []
    for station, a, b in zip(stations, reference.T, current.T):
        scale = a.max()
        if scale <= 0 or a.sum() <= 0:
            raise ValueError("Positive reference peak and volume required for relative tolerances")
        errors = dict(hourly_max_pct=100*np.abs(b-a).max()/scale,
                      peak_pct=100*abs(b.max()-scale)/scale,
                      volume_pct=100*abs(b.sum()/a.sum()-1),
                      peak_shift_h=int(abs(b.argmax()-a.argmax())))
        results.append(dict(station=station["station"], **errors,
                            feasible=all(errors[key] <= lim for key,lim in limits.items())))
    return results


def read_peaks(case, ids, hours):
    with (case/"channel/profile_peaks.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    if [int(row["element"]) for row in rows] != list(ids):
        raise ValueError(f"Missing or unordered gauge peaks in {case}")
    peaks = np.array([(float(row["peak_m3s"]),float(row["time_seconds"])) for row in rows])
    if (not np.isfinite(peaks).all() or np.any(peaks < 0) or
            np.any(peaks[:,1] <= 0) or np.any(peaks[:,1] > hours*3600)):
        raise ValueError(f"Invalid gauge peak or time in {case}")
    return peaks


def peak_changes(finer, coarser, stations):
    rows = []
    for station,(q,t),(other_q,other_t) in zip(stations,finer,coarser,strict=True):
        delta = abs(other_q-q)
        lag = (other_t-t)/60.
        relative = 100.*delta/q if q > 0 else (0. if delta == 0 else None)
        allowance = CONVERGENCE["peak_abs_m3s"] + q*CONVERGENCE["peak_pct"]/100
        feasible = delta <= allowance and abs(lag) <= CONVERGENCE["peak_shift_min"]
        rows.append(dict(station=station["station"], finer_peak_m3s=q, coarser_peak_m3s=other_q,
                         finer_peak_min=t/60., coarser_peak_min=other_t/60., peak_pct=relative,
                         peak_abs_m3s=delta, allowed_peak_change_m3s=allowance,
                         peak_lag_min=lag, feasible=bool(feasible)))
    return rows


def plot_best(case, reference, current, stations, out, prefix):
    xyz, tri = mesh_arrays(case/"mesh.msh",2)
    fig,ax = plt.subplots(figsize=(7,8),layout="constrained")
    a,b,c = xyz[tri,:2].transpose(1,0,2)
    twice_area = np.abs((b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]))
    lengths = np.sqrt(2*twice_area/np.sqrt(3))
    colors = ax.tripcolor(xyz[:,0]/1000, xyz[:,1]/1000, tri, facecolors=lengths, cmap="viridis",
                          edgecolors="0.25", linewidth=.22)
    fig.colorbar(colors, ax=ax, shrink=.7, label="Area-equivalent triangle edge length (m)")
    zones = json.loads((case/"zones.json").read_text())["zones"]
    if len(zones)>1:
        polygon = shape(min(zones,key=lambda z:z["target_m"])["geometry"])
        parts = [polygon] if polygon.geom_type == "Polygon" else polygon.geoms
        for part in parts:
            for ring in [part.exterior,*part.interiors]:
                xy = np.array(ring.coords)/1000
                ax.plot(*xy.T, color="white", lw=.8, linestyle="--")
    for station in stations:
        x,y = float(station["easting_m"])/1000,float(station["northing_m"])/1000
        ax.plot(x,y,"o",ms=4,color="#aa3827")
        ax.annotate(station["station"],(x,y),xytext=(4,3),textcoords="offset points")
    ax.set(aspect="equal",xlabel="UTM easting (km)",ylabel="UTM northing (km)",title=f"Synthetic catchment · {case.name} · {len(tri):,} cells")
    fig.savefig(out/f"{prefix}_mesh.png",dpi=160)
    plt.close(fig)
    fig,axes = plt.subplots(3,2,figsize=(10,7),sharex=True,layout="constrained")
    for i,ax in enumerate(axes.flat):
        hours = np.arange(1,len(reference)+1)
        ax.plot(hours,reference[:,i],color="black",label="Converged triangular reference")
        ax.plot(hours,current[:,i],"--",color="#2b8a78",label="Selected triangles")
        ax.set(title=stations[i]["name"],ylabel="Discharge (m³/s)")
    axes[0,0].legend()
    for ax in axes[-1]: ax.set_xlabel("Hour ending")
    fig.savefig(out/f"{prefix}_profiles.png",dpi=150)
    plt.close(fig)


def plot_landscape(out, basin, stations):
    from matplotlib.colors import ListedColormap
    with np.load(out/"landscape.npz") as atlas:
        xy = atlas["xy"]/1000
        fig,axes = plt.subplots(1,2,figsize=(10,6),layout="constrained")
        for ax in axes:
            for poly in basin.outline.geoms if basin.outline.geom_type=="MultiPolygon" else [basin.outline]:
                x,y = np.array(poly.exterior.coords).T/1000
                ax.fill(x,y,color="#ece8d9",edgecolor="#576254",linewidth=.7)
            ax.set(aspect="equal",xlabel="UTM easting (km)")
        axes[0].set_ylabel("UTM northing (km)")
        axes[0].set_title("Headwater slope")
        slope = axes[0].scatter(*xy.T,c=atlas["slope"],s=.65,marker="s",linewidths=0,cmap="viridis")
        fig.colorbar(slope,ax=axes[0],shrink=.6,label="Slope (m/m)")
        axes[1].set_title("Synthetic land cover")
        cover = axes[1].scatter(*xy.T,c=atlas["cover"],s=.65,marker="s",linewidths=0,
                                cmap=ListedColormap(["#385c3b","#96ac68","#9b7564"]),vmin=-.5,vmax=2.5)
        bar = fig.colorbar(cover,ax=axes[1],shrink=.6,ticks=[0,1,2])
        bar.ax.set_yticklabels(["Forest","Meadow","Bedrock"])
        for station in stations:
            x,y = float(station["easting_m"])/1000,float(station["northing_m"])/1000
            for ax in axes:
                ax.plot(x,y,"k.",ms=3)
                ax.annotate(station["station"],(x,y),xytext=(3,2),textcoords="offset points",fontsize=7)
        fig.savefig(out/"landscape.png",dpi=160)
        plt.close(fig)


def simulate(case, spec, basin, weather, ids, driver, progress, parent=None, mesh_ready=None):
    source = BASE/"drutes"
    hours = 24*len(weather)
    case.mkdir()
    with progress.stage("mesh"):
        weights = write_geometry(basin, case, spec, parent)
        cells = weights.shape[0]
        with progress.lock:
            progress.context.update(cells=cells,mesh_generated=True)
        grading = json.loads((case/"grading.json").read_text())
        if case.name.startswith("de-"):
            _,fine,upper,head = spec
            mask = basin.fine_core(upper,head)[basin.tile_ids]
            touches_core = (weights @ mask.astype(float)) > 0
            areas = weights.sum(axis=1).A1
            edge = np.sqrt(4*areas/np.sqrt(3))
            actual = edge[touches_core]
            headwater = basin.headwaters["W1"] | basin.headwaters["E1"]
            in_heads = weights @ headwater[basin.tile_ids].astype(float) >= .5*areas
            grading["headwater_median_edge_m"] = float(np.median(edge[in_heads]))
            grading["core_max_equivalent_edge_m"] = float(actual.max())
            grading["core_size_passed"] = bool(actual.max() <= 2*fine)
            (case/"grading.json").write_text(json.dumps(grading,indent=2)+"\n")
        if mesh_ready is not None:
            mesh_ready.set_result((case,cells))
        progress.emit("mesh_ready", **grading)
    with progress.stage("weather"):
        shutil.copytree(source/"drutes.conf", case/"drutes.conf")
        (case/"drutes.conf/output.conf").write_text("profiles_daily\n1\n")
        write_weather(case/"weather.csv", weather, weights)
    with progress.stage("land",case/"land.log"):
        run(driver, case, "land", "land")
    routing = case/"channel"
    with progress.stage("route",routing/"route.log"):
        routing.mkdir()
        for filename in ("mesh.msh","network.csv","drutes.conf"):
            (routing/filename).symlink_to(source/filename)
        (routing/"depths.bin").symlink_to(case/"depths.bin")
        overlap = weights.tocoo()
        with (routing/"overlap.bin").open("wb") as stream:
            np.array([hours,cells,weights.nnz],dtype=np.int64).tofile(stream)
            (overlap.row.astype(np.int64)+1).tofile(stream)
            (overlap.col.astype(np.int64)+1).tofile(stream)
            overlap.data.astype(np.float64).tofile(stream)
        run(driver, routing, "route", "route-reference" if spec[3]=="uniform-reference" else "route")
        current = profile_matrix(routing/"closure_profiles.csv",ids,hours)
        (routing/"depths.bin").unlink()
        (case/"depths.bin").unlink()
        (routing/"overlap.bin").unlink()
    return current, cells, grading


def uniform_reference(out, basin, weather, stations, ids, driver, log, smoke, candidate_plan, optional_plan=()):
    # A globally constant Gmsh target followed by four-child refinement of EVERY triangle.
    first_h = 250
    default_max_h = 125
    max_h = float(os.environ.get("REFERENCE_MAX_H_M",default_max_h))
    if not math.isfinite(max_h) or not 0 < max_h <= default_max_h:
        raise ValueError(f"REFERENCE_MAX_H_M must be positive and at most {default_max_h:g} m in this mode")
    required_levels = max(2,1+math.ceil(math.log2(first_h)-math.log2(max_h)))
    limit = os.environ.get("MAX_UNIFORM_LEVELS")
    max_levels = int(limit) if limit else None
    if max_levels is not None and max_levels < required_levels:
        raise ValueError(f"MAX_UNIFORM_LEVELS must allow at least {required_levels} levels to reach {max_h:g} m")
    previous = None
    streak = 0
    history = []
    cells = round(basin.outline.area/(np.sqrt(3)/4*first_h**2))
    hours = 24*len(weather)
    def job(level):
        h = first_h / 2**level
        return (f"uniform-reference-{h:g}m", seed_estimate*4**level, hours)

    def simulate_level(level, predecessor, ready):
        name, estimate, _ = job(level)
        h = first_h / 2**level
        child = log.trial(name,estimate,hours)
        child.context.update(target_m=h,level=level+1)
        try:
            parent_case, parent_cells = predecessor.result() if predecessor else (None,None)
            if parent_cells:
                estimate = 4*parent_cells
                child.context["cells"] = estimate
            required = estimate*hours*8
            free = shutil.disk_usage(out).free
            child.emit("uniform_level",maximum_acceptable_target_m=max_h,
                       level_limit=max_levels,thresholds=CONVERGENCE,depth_stream_bytes=required,free_disk_bytes=free)
            if free < required:
                raise RuntimeError(f"Uniform level needs at least {required:,} bytes for the hourly runoff stream; {free:,} free")
            case = out/name
            current,count,grading = simulate(case,(h,h,0,"uniform-reference"),basin,weather,ids,driver,child,parent_case,ready)
            if parent_cells and count != 4*parent_cells:
                raise RuntimeError("Uniform refinement did not quadruple the triangle count")
            if grading["over_limit"]:
                raise RuntimeError(f"Uniform grid failed the neighbouring size limit at {h:g} m")
            return case,h,current,count,child
        except BaseException as exc:
            if not ready.done():
                ready.set_exception(exc)
            raise

    seed_estimate = cells
    predecessor = None
    level = 0
    while max_levels is None or level < max_levels:
        end = required_levels if level == 0 else level+1
        batch = [job(k) for k in range(level,end)]
        additional = 0
        horizon = max_levels if max_levels is not None else end+additional+1
        earliest = [batch]+[[job(k)] for k in range(end,min(end+additional,horizon))]+[candidate_plan]
        extended = [batch]+[[job(k)] for k in range(end,horizon)]+[candidate_plan,*optional_plan]
        log.plan(earliest,extended)
        with ThreadPoolExecutor(max_workers=log.workers) as pool:
            futures = []
            for k in range(level,end):
                ready = Future()
                futures.append(pool.submit(simulate_level,k,predecessor,ready))
                predecessor = ready
            for k,future in zip(range(level,end),futures):
                case,h,current,cells,child = future.result()
                peaks = read_peaks(case,ids,hours)
                accepted = False
                if previous is not None:
                    rows = peak_changes(peaks,previous,stations)
                    write_rows(case/"change_from_previous.csv",rows)
                    passed = all(row["feasible"] for row in rows)
                    streak = streak+1 if passed else 0
                    child.emit("successive_grid_change",gauges=rows,consecutive_passes=streak)
                    accepted = passed and h <= max_h
                    child.emit("reference_decision",stable=passed,size_gate_passed=h<=max_h,accepted=accepted)
                history.append(dict(level=k+1,target_m=h,cells=cells,consecutive_passes=streak,
                                    size_gate_passed=h<=max_h,accepted=accepted))
                write_rows(out/"uniform_convergence.csv",history)
                if accepted:
                    reference = dict(mesh=case.name,target_m=h,maximum_acceptable_target_m=max_h,
                                     cells=cells,days=len(weather),thresholds=CONVERGENCE,
                                     rule="one successive halving, absolute plus relative peak allowance",
                                     profiles=str((case/"channel/closure_profiles.csv").relative_to(out)))
                    (out/"reference.json").write_text(json.dumps(reference,indent=2)+"\n")
                    child.emit("reference_accepted",reference=reference)
                    return current,reference
                previous = peaks
        level = end
    raise RuntimeError("Uniform triangular convergence was not demonstrated; coarsening has not started. "
                       "See uniform_convergence.csv and the per-gauge changes.")


def experiment(mode, out, log):
    smoke = mode=="smoke"
    days = 8 if smoke else 61
    hours = 24*days
    with log.stage("inputs"):
        with (BASE/"stations.csv").open() as f:
            stations = list(csv.DictReader(f))
        ids = np.array([int(s["element"]) for s in stations])
        driver = out/"build/mesh_experiment"
        basin = Basin(BASE/"drutes",stations)
        basin.landscape = Landscape(basin,out)
        plot_landscape(out,basin,stations)
        weather = load_forcing(BASE/"drutes/weather.csv",days,len(basin.xy))
        size = int(os.environ.get("DE_POPULATION",4 if smoke else 20))
        generations = int(os.environ.get("DE_GENERATIONS",1 if smoke else 10))
        patience = int(os.environ.get("DE_PATIENCE",4))
        seed = int(os.environ.get("DE_SEED",20261207))
        if size<4 or generations<1 or patience<1 or seed<0:
            raise ValueError("Invalid DE_POPULATION, DE_GENERATIONS, DE_PATIENCE or DE_SEED")
        settings = dict(size=size,generations=generations,patience=patience,seed=seed)
        def forecast_wave(g):
            return [(f"forecast-{g}-{i}",2000,hours) for i in range(size)]
        control = "forcing-aligned"
        initial_plan = [(control,1200,hours)]
        future = [forecast_wave(g) for g in range(generations+1)]
        log.emit("experiment_plan",catchment="heterogeneous synthetic headwaters",mode=mode,workers=log.workers,days=days,
                 source_edge_m=50,upper_tiles=int(basin.landscape.upper.sum()),peak_rule="absolute plus relative",
                 optimizer="NumPy DE/rand/1/bin",**settings,
                 convergence_thresholds=CONVERGENCE,selection_thresholds=LIMITS)
    reference, reference_info = uniform_reference(out,basin,weather,stations,ids,driver,log,smoke,initial_plan,future)
    log.plan([initial_plan],[initial_plan,*future])
    control_q,_,_ = simulate(out/control,(1000,1000,0,"aligned"),basin,weather,ids,driver,log.trial(control,1200,hours))
    check_reference(control_q,stations)
    log.emit("archive_control_passed")
    scored, screened, cache, history = [], [], {}, []
    ref_cells = reference_info["cells"]

    def score(name,spec,estimate,generation):
        coarse,fine,upper,head = spec
        child = log.trial(name,estimate,hours)
        child.emit("coarsening_trial",generation=generation,coarse_m=coarse,fine_m=fine,upper_fraction=upper,headwaters=head)
        case = out/name
        current,cells,grading = simulate(case,spec,basin,weather,ids,driver,child)
        result = metrics(reference,current,stations)
        write_rows(case/"gauge_metrics.csv",result)
        worst = {key:max(m[key] for m in result) for key in LIMITS}
        violation = max(0.,(cells+1)/ref_cells-1, grading["max_neighbour_ratio"]/grading["ratio_limit"]-1-1e-10,
                        grading["core_max_equivalent_edge_m"]/(2*fine)-1,
                        *(worst[key]/limit-1 for key,limit in LIMITS.items()))
        feasible = (cells<ref_cells and grading["over_limit"]==0 and grading["core_size_passed"]
                    and all(m["feasible"] for m in result))
        row = dict(mesh=name,generation=generation,coarse_m=coarse,fine_m=fine,upper_fraction=upper,headwaters=head,
                   upper_median_edge_m=grading["upper_median_edge_m"],lower_median_edge_m=grading["lower_median_edge_m"],
                   headwater_median_edge_m=grading["headwater_median_edge_m"],
                   cells=cells,feasible=feasible,max_neighbour_ratio=grading["max_neighbour_ratio"],
                   edges_over_limit=grading["over_limit"],violation=violation,**worst)
        child.emit("candidate_scored",result=row,gauges=result)
        rank = (0,cells,worst["hourly_max_pct"]) if feasible else (1,violation,cells)
        return row,rank

    def evaluate(population,generation):
        specs = [mesh_spec(vector) for vector in population]
        incumbent = min([ref_cells,*[r["cells"] for r in scored if r["feasible"]]])
        jobs = []
        for spec in dict.fromkeys(specs):
            if spec in cache:
                continue
            coarse,fine,upper,head = spec
            name = f"de-{generation:02d}-{len(cache)+len(jobs)+1:04d}"
            core_area = int(basin.fine_core(upper,head).sum())*1e6
            bound = math.ceil(core_area/(np.sqrt(3)/4*(2*fine)**2))
            if bound > incumbent:
                row = dict(mesh=name,generation=generation,coarse_m=coarse,fine_m=fine,upper_fraction=upper,
                           headwaters=head,minimum_cells=bound,best_accepted_cells=incumbent)
                cache[spec] = (2,bound,0)
                screened.append(row)
                log.emit("design_screened",**row)
                write_rows(out/"screened.csv",screened)
            else:
                jobs.append((name,spec,4*bound+1000,generation))
        wave = [(n,count,hours) for n,_,count,_ in jobs]
        log.plan([wave],[wave,*future[generation+1:]])
        with ThreadPoolExecutor(max_workers=log.workers) as pool:
            tasks = {pool.submit(score,*args):args[1] for args in jobs}
            for task in as_completed(tasks):
                row,rank = task.result()
                cache[tasks[task]] = rank
                scored.append(row)
                write_rows(out/"candidates.csv",sorted(scored,key=lambda r:r["mesh"]))
        return [cache[spec] for spec in specs]

    # Measure these controls even when a cheap incumbent could screen them.
    # The equal-size control isolates the effect of refining the two headwaters.
    controls = [(500,500,0,"both"),(500,50,0,"both")]
    if not smoke:
        controls.extend([(500,125,0,"both"),(1000,50,0,"both")])
    comparisons = []
    for coarse,fine,upper,head in controls:
        spec = (coarse,fine,upper,head)
        name = f"de-control-{coarse}m-{fine}m"
        row,rank = score(name,spec,ref_cells,0)
        comparisons.append(row)
        cache[spec] = rank
        scored.append(row)
        write_rows(out/"mesh_controls.csv",comparisons)

    def record(generation,rank,stalled):
        feasible = [row for row in scored if row["feasible"]]
        winner = min(feasible,key=lambda r:(r["cells"],r["hourly_max_pct"],r["mesh"])) if feasible else None
        row = dict(generation=generation,simulations=len(scored),screened=len(screened),
                   best_mesh=winner["mesh"] if winner else "",best_cells=winner["cells"] if winner else None,
                   stagnant_generations=stalled)
        history.append(row)
        write_rows(out/"de_history.csv",history)
        log.emit("de_generation_completed",**row)

    final_generation,stop = evolve(evaluate,record,**settings)
    feasible = sorted((r for r in scored if r["feasible"]),key=lambda r:(r["cells"],r["hourly_max_pct"],r["mesh"]))
    graded = feasible[0] if feasible else None
    best = graded or dict(mesh=reference_info["mesh"],cells=ref_cells)
    case = out/best["mesh"]
    plot_best(case,reference,profile_matrix(case/"channel/closure_profiles.csv",ids,hours),stations,out,"selected")
    summary = dict(mode=mode,days=days,reference=reference_info,fixed_channel_reaches=len(basin.xy),
                   optimizer="NumPy DE/rand/1/bin",de_settings=settings,final_generation=final_generation,
                   stop_reason=stop,candidates=len(scored),screened=len(screened),workers=log.workers,limits=LIMITS,best_tested=best,best_zoned=graded)
    (out/"selection.json").write_text(json.dumps(summary,indent=2)+"\n")
    log.emit("completed",selection=summary,eta_remaining_s=0,eta_earliest_s=0,eta_long_scenario_s=0)
    print(json.dumps(summary,indent=2),flush=True)


if __name__=="__main__":
    out = Path(sys.argv[2]).resolve()
    progress = Progress(out)
    try:
        experiment(sys.argv[1],out,progress)
    except BaseException as exc:
        progress.emit("failed",reason=str(exc)[-2000:])
        raise
