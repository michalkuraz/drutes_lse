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

from geometry import Basin, mesh_arrays, write_geometry
from progress import Progress


HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "synthetic_catchment"
if not BASE.exists():
    BASE = HERE.parent / "sumava_pear_fine"  # historical repository input directory
HISTORY = BASE / "server-results-20261204/verified/analysis/station_hourly.csv"
LIMITS = dict(hourly_max_pct=1., peak_pct=1., volume_pct=0.5, peak_shift_h=1)
CONVERGENCE = dict(hourly_max_pct=0.1, peak_pct=0.1, volume_pct=0.05, peak_shift_h=0)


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


def designs(smoke):
    coarse = ("uniform-6000",(6000,6000,0,"none"))
    control = ("forcing-aligned",(1000,1000,0,"aligned"))
    if smoke:
        return [coarse, ("graded-3000-750-25-both",(3000,750,.25,"both")), control]
    result = [coarse, ("uniform-3000",(3000,3000,0,"none")), ("uniform-1000",(1000,1000,0,"none"))]
    for outer, inner in ((6000,1000),(6000,500),(3000,750)):
        for percent in (15,35):
            for head in ("none","W1","E1","both"):
                result.append((f"graded-{outer}-{inner}-{percent}-{head}",(outer,inner,percent/100,head)))
    return result+[control]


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


def simulate(case, spec, basin, weather, ids, driver, progress, parent=None, mesh_ready=None):
    source = BASE/"drutes"
    hours = 24*len(weather)
    case.mkdir()
    with progress.stage("mesh"):
        weights = write_geometry(basin, case, spec, parent)
        cells = weights.shape[0]
        progress.context["cells"] = cells
        grading = json.loads((case/"grading.json").read_text())
        if case.name.startswith("upper-"):
            _,fine,upper,head = spec
            mask = basin.fine_core(upper,head)[basin.tile_ids]
            touches_core = (weights @ mask.astype(float)) > 0
            actual = np.sqrt(4*weights.sum(axis=1).A1[touches_core]/np.sqrt(3))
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
        run(driver, routing, "route", "route")
        current = profile_matrix(routing/"closure_profiles.csv",ids,hours)
        (routing/"depths.bin").unlink()
        (case/"depths.bin").unlink()
        (routing/"overlap.bin").unlink()
    return current, cells, grading


def uniform_reference(out, basin, weather, stations, ids, driver, log, smoke, candidate_plan, optional_plan=()):
    # A globally constant Gmsh target followed by four-child refinement of EVERY triangle.
    first_h = 1000 if smoke else 250
    default_max_h = 125 if smoke else 31.25
    max_h = float(os.environ.get("REFERENCE_MAX_H_M",default_max_h))
    if not math.isfinite(max_h) or not 0 < max_h <= default_max_h:
        raise ValueError(f"REFERENCE_MAX_H_M must be positive and at most {default_max_h:g} m in this mode")
    required_levels = max(3,1+math.ceil(math.log2(first_h)-math.log2(max_h)))
    limit = os.environ.get("MAX_UNIFORM_LEVELS")
    max_levels = int(limit) if limit else None
    if max_levels is not None and max_levels < required_levels:
        raise ValueError(f"MAX_UNIFORM_LEVELS must allow at least {required_levels} levels to reach {max_h:g} m")
    previous = anchor = parent = None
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
        try:
            parent_case, parent_cells = predecessor.result() if predecessor else (None,None)
            if parent_cells:
                estimate = 4*parent_cells
                child.context["cells"] = estimate
            required = estimate*hours*8
            free = shutil.disk_usage(out).free
            child.emit("uniform_level",level=level+1,target_m=h,maximum_acceptable_target_m=max_h,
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
        additional = max(0,1-streak) if level else 0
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
                accepted = False
                if previous is not None:
                    rows = metrics(current,previous,stations,CONVERGENCE)
                    write_rows(case/"change_from_previous.csv",rows)
                    passed = all(row["feasible"] for row in rows)
                    streak = streak+1 if passed else 0
                    child.emit("successive_grid_change",gauges=rows,consecutive_passes=streak)
                    if streak>=2:
                        drift = metrics(current,anchor,stations,CONVERGENCE)
                        write_rows(case/"change_over_two_levels.csv",drift)
                        stable = all(row["feasible"] for row in drift)
                        accepted = stable and h <= max_h
                        child.emit("two_level_change",gauges=drift,stable=stable,size_gate_passed=h<=max_h,accepted=accepted)
                history.append(dict(level=k+1,target_m=h,cells=cells,consecutive_passes=streak,
                                    size_gate_passed=h<=max_h,accepted=accepted))
                write_rows(out/"uniform_convergence.csv",history)
                if accepted:
                    reference = dict(mesh=case.name,target_m=h,maximum_acceptable_target_m=max_h,
                                     cells=cells,days=len(weather),thresholds=CONVERGENCE,
                                     profiles=str((case/"channel/closure_profiles.csv").relative_to(out)))
                    (out/"reference.json").write_text(json.dumps(reference,indent=2)+"\n")
                    child.emit("reference_accepted",reference=reference)
                    return current,reference
                anchor, previous = previous,current
        level = end
    raise RuntimeError("Uniform triangular convergence was not demonstrated; coarsening has not started. "
                       "See uniform_convergence.csv and the per-gauge changes.")


def experiment(mode, out, log):
    smoke = mode=="smoke"
    days = 3 if smoke else 61
    hours = 24*days
    with log.stage("inputs"):
        with (BASE/"stations.csv").open() as f:
            stations = list(csv.DictReader(f))
        ids = np.array([int(s["element"]) for s in stations])
        driver = out/"build/mesh_experiment"
        basin = Basin(BASE/"drutes",stations)
        weather = load_forcing(BASE/"drutes/weather.csv",days,len(basin.xy))
        trials = designs(smoke)
        with (HERE/"smoke-results/server-design-grading.csv").open() as f:
            counts = {r["mesh"]:int(r["cells"]) for r in csv.DictReader(f)}
        planned = [(name,counts.get(name,2148),hours) for name,_ in trials]
        upper_batches = []
        lower_bounds = {}
        for fine in ([15.625] if smoke else [125.,62.5,31.25,15.625]):
            batch = []
            for upper,head in ([(0,"W1")] if smoke else [(0,"W1"),(0,"E1"),(0,"both"),(.15,"none")]):
                name = f"upper-{fine:g}m-{head if head!='none' else 'high-terrain'}"
                area = int(basin.fine_core(upper,head).sum())*1e6
                # Every eligible triangle touching this core has equivalent edge <= 2*h.
                lower_bounds[name] = math.ceil(area/(np.sqrt(3)/4*(2*fine)**2))
                counts[name] = 4*lower_bounds[name]+1000
                batch.append((name,(3000,fine,upper,head)))
            upper_batches.append(batch)
        optional = [[(n,counts[n],hours) for n,_ in batch] for batch in upper_batches]
        log.emit("experiment_plan",catchment="synthetic",mode=mode,workers=log.workers,days=days,
                 coarsening_trials=len(trials),additional_upper_trials=len(lower_bounds),
                 convergence_thresholds=CONVERGENCE,selection_thresholds=LIMITS)
    reference, reference_info = uniform_reference(out,basin,weather,stations,ids,driver,log,smoke,planned,optional)
    ranked,screened = [],[]

    def score(name,spec):
        case = out/name
        child = log.trial(name,counts.get(name,2148),hours)
        child.emit("coarsening_trial",reference=reference_info["mesh"])
        current,cells,grading = simulate(case,spec,basin,weather,ids,driver,child)
        if name == "forcing-aligned":
            check_reference(current,stations)
        result = metrics(reference,current,stations)
        write_rows(case/"gauge_metrics.csv",result)
        row = dict(mesh=name,cells=cells,feasible=cells < reference_info["cells"] and
                   grading["over_limit"]==0 and grading.get("core_size_passed",True) and all(m["feasible"] for m in result),
                   max_neighbour_ratio=grading["max_neighbour_ratio"],edges_over_limit=grading["over_limit"],
                   **{key:max(m[key] for m in result) for key in LIMITS})
        child.emit("candidate_scored",result=row,gauges=result)
        return row

    batches = [trials,*upper_batches]
    with ThreadPoolExecutor(max_workers=log.workers) as pool:
        for index,batch in enumerate(batches):
            incumbent = min([reference_info["cells"],*[r["cells"] for r in ranked if r["feasible"]]])
            jobs = []
            for name,spec in batch:
                if lower_bounds.get(name,0) > incumbent:
                    row = dict(mesh=name,minimum_cells=lower_bounds[name],best_accepted_cells=incumbent)
                    screened.append(row)
                    log.emit("upper_design_screened",**row)
                    write_rows(out/"screened.csv",screened)
                else:
                    jobs.append((name,spec))
            wave = [(n,counts.get(n,2148),hours) for n,_ in jobs]
            later = [[(n,counts[n],hours) for n,_ in group if lower_bounds[n]<=incumbent]
                     for group in batches[index+1:]]
            log.plan([wave],[wave,*[group for group in later if group]])
            futures = [pool.submit(score,n,spec) for n,spec in jobs]
            for future in as_completed(futures):
                ranked.append(future.result())
                write_rows(out/"candidates.csv",sorted(ranked,key=lambda r:r["mesh"]))
    feasible = sorted((r for r in ranked if r["feasible"]),key=lambda r:(r["cells"],r["hourly_max_pct"],r["mesh"]))
    best = feasible[0] if feasible else dict(mesh=reference_info["mesh"],cells=reference_info["cells"])
    graded = next((r for r in feasible if r["mesh"].startswith(("graded-","upper-"))),None)
    case = out/best["mesh"]
    plot_best(case,reference,profile_matrix(case/"channel/closure_profiles.csv",ids,hours),stations,out,"selected")
    if graded and graded != best:
        graded_case = out/graded["mesh"]
        plot_best(graded_case,reference,profile_matrix(graded_case/"channel/closure_profiles.csv",ids,hours),
                  stations,out,"best_zoned")
    summary = dict(mode=mode,days=days,reference=reference_info,fixed_channel_reaches=len(basin.xy),
                   candidates=len(ranked),screened=len(screened),workers=log.workers,limits=LIMITS,best_tested=best,best_zoned=graded)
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
