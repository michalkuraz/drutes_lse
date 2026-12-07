"""Minimize the number of land triangles subject to six hourly gauge constraints."""
import csv
import json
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


def simulate(case, spec, basin, weather, ids, driver, progress, parent=None):
    source = BASE/"drutes"
    hours = 24*len(weather)
    case.mkdir()
    with progress.stage("mesh"):
        weights = write_geometry(basin, case, spec, parent)
        cells = weights.shape[0]
        progress.context["cells"] = cells
        grading = json.loads((case/"grading.json").read_text())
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


def uniform_reference(out, basin, weather, stations, ids, driver, log, smoke, candidate_counts):
    # A globally constant Gmsh target followed by four-child refinement of EVERY triangle.
    first_h = 1000 if smoke else 250
    limit = os.environ.get("MAX_UNIFORM_LEVELS")
    max_levels = int(limit) if limit else None
    if max_levels is not None and max_levels < 3:
        raise ValueError("MAX_UNIFORM_LEVELS must allow at least three uniform levels")
    previous = anchor = parent = None
    streak = 0
    history = []
    cells = round(basin.outline.area/(np.sqrt(3)/4*first_h**2))
    level = 0
    while max_levels is None or level < max_levels:
        h = first_h / 2**level
        case = out/f"uniform-reference-{h:g}m"
        estimate = cells if level==0 else 4*cells
        extra_min = 2 if level==0 else max(0,1-streak)
        remaining_levels = max_levels-level-1 if max_levels is not None else extra_min+1
        remaining = [estimate*4**k for k in range(1,remaining_levels+1)]
        log.trial(case.name,estimate,24*len(weather),remaining[:extra_min]+candidate_counts,remaining+candidate_counts)
        log.context["eta_long_scenario"] = "configured_level_limit" if limit else "one_extra_refinement"
        required = estimate*24*len(weather)*8
        free = shutil.disk_usage(out).free
        log.emit("uniform_level",level=level+1,target_m=h,level_limit=max_levels,thresholds=CONVERGENCE,
                 depth_stream_bytes=required,free_disk_bytes=free)
        if free < required:
            raise RuntimeError(f"Uniform level needs at least {required:,} bytes for the hourly runoff stream; {free:,} free")
        current, cells, grading = simulate(case,(h,h,0,"uniform-reference"),basin,weather,ids,driver,log,parent)
        if level and cells != estimate:
            raise RuntimeError("Uniform refinement did not quadruple the triangle count")
        if grading["over_limit"]:
            raise RuntimeError(f"Uniform grid failed the neighbouring size limit at {h:g} m")
        accepted = False
        if previous is not None:
            rows = metrics(current,previous,stations,CONVERGENCE)
            write_rows(case/"change_from_previous.csv",rows)
            passed = all(row["feasible"] for row in rows)
            streak = streak+1 if passed else 0
            log.emit("successive_grid_change",gauges=rows,consecutive_passes=streak)
            if streak>=2:
                drift = metrics(current,anchor,stations,CONVERGENCE)
                write_rows(case/"change_over_two_levels.csv",drift)
                accepted = all(row["feasible"] for row in drift)
                log.emit("two_level_change",gauges=drift,accepted=accepted)
        history.append(dict(level=level+1,target_m=h,cells=cells,consecutive_passes=streak,accepted=accepted))
        write_rows(out/"uniform_convergence.csv",history)
        if accepted:
            reference = dict(mesh=case.name,target_m=h,cells=cells,days=len(weather),thresholds=CONVERGENCE,
                             profiles=str((case/"channel/closure_profiles.csv").relative_to(out)))
            (out/"reference.json").write_text(json.dumps(reference,indent=2)+"\n")
            log.emit("reference_accepted",reference=reference)
            return current,reference
        anchor, previous, parent = previous,current,case
        level += 1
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
        estimates = [counts.get(name,2148) for name,_ in trials]
        log.emit("experiment_plan",catchment="synthetic",mode=mode,days=days,coarsening_trials=len(trials),
                 convergence_thresholds=CONVERGENCE,selection_thresholds=LIMITS)
    reference, reference_info = uniform_reference(out,basin,weather,stations,ids,driver,log,smoke,estimates)
    ranked = []
    for i,(name,spec) in enumerate(trials):
        case = out/name
        log.trial(name,estimates[i],hours,estimates[i+1:],estimates[i+1:])
        log.emit("coarsening_trial",index=i+1,total=len(trials),reference=reference_info["mesh"])
        current,cells,grading = simulate(case,spec,basin,weather,ids,driver,log)
        if name == "forcing-aligned":
            check_reference(current,stations)  # Independent check on the archived model and routing.
        result = metrics(reference,current,stations)
        write_rows(case/"gauge_metrics.csv",result)
        ranked.append(dict(mesh=name,cells=cells,feasible=cells < reference_info["cells"] and
                           grading["over_limit"]==0 and all(m["feasible"] for m in result),
                           max_neighbour_ratio=grading["max_neighbour_ratio"],edges_over_limit=grading["over_limit"],
                           **{key:max(m[key] for m in result) for key in LIMITS}))
        write_rows(out/"candidates.csv",ranked)
        log.emit("candidate_scored",result=ranked[-1],gauges=result)
    feasible = sorted((r for r in ranked if r["feasible"]),key=lambda r:(r["cells"],r["hourly_max_pct"],r["mesh"]))
    best = feasible[0] if feasible else dict(mesh=reference_info["mesh"],cells=reference_info["cells"])
    graded = next((r for r in feasible if r["mesh"].startswith("graded-")),None)
    case = out/best["mesh"]
    plot_best(case,reference,profile_matrix(case/"channel/closure_profiles.csv",ids,hours),stations,out,"selected")
    if graded and graded != best:
        graded_case = out/graded["mesh"]
        plot_best(graded_case,reference,profile_matrix(graded_case/"channel/closure_profiles.csv",ids,hours),
                  stations,out,"best_zoned")
    summary = dict(mode=mode,days=days,reference=reference_info,fixed_channel_reaches=len(basin.xy),
                   candidates=len(ranked),limits=LIMITS,best_tested=best,best_zoned=graded)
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
