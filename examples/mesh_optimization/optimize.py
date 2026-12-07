"""Minimize the number of land triangles subject to six hourly gauge constraints."""
import csv
import json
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


HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "sumava_pear_fine"
HISTORY = BASE / "server-results-20261204/verified/analysis/station_hourly.csv"
LIMITS = dict(hourly_max_pct=1., peak_pct=1., volume_pct=0.5, peak_shift_h=1)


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


def metrics(reference, current, stations):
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
                            feasible=all(errors[key] <= lim for key,lim in LIMITS.items())))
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
    ax.set(aspect="equal",xlabel="UTM easting (km)",ylabel="UTM northing (km)",title=f"{case.name} · {len(tri):,} land cells")
    fig.savefig(out/f"{prefix}_mesh.png",dpi=160)
    plt.close(fig)
    fig,axes = plt.subplots(3,2,figsize=(10,7),sharex=True,layout="constrained")
    for i,ax in enumerate(axes.flat):
        hours = np.arange(1,len(reference)+1)
        ax.plot(hours,reference[:,i],color="black",label="125 m reference")
        ax.plot(hours,current[:,i],"--",color="#2b8a78",label="Selected triangles")
        ax.set(title=stations[i]["name"],ylabel="Discharge (m³/s)")
    axes[0,0].legend()
    for ax in axes[-1]: ax.set_xlabel("Hour ending")
    fig.savefig(out/f"{prefix}_profiles.png",dpi=150)
    plt.close(fig)


def experiment(mode, out):
    days = 3 if mode=="smoke" else 61
    hours = 24*days
    with (BASE/"stations.csv").open() as f:
        stations = list(csv.DictReader(f))
    ids = np.array([int(s["element"]) for s in stations])
    model, driver = out/"build/nour_model", out/"build/mesh_experiment"
    source = BASE/"drutes"
    basin = Basin(source, stations)
    weather = load_forcing(source/"weather.csv", days, len(basin.xy))
    ref = out/"reference"
    ref.mkdir()
    shutil.copytree(source/"drutes.conf",ref/"drutes.conf")
    for name in ("mesh.msh","network.csv"): (ref/name).symlink_to(source/name)
    if days == 61: (ref/"weather.csv").symlink_to(source/"weather.csv")
    else: write_weather(ref/"weather.csv", weather)
    print(f"Building the {days}-day, {len(basin.xy):,}-cell reference",flush=True)
    run(model, ref, "reference")
    reference = profile_matrix(ref/"closure_profiles.csv",ids,hours)
    check_reference(reference,stations)
    ranked = []
    for name, spec in designs(mode=="smoke"):
        print(f"Meshing and testing {name}",flush=True)
        case = out/name
        case.mkdir()
        weights = write_geometry(basin, case, spec)
        shutil.copytree(source/"drutes.conf", case/"drutes.conf")
        (case/"drutes.conf/output.conf").write_text("profiles_daily\n1\n")
        write_weather(case/"weather.csv", weather, weights)
        run(driver, case, "land", "land")
        routing = case/"channel"
        routing.mkdir()
        for p in ("mesh.msh","network.csv","drutes.conf"): (routing/p).symlink_to(ref/p)
        (routing/"depths.bin").symlink_to(case/"depths.bin")
        overlap = weights.tocoo()
        with (routing/"overlap.bin").open("wb") as stream:
            np.array([hours,weights.shape[0],weights.nnz],dtype=np.int64).tofile(stream)
            (overlap.row.astype(np.int64)+1).tofile(stream)
            (overlap.col.astype(np.int64)+1).tofile(stream)
            overlap.data.astype(np.float64).tofile(stream)
        run(driver, routing, "route", "route")
        current = profile_matrix(routing/"closure_profiles.csv",ids,hours)
        if name == "forcing-aligned":
            np.testing.assert_allclose(current, reference, rtol=2e-10, atol=1e-10)
        result = metrics(reference,current,stations)
        write_rows(case/"gauge_metrics.csv",result)
        grading = json.loads((case/"grading.json").read_text())
        ranked.append(dict(mesh=name,cells=weights.shape[0],feasible=grading["over_limit"]==0 and all(m["feasible"] for m in result),
                           max_neighbour_ratio=grading["max_neighbour_ratio"],edges_over_limit=grading["over_limit"],
                           **{key:max(m[key] for m in result) for key in LIMITS}))
        write_rows(out/"candidates.csv",ranked)
        print(ranked[-1],flush=True)
        # These two transient streams can be rebuilt from the stored mesh and forcing.
        (routing/"depths.bin").unlink()
        (case/"depths.bin").unlink()
        (routing/"overlap.bin").unlink()
    feasible = sorted((r for r in ranked if r["feasible"]),key=lambda r:(r["cells"],r["hourly_max_pct"],r["mesh"]))
    best = feasible[0]
    graded = next((r for r in feasible if r["mesh"].startswith("graded-")),None)
    case = out/best["mesh"]
    plot_best(case,reference,profile_matrix(case/"channel/closure_profiles.csv",ids,hours),stations,out,"selected")
    if graded and graded != best:
        graded_case = out/graded["mesh"]
        plot_best(graded_case,reference,profile_matrix(graded_case/"channel/closure_profiles.csv",ids,hours),
                  stations,out,"best_zoned")
    summary = dict(mode=mode,days=days,reference_cells=len(basin.xy),fixed_channel_reaches=len(basin.xy),
                   candidates=len(ranked),limits=LIMITS,best_tested=best,best_zoned=graded)
    (out/"selection.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)


if __name__=="__main__":
    experiment(sys.argv[1],Path(sys.argv[2]).resolve())
