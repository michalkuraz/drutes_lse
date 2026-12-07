"""Compare the two triangle runs with the verified 125 m server benchmark."""
import argparse
import csv
import json
import re
import sys
from datetime import datetime, timedelta
from itertools import islice
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"sumava_pear_fine"))
from analyze import ATOL, RTOL, Grid, daily_fields, profile_series, stations
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.collections import LineCollection

from prepare import triangulate


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_metrics(path,rows):
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def confluence(receivers,west,east):
    """First common downstream reach of the two lower tributary gauges (zero-based)."""
    def path(i):
        while i>=0:
            yield i
            i = receivers[i]
    west_path = set(path(west))
    return next(i for i in path(east) if i in west_path)


def check_output_mesh(path,xyz,tri):
    with path.open() as stream:
        for line in stream:
            if line.strip()=="$Nodes": break
        assert int(next(stream))==len(xyz)
        nodes = np.loadtxt(islice(stream,len(xyz)))
        np.testing.assert_array_equal(nodes[:,0],np.arange(1,len(xyz)+1))
        np.testing.assert_allclose(nodes[:,1:],xyz,rtol=0,atol=1e-10)
        assert next(stream).strip()=="$EndNodes" and next(stream).strip()=="$Elements"
        assert int(next(stream))==len(tri)
        elements = np.loadtxt(islice(stream,len(tri)),dtype=int)
        np.testing.assert_array_equal(elements[:,0],np.arange(1,len(tri)+1))
        assert np.all(elements[:,1:3]==[2,2])
        np.testing.assert_array_equal(elements[:,-3:],tri+1)


def compare(reference,work):
    grid = Grid(reference)
    sites = stations(reference,grid)
    verified = read_csv(reference/"analysis/station_hourly.csv")
    dates = [datetime.fromisoformat(r["hour_ending"]) for r in verified if r["station"]==sites[0][0]]
    hours = np.arange(1,len(dates)+1)
    config = (reference/"mhm/mhm.nml").read_text()
    bounds = [datetime.fromisoformat(re.search(rf'^\s*sim_{key}\s*=\s*"([^"]+)"',config,re.M)[1])
              for key in ("start","end")]
    assert dates==[bounds[0]+timedelta(hours=int(h)) for h in hours] and dates[-1]==bounds[1]
    days,remainder = divmod(len(hours),24)
    assert not remainder
    modes = ("control","edge")
    labels = {"control":"Triangles, original routing","edge":"Triangles, shared-edge routing"}
    outlet_code, = [code for code,_,i in sites if i==grid.outlet]
    metrics = []
    traces = {}
    for mode in modes:
        case = work/mode
        rows = read_csv(case/"stations.csv")
        series = profile_series(case/"closure_profiles.csv",hours,[int(r["triangle"])-1 for r in rows])
        for code,name,i in sites:
            mask = [r["station"]==code for r in rows]
            q = series[:,mask].sum(axis=1)
            upstream = sum(float(r["upstream_km2"]) for r in rows if r["station"]==code)
            ref = [r for r in verified if r["station"]==code]
            assert [datetime.fromisoformat(r["hour_ending"]) for r in ref]==dates
            quad,mrm = np.array([[float(r["drutes_m3s"]),float(r["mrm_m3s"])] for r in ref]).T
            error = q-quad
            denom = np.sum((quad-quad.mean())**2)
            metrics.append(dict(mode=mode,station=code,name=name,area_km2=upstream,
                                reference_area_km2=grid.area[i],hours=len(q),
                                peak_m3s=q.max(),reference_peak_m3s=quad.max(),
                                peak_time=dates[q.argmax()].isoformat(),reference_peak_time=dates[quad.argmax()].isoformat(),
                                peak_shift_hours=int(q.argmax()-quad.argmax()),
                                volume_m3=3600*q.sum(),reference_volume_m3=3600*quad.sum(),
                                volume_difference_pct=100*error.sum()/quad.sum(),
                                rmse_m3s=np.sqrt(np.mean(error**2)),nse=1-np.sum(error**2)/denom,
                                max_abs_vs_quad_m3s=abs(error).max(),max_abs_vs_mrm_m3s=abs(q-mrm).max(),
                                failed_vs_quad=int((abs(error)>ATOL+RTOL*abs(quad)).sum()),
                                failed_vs_mrm=int((abs(q-mrm)>ATOL+RTOL*abs(mrm)).sum())))
            traces[code,mode] = q
            traces[code,"quad"] = quad
    write_metrics(work/"station_comparison.csv",metrics)
    fig,axes = plt.subplots(3,2,figsize=(11,8),sharex=True,layout="constrained")
    for ax,(code,name,_) in zip(axes.flat,sites):
        ax.plot(dates,traces[code,"quad"],color="#26364a",lw=2,label="Quadrilaterals")
        ax.plot(dates,traces[code,"control"],color="#339388",lw=1,ls="--",label=labels["control"])
        ax.plot(dates,traces[code,"edge"],color="#ba542a",lw=1.2,label=labels["edge"])
        ax.set(title=f"{code} · {name}",ylabel="Discharge (m³/s)")
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
        ax.grid(axis="y",alpha=.22)
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.savefig(work/"station_hydrographs.png",dpi=160)
    plt.close(fig)

    tri_grid = SimpleNamespace(n=2*grid.n,ids=np.arange(1,2*grid.n+1))
    paths = [reference/"drutes"]+[work/m for m in modes]
    streams = [daily_fields(path/"daily_routed_runoff.msh",g) for path,g in zip(paths,[grid,tri_grid,tri_grid])]
    targets = np.loadtxt(work/"edge/network.csv",delimiter=",",skiprows=1,usecols=1,dtype=int)
    _,xyz,tri,_ = triangulate(reference/"drutes/mesh.msh")
    for mode in modes:
        check_output_mesh(work/mode/"daily_routed_runoff.msh",xyz,tri)
        assert "Model run completed successfully." in (work/mode/"DRUtES.log").read_text()
    edge_sites = {r["station"]:int(r["triangle"])-1 for r in read_csv(work/"edge/stations.csv")}
    quad_sites = {code:i for code,_,i in sites}
    junction = confluence(targets-1,edge_sites["W2"],edge_sites["E2"])
    quad_junction = confluence(grid.down,quad_sites["W2"],quad_sites["E2"])
    assert quad_sites["J"] == quad_junction
    jxy = xyz[tri[junction],:2].mean(axis=0)
    distance = np.linalg.norm(jxy-grid.points[quad_junction])
    # Count the actual upstream triangles independently of the preparer's area array.
    reverse = [[] for _ in targets]
    for i,receiver in enumerate(targets):
        if receiver: reverse[receiver-1].append(i)
    root, = np.flatnonzero(targets==0)
    enter = np.empty(len(targets),int)
    leave = np.empty_like(enter)
    stack = [(root,False)]
    count = 0
    while stack:
        i,visited = stack.pop()
        if visited:
            leave[i] = count
        else:
            enter[i] = count
            count += 1
            stack.append((i,True))
            stack.extend((j,False) for j in reverse[i])
    assert count==len(targets)
    upstream = leave[junction]-enter[junction]
    jrows = []
    # Keep the last visit to a parent square on each flow path. If its two
    # triangles feed disjoint branches, both through-flows are additive.
    partner = np.arange(len(targets)) ^ 1
    feeds_partner = (enter[partner]<enter) & (enter<leave[partner])
    exits = ~feeds_partner
    assert exits.reshape(-1,2).any(axis=1).all()
    wanted = {line for line in (reference/"observation_times.txt").read_text().splitlines() if line and line[0]!="#"}
    report = []
    snapshots = {}
    for day,(ref,control,edge) in enumerate(zip(*streams,strict=True)):
        date = (dates[0]+timedelta(days=day)).date()
        jrows.append(dict(date=date.isoformat(),triangle=junction+1,easting_m=jxy[0],northing_m=jxy[1],
                          offset_m=distance,upstream_km2=upstream*7812.5/1e6,
                          edge_m3s=edge[junction],quad_m3s=ref[quad_junction]))
        native = (edge*exits).reshape(-1,2).sum(axis=1)
        for mode,field in zip(modes,(control.reshape(-1,2).sum(axis=1),native)):
            hourly = traces[outlet_code,mode][24*day:24*(day+1)]
            np.testing.assert_allclose(field[grid.outlet],hourly.mean(),atol=ATOL,rtol=RTOL)
            err = field-ref
            report.append(dict(date=date.isoformat(),mode=mode,cells=grid.n,rmse_m3s=np.sqrt(np.mean(err**2)),
                               max_abs_m3s=abs(err).max(),max_abs_element=int(abs(err).argmax()+1),
                               outside_tolerance=int((abs(err)>ATOL+RTOL*abs(ref)).sum())))
        if date.isoformat() in wanted:
            snapshots[date] = (native,ref)
    assert len(report)==2*days and len(snapshots)==len(wanted)
    write_metrics(work/"daily_comparison.csv",report)
    write_metrics(work/"confluence_daily.csv",jrows)
    # Regional discharge summaries are reach flows, not runoff depths.
    from matplotlib.colors import PowerNorm, Normalize
    vmax = max(v.max() for pair in snapshots.values() for v in pair)
    limit = max(abs(a-b).max() for a,b in snapshots.values())
    for date,(a,b) in snapshots.items():
        fig,axes = plt.subplots(1,3,figsize=(10,5),layout="constrained",sharex=True,sharey=True)
        for ax,field,title in zip(axes,(a,b,a-b),("Triangle exits","Quadrilateral reach","Triangle minus quad")):
            diff = ax is axes[-1]
            im = ax.imshow(grid.raster(field),extent=grid.extent,interpolation="nearest",
                           cmap="RdBu_r" if diff else "viridis",norm=Normalize(-limit,limit) if diff else PowerNorm(.4,vmin=0,vmax=vmax))
            ax.set(title=title,xlabel="Easting (km)")
            if ax is axes[1] or diff:
                fig.colorbar(im,ax=ax if diff else list(axes[:2]),location="bottom",shrink=.8,label="m³/s")
        axes[0].set_ylabel("Northing (km)")
        fig.suptitle(f"Daily mean routed discharge · {date}")
        fig.savefig(work/f"map_{date}.png",dpi=145)
        plt.close(fig)

    site = next(i for code,_,i in sites if code=="J")
    xy = xyz[tri,:2]/1000
    centre = grid.points[site]/1000
    middle = (centre+jxy/1000)/2
    halfwidth = max(.7,abs(centre-jxy/1000).max()/2+.2)
    close = np.max(abs(xy.mean(axis=1)-middle),axis=1)<halfwidth+.2
    fig,(ax,zoom) = plt.subplots(1,2,figsize=(9,6),layout="constrained")
    ax.imshow(grid.dem,extent=grid.extent,cmap="terrain")
    for code,_,i in sites:
        ax.plot(*(grid.points[i]/1000),"ko",ms=3)
        ax.annotate(code,grid.points[i]/1000,xytext=(4,2),textcoords="offset points")
    polys = xy[close][:,[0,1,2,0]]
    zoom.add_collection(LineCollection(polys,colors="#879398",linewidths=.55))
    centres = xy.mean(axis=1)
    send = np.flatnonzero(close & (targets>0))
    dxy = centres[targets[send]-1]-centres[send]
    zoom.quiver(*centres[send].T,*dxy.T,angles="xy",scale_units="xy",scale=1.2,color="#126586",width=.0024)
    zoom.plot(*centre,"o",mfc="white",mec="black",label="Original J")
    zoom.plot(*(jxy/1000),"*",ms=10,color="#bd4c23",label="Triangle confluence")
    zoom.legend(frameon=True,fontsize=8)
    zoom.set(xlim=(middle[0]-halfwidth,middle[0]+halfwidth),ylim=(middle[1]-halfwidth,middle[1]+halfwidth),
             aspect="equal",title="Triangle routing near J")
    ax.set(title="Catchment and profiles",ylabel="Northing (km)")
    for a in (ax,zoom):
        a.set_xlabel("Easting (km)")
        a.ticklabel_format(useOffset=False)
    fig.savefig(work/"triangle_mesh.png",dpi=160)
    plt.close(fig)
    for m in metrics:
        if m["station"]==outlet_code: print(json.dumps(m),flush=True)
    with (work/"summary.md").open("w",encoding="utf-8") as out:
        print("# Triangular mesh results\n",file=out)
        print(f"Both DRUtES runs completed {len(dates):,} hourly steps on {len(tri):,} equal-area triangles. "
              "The table compares the outlet of the 600 km² catchment. Times are hour-ending model timestamps.\n",file=out)
        print("| Routing and mesh | Peak (m³/s) | Peak hour | Volume (m³) | RMSE vs. square grid (m³/s) |",file=out)
        print("|---|---:|---|---:|---:|",file=out)
        rows = [r for r in metrics if r["station"]==outlet_code]
        r = rows[0]
        print(f"| Original squares | {r['reference_peak_m3s']:.4f} | {r['reference_peak_time']} | "
              f"{r['reference_volume_m3']:,.0f} | 0 |",file=out)
        for r in rows:
            print(f"| {labels[r['mode']]} | {r['peak_m3s']:.4f} | {r['peak_time']} | "
                  f"{r['volume_m3']:,.0f} | {r['rmse_m3s']:.4g} |",file=out)
        mr = [r for r in metrics if r["mode"]=="control"]
        dr = [r for r in report if r["mode"]=="control"]
        print(f"\nWith the original routing, {sum(r['failed_vs_quad'] for r in mr):,} of {len(dates)*len(sites):,} "
              f"hourly station discharges and {sum(r['outside_tolerance'] for r in dr):,} of {grid.n*len(dr):,} "
              f"daily cell discharges exceeded the original benchmark tolerance versus square-grid DRUtES. "
              f"The largest hourly differences were {max(r['max_abs_vs_quad_m3s'] for r in mr):.4g} m³/s "
              f"versus square-grid DRUtES and {max(r['max_abs_vs_mrm_m3s'] for r in mr):.4g} m³/s versus mHM/mRM.",file=out)
        print("\n| Gauge | Square area (km²) | Triangle area (km²) | Square peak (m³/s) | "
              "Triangle peak (m³/s) | Peak shift (h) | Volume change (%) |",file=out)
        print("|---|---:|---:|---:|---:|---:|---:|",file=out)
        for r in metrics:
            if r["mode"]=="edge":
                print(f"| {r['station']} {r['name']} | {r['reference_area_km2']:.3f} | {r['area_km2']:.3f} | "
                      f"{r['reference_peak_m3s']:.4f} | {r['peak_m3s']:.4f} | {r['peak_shift_hours']:+d} | "
                      f"{r['volume_difference_pct']:+.3f} |",file=out)
        edge_j,quad_j = np.array([[r["edge_m3s"],r["quad_m3s"]] for r in jrows]).T
        print(f"\nFollowing both tributaries to their actual confluence puts the triangular gauge {distance:.1f} m "
              f"from the original J location. Its contributing area is {upstream*7812.5/1e6:.3f} km². "
              f"The peak daily means there are {edge_j.max():.4f} m³/s on triangles and {quad_j.max():.4f} m³/s "
              f"on squares. The {days}-day daily-discharge RMSE is {np.mean((edge_j-quad_j)**2)**.5:.4f} m³/s.",file=out)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("results",type=Path)
    args = parser.parse_args()
    compare(args.reference,args.results)
