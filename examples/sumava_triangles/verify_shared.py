"""Verify the rectangular-equivalent channel solution against the original DRUtES and mRM outputs."""
import argparse
import csv
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from netCDF4 import Dataset, num2date
from compare import (ATOL, RTOL, Grid, check_output_mesh, daily_fields, plt, profile_series,
                     read_csv, stations, triangulate, write_metrics)
from analyze import indices
import matplotlib.dates as mdates


def verify(reference, case, previous=None):
    grid = Grid(reference)
    sites = stations(reference, grid)
    picks = np.array([el for _, _, el in sites])
    start = datetime(2001,6,1)
    hours = np.arange(1,1465)
    dates = [start+timedelta(hours=int(h)) for h in hours]
    geometry = triangulate(reference/"drutes/mesh.msh")
    check_output_mesh(case/"daily_routed_runoff.msh",geometry[1],geometry[2])
    grouped = profile_series(case/"closure_profiles.csv", hours, 2*picks)
    square = profile_series(reference/"drutes/closure_profiles.csv", hours, picks)
    gridded = daily_fields(case/"daily_routed_runoff.msh", SimpleNamespace(n=2*grid.n,ids=np.arange(1,2*grid.n+1)))
    original = daily_fields(reference/"drutes/daily_routed_runoff.msh", grid)
    reference_profiles = np.empty_like(square)
    daily = []
    with Dataset(reference/"mhm/output/mrm_output.nc") as src:
        t = src["time"]
        endpoints = num2date(t[:],t.units,calendar=getattr(t,"calendar","standard"))
        assert [x.isoformat() for x in endpoints]==[d.isoformat() for d in dates]
        starts = num2date(src[t.bounds][:,0],t.units,calendar=getattr(t,"calendar","standard"))
        assert [x.isoformat() for x in starts]==[(d-timedelta(hours=1)).isoformat() for d in dates]
        var = src["discharge"]
        assert var.units.replace(" ","") in ("m3/s","m3s-1")
        coords = {d:indices(src[d][:],grid.points[:,k]) for k,d in enumerate(("x","y"))}
        order = tuple(coords[d] for d in var.dimensions if d!="time")
        total = np.zeros(grid.n)
        for k,dt in enumerate(dates):
            field = var[tuple(k if d=="time" else slice(None) for d in var.dimensions)][order]
            assert not np.ma.getmaskarray(field).any() and np.isfinite(field).all()
            reference_profiles[k] = field[picks]
            total += field
            if (k+1)%24:
                continue
            pair = next(gridded).reshape(-1,2)
            np.testing.assert_array_equal(pair[:,0], pair[:,1])
            q = next(original)
            m = total/24
            err = abs(pair[:,0]-q)
            other = abs(pair[:,0]-m)
            daily.append(dict(date=(dt-timedelta(hours=1)).date(),reaches=grid.n,
                              nonidentical_square=int(np.count_nonzero(err)),max_abs_square_m3s=err.max(),
                              outside_mrm=int(np.count_nonzero(other>ATOL+RTOL*abs(m))),max_abs_mrm_m3s=other.max()))
            total.fill(0)
    assert next(gridded,None) is None and next(original,None) is None
    write_metrics(case/"daily_agreement.csv",daily)
    edge = None
    if previous:
        by_station = {r["station"]:int(r["triangle"])-1 for r in read_csv(previous/"edge/stations.csv")}
        edge = profile_series(previous/"edge/closure_profiles.csv",hours,[by_station[c] for c,_,_ in sites])
    rows = []
    fig,axes = plt.subplots(3,2,figsize=(11,8),sharex=True,layout="constrained")
    for j,(code,name,_) in enumerate(sites):
        a,b,m = grouped[:,j],square[:,j],reference_profiles[:,j]
        err,other = abs(a-b),abs(a-m)
        rows.append(dict(station=code,hours=len(a),nonidentical_square=int(np.count_nonzero(err)),
                         max_abs_square_m3s=err.max(),outside_mrm=int(np.count_nonzero(other>ATOL+RTOL*abs(m))),
                         max_abs_mrm_m3s=other.max(),peak_m3s=a.max(),peak_hour=dates[a.argmax()].isoformat(),
                         volume_m3=3600*a.sum()))
        ax = axes.flat[j]
        if edge is not None: ax.plot(dates,edge[:,j],color="#b26f37",lw=1,label="Original shared-edge triangles")
        ax.plot(dates,b,color="#26364a",lw=2.2,label="Rectangular DRUtES")
        ax.plot(dates,a,color="#54b8aa",lw=1.1,ls="--",label="Triangles with shared reaches")
        ax.set(title=f"{code} · {name}",ylabel="Discharge (m³/s)")
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    axes.flat[0].legend(fontsize=8,frameon=False)
    fig.savefig(case/"verified_hydrographs.png",dpi=165)
    plt.close(fig)
    write_metrics(case/"profile_agreement.csv",rows)
    summary = []
    for label,records,key in (("Hourly station discharges",rows,"hours"),("Daily reach discharges",daily,"reaches")):
        n = sum(r[key] for r in records)
        unequal = sum(r["nonidentical_square"] for r in records)
        outside = sum(r["outside_mrm"] for r in records)
        square_max = max(r["max_abs_square_m3s"] for r in records)
        mrm_max = max(r["max_abs_mrm_m3s"] for r in records)
        summary.append(f"{label}: {n:,} checked, {unequal:,} different from rectangular DRUtES "
                       f"(max {square_max:.12g} m³/s), {outside:,} outside tolerance against mRM "
                       f"(max {mrm_max:.12g} m³/s).")
    summary.append("Both triangle values in every parent reach agreed exactly on all 61 days.")
    text = "\n".join(summary)+"\n"
    (case/"verification.txt").write_text(text,encoding="utf-8")
    print(text)
    if any(r["nonidentical_square"] or r["outside_mrm"] for r in rows+daily):
        raise SystemExit(2)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("case",type=Path)
    parser.add_argument("--previous",type=Path)
    args = parser.parse_args()
    verify(args.reference,args.case,args.previous)
