"""Compare hourly closure profiles and daily cell discharge against mRM."""
import argparse
import csv
import re
from datetime import datetime,timedelta
from itertools import islice
from pathlib import Path
from tempfile import mkdtemp
import numpy as np
from netCDF4 import Dataset,num2date
from observations import Grid,grid_plot
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import Normalize,PowerNorm

ATOL,RTOL = 1.e-8,1.e-9


def stations(root,grid):
    with (root/"stations.csv").open(newline="") as src:
        rows = list(csv.DictReader(src))
    sites = []
    for row in rows:
        i = int(row["element"])-1
        if not 0<=i<grid.n:
            raise ValueError(f"Unknown station element {i+1}")
        np.testing.assert_allclose(grid.points[i],[float(row["easting_m"]),float(row["northing_m"])],rtol=0,atol=.001)
        sites.append((row["station"],row["name"],i))
    if not sites or len({s[0] for s in sites})!=len(sites):
        raise ValueError("Station identifiers must be unique")
    return sites


def indices(axis, coordinates):
    table = {round(float(v),3):i for i,v in enumerate(axis)}
    return np.array([table[round(float(v),3)] for v in coordinates])


def maps(grid,sites,snapshots,target):
    magnitude = max(float(np.max(v)) for pair in snapshots.values() for v in pair)
    span = max(float(np.max(abs(a-b))) for a,b in snapshots.values())
    qscale = PowerNorm(.4,vmin=0,vmax=max(magnitude,1.e-12))
    dscale = Normalize(-max(span,1.e-15),max(span,1.e-15))
    for dt,(a,b) in snapshots.items():
        fig,axes = plt.subplots(1,3,figsize=(11,6),layout="constrained",sharex=True,sharey=True)
        for ax,values,label in zip(axes,(a,b,a-b),("DRUtES","mHM/mRM","DRUtES minus mHM")):
            difference = ax is axes[-1]
            im = ax.imshow(grid.raster(values),extent=grid.extent,interpolation="nearest",
                           cmap="RdBu_r" if difference else "viridis",norm=dscale if difference else qscale)
            for code,_,i in sites:
                ax.plot(*(grid.points[i]/1000),"o",ms=3,mfc="white",mec="black",mew=.7)
            ax.set(title=label,xlabel="UTM easting (km)")
            ax.ticklabel_format(useOffset=False)
            if ax is axes[1] or difference:
                fig.colorbar(im,ax=ax if difference else list(axes[:2]),location="bottom",shrink=.8,
                             label="Difference (m³/s)" if difference else "Daily mean discharge (m³/s)")
        axes[0].set_ylabel("UTM northing (km)")
        fig.suptitle(f"Daily mean routed discharge · {dt:%d %b %Y}",weight="bold")
        fig.savefig(target/f"discharge_{dt:%Y%m%d}.png",dpi=160)
        plt.close(fig)


def profile_series(path, hours, pick):
    with path.open() as stream:
        if next(stream).strip() != "hour_ending,element,discharge_m3s":
            raise ValueError("Invalid closure profile header")
        values = np.loadtxt(stream, delimiter=",", ndmin=2)
    if values.shape[1] != 3 or len(values) % len(hours):
        raise ValueError("Incomplete closure profiles")
    data = values.reshape(len(hours), -1, 3)
    np.testing.assert_array_equal(data[:,:,0], np.broadcast_to(hours[:,None], data.shape[:2]))
    ids = data[0,:,1].astype(int)
    np.testing.assert_array_equal(data[:,:,1], np.broadcast_to(ids, data.shape[:2]))
    lookup = {element: j for j, element in enumerate(ids)}
    if len(lookup) != len(ids) or not np.isfinite(data[:,:,2]).all():
        raise ValueError("Invalid closure-profile data")
    return data[:,[lookup[i+1] for i in pick],2]


def daily_fields(path, grid):
    with path.open() as stream:
        if [next(stream).strip() for _ in range(3)] != ["$MeshFormat", "2.2 0 8", "$EndMeshFormat"]:
            raise ValueError("Expected Gmsh 2.2 ASCII mesh")
        day = 0
        for line in stream:
            if line.strip() != "$ElementData":
                continue
            day += 1
            header = [next(stream).strip() for _ in range(8)]
            expected = ["1", '"Daily mean routed discharge [m3/s]"', "1", str(day),
                        "3", str(day-1), "1", str(grid.n)]
            if header != expected:
                raise ValueError(f"Unexpected Gmsh field header for day {day}")
            block = np.loadtxt(islice(stream, grid.n), ndmin=2)
            if block.shape != (grid.n,2) or not np.isfinite(block[:,1]).all():
                raise ValueError(f"Incomplete Gmsh field for day {day}")
            np.testing.assert_array_equal(block[:,0], grid.ids)
            if next(stream).strip() != "$EndElementData":
                raise ValueError(f"Incomplete Gmsh data block for day {day}")
            yield block[:,1]


def detailed_fields(path, grid, hours):
    with path.open() as stream:
        header = next(stream).strip().split(",")
        cols = [header.index(name) for name in ("step", "element", "NodeDischarge_m3s")]
        for hour in hours:
            block = np.loadtxt(islice(stream,grid.n), delimiter=",", usecols=cols, ndmin=2)
            np.testing.assert_array_equal(block[:,1], grid.ids)
            if not np.all(block[:,0] == hour) or not np.isfinite(block[:,2]).all():
                raise ValueError(f"Invalid detailed discharge at hour {hour}")
            yield block[:,2]
        if any(line.strip() for line in stream):
            raise ValueError("Unexpected additional detailed discharge records")


def run(root):
    grid = Grid(root)
    sites = stations(root,grid)
    pick = [i for _,_,i in sites]
    wanted = set()
    for line in (root/"observation_times.txt").read_text().splitlines():
        stamp = line.partition("#")[0].strip()
        if stamp:
            dt = datetime.fromisoformat(stamp)
            # Older files used hour-ending timestamps. Midnight closes the preceding day.
            wanted.add((dt - timedelta(microseconds=1) if len(stamp)>10 else dt).date())
    if not wanted:
        raise ValueError("Select at least one observation date")
    target = root/"analysis"
    if target.exists():
        target = Path(mkdtemp(prefix="analysis-",dir=root))
    else:
        target.mkdir()
    grid_plot(grid,sites,target/"grid_and_stations.png")
    nml = (root/"mhm/mhm.nml").read_text()
    def sim_time(key):
        value = re.search(rf'^\s*{key}\s*=\s*["\']([^"\']+)["\']', nml, re.M | re.I)
        if value is None:
            raise ValueError(f"Missing {key} in mhm.nml")
        return datetime.fromisoformat(value.group(1))
    origin, end = sim_time("sim_start"), sim_time("sim_end")
    if origin.time() != datetime.min.time() or end.time() != origin.time() or end <= origin:
        raise ValueError("The daily comparison requires complete calendar days")
    hours = np.arange(1,(end-origin).days*24+1)
    dates = [origin+timedelta(hours=int(h)) for h in hours]
    if any(d < origin.date() or d >= end.date() for d in wanted):
        raise ValueError("An observation date is outside the simulated days")
    pairs = np.empty((len(hours),len(sites),2))
    snapshots = {}
    daily_failures = 0
    largest = -1.
    case = root/"drutes"
    config = case/"drutes.conf/output.conf"
    mode = next((v.partition("#")[0].strip() for v in config.read_text().splitlines()
                 if v.partition("#")[0].strip()), "") if config.exists() else "detailed"
    detailed = frames = None
    if mode == "profiles_daily":
        pairs[:,:,0] = profile_series(case/"closure_profiles.csv", hours, pick)
        frames = daily_fields(case/"daily_routed_runoff.msh", grid)
    elif mode == "detailed":
        detailed = detailed_fields(case/"routing_results.csv", grid, hours)
    else:
        raise ValueError(f"Unknown output mode {mode!r}")
    reference_sum = np.zeros(grid.n)
    detailed_sum = np.zeros(grid.n) if detailed is not None else None
    with Dataset(root/"mhm/output/mrm_output.nc") as src:
        time = src["time"]
        actual = num2date(time[:],time.units,calendar=getattr(time,"calendar","standard"))
        np.testing.assert_array_equal([t.isoformat() for t in actual],[t.isoformat() for t in dates])
        bounds = src[time.bounds][:]
        np.testing.assert_allclose(bounds[:,1],time[:])
        starts = num2date(bounds[:,0],time.units,calendar=getattr(time,"calendar","standard"))
        np.testing.assert_array_equal([t.isoformat() for t in starts],[(t-timedelta(hours=1)).isoformat() for t in dates])
        var = src["discharge"]
        if var.units.replace(" ","") not in ("m3/s","m3s-1") or set(var.dimensions)!={"x","y","time"}:
            raise ValueError("Unexpected mRM discharge units or dimensions")
        coords = {"x":indices(src["x"][:],grid.points[:,0]),"y":indices(src["y"][:],grid.points[:,1])}
        order = tuple(coords[d] for d in var.dimensions if d!="time")
        for k,dt in enumerate(dates):
            # Read a complete raster first. Orthogonal NetCDF indexing of two
            # vectors would select their Cartesian product, not paired cells.
            slab = var[tuple(k if d=="time" else slice(None) for d in var.dimensions)]
            b = slab[order]
            if np.ma.getmaskarray(b).any() or not np.isfinite(b).all():
                raise ValueError(f"Missing mRM discharge at {dt}")
            b = np.asarray(b)
            pairs[k,:,1] = b[pick]
            reference_sum += b
            if detailed is not None:
                field = next(detailed)
                pairs[k,:,0] = field[pick]
                detailed_sum += field
            if (k+1)%24:
                continue
            day = (dt-timedelta(hours=1)).date()
            daily_a = next(frames) if frames is not None else detailed_sum/24
            daily_b = reference_sum/24
            err = abs(daily_a-daily_b)
            daily_failures += np.count_nonzero(err > ATOL+RTOL*abs(daily_b))
            if err.max() > largest:
                largest = float(err.max())
                peak_location = day, int(err.argmax()+1)
            if day in wanted:
                snapshots[day] = daily_a, daily_b
            reference_sum.fill(0)
            if detailed is not None:
                detailed_sum.fill(0)
    if next(frames if frames is not None else detailed, None) is not None:
        raise ValueError("Unexpected additional DRUtES data")
    profile_error = abs(pairs[:,:,0]-pairs[:,:,1])
    profile_failures = np.count_nonzero(profile_error > ATOL+RTOL*abs(pairs[:,:,1]))
    failures = profile_failures + daily_failures

    fig,axes = plt.subplots((len(sites)+1)//2,2,squeeze=False,figsize=(11,2.4*((len(sites)+1)//2)),
                            layout="constrained",sharex=True)
    with (target/"station_hourly.csv").open("w",newline="") as hourly, (target/"station_metrics.csv").open("w",newline="") as stats:
        hw,sw = csv.writer(hourly),csv.writer(stats)
        hw.writerow(["hour_ending","station","drutes_m3s","mrm_m3s","difference_m3s","within_tolerance"])
        sw.writerow(["station","name","upstream_km2","hours","hours_failed","max_abs_m3s","rmse_m3s",
                     "drutes_peak_m3s","mrm_peak_m3s","drutes_peak_time","mrm_peak_time","drutes_volume_m3","mrm_volume_m3"])
        for j,(code,name,i) in enumerate(sites):
            a,b = pairs[:,j,:].T
            ok = abs(a-b)<=ATOL+RTOL*abs(b)
            for dt,l,r,passed in zip(dates,a,b,ok):
                hw.writerow([dt.isoformat(),code,l,r,l-r,bool(passed)])
            sw.writerow([code,name,grid.area[i],len(hours),int((~ok).sum()),abs(a-b).max(),np.sqrt(np.mean((a-b)**2)),
                         a.max(),b.max(),dates[a.argmax()].isoformat(),dates[b.argmax()].isoformat(),3600*a.sum(),3600*b.sum()])
            ax = axes.flat[j]
            ax.plot(dates,a,color="#137c83",lw=1.8,label="DRUtES")
            ax.plot(dates,b,color="#a65131",lw=1.2,ls="--",label="mHM/mRM")
            ax.set(title=f"{code} · {name}",ylabel="Discharge (m³/s)")
            ax.grid(axis="y",alpha=.22)
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
        axes.flat[0].legend(frameon=False)
        for ax in list(axes.flat)[len(sites):]:
            ax.set_visible(False)
    fig.savefig(target/"station_hydrographs.png",dpi=160)
    plt.close(fig)
    maps(grid,sites,snapshots,target)
    status = "FAIL" if failures else "PASS"
    report = (f"{status} · routed discharge comparison\n"
              f"Hourly closure profiles: {profile_failures:,} of {profile_error.size:,} outside tolerance; "
              f"maximum difference {profile_error.max():.12g} m³/s\n"
              f"Daily cell means: {daily_failures:,} of {grid.n*(len(hours)//24):,} outside tolerance; "
              f"maximum difference {largest:.12g} m³/s at element {peak_location[1]} on {peak_location[0]}\n"
              f"Tolerance: {ATOL:g} + {RTOL:g} * |mRM| m³/s\n")
    (target/"summary.txt").write_text(report,encoding="utf-8")
    print(report, f"Results in {target}",sep="\n")
    return 2 if failures else 0


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory",type=Path,nargs="?",default=Path(__file__).resolve().parent)
    raise SystemExit(run(parser.parse_args().run_directory.resolve()))
