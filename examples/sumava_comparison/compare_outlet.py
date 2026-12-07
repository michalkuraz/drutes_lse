"""Compare hourly outlet records on their native time axes."""
from pathlib import Path
from datetime import datetime, timedelta
import csv
import numpy as np
from netCDF4 import Dataset, num2date
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

root = Path(__file__).resolve().parent
result = root / "comparison"
result.mkdir(exist_ok=True)
dr = np.genfromtxt(root/"drutes/outlet_hydrograph.csv", delimiter=",", names=True)
origin = datetime(2001, 6, 1)
dates = [origin + timedelta(hours=float(h)) for h in dr["time_hours"]]
np.testing.assert_array_equal(dr["time_hours"], np.arange(1,1465))
a = dr["outlet_Q_m3s"]
with Dataset(root/"mhm/input/morph/input.nc") as morph:
    accumulation = morph["facc"][:]
    outlets = np.argwhere(np.ma.filled(accumulation == accumulation.count(), False))
    if outlets.shape != (1, 2):
        raise ValueError("Expected one outlet draining all active cells")
    row, col = outlets[0]
    outlet_x, outlet_y = morph["x"][col], morph["y"][row]
with Dataset(root/"mhm/output/mrm_output.nc") as ds:
    v = ds["discharge"]
    x, = np.flatnonzero(np.isclose(ds["x"][:],outlet_x,rtol=0,atol=.01))
    y, = np.flatnonzero(np.isclose(ds["y"][:],outlet_y,rtol=0,atol=.01))
    idx = {"x":x, "y":y, "time":slice(None)}
    q = v[tuple(idx[d] for d in v.dimensions)]
    assert not np.ma.getmaskarray(q).any() and v.units.replace(" ","") in ("m3s-1","m3/s")
    b = np.asarray(q)
    time = ds["time"]
    stamps = num2date(time[:], time.units, calendar=getattr(time,"calendar","standard"))
    assert [t.isoformat() for t in stamps] == [t.isoformat() for t in dates]
assert np.isfinite(a).all() and np.isfinite(b).all()
diff = a-b
ok = np.abs(diff) <= 1e-8 + 1e-9*np.abs(b)
with (result/"hourly_outlet.csv").open("w",newline="") as out:
    w = csv.writer(out)
    w.writerow(["hour_ending","drutes_m3_s","mhm_mrm_m3_s","drutes_minus_mhm_m3_s","within_tolerance"])
    w.writerows(zip([s.isoformat() for s in dates],a,b,diff,ok))
lines = [f"Aligned hours: {len(a)}, within tolerance: {ok.sum()}",
         f"Max absolute difference: {abs(diff).max():.12g} m3/s at {dates[np.argmax(abs(diff))]}",
         f"RMSE: {np.sqrt(np.mean(diff**2)):.12g} m3/s"]
for label,values in [("DRUtES",a),("mHM/mRM",b)]:
    lines.append(f"{label} peak: {values.max():.12g} m3/s at {dates[np.argmax(values)]}; volume: {values.sum()*3600:.12g} m3")
lines.append(f"Signed volume difference (DRUtES minus mHM): {diff.sum()*3600:.12g} m3")
(result/"metrics.txt").write_text("\n".join(lines)+"\n")
print("\n".join(lines))
fig,(top,bot)=plt.subplots(2,1,sharex=True,figsize=(10,5.7),layout="constrained",gridspec_kw={"height_ratios":[2,1]})
top.plot(dates,a,color="#176b77",label="DRUtES_lse",lw=2.2)
top.plot(dates,b,color="#b04d22",label="mHM/mRM",ls="--",lw=1.2)
top.set_ylabel("Discharge (m³/s)")
top.legend(frameon=False)
bot.plot(dates,diff,color="#66416b",lw=1)
bot.axhline(0,color="grey",lw=.6)
bot.set_ylabel("DRUtES − mHM (m³/s)")
bot.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
for ax in (top,bot):
    ax.spines[['right','top']].set_visible(False)
    ax.grid(axis="y",alpha=.18)
fig.suptitle("Synthetic Šumava catchment  |  Hourly outlet discharge, June–July 2001")
fig.savefig(result/"outlet_comparison.png",dpi=180)
