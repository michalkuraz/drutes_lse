"""Prepare the synthetic 1 km comparison from an mHM v6 domain_01 template."""
from pathlib import Path
import re
import shutil
import subprocess
import sys
import os
from datetime import date, timedelta

import numpy as np
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap

root = Path(__file__).resolve().parent
template = Path(sys.argv[1]) / "examples/domain_01"
mhm = root / "mhm"
drutes = root / "drutes"
for path in [mhm/"input/meteo", mhm/"input/morph", mhm/"output", drutes/"drutes.conf"]:
    path.mkdir(exist_ok=True, parents=True)

nx, ny, nd = 25, 24, 61
cell = 1000
west, north = 395000, 5430000
start = date(2001, 6, 1)
dates = [start + timedelta(days=i) for i in range(nd)]
r, c = np.indices((ny, nx))
mountain = r >= 18
vr, vc = np.indices((ny+1, nx+1))
def elevation(row, col):
    valley = 12.5 + 2.4*np.sin(row/5)
    relief = np.maximum(row-18, 0)
    return 545 + 2.8*row + 4*np.abs(col-valley) + relief*(108 + 15*np.cos(col/3.5))
vz = elevation(vr, vc)
z = (vz[:-1,:-1]+vz[1:,:-1]+vz[:-1,1:]+vz[1:,1:])/4
gx = (vz[:-1,1:]+vz[1:,1:]-vz[:-1,:-1]-vz[1:,:-1])/(2*cell)
gy = (vz[:-1,1:]+vz[:-1,:-1]-vz[1:,1:]-vz[1:,:-1])/(2*cell)
slope = 100*np.hypot(gx,gy)
aspect = np.degrees(np.arctan2(-gx,-gy))%360
x = west+(c[0]+0.5)*cell
y = north-(r[:,0]+0.5)*cell
xx, yy = np.meshgrid(x,y)
try:
    from pyproj import Transformer
    lon,lat = Transformer.from_crs(32633,4326,always_xy=True).transform(xx,yy)
except ImportError:
    binary = shutil.which("cs2cs") or r"C:\Program Files\QGIS 3.36.3\bin\cs2cs.exe"
    env = dict(os.environ, PROJ_DATA=str(Path(binary).parents[1]/"share/proj"))
    result = subprocess.run([binary,"+proj=utm","+zone=33","+datum=WGS84","+to","+proj=longlat","+datum=WGS84","-f","%.10f"],
        input="".join(f"{a} {b}\n" for a,b in zip(xx.flat,yy.flat)),text=True,capture_output=True,check=True,env=env)
    lon,lat = np.array([s.split()[:2] for s in result.stdout.splitlines()],float).T.reshape(2,ny,nx)

dirs = [(0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1)]
receiver = np.zeros_like(r)
fdir = np.zeros_like(r)
length = np.zeros_like(z)
for i,j in np.ndindex(z.shape):
    best = 0.
    for k,(di,dj) in enumerate(dirs):
        a,b = i+di,j+dj
        if not (0<=a<ny and 0<=b<nx): continue
        dist = cell*np.hypot(di,dj)
        drop = (z[i,j]-z[a,b])/dist
        if drop > best:
            best=drop
            receiver[i,j]=1+a*nx+b
            fdir[i,j]=2**k
            length[i,j]=dist
out, = np.flatnonzero(receiver.ravel()==0)
assert out//nx==0
fdir.flat[out]=64  # Northwards out of the active mask
area = np.ones(z.size,int)
for i in np.argsort(-z.ravel()):
    dest=receiver.flat[i]
    if dest: area[dest-1]+=area[i]
assert area[out]==nx*ny and mountain.sum()==150

# Shared daily fields. Four synoptic events add orographic enhancement.
rng=np.random.default_rng(907)
t=np.arange(nd)[:,None,None]
wet=rng.random(nd)<0.31
background=(wet*rng.uniform(1.0,6.0,nd))[:,None,None]*(1+.17*np.cos(c/6+r/7+t/10))
rain=background.copy()
for day,peak,centre,width in [(6,44,7,0.9),(21,66,15,1.15),(39,52,10,1.1),(52,72,17,.95)]:
    pulse=np.exp(-0.5*((t-day)/width)**2)
    rain+=pulse*(6.5+.13*c+mountain*(peak-8)*(.65+.35*np.exp(-((c-centre)/6)**2)))
rain=np.round(np.where(rain<.1,0,rain),3)
temp=np.round(16+2.7*np.sin((t-14)/27)+1.4*np.sin(t/3.3)-.006*(z-545)-.032*rain,3)
pet=np.round(np.maximum(.65,3.8+.035*(temp-16)+.45*np.cos(t/6)-.055*rain),3)
fields={"pre":rain,"tavg":temp,"pet":pet}

def nc(relative, values):
    """Use the installed mHM example's variable types, coordinates and attributes."""
    with Dataset(template/"input"/relative) as src, Dataset(mhm/"input"/relative,"w") as dst:
        dst.title="Synthetic Sumava headwaters comparison"
        dst.Conventions="CF-1.8"
        dst.projected_crs="EPSG:32633"
        for key in src.dimensions:
            n={"x":nx,"xc":nx,"y":ny,"yc":ny,"time":1 if "lc_periods" in relative else nd,"bnds":2}[key]
            dst.createDimension(key,n)
        for key,v in src.variables.items():
            w=dst.createVariable(key,v.dtype,v.dimensions,fill_value=getattr(v,"_FillValue",None))
            w.setncatts({a:v.getncattr(a) for a in v.ncattrs() if a!="_FillValue"})
            if key in ("time","time_bnds"):
                w.units="days since 2001-06-01 00:00:00"
            w[:]=values[key]
coord=dict(x=x,y=y,xc=x,yc=y,lon=lon,lat=lat,x_bnds=np.array([x-500,x+500]).T,y_bnds=np.array([y+500,y-500]).T)
for name,data in fields.items():
    nc("meteo/"+name+".nc",{**coord,"time":np.arange(nd),name:data})
nc("meteo/mask.nc",{**coord,"mask":np.ones_like(r)})
nc("morph/input.nc",{**coord,"dem":z,"slope":slope,"aspect":aspect,"fdir":fdir,"facc":area.reshape(z.shape),
    "soil_class":1,"geology_class":1,"LAI_class":1})
nc("morph/lc_periods.nc",{**coord,"land_cover":1,"time":[0],"time_bnds":[[0,nd]]})
for name in ["geology_classdefinition.txt","LAI_classdefinition.txt","soil_classdefinition.txt"]:
    shutil.copyfile(template/"input/morph"/name,mhm/"input/morph"/name)
def set_nml(text,key,value):
    updated,n=re.subn(r"(?m)^(\s*"+key+r"\s*=\s*).+$",lambda m:m[1]+value,text)
    assert n>0,key
    return updated
nml=(template/"mhm.nml").read_text()
for name,value in dict(project_details='"Synthetic Sumava headwaters"',setup_description='"Shared 1 km comparison grid"',
    simulation_type='"synthetic experiment"',history='"Deterministic synthetic input generation"',sim_start='"2001-06-01 00:00"',
    eval_start='"2001-06-01 00:00"',sim_end='"2001-08-01 00:00"',hydro="1000.",route="1000.",routing="2",pet="-2",
    frac_night_temp="12*0.0",frac_night_pre="12*0.5",frac_night_pet="12*0.5").items():
    nml=set_nml(nml,name,value)
nml=nml.replace("&config_mpr", "&config_mpr\n  read_restart = .true.\n  restart_input_path = 'input/morph/effective.nc'")
(mhm/"mhm.nml").write_text(nml)
params=(template/"parameters.nml").read_text()
params=re.sub(r"&routing_3\b.*?/", "&routing_2\n  streamflow_celerity = 1.0, .false.\n/",params,flags=re.S)
params=re.sub(r"&pet_m1\b.*?/","&pet_m2\n  correction_factor_min = 1.0, .false.\n  correction_factor_delta = 0.0, .false.\n  aspect_threshold = 180.0, .false.\n/",params,flags=re.S)
(mhm/"parameters.nml").write_text(params)
outputs=set_nml((template/"outputs.nml").read_text(),"output_frequency","1")
(mhm/"outputs.nml").write_text(set_nml(outputs,"output_double_precision",".true."))
def node(i,j):return 1+i*(nx+1)+j
with (drutes/"mesh.msh").open("w") as f:
    f.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{vz.size}\n")
    for i,j in np.ndindex(vz.shape):
        f.write(f"{node(i,j)} {west+cell*j} {north-cell*i} {vz[i,j]:.12f}\n")
    f.write(f"$EndNodes\n$Elements\n{z.size}\n")
    for i,j in np.ndindex(z.shape):
        f.write(f"{i*nx+j+1} 3 2 1 1 {node(i,j)} {node(i+1,j)} {node(i+1,j+1)} {node(i,j+1)}\n")
    f.write("$EndElements\n")
with (drutes/"weather.csv").open("w") as f:
    f.write(f"day,element,rain_mm,tmean_c,pet_mm\n{nd},{z.size}\n")
    for d,i,j in np.ndindex(rain.shape):
        f.write(f"{d+1},{1+i*nx+j},{rain[d,i,j]:.3f},{temp[d,i,j]:.3f},{pet[d,i,j]:.3f}\n")
with (drutes/"network.csv").open("w") as f:
    f.write("element,downstream,length_m,celerity_m_s\n")
    for i in range(z.size):
        f.write(f"{i+1},{receiver.flat[i]},{length.flat[i]:.12f},{int(i!=out)}\n")
conf=drutes/"drutes.conf"
(conf/"global.conf").write_text("hydrology\nmesh.msh\nweather.csv\nregions\ndrutes.conf/materials.conf\n")
(conf/"terrain.conf").write_text("mesh_z\n")
(conf/"routing.conf").write_text("mrm\ny\nnetwork.csv\n")
# Prescribe effective parameters in mHM's native MPR restart layout so
# regionalization cannot silently create different effective soils or rates.
thick=np.array([200.,800.])
theta_sat,theta_fc,theta_wilt=.45,.30,.10
roots=np.array([.75,.25])
fast,slow,perco,base=.08,.012,.002,.001
canopy,threshold,melt_dry,melt_max,melt_inc=1.65,1.,1.5,4.,.5
(conf/"materials.conf").write_text(
    "# Shared effective soil and reservoir parameters; all storages in mm.\n"
    f"1 1\n1 2 0 2 1\n{canopy} 0\n1 {threshold} 15 {melt_dry} {melt_max} {melt_inc}\n"
    f"20 {fast} {slow} 1 {perco} {base} 10 75\n" +
    "".join(f"{h} {theta_sat} {theta_fc} {theta_wilt} 2.5 {rootfrac} {theta_fc/2}\n" for h,rootfrac in zip(thick,roots)))
soil="L1_SoilHorizons"
lc="L1_LandCoverPeriods"
lai="L1_LAITimesteps"
with Dataset(mhm/"input/morph/effective.nc","w") as ds:
    ds.title="Shared prescribed effective parameters for process equivalence"
    for name,n in [("x",nx),("y",ny),(soil,2),(lc,1),(lai,12),("bnds",2)]:
        ds.createDimension(name,n)
    for name,values in [("x",x),("y",y)]:
        axis=ds.createVariable(name,"f8",(name,))
        axis[:]=values
        axis.units="m"
    for name,val in [("mask_col_cnt",np.full(ny,nx)),("mask_cum_col_cnt",nx*np.arange(ny))]:
        ds.createVariable(name,"i8",("y",))[:]=val
    for name,val in [("lon",lon),("lat",lat)]:
        w=ds.createVariable(name,"f8",("y","x"))
        w[:]=val
        w.units="degrees_east" if name=="lon" else "degrees_north"
    meta=ds.createVariable("mpr_meta","i4")
    meta.lai_time_step=np.int32(0)
    meta.n_lai_periods=np.int32(12)
    meta.n_land_cover_periods=np.int32(1)
    meta.domain=np.int32(1)
    meta.time_stamp="2001-06-01 00:00"
    for name,dtype,bounds in [(lai,"i4",np.c_[np.arange(1,13),np.arange(2,14)]),
                              (soil,"f8",[[0,200],[200,1000]])]:
        axis=ds.createVariable(name,dtype,(name,))
        axis.bounds=name+"_bnds"
        axis[:]=np.asarray(bounds)[:,0]
        ds.createVariable(axis.bounds,dtype,(name,"bnds"))[:]=bounds
        if name==soil: axis.units="mm"
    # K variables in mHM are days. DRUtES reads fractions per one-hour step.
    for name,val,dims in [
        ("fSealed",0,(lc,)),("maxInter",canopy,(lai,)),("tempThresh",threshold,(lc,)),
        ("degDayNoPre",melt_dry,(lc,)),("degDayInc",melt_inc,(lc,)),("degDayMax",melt_max,(lc,)),
        ("fAsp",1,()),("unsatThresh",20,()),("karstLoss",1,()),("sealedThresh",2,()),("alpha",0,(lc,)),
        ("kfastFlow",1/(24*fast),(lc,)),("kSlowFlow",1/(24*slow),(lc,)),
        ("kPerco",1/(24*perco),(lc,)),("kBaseFlow",1/(24*base),(lc,)),
        ("fRoots",roots,(lc,soil)),("soilMoistSat",theta_sat*thick,(lc,soil)),
        ("soilMoistFC",theta_fc*thick,(lc,soil)),("wiltingPoint",theta_wilt*thick,(lc,soil)),
        ("soilMoistExp",np.full(2,2.5),(lc,soil))]:
        w=ds.createVariable("L1_"+name,"f8",dims+("y","x"),fill_value=-9999.,zlib=True)
        w[:]=np.broadcast_to(np.asarray(val).reshape(-1,1,1),w.shape) if dims else val
# Re-read the independently serialized forcing fields and compare all day/cell pairs.
csv=np.loadtxt(drutes/"weather.csv",delimiter=",",skiprows=2).reshape(nd,ny,nx,5)
for k,name in enumerate(fields,2):
    with Dataset(mhm/"input/meteo"/(name+".nc")) as ds:
        np.testing.assert_array_equal(csv[:,:,:,k],ds[name][:])
np.testing.assert_array_equal(csv[:,:,:,1],np.broadcast_to(r*nx+c+1,rain.shape))
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":"white"})
fig,(ax,profile)=plt.subplots(1,2,figsize=(11,4.7),layout="constrained",gridspec_kw={"width_ratios":[1.05,1]})
im=ax.imshow(z,extent=(0,nx,0,ny),cmap=LinearSegmentedColormap.from_list("relief",["#eef4dc","#acd0a6","#91ad76","#a58a69","#735644"]),aspect="equal")
segments=[]
for i in np.flatnonzero((area>=14)&(receiver.ravel()>0)):
    j=receiver.flat[i]-1
    segments.append([(i%nx+.5,ny-i//nx-.5),(j%nx+.5,ny-j//nx-.5)])
ax.add_collection(LineCollection(segments,colors="#134b72",linewidths=1))
ax.scatter(out%nx+.5,ny-.5,marker="*",s=105,color="#c32727",edgecolors="white",label="Outlet")
ax.axhline(6,color="#20272c",ls="--",lw=1,label="Mountain boundary")
ax.legend(loc="upper left",fontsize=8)
fig.colorbar(im,ax=ax,label="Elevation (m)",shrink=.85)
ax.set(xlabel="East (km)",ylabel="North (km)",title="Elevation and drainage")
profile.fill_between(np.arange(ny)+.5,z.min(1),z.max(1),color="#c5dac9",label="Range across each row")
profile.plot(np.arange(ny)+.5,z.mean(1),color="#274f41",label="Mean elevation")
profile.axvspan(18,24,color="#dbb68c",alpha=.32)
profile.set(xlabel="Distance south from outlet boundary (km)",ylabel="Elevation (m)",title="Lowland to headwaters",xlim=(0,24))
profile.legend(loc="upper left",fontsize=8)
fig.suptitle("Synthetic Šumava-inspired catchment  |  600 km²",fontweight="bold")
fig.savefig(root/"terrain.png",dpi=180);plt.close(fig)

fig,axes=plt.subplots(3,1,figsize=(10,6.4),sharex=True,layout="constrained")
for ax,(label,data) in zip(axes,[("Rainfall (mm/day)",rain),("Temperature (°C)",temp),("PET (mm/day)",pet)]):
    for zone,col,name in [(mountain,"#943e21","Mountain headwaters"),(~mountain,"#22658a","Lower catchment")]:
        ax.plot(dates,data[:,zone].mean(1),color=col,lw=1.8,label=name)
    ax.set_ylabel(label);ax.grid(axis="y",alpha=.18)
axes[0].legend(loc="upper left", ncol=1,frameon=False)
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
fig.suptitle("Daily forcing by elevation zone  |  June–July 2001",fontweight="bold")
fig.savefig(root/"weather.png",dpi=180);plt.close(fig)
print("Outlet ID",out+1,"DEM",z.min(),z.max(),"slopes",slope[mountain].mean(),slope[~mountain].mean())
for zone in (mountain,~mountain):
    print("Zonal rain total and peak daily mean", rain[:,zone].mean(1).sum(),rain[:,zone].mean(1).max())
