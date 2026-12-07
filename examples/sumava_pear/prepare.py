"""Regrid the comparison inputs onto the pear-shaped watershed."""
from pathlib import Path
import os
import argparse
import shutil
import subprocess
import numpy as np
from netCDF4 import Dataset
root = Path(__file__).resolve().parent
base = root.parent / "sumava_comparison"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--fine", action="store_true", help="export the 125 m server case")
fine = parser.parse_args().fine
cell = 125 if fine else 1000
if fine:
    import refined as g
    parent_case = root
    root = root.parent/"sumava_pear_fine"
else:
    import terrain as g
count = g.active.sum()
mhm, drutes = root/"mhm", root/"drutes"
drutes.mkdir(parents=True,exist_ok=True)
(mhm/"output").mkdir(parents=True, exist_ok=True)
shutil.copytree(base/"drutes/drutes.conf", drutes/"drutes.conf", dirs_exist_ok=True)
for folder in ("meteo","morph"):
    (mhm/"input"/folder).mkdir(parents=True, exist_ok=True)
for src in (base/"mhm/input/morph").glob("*.txt"):
    shutil.copyfile(src, mhm/"input/morph"/src.name)
for src in (base/"mhm").glob("*.nml"):
    shutil.copyfile(src,mhm/src.name)

if fine:
    nml = mhm/"mhm.nml"
    import re
    data,n = re.subn(r"(?m)^(\s*(?:hydro|route)\s*=\s*)1000\.",r"\g<1>125.",nml.read_text())
    assert n == 2
    nml.write_text(data.replace("Shared 1 km comparison grid","Shared 125 m comparison grid"))
x = 1000*g.west + cell*(np.arange(g.nx)+.5)
y = 1000*g.north - cell*(np.arange(g.ny)+.5)
xx,yy = np.meshgrid(x,y)
try:
    from pyproj import Transformer
    lon,lat = Transformer.from_crs(32633,4326,always_xy=True).transform(xx,yy)
except ImportError:
    exe = shutil.which("cs2cs") or r"C:\Program Files\QGIS 3.36.3\bin\cs2cs.exe"
    env = os.environ.copy()
    if os.name == "nt":
        env["PROJ_DATA"] = str(Path(exe).parents[1]/"share/proj")
    converted = subprocess.run([exe,"+proj=utm","+zone=33","+datum=WGS84","+to","+proj=longlat",
                                "+datum=WGS84","-f","%.10f"],check=True,capture_output=True,text=True,
                               input="".join(f"{e} {n}\n" for e,n in zip(xx.flat,yy.flat)),env=env)
    lon,lat = np.array([s.split()[:2] for s in converted.stdout.splitlines()],float).T.reshape(2,*xx.shape)

t = np.arange(61)[:,None,None]
rng = np.random.default_rng(907)
wet = rng.random(61)<.31
c = 24*(g.col-g.col[g.active].min())/np.ptp(g.col[g.active])
r = 23*g.row/(g.ny-1)
rain = (wet*rng.uniform(1,6,61))[:,None,None]*(1+.17*np.cos(c/6+r/7+t/10))
for day,peak,centre,width in [(6,44,7,.9),(21,66,15,1.15),(39,52,10,1.1),(52,72,17,.95)]:
    pulse = np.exp(-.5*((t-day)/width)**2)
    rain += pulse*(6.5+.13*c+g.mountain*(peak-8)*(.65+.35*np.exp(-((c-centre)/6)**2)))
rain = np.round(np.where(rain<.1,0,rain),3)
temp = np.round(16+2.7*np.sin((t-14)/27)+1.4*np.sin(t/3.3)-.006*(g.z-545)-.032*rain,3)
pet = np.round(np.maximum(.65,3.8+.035*(temp-16)+.45*np.cos(t/6)-.055*rain),3)
if fine:
    def refine_forcing(key):
        with Dataset(parent_case/f"mhm/input/meteo/{key}.nc") as nc:
            return nc[key][:].filled(np.nan).repeat(g.factor,axis=1).repeat(g.factor,axis=2)
    rain,temp,pet = [refine_forcing(k) for k in ("pre","tavg","pet")]
acc = np.zeros_like(g.ids)
acc[g.active] = g.area
values = dict(x=x,xc=x,y=y,yc=y,lon=lon,lat=lat,x_bnds=np.c_[x-cell/2,x+cell/2],y_bnds=np.c_[y+cell/2,y-cell/2],
              mask=1,dem=g.z,fdir=g.fdir,slope=g.slope,aspect=g.aspect,facc=acc,
              soil_class=1,geology_class=1,LAI_class=1,land_cover=1,pre=rain,tavg=temp,pet=pet,
              mask_col_cnt=g.width,mask_cum_col_cnt=np.r_[0,np.cumsum(g.width)[:-1]])
for src in sorted((base/"mhm/input").rglob("*.nc")):
    with Dataset(src) as old, Dataset(mhm/src.relative_to(base/"mhm"),"w") as new:
        new.setncatts({k:old.getncattr(k) for k in old.ncattrs()})
        new.title = "Synthetic pear-shaped Sumava headwaters"
        for key,dim in old.dimensions.items():
            new.createDimension(key,{"x":g.nx,"xc":g.nx,"y":g.ny,"yc":g.ny}.get(key,len(dim)))
        for key,v in old.variables.items():
            fill = getattr(v,"_FillValue",None)
            w = new.createVariable(key,v.dtype,v.dimensions,fill_value=fill,zlib=v.ndim>=2)
            w.setncatts({a:v.getncattr(a) for a in v.ncattrs() if a!="_FillValue"})
            if key in values:
                data = values[key]
            elif v.dimensions[-2:] == ("y","x"):
                # The reference experiment prescribes uniform effective parameters.
                data = v[...,0:1,0:1]
                np.testing.assert_array_equal(v[:],np.broadcast_to(data,v.shape))
            else:
                data = v[...]
            if fill is not None and v.dimensions[-2:] in (("y","x"),("yc","xc")):
                data = np.where(g.active,data,fill)
            w[...] = data
        if src.name == "effective.nc":
            mask = new.createVariable("mask","i4",("y","x"),fill_value=-9999)
            mask[:] = np.where(g.active,1,-9999)

node = np.zeros_like(g.used,dtype=int)
node[g.used] = np.arange(1,g.used.sum()+1)
with (drutes/"mesh.msh").open("w") as f:
    f.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{g.used.sum()}\n")
    for i,j in zip(*np.where(g.used)):
        f.write(f"{node[i,j]} {1000*g.west+cell*j:.0f} {1000*g.north-cell*i:.0f} {g.vz[i,j]:.12f}\n")
    f.write(f"$EndNodes\n$Elements\n{g.active.sum()}\n")
    for i,j in zip(*np.where(g.active)):
        f.write(f"{g.ids[i,j]} 3 2 1 1 {node[i,j]} {node[i+1,j]} {node[i+1,j+1]} {node[i,j+1]}\n")
    f.write("$EndElements\n")
with (drutes/"network.csv").open("w") as f:
    f.write("element,downstream,length_m,celerity_m_s\n")
    for i,d,dist in zip(g.ids[g.active],g.dest,g.length[g.active]):
        f.write(f"{i},{d},{dist:.12f},{int(d!=0)}\n")
with (drutes/"weather.csv").open("w") as f:
    f.write(f"day,element,rain_mm,tmean_c,pet_mm\n61,{count}\n")
    for day in range(61):
        np.savetxt(f,np.column_stack((np.full(count,day+1),g.ids[g.active],rain[day,g.active],
                                      temp[day,g.active],pet[day,g.active])),fmt="%d,%d,%.3f,%.3f,%.3f")

# Check the stored inputs independently of the arrays used to write them.
series = np.loadtxt(drutes/"weather.csv",delimiter=",",skiprows=2).reshape(61,count,5)
np.testing.assert_array_equal(series[:,:,1],np.broadcast_to(np.arange(1,count+1),(61,count)))
for k,key in enumerate(("pre","tavg","pet"),2):
    with Dataset(mhm/f"input/meteo/{key}.nc") as nc:
        field = nc[key][:]
        assert np.all(field.mask == ~g.active)
        np.testing.assert_array_equal(field[:,g.active],series[:,:,k])
with Dataset(mhm/"input/morph/input.nc") as nc:
    dem, route = nc["dem"][:], nc["fdir"][:]
    assert np.array_equal(~dem.mask,g.active)
    links = np.loadtxt(drutes/"network.csv",delimiter=",",skiprows=1)
    heights = dem.filled(np.nan)
    for i,j in zip(*np.where(g.active)):
        di,dj = g.directions[int(route[i,j]).bit_length()-1]
        dst = links[g.ids[i,j]-1,1]
        if (i,j) != g.out:
            assert g.ids[i+di,j+dj] == dst and heights[i+di,j+dj] < heights[i,j]
        else:
            assert dst == 0 and i+di == g.ny

if fine:
    import sys
    subprocess.run([sys.executable, str(root/"observations.py")], check=True)
