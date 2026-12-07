"""Draw the routed basin from its serialized mesh, DEM, network and forcing."""
from collections import Counter
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from netCDF4 import Dataset
import numpy as np
import terrain as g

root = Path(__file__).resolve().parent
mesh = (root/"drutes/mesh.msh").read_text().splitlines()
nodes = np.array([s.split()[1:] for s in mesh[mesh.index("$Nodes")+2:mesh.index("$EndNodes")]], float)
nodes[:,:2] /= 1000
quad = np.array([s.split()[-4:] for s in mesh[mesh.index("$Elements")+2:mesh.index("$EndElements")]],int)-1
faces = nodes[quad]
p = faces.mean(axis=1)
with Dataset(root/"mhm/input/morph/input.nc") as ds:
    dem = ds["dem"][:]
    x,y = np.meshgrid(ds["x"][:]/1000,ds["y"][:]/1000)
    np.testing.assert_allclose(p,np.column_stack([x[~dem.mask],y[~dem.mask],dem.compressed()]))
    area = ds["facc"][:].compressed()
network = np.genfromtxt(root/"drutes/network.csv",names=True,delimiter=",")
dst = network["downstream"].astype(int)-1
out, = np.flatnonzero(dst<0)
top = p[:,2].argmax()
path = [top]
while dst[path[-1]] >= 0:
    path.append(dst[path[-1]])
assert path[-1] == out
keep = np.flatnonzero((dst>=0) & (area>=3))
blue, dark, divide = "#2f7da1","#173d50","#52654d"
cmap = LinearSegmentedColormap.from_list("valley",[(0,"#faf1b5"),(.07,"#e8e5a5"),(.15,"#bed392"),
                                                   (.4,"#94bb84"),(.75,"#638e72"),(1,"#456d63")])
norm = Normalize(nodes[:,2].min(),nodes[:,2].max())
edges = Counter(tuple(sorted(pair)) for cell in quad for pair in zip(cell,np.roll(cell,-1)))
rim = nodes[[edge for edge,n in edges.items() if n==1]]
streams = p[np.column_stack((keep,dst[keep]))]
lw = .60 + .80*np.log1p(area[keep]/15)
font = "#243f3d"
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":font,"axes.labelcolor":font,
                     "xtick.color":font,"ytick.color":font,"axes.edgecolor":"#9ca8a1"})
legend = [Line2D([],[],color=divide,lw=1.5,label="Watershed boundary"),
          Line2D([],[],color=blue,lw=1.3,label="Tributary"),
          Line2D([],[],color=dark,lw=2,label="Highest cell to outlet"),
          Line2D([],[],ls="",marker="^",color="#865139",label="Highest cell"),
          Line2D([],[],ls="",marker="o",mfc="white",mec=dark,label="Outlet")]

def title(fig, main, sub):
    fig.text(.055,.95,main,fontsize=23,weight="bold",va="top")
    fig.text(.055,.888,sub,fontsize=11,va="top")

fig = plt.figure(figsize=(11.5,7.3))
title(fig,"Headwaters to outlet","Synthetic Šumava-inspired watershed   ·   600 km²   ·   View looking north")
ax = fig.add_axes([.015,.095,.64,.76],projection="3d",computed_zorder=False)
ax.set_proj_type("ortho")
ax.view_init(elev=43,azim=-82)
rgb = cmap(norm(p[:,2]))
shade = np.clip(.99 + .0007*(faces[:,0,2]-faces[:,2,2]),.8,1.08)
rgb[:,:3] = np.clip(rgb[:,:3]*shade[:,None],0,1)
ax.add_collection3d(Poly3DCollection(faces,facecolors=rgb,edgecolors=rgb,linewidths=.22,zorder=1))
ax.add_collection3d(Line3DCollection(rim,colors=divide,linewidths=.7,zorder=2))
ax.add_collection3d(Line3DCollection(streams,colors=blue,linewidths=lw*.64,zorder=3))
ax.plot(*p[path].T,color=dark,lw=1.8,zorder=4)
for i,marker,fc in [(top,"^","#865139"),(out,"o","white")]:
    ax.scatter(*p[i],marker=marker,facecolor=fc,edgecolor=dark,s=48,zorder=5)
ax.set(xlim=(nodes[:,0].min(),nodes[:,0].max()),ylim=(nodes[:,1].min(),nodes[:,1].max()),
       zlim=(450,1450),xlabel="Easting (km)",ylabel="Northing (km)",zlabel="Elevation (m)")
ax.set_box_aspect((np.ptp(nodes[:,0]),np.ptp(nodes[:,1]),10))
ax.set_zticks([500,900,1300])
ax.ticklabel_format(useOffset=False)
ax.tick_params(labelsize=8)
fig.legend(handles=legend,loc="upper left",bbox_to_anchor=(.67,.85),frameon=False,fontsize=10)
profile = fig.add_axes([.69,.29,.26,.23])
km = np.r_[0,np.cumsum(network["length_m"][path[:-1]])]/1000
profile.fill_between(km,p[path,2],450,color="#e1ead5")
profile.plot(km,p[path,2],color=dark,lw=1.8)
profile.scatter(km[[0,-1]],p[[top,out],2],color=dark,s=14)
profile.set(title="Downstream elevation profile",xlabel="Distance along flow path (km)",ylabel="Elevation (m)")
profile.spines[["top","right"]].set_visible(False)
profile.grid(axis="y",alpha=.22)
fig.text(.69,.13,f"{p[top,2]:,.0f} m to {p[out,2]:,.0f} m over {km[-1]:.1f} km",fontsize=12,weight="bold")
fig.text(.055,.045,"10× vertical exaggeration. Tributaries are shown from 3 km² contributing area.  |  WGS 84 / UTM zone 33N",fontsize=9)
fig.savefig(root/"watershed_3d.png",dpi=185)
plt.close(fig)

fig = plt.figure(figsize=(9.4,8.4))
title(fig,"Watershed and hydrological grid","North-up plan view   ·   Each active cell is 1 km × 1 km")
ax = fig.add_axes([.09,.135,.55,.69],aspect="equal")
ax.add_collection(PolyCollection(faces[:,:,:2],facecolors=cmap(norm(p[:,2])),edgecolors="#a9b08c",linewidths=.45))
ax.add_collection(LineCollection(rim[:,:,:2],colors=divide,linewidths=1))
ax.add_collection(LineCollection(streams[:,:,:2],colors=blue,linewidths=lw*.70))
ax.plot(*p[path,:2].T,color=dark,lw=1.85)
for i,marker,fc in [(top,"^","#865139"),(out,"o","white")]:
    ax.scatter(*p[i,:2],marker=marker,facecolor=fc,edgecolor=dark,s=52,zorder=4)
ax.set(xlim=(nodes[:,0].min()-1.5,nodes[:,0].max()+1.5),ylim=(nodes[:,1].min()-1.3,nodes[:,1].max()+1.5),
       xlabel="UTM easting (km)",ylabel="UTM northing (km)")
ax.ticklabel_format(useOffset=False)
ax.spines[["top","right"]].set_visible(False)
fig.legend(handles=legend,loc="upper left",bbox_to_anchor=(.66,.78),frameon=False,labelspacing=.9)
fig.text(.674,.48,"Cell elevation (m)",fontsize=10)
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.675,.44,.24,.02]),orientation="horizontal")
cb.set_ticks([500,750,1000,1250])
fig.text(.674,.33,"600 quadrilaterals",fontsize=15,weight="bold")
fig.text(.674,.23,"150 km² mountain headwaters\n450 km² lower catchment",fontsize=10,linespacing=1.65)
fig.text(.055,.045,"Stream width increases with contributing area. The dark line traces the same path as the elevation profile.",fontsize=9)
fig.savefig(root/"hydrological_grid.png",dpi=185)
plt.close(fig)

dates = np.datetime64("2001-06-01") + np.arange(61)
fig,axes = plt.subplots(3,1,figsize=(9,6.6),sharex=True,layout="constrained")
for ax,key,label in zip(axes,("pre","tavg","pet"),("Rain (mm/day)","Temperature (°C)","PET (mm/day)")):
    with Dataset(root/f"mhm/input/meteo/{key}.nc") as nc:
        field = nc[key][:]
        for zone,color,name in [(g.mountain,"#95523a","Mountain headwaters"),(g.active & ~g.mountain,blue,"Lower catchment")]:
            ax.plot(dates,field[:,zone].mean(axis=1),color=color,label=name,lw=1.8)
    ax.set_ylabel(label)
    ax.grid(axis="y",alpha=.2)
    ax.spines[["top","right"]].set_visible(False)
axes[0].legend(frameon=False)
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
fig.suptitle("Daily forcing in the revised watershed · June–July 2001",weight="bold")
fig.savefig(root/"weather.png",dpi=160)

