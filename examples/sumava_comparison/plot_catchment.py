"""Plot the actual quadrilateral mesh and its outlet-contributing area."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LightSource, LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from netCDF4 import Dataset


root = Path(__file__).resolve().parent
lines = (root / "drutes/mesh.msh").read_text().splitlines()
start, end = lines.index("$Nodes") + 2, lines.index("$EndNodes")
nodes = {int(i): np.array([float(x)/1000, float(y)/1000, float(z)])
         for i, x, y, z in (line.split() for line in lines[start:end])}
start, end = lines.index("$Elements") + 2, lines.index("$EndElements")
cells = {}
for line in lines[start:end]:
    element, kind, n_tags, *data = map(int, line.split())
    assert kind == 3
    cells[element] = np.array([nodes[i] for i in data[n_tags:]])
centres = {i: corners.mean(axis=0) for i, corners in cells.items()}
links = np.genfromtxt(root / "drutes/network.csv", delimiter=",", names=True)
receiver = {int(row["element"]): int(row["downstream"]) for row in links}
outlet, = [i for i in cells if receiver[i] == 0]
area = dict.fromkeys(cells, 1)
for i in sorted(cells, key=lambda i: centres[i][2], reverse=True):
    dest = receiver[i]
    if dest:
        assert centres[dest][2] < centres[i][2]
        area[dest] += area[i]
assert area[outlet] == len(cells) == 600

with Dataset(root / "mhm/input/morph/input.nc") as ds:
    east, north = np.meshgrid(ds["x"][:]/1000, ds["y"][:]/1000)
    xyz = np.stack((east, north, ds["dem"][:]), axis=-1)
    np.testing.assert_allclose(xyz.reshape(-1, 3), [centres[i] for i in sorted(cells)])
    np.testing.assert_allclose(ds["facc"][:].ravel(), [area[i] for i in sorted(cells)])
    assert np.allclose(np.diff(east[0]), 1) and np.allclose(np.diff(north[:, 0]), -1)

points = np.array(list(nodes.values()))
x, y = np.meshgrid(np.unique(points[:, 0]), np.unique(points[:, 1]))
z = points[np.lexsort((points[:, 0], points[:, 1])), 2].reshape(x.shape)
surface = np.stack((x, y, z), axis=-1)
rim = np.concatenate((surface[0], surface[1:, -1], surface[-1, -2::-1], surface[-2::-1, 0]))
stream = [np.array([centres[i], centres[d]]) for i, d in receiver.items() if d and area[i] >= 12]
q = centres[outlet]
water, ink, boundary = "#14788d", "#20343a", "#542e51"
cmap = LinearSegmentedColormap.from_list("uplands", ["#d9e8cb", "#acc397", "#c5b790", "#a68a73", "#766761"])
norm = Normalize(z.min(), z.max())
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": ink, "axes.labelcolor": ink,
                     "xtick.color": ink, "ytick.color": ink, "axes.edgecolor": "#91a0a0"})
handles = [Line2D([], [], color=boundary, lw=2, label="Watershed boundary"),
           Line2D([], [], color=water, lw=2, label="Drainage links¹"),
           Line2D([], [], marker="*", color="white", markeredgecolor=ink, markersize=13,
                  linestyle="none", label="Outlet · cell 13")]

def heading(fig, title, subtitle):
    fig.text(.055, .947, title, fontsize=22, weight="bold", va="top")
    fig.text(.055, .888, subtitle, fontsize=11, va="top")

fig = plt.figure(figsize=(10.2, 7.3))
heading(fig, "Terrain and watershed", "Synthetic Šumava-inspired catchment   ·   View from the northeast")
ax = fig.add_axes([.02, .10, .70, .75], projection="3d", computed_zorder=False)
ax.view_init(elev=27, azim=56)
ax.set_proj_type("ortho")
rgb = LightSource(azdeg=305, altdeg=45).shade(z, cmap=cmap, norm=norm, vert_exag=5, dx=1000, dy=1000)
rgb = .35 * rgb + .65 * cmap(norm(z))
ax.plot_surface(x, y, z, facecolors=rgb, shade=False, linewidth=0, antialiased=True, zorder=1)
ax.plot(*rim.T, color=boundary, lw=1.8, zorder=2)
for seg in stream:
    ax.plot(*seg.T, color=water, lw=1.45, zorder=3)
ax.scatter(*q, marker="*", s=155, c="white", edgecolor=ink, linewidth=1.3, zorder=4)
ax.set(xlabel="Easting (km)", ylabel="Northing (km)", zlabel="Elevation (m)")
ax.set_box_aspect((25, 24, (z.max()-z.min())/1000*12))
ax.set_zlim(z.min(), z.max())
ax.set_xticks([395, 405, 415])
ax.set_yticks([5406, 5416, 5426])
ax.set_zticks([600, 900, 1200])
ax.ticklabel_format(useOffset=False)
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.73,.73), frameon=False, labelspacing=1.2)
fig.text(.75,.44,"Elevation (m)", fontsize=10)
bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap), cax=fig.add_axes([.75,.39,.19,.021]), orientation="horizontal")
bar.set_ticks([600, 900, 1200])
fig.text(.75,.29,"12× vertical exaggeration", fontsize=9)
fig.text(.055,.042,"¹ Links with at least 12 km² upstream, including their own cell.     |     WGS 84 / UTM zone 33N",fontsize=9)
fig.savefig(root / "watershed_3d.png", dpi=180)
plt.close(fig)

fig = plt.figure(figsize=(9.2, 7.5))
heading(fig, "Hydrological grid", "Each mHM raster cell coincides with one DRUtES quadrilateral.")
ax = fig.add_axes([.105,.145,.57,.67], aspect="equal")
upper, lower = "#c1a684", "#e0e9d4"
ny = north.shape[0]
upper_ids = {i for i, p in centres.items() if p[1] < np.sort(np.unique(north))[ny//4]}
assert len(upper_ids) == 150
polys = [p[:, :2] for p in cells.values()]
ax.add_collection(PolyCollection(polys, facecolors=[upper if i in upper_ids else lower for i in cells],
                                 edgecolors=to_rgba("#587069", .65), linewidths=.48))
ax.add_collection(LineCollection([p[:,:2] for p in stream], colors=water, linewidths=1.4))
ax.plot(*rim[:,:2].T, color=boundary, lw=1.9)
ax.scatter(*q[:2], marker="*", s=145, facecolor="white", edgecolor=ink, zorder=4)
ax.set(xlim=(394,421), ylim=(5405,5431), xlabel="UTM easting (km)", ylabel="UTM northing (km)")
ax.ticklabel_format(useOffset=False)
ax.spines[["top","right"]].set_visible(False)
fig.text(.72,.76,"25 × 24 cells",size=17,weight="bold")
fig.text(.72,.70,"1 km × 1 km per cell\n600 km² total area",size=11,linespacing=1.5)
fig.legend(handles=[Patch(facecolor=upper,label="Mountain · 150 cells"),
                    Patch(facecolor=lower,label="Lowland · 450 cells"), *handles],
           loc="upper left",bbox_to_anchor=(.70,.57),frameon=False,labelspacing=.95)
fig.text(.055,.045,"¹ Links with at least 12 km² upstream.     |     North is up.     |     WGS 84 / UTM zone 33N",fontsize=9)
fig.savefig(root / "hydrological_grid.png", dpi=180)
