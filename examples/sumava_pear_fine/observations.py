"""Prepare and verify observation locations on the shared hydrological grid."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from netCDF4 import Dataset


class Grid:
    def __init__(self, root):
        with Dataset(root/"mhm/input/morph/input.nc") as src:
            self.x,self.y = src["x"][:].data,src["y"][:].data
            self.dem = src["dem"][:]
            acc = src["facc"][:]
        self.active = ~np.ma.getmaskarray(self.dem)
        dx,dy = np.diff(self.x),np.diff(self.y)
        self.cell = dx[0]
        np.testing.assert_allclose(dx,self.cell)
        np.testing.assert_allclose(dy,-self.cell)
        # Locate each DRUtES element independently on the mHM coordinate axes.
        lines = (root/"drutes/mesh.msh").read_text().splitlines()
        nodes = np.loadtxt(lines[lines.index("$Nodes")+2:lines.index("$EndNodes")])
        elements = np.loadtxt(lines[lines.index("$Elements")+2:lines.index("$EndElements")],dtype=int)
        np.testing.assert_array_equal(nodes[:,0],np.arange(1,len(nodes)+1))
        elements = elements[np.argsort(elements[:,0])]
        self.n = len(elements)
        self.ids = np.arange(1,self.n+1)
        np.testing.assert_array_equal(elements[:,0],self.ids)
        if not np.all((elements[:,1]==3)&(elements[:,2]==2)):
            raise ValueError("Expected Gmsh quadrilaterals with two tags")
        corners = nodes[elements[:,-4:]-1,1:]
        centres = corners.mean(axis=1)
        self.c = np.rint((centres[:,0]-self.x[0])/self.cell).astype(int)
        self.r = np.rint((self.y[0]-centres[:,1])/self.cell).astype(int)
        np.testing.assert_allclose(centres[:,0],self.x[self.c],rtol=0,atol=.001)
        np.testing.assert_allclose(centres[:,1],self.y[self.r],rtol=0,atol=.001)
        np.testing.assert_allclose(np.abs(corners[:,:,:2]-centres[:,None,:2]),self.cell/2)
        mapping = np.zeros(self.active.shape,int)
        mapping[self.r,self.c] = self.ids
        np.testing.assert_array_equal(mapping>0,self.active)
        assert self.active.sum() == self.n
        np.testing.assert_allclose(self.dem[self.r,self.c],centres[:,2],rtol=0,atol=1.e-7)
        self.points = centres[:,:2]
        self.area = np.asarray(acc[self.r,self.c])*self.cell**2/1e6
        network = np.loadtxt(root/"drutes/network.csv",delimiter=",",skiprows=1)
        np.testing.assert_array_equal(network[:,0],self.ids)
        self.down = network[:,1].astype(int)-1
        self.length = network[:,2]
        self.outlet, = np.flatnonzero(self.down==-1)
        np.testing.assert_allclose(self.area[self.outlet],self.n*self.cell**2/1e6)
        self.extent = np.array([self.x[0]-self.cell/2,self.x[-1]+self.cell/2,
                                self.y[-1]-self.cell/2,self.y[0]+self.cell/2])/1000

    def raster(self, values):
        field = np.full(self.active.shape,np.nan)
        field[self.r,self.c] = values
        return field


def choose_points(grid):
    upstream = [[] for _ in grid.ids]
    for i,d in enumerate(grid.down):
        if d>=0:
            upstream[d].append(i)
    for branches in upstream:
        branches.sort(key=lambda i:grid.area[i],reverse=True)
    forks = [i for i,b in enumerate(upstream) if len(b)>=2 and grid.area[i]<.9*grid.area[grid.outlet]]
    fork = max(forks,key=lambda i:grid.area[upstream[i][1]])
    arms = []
    for start in upstream[fork][:2]:
        chain = [start]
        while upstream[chain[-1]]:
            chain.append(upstream[chain[-1]][0])
        length = np.cumsum(grid.length[chain])
        arms.append([chain[np.argmin(abs(length-length[-1]*fraction))] for fraction in (.7,.25)])
    arms.sort(key=lambda a:grid.points[a[0],0])
    return [("W1","Western headwater",arms[0][0]),("W2","Western tributary",arms[0][1]),
            ("E1","Eastern headwater",arms[1][0]),("E2","Eastern tributary",arms[1][1]),
            ("J","Main confluence",fork),("O","Closure profile",grid.outlet)]


def grid_plot(grid, sites, path):
    fig,(ax,zoom) = plt.subplots(1,2,figsize=(10,6.8),layout="constrained",
                                  gridspec_kw={"width_ratios":[1.45,1]})
    xy = grid.points/1000
    channel = np.flatnonzero((grid.area>=3)&(grid.down>=0))
    seg = np.stack((xy[channel],xy[grid.down[channel]]),axis=1)
    terrain = LinearSegmentedColormap.from_list("uplands",["#f2ecc9","#d0dda9","#90b58b","#698370","#947f6e"])
    for a in (ax,zoom):
        relief = a.imshow(grid.dem,extent=grid.extent,cmap=terrain,interpolation="nearest")
        a.add_collection(LineCollection(seg,colors="#245d85",linewidths=.55+.22*np.log1p(grid.area[channel])))
        a.set(xlabel="UTM easting (km)",ylabel="UTM northing (km)")
        a.ticklabel_format(useOffset=False)
    for code,_,i in sites:
        ax.scatter(*xy[i],s=35,c="white",edgecolor="#273444",zorder=4)
        ax.annotate(code,xy[i],xytext=(5,4),textcoords="offset points",weight="bold")
    i = sites[-2][2]
    x,y = xy[i]
    h = grid.cell/1000
    for k in np.arange(-8.5,9):
        zoom.axvline(x+k*h,color="#555555",lw=.4,alpha=.7)
        zoom.axhline(y+k*h,color="#555555",lw=.4,alpha=.7)
    zoom.scatter(x,y,c="white",edgecolor="black",s=50,zorder=4)
    zoom.set(xlim=(x-8.5*h,x+8.5*h),ylim=(y-8.5*h,y+8.5*h),title=f"Confluence detail · {grid.cell:g} m cells")
    ax.set(title=f"{grid.n:,} cells · {grid.area[grid.outlet]:g} km²")
    fig.colorbar(relief,ax=[ax,zoom],location="bottom",shrink=.55,aspect=45,label="Elevation (m)")
    fig.suptitle("Hydrological grid and observation points",weight="bold",fontsize=16)
    fig.savefig(path,dpi=180)
    plt.close(fig)


def prepare(root):
    grid = Grid(root)
    sites = choose_points(grid)
    assert len({i for _,_,i in sites})==len(sites)
    (root/"drutes/drutes.conf/output.conf").write_text(
        "profiles_daily\n" + "".join(f"{i+1}\n" for _, _, i in sites), encoding="ascii")
    with (root/"stations.csv").open("w",newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["station","name","element","easting_m","northing_m","upstream_km2"])
        for code,name,i in sites:
            writer.writerow([code,name,i+1,*grid.points[i],round(grid.area[i],6)])
    grid_plot(grid,sites,root/"observation_grid.png")


if __name__=="__main__":
    prepare(Path(__file__).resolve().parent)
