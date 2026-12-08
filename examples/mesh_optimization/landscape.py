"""Fixed 50 m headwater landscape and conservative transfer to Gmsh triangles."""
import numpy as np
import shapely as shp


class Landscape:
    def __init__(self, basin, out):
        self.basin = basin
        heads = basin.headwaters["W1"] | basin.headwaters["E1"]
        ranked = np.flatnonzero(~heads)
        upper = heads.copy()
        upper[ranked[np.argsort(-basin.relief[ranked])[:max(0,150-heads.sum())]]] = True
        self.upper = upper
        self.upper_tiles = set(map(tuple,basin.tiles[upper]))
        self.lowland = np.array([0.03,1.8,0.08,20.0])
        axis = np.arange(25,1000,50)
        offset = np.stack(np.meshgrid(axis,axis),axis=-1).reshape(-1,2)
        xy = (basin.tiles[upper,None,:]+offset).reshape(-1,2)
        self.boxes = shp.box(*(xy-25).T,*(xy+25).T)
        self.tree = shp.STRtree(self.boxes)
        dx = (self.elevation(xy+[5,0])-self.elevation(xy-[5,0]))/10
        dy = (self.elevation(xy+[0,5])-self.elevation(xy-[0,5]))/10
        slope = np.hypot(dx,dy)
        x,y = xy.T
        pattern = np.sin(x/47+y/109) + .7*np.cos(y/56-x/143)
        cover = np.select([pattern < -.45, pattern > .55],[0,2],default=1)
        # Forest, meadow and exposed bedrock. Slope speeds the fast reservoir response.
        sealed = np.choose(cover,[.005,.06,.65])
        canopy = np.choose(cover,[4.5,1.2,.15])
        steep = np.minimum(slope/.7,1.)
        fast = np.choose(cover,[.035,.10,.26]) + .22*steep
        threshold = np.choose(cover,[27.,14.,3.]) * (1.-.55*steep)
        self.fields = np.column_stack([sealed,canopy,fast,threshold])
        np.savez_compressed(out/"landscape.npz", upper_tiles=basin.tiles[upper],xy=xy,
                            elevation_m=self.elevation(xy),slope=slope,cover=cover,
                            parameters=self.fields,lowland=self.lowland,source_edge_m=50)

    def elevation(self, xy):
        z = self.basin.elevations(xy)
        tiles = np.floor(xy/1000).astype(int)*1000
        active = np.fromiter((tuple(t) in self.upper_tiles for t in tiles),bool,count=len(xy))
        x,y = xy[active].T
        taper = (np.sin(np.pi*x/1000)*np.sin(np.pi*y/1000))**2
        z[active] += taper*(24*np.sin(x/59+y/97)+15*np.cos(y/42-x/113))
        return z

    def transfer(self, xy, triangles, case):
        # Use full polygon intersections. The uncovered area has lowland parameters.
        params = np.tile(self.lowland,(len(triangles),1))
        upper_share = np.zeros(len(triangles))
        actual_area = np.empty(len(triangles))
        for start in range(0,len(triangles),2048):
            polys = shp.polygons(xy[triangles[start:start+2048]])
            areas = shp.area(polys)
            actual_area[start:start+len(polys)] = areas
            land, atlas = self.tree.query(polys,predicate="intersects")
            overlap = shp.area(shp.intersection(polys[land],self.boxes[atlas]))
            fraction = overlap/areas[land]
            upper_share[start:start+len(polys)] = np.bincount(land,weights=fraction,minlength=len(polys))
            for col in range(self.fields.shape[1]):
                params[start:start+len(polys),col] += np.bincount(
                    land, weights=fraction*(self.fields[atlas,col]-self.lowland[col]),minlength=len(polys))
        upper_area = len(self.boxes)*2500.
        np.testing.assert_allclose(actual_area @ upper_share,upper_area,rtol=1e-8)
        np.testing.assert_allclose(actual_area @ params,
            2500*self.fields.sum(axis=0)+(actual_area.sum()-upper_area)*self.lowland,rtol=1e-8)
        unique, index = np.unique(params,axis=0,return_inverse=True)
        with (case/"land_parameters.bin").open("wb") as stream:
            np.asarray([len(unique),len(triangles)],dtype=np.int64).tofile(stream)
            unique.astype(np.float64).tofile(stream)
            (index.astype(np.int64)+1).tofile(stream)
        edges = np.sqrt(4*actual_area/np.sqrt(3))
        return {key:float(np.median(edges[mask])) if mask.any() else None
                for key,mask in [("upper_median_edge_m",upper_share>=.5),("lower_median_edge_m",upper_share<.5)]}
