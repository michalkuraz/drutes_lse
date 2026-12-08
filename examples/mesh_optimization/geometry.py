"""Gmsh zoning, terrain interpolation and conservative land-to-channel overlays."""
import json
import subprocess

import numpy as np
import shapely as shp
from scipy.sparse import csr_matrix, vstack
from shapely.geometry import mapping


MAX_SIZE_GRADIENT = 0.20
MAX_NEIGHBOUR_RATIO = 1.50
# Linear interpolation on the two right triangles can combine two axial slopes.
DISTANCE_SLOPE = MAX_SIZE_GRADIENT / np.sqrt(2)


def background_mesh(basin, fine_core, fine, coarse):
    offsets = np.array([(0,0), (500,0), (0,500), (500,500)])
    origins = (basin.tiles[:,None,:] + offsets).reshape(-1,2)
    corners = origins[:,None,:] + np.array([(0,0),(500,0),(500,500),(0,500)])
    xy, ids = np.unique(corners.reshape(-1,2), axis=0, return_inverse=True)
    triangles = ids.reshape(-1,4)[:,[0,1,2,0,2,3]].reshape(-1,3)
    h = np.full(len(xy), float(coarse))
    if fine_core is not None:
        distance = shp.distance(shp.points(xy), fine_core)
        h = np.minimum(h, fine + DISTANCE_SLOPE * distance)
    # Short watershed segments constrain the achievable boundary element size.
    for polygon in shp.get_parts(basin.outline):
        for ring in [polygon.exterior, *polygon.interiors]:
            vertices = np.asarray(ring.coords)[:-1]
            lengths = np.linalg.norm(np.roll(vertices,-1,axis=0)-vertices,axis=1)
            for point, length in zip(vertices, np.minimum(lengths,np.roll(lengths,1))):
                h = np.minimum(h, length + DISTANCE_SLOPE*np.linalg.norm(xy-point,axis=1))
    return xy, triangles, h


def write_background(path, xy, triangles, h):
    with path.open("w") as out:
        print('View "Continuous target edge length (m)" {', file=out)
        for vertices in triangles:
            coordinates = ",".join(f"{x},{y},0" for x,y in xy[vertices])
            sizes = ",".join(f"{v:.15g}" for v in h[vertices])
            print(f"ST({coordinates}){{{sizes}}};", file=out)
        print("};", file=out)


def check_neighbours(xy, tri, outline):
    a,b,c = xy[tri].transpose(1,0,2)
    area = np.abs((b[:,0]-a[:,0])*(c[:,1]-a[:,1]) - (b[:,1]-a[:,1])*(c[:,0]-a[:,0]))/2
    if not np.all(area > 0):
        raise ValueError("Degenerate triangle in Gmsh mesh")
    h = np.sqrt(4*area/np.sqrt(3))
    edges = np.sort(tri[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1)
    unique, edge_id, count = np.unique(edges, axis=0, return_inverse=True, return_counts=True)
    order = np.argsort(edge_id.ravel(),kind="stable")
    first = np.cumsum(count)-count
    boundary = shp.linestrings(xy[unique[count==1]])
    if np.any(count>2) or not np.all(shp.covered_by(boundary, outline.boundary.buffer(1e-5))):
        raise ValueError("Nonconforming edge or open interior edge in Gmsh mesh")
    start = first[count==2]
    left, right = order[start]//3, order[start+1]//3
    large = np.where(h[left]>h[right],left,right)
    small = np.where(large==left,right,left)
    ratio = h[large]/h[small]
    bad = ratio > MAX_NEIGHBOUR_RATIO + 1e-10
    stats = dict(max_neighbour_ratio=float(ratio.max()), p95_neighbour_ratio=float(np.quantile(ratio,.95)),
                 interior_edges=len(ratio), over_limit=int(bad.sum()), ratio_limit=MAX_NEIGHBOUR_RATIO)
    rejected = large[bad]
    return stats, (a[rejected]+b[rejected]+c[rejected])/3, h[small[bad]]


def mesh_arrays(path, kind):
    lines = path.read_text().splitlines()
    nodes = np.loadtxt(lines[lines.index("$Nodes")+2:lines.index("$EndNodes")])
    index = {int(tag): i for i, tag in enumerate(nodes[:, 0])}
    cells = []
    for line in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        _, element_type, tags, *data = map(int, line.split())
        if element_type == kind:
            if data[0] != 1:
                raise ValueError("This benchmark requires the single reference material 1")
            cells.append([index[tag] for tag in data[tags:]])
    return nodes[:, 1:], np.array(cells)


class Basin:
    def __init__(self, base, stations):
        self.xyz, quads = mesh_arrays(base / "mesh.msh", 3)
        corners = self.xyz[quads]
        self.xy = corners[:, :, :2].mean(axis=1)
        low = corners[:, :, :2].min(axis=1)
        high = corners[:, :, :2].max(axis=1)
        np.testing.assert_array_equal(high-low, np.full_like(low, 125))
        self.squares = shp.box(*low.T, *high.T)
        self.tree = shp.STRtree(self.squares)
        self.vertex_z = {(x, y): z for x, y, z in self.xyz}
        self.tiles, tile_ids, counts = np.unique(
            np.floor(self.xy/1000).astype(int)*1000, axis=0, return_inverse=True, return_counts=True)
        self.tile_ids = tile_ids.ravel()
        if not np.all(counts == 64):
            raise ValueError("Reference climate tiles must contain 64 cells of 125 m")
        self.tile_boxes = shp.box(*self.tiles.T, *(self.tiles+1000).T)
        self.outline = shp.union_all(self.tile_boxes).simplify(0)
        self.relief = np.bincount(tile_ids, weights=corners[:, :, 2].mean(axis=1))/counts
        receiver = np.loadtxt(base/"network.csv", delimiter=",", skiprows=1, usecols=1, dtype=int)
        incoming = [[] for _ in receiver]
        for i, target in enumerate(receiver):
            if target:
                incoming[target-1].append(i)
        self.headwaters = {}
        for station in stations:
            stack = [int(station["element"])-1]
            upstream = []
            while stack:
                cell = stack.pop()
                upstream.append(cell)
                stack.extend(incoming[cell])
            if len(upstream)*125**2 != float(station["upstream_km2"])*1e6:
                raise ValueError("Gauge upstream area disagrees with the fixed network")
            if station["station"] in ("W1", "E1"):
                self.headwaters[station["station"]] = np.bincount(tile_ids[upstream], minlength=len(counts)) > 0

    def fine_core(self, upper, head):
        mask = np.zeros(len(self.tiles), dtype=bool)
        if upper:
            mask |= self.relief >= np.quantile(self.relief, 1-upper)
        for code in ("W1","E1"):
            if head in (code,"both"):
                mask |= self.headwaters[code]
        return mask

    def elevations(self, xy):
        # Select a covering reference cell even on the outer watershed boundary.
        nearest = self.tree.nearest(shp.points(xy))
        low = self.xy[nearest]-62.5
        uv = np.clip((xy-low)/125, 0, 1)
        z = np.zeros(len(xy))
        for dx, dy in ((0,0), (0,1), (1,0), (1,1)):
            weights = (uv[:,0] if dx else 1-uv[:,0]) * (uv[:,1] if dy else 1-uv[:,1])
            z += weights * [self.vertex_z[tuple(p)] for p in low + [125*dx, 125*dy]]
        return z

    def overlay(self, xy, triangles):
        blocks = []
        for start in range(0,len(triangles),8192):
            polygons = shp.polygons(xy[triangles[start:start+8192]])
            land, reach = self.tree.query(polygons, predicate="intersects")
            area = shp.area(shp.intersection(polygons[land], self.squares[reach]))
            keep = area > 0
            block = csr_matrix((area[keep], (land[keep], reach[keep])), shape=(len(polygons), len(self.xy)))
            np.testing.assert_allclose(block.sum(axis=1).A1, shp.area(polygons), rtol=2e-8, atol=1e-4)
            blocks.append(block)
        weights = vstack(blocks,format="csr")
        np.testing.assert_allclose(weights.sum(axis=0).A1, 125**2, rtol=2e-8, atol=1e-4)
        return weights


def write_geometry(basin, case, spec, parent=None):
    coarse, fine, upper, head = spec
    aligned = head == "aligned"
    uniform = head == "uniform-reference"
    mask = basin.fine_core(upper,head)
    sizes = np.where(mask, fine, coarse)
    zones = []
    for size in np.unique(sizes):
        polygon = shp.union_all(basin.tile_boxes[sizes == size]).simplify(0)
        zones.append(dict(target_m=float(size), geometry=mapping(polygon)))
    (case/"zones.json").write_text(json.dumps(dict(crs="EPSG:32633", zones=zones,
        max_target_gradient=MAX_SIZE_GRADIENT, distance_slope=DISTANCE_SLOPE))+"\n")
    geo = ["Mesh.MshFileVersion=2.2;", "Mesh.Binary=0;", "Mesh.ElementOrder=1;", "Mesh.Algorithm=6;",
           "Mesh.MeshSizeExtendFromBoundary=0;", "Mesh.MeshSizeFromPoints=0;", "Mesh.MeshSizeFromCurvature=0;"]
    points, edges, loops, surfaces = {}, {}, [], []

    def ring(coords):
        ids = []
        for point in list(coords)[:-1]:
            if point not in points:
                points[point] = len(points)+1
                geo.append(f"Point({points[point]})={{{point[0]},{point[1]},0}};")
            ids.append(points[point])
        sides = []
        for a,b in zip(ids, ids[1:]+ids[:1]):
            key = tuple(sorted((a,b)))
            if key not in edges:
                edges[key] = len(edges)+1
                geo.append(f"Line({edges[key]})={{{key[0]},{key[1]}}};")
            sides.append(edges[key] if a<b else -edges[key])
        loops.append(len(loops)+1)
        geo.append(f"Curve Loop({loops[-1]})={{{','.join(map(str,sides))}}};")
        return loops[-1]

    for poly in basin.tile_boxes if aligned else shp.get_parts(basin.outline):
        rings = [ring(poly.exterior.coords)] + [ring(h.coords) for h in poly.interiors]
        surfaces.append(len(surfaces)+1)
        geo.append(f"Plane Surface({surfaces[-1]})={{{','.join(map(str,rings))}}};")
    if aligned:
        geo.extend(['Transfinite Curve "*" = 2;', 'Transfinite Surface "*";'])
    elif uniform:
        geo.extend([f"Mesh.MeshSizeMin={fine};", f"Mesh.MeshSizeMax={fine};"])
    else:
        core = shp.union_all(basin.tile_boxes[mask]) if np.any(mask) else None
        field_xy, field_tri, h = background_mesh(basin, core, fine, coarse)
        geo.extend(['Merge "sizes.pos";', 'Background Mesh View[0];', f'Mesh.MeshSizeMax={coarse};'])
    geo.append(f"Physical Surface(1)={{{','.join(map(str,surfaces))}}};")
    (case/"mesh.geo").write_text("\n".join(geo)+"\n")
    for attempt in range(1,9):
        if not aligned and not uniform:
            write_background(case/"sizes.pos", field_xy, field_tri, h)
        args = ["mesh.geo","-2"] if parent is None else [str(parent/"planar.msh"),"-refine"]
        with (case/"gmsh.log").open("a") as log:
            subprocess.run(["gmsh",*args,"-nt","1","-format","msh2","-o","planar.msh"],
                           cwd=case, stdout=log, stderr=subprocess.STDOUT, check=True)
        xyz, tri = mesh_arrays(case/"planar.msh", 2)
        grading, centres, smaller_h = check_neighbours(xyz[:,:2], tri, basin.outline)
        grading["meshing_passes"] = attempt
        if not aligned and not uniform:
            dx = field_xy[field_tri[:,1:]] - field_xy[field_tri[:,0],None]
            dh = h[field_tri[:,1:]] - h[field_tri[:,0],None]
            gradient = np.linalg.solve(dx, dh[:,:,None])[:,:,0]
            maximum = float(np.linalg.norm(gradient,axis=1).max())
            if maximum > MAX_SIZE_GRADIENT + 1e-10:
                raise ValueError(f"Background size gradient exceeds limit: {maximum}")
            grading["max_target_gradient"] = maximum
        if grading["over_limit"] == 0 or aligned or uniform or attempt == 8:
            break
        for centre, target in zip(centres, smaller_h):
            h = np.minimum(h, .85*target + DISTANCE_SLOPE*np.linalg.norm(field_xy-centre,axis=1))
    if not aligned and hasattr(basin,"landscape"):
        grading.update(basin.landscape.transfer(xyz[:,:2],tri,case))
        xyz[:,2] = basin.landscape.elevation(xyz[:,:2])
    else:
        xyz[:,2] = basin.elevations(xyz[:,:2])
    (case/"grading.json").write_text(json.dumps(grading,indent=2)+"\n")
    with (case/"mesh.msh").open("w") as out:
        print("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes", len(xyz), sep="\n", file=out)
        for i,(x,y,z) in enumerate(xyz,1):
            print(i, repr(float(x)), repr(float(y)), repr(float(z)), file=out)
        print("$EndNodes\n$Elements", len(tri), sep="\n", file=out)
        for i, vertices in enumerate(tri+1, 1):
            print(i, 2, 2, 1, 1, *vertices, file=out)
        print("$EndElements", file=out)
    return basin.overlay(xyz[:,:2], tri)
