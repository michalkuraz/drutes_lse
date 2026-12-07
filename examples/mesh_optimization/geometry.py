"""Gmsh zoning, terrain interpolation and conservative land-to-channel overlays."""
import json
import subprocess
from pathlib import Path

import numpy as np
import shapely as shp
from scipy.sparse import csr_matrix
from shapely.geometry import mapping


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
        polygons = shp.polygons(xy[triangles])
        land, reach = self.tree.query(polygons, predicate="intersects")
        area = shp.area(shp.intersection(polygons[land], self.squares[reach]))
        keep = area > 0
        weights = csr_matrix((area[keep], (land[keep], reach[keep])), shape=(len(triangles), len(self.xy)))
        np.testing.assert_allclose(weights.sum(axis=1).A1, shp.area(polygons), rtol=2e-8, atol=1e-4)
        np.testing.assert_allclose(weights.sum(axis=0).A1, 125**2, rtol=2e-8, atol=1e-4)
        return weights


def write_geometry(basin, case, spec):
    coarse, fine, upper, head = spec
    aligned = head == "aligned"
    mask = np.zeros(len(basin.tiles), dtype=bool)
    if upper:
        mask |= basin.relief >= np.quantile(basin.relief, 1-upper)
    for code in ("W1", "E1"):
        if head in (code, "both"):
            mask |= basin.headwaters[code]
    sizes = np.where(mask, fine, coarse)
    zones = []
    for size in np.unique(sizes):
        polygon = shp.union_all(basin.tile_boxes[sizes == size]).simplify(0)
        zones.append(dict(target_m=int(size), geometry=mapping(polygon)))
    (case/"zones.json").write_text(json.dumps(dict(crs="EPSG:32633", zones=zones))+"\n")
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
    else:
        with (case/"sizes.pos").open("w") as out:
            print('View "target edge length (m)" {', file=out)
            for (x,y), size in zip(basin.tiles, sizes):
                for a,b,c in (((x,y),(x+1000,y),(x+1000,y+1000)), ((x,y),(x+1000,y+1000),(x,y+1000))):
                    print(f"ST({a[0]},{a[1]},0,{b[0]},{b[1]},0,{c[0]},{c[1]},0){{{size},{size},{size}}};", file=out)
            print("};", file=out)
        geo.extend(['Merge "sizes.pos";', 'Background Mesh View[0];', f'Mesh.MeshSizeMax={coarse};'])
    geo.append(f"Physical Surface(1)={{{','.join(map(str,surfaces))}}};")
    (case/"mesh.geo").write_text("\n".join(geo)+"\n")
    with (case/"gmsh.log").open("w") as log:
        subprocess.run(["gmsh","mesh.geo","-2","-nt","1","-format","msh2","-o","planar.msh"],
                       cwd=case, stdout=log, stderr=subprocess.STDOUT, check=True)
    xyz, tri = mesh_arrays(case/"planar.msh", 2)
    xyz[:,2] = basin.elevations(xyz[:,:2])
    with (case/"mesh.msh").open("w") as out:
        print("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes", len(xyz), sep="\n", file=out)
        for i,(x,y,z) in enumerate(xyz,1):
            print(i, repr(float(x)), repr(float(y)), repr(float(z)), file=out)
        print("$EndNodes\n$Elements", len(tri), sep="\n", file=out)
        for i, vertices in enumerate(tri+1, 1):
            print(i, 2, 2, 1, 1, *vertices, file=out)
        print("$EndElements", file=out)
    return basin.overlay(xyz[:,:2], tri)
