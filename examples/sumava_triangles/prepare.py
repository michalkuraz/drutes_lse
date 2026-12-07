"""Prepare two DRUtES triangle experiments from the 125 m quadrilateral case."""
import argparse
import csv
import heapq
import json
import os
import shutil
from pathlib import Path

import numpy as np


def triangulate(path):
    lines = path.read_text().splitlines()
    start = lines.index("$Nodes")
    xyz = np.loadtxt(lines[start+2:lines.index("$EndNodes")])
    np.testing.assert_array_equal(xyz[:,0], np.arange(1,len(xyz)+1))
    start = lines.index("$Elements")
    quads = np.loadtxt(lines[start+2:lines.index("$EndElements")], dtype=int)
    np.testing.assert_array_equal(quads[:,0], np.arange(1,len(quads)+1))
    assert np.all(quads[:,1:3] == [3,2])
    corners = quads[:,5:9]-1
    xyz = xyz[:,1:]
    xy = xyz[corners[:,0],:2]
    parity = np.rint((xy-xy.min(axis=0))/125).astype(int).sum(axis=1)%2
    rotated = corners.copy()
    rotated[parity==1] = np.roll(corners[parity==1], -1, axis=1)
    triangles = rotated[:,[0,1,2,0,2,3]].reshape(-1,3)
    a,b,c = xyz[triangles,:2].transpose(1,0,2)
    area = ((b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(c[:,0]-a[:,0])*(b[:,1]-a[:,1]))/2
    np.testing.assert_array_equal(area,np.full(len(area),7812.5))
    return lines[:start], xyz, triangles, quads[:,3:5].repeat(2,axis=0)


def edge_network(xyz, triangles, outlet):
    centres = xyz[triangles].mean(axis=1)
    adjacency = [[] for _ in triangles]
    pending = {}
    for i, tri in enumerate(triangles):
        for u,v in zip(tri,np.roll(tri,1)):
            edge = tuple(sorted((u,v)))
            if edge in pending:
                j = pending.pop(edge)
                distance = np.linalg.norm(centres[i,:2]-centres[j,:2])
                adjacency[i].append((j,distance))
                adjacency[j].append((i,distance))
            else:
                pending[edge] = i
    assert outlet in pending.values()
    # Priority flood on triangle means with only the designated outlet open.
    # The mesh elevations stay intact. The flood supplies a routing surface
    # and a downstream predecessor for filled or level reaches.
    elevation = centres[:,2]
    filled = np.full(len(triangles),np.inf)
    predecessor = np.full(len(triangles),-1)
    filled[outlet] = elevation[outlet]
    queue = [(filled[outlet],outlet)]
    order = []
    while queue:
        level,i = heapq.heappop(queue)
        order.append(i)
        for j,_ in adjacency[i]:
            if np.isfinite(filled[j]):
                continue
            filled[j] = max(level,elevation[j])
            predecessor[j] = i
            heapq.heappush(queue,(filled[j],j))
    assert len(order)==len(triangles), "Disconnected watershed"
    rank = np.empty(len(order),int)
    rank[order] = np.arange(len(order))
    receiver = np.full(len(order),-1)
    length = np.zeros(len(order))
    upstream = np.ones(len(order),int)
    for i in reversed(order):
        if i==outlet:
            continue
        slopes = [((filled[i]-filled[j])/dist,j,dist) for j,dist in adjacency[i]]
        slope,j,dist = max(slopes)
        if slope<=0:
            j = predecessor[i]
            dist = dict(adjacency[i])[j]
        assert rank[j]<rank[i] and filled[j]<=filled[i]
        receiver[i],length[i] = j,dist
        upstream[j] += upstream[i]
    assert upstream[outlet]==len(order)
    real = receiver>=0
    rise = elevation[receiver[real]]-elevation[real]
    diagnostics = dict(triangles=len(order),outlet_triangle=int(outlet+1),
                       conditioned_triangles=int(np.count_nonzero(filled>elevation+1e-9)),
                       maximum_fill_m=float(max(filled-elevation)),
                       uphill_links_on_original_terrain=int(np.count_nonzero(rise>1e-9)),
                       maximum_uphill_link_m=float(max(0,max(rise))))
    return receiver,length,upstream,diagnostics


def write_forcing(source,target,n):
    with source.open() as inp, target.open("w") as out:
        header = next(inp)
        days,count = map(int,next(inp).split(","))
        assert count==n
        out.write(header)
        out.write(f"{days},{2*n}\n")
        for day in range(1,days+1):
            for i in range(1,n+1):
                d,el,weather = next(inp).split(",",2)
                assert int(d)==day and int(el)==i
                out.write(f"{day},{2*i-1},{weather}{day},{2*i},{weather}")
        assert not inp.read().strip()


def prepare(source,work):
    base = source/"drutes"
    head,xyz,tri,tags = triangulate(base/"mesh.msh")
    n = len(tri)//2
    links = np.loadtxt(base/"network.csv",delimiter=",",skiprows=1)
    np.testing.assert_array_equal(links[:,0], np.arange(1,n+1))
    terminal, = np.flatnonzero(links[:,1]==0)
    # Select the triangle touching the south face of the original outlet cell.
    pair = tri[2*terminal:2*terminal+2]
    ys = xyz[pair,1]
    south, = np.flatnonzero((ys==ys.min()).sum(axis=1)==2)
    dest,length,area,diagnostics = edge_network(xyz,tri,2*terminal+south)
    with (source/"stations.csv").open() as f:
        stations = list(csv.DictReader(f))
    for mode in ("control","edge"):
        case = work/mode
        case.mkdir(parents=True,exist_ok=False)
        shutil.copytree(base/"drutes.conf",case/"drutes.conf")
        if mode=="control":
            with (case/"mesh.msh").open("w") as out:
                out.write("\n".join(head)+f"\n$Elements\n{2*n}\n")
                for i,(nodes,tag) in enumerate(zip(tri,tags),1):
                    print(i,2,2,*tag,*(nodes+1),file=out)
                print("$EndElements",file=out)
            write_forcing(base/"weather.csv",case/"weather.csv",n)
            targets = np.where(links[:,1,None]>0,2*links[:,1,None]-[1,0],0).ravel()
            distances = links[:,2].repeat(2)
            speeds = links[:,3].repeat(2)
        else:
            for name in ("mesh.msh","weather.csv"):
                os.link(work/"control"/name,case/name)
            targets,distances,speeds = dest+1,length,(dest>=0).astype(int)
        np.savetxt(case/"network.csv", np.column_stack((np.arange(1,2*n+1),targets,distances,speeds)),
                   fmt="%d,%d,%.12f,%.12g",header="element,downstream,length_m,celerity_m_s",comments="")
        selected = []
        with (case/"stations.csv").open("w",newline="") as out:
            w = csv.writer(out)
            w.writerow(["station","parent","triangle","upstream_km2"])
            for row in stations:
                parent = int(row["element"])
                pair_ids = np.array([2*parent-1,2*parent])
                ids = pair_ids if mode=="control" else [pair_ids[area[pair_ids-1].argmax()]]
                for el in ids:
                    selected.append(el)
                    km2 = float(row["upstream_km2"])/2 if mode=="control" else area[el-1]*7812.5/1e6
                    w.writerow([row["station"],parent,el,km2])
        (case/"drutes.conf/output.conf").write_text("profiles_daily\n"+"".join(f"{i}\n" for i in selected))
    (work/"routing_checks.json").write_text(json.dumps(diagnostics,indent=2)+"\n")
    print(diagnostics,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline",type=Path)
    parser.add_argument("work",type=Path)
    args = parser.parse_args()
    prepare(args.baseline,args.work)
