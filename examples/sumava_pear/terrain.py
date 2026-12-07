"""Synthetic pear-shaped 600 km² basin in UTM zone 33N. Distances are km."""
from heapq import heappop, heappush
import numpy as np


ny, nx = 37, 43
west, north = 390., 5440.
row, col = np.indices((ny, nx))
t = np.linspace(0, 1, ny)
# Broad, lobed northern divide and a tapering, southeast-trending valley.
raw = np.interp(t, [0,.07,.19,.32,.43,.57,.67,.78,.9,1],
                [4,17,25,26,23,20,16,12,6,1])
raw *= 600 / raw.sum()
width = np.floor(raw).astype(int)
width[np.argsort(-(raw-width))[:600-width.sum()]] += 1
axis = 13 + 15*t + 1.6*np.sin(2.7*np.pi*t) + .8*np.sin(6*np.pi*t)
left = np.rint(axis-(width-1)/2).astype(int)
active = (col >= left[:,None]) & (col < (left+width)[:,None])
assert active.sum() == 600 and width[-1] == 1
ids = np.zeros_like(row)
ids[active] = np.arange(1,601)
out = (ny-1, left[-1])

# A spatially correlated travel cost gives adjacent hillsides shared valleys.
# The shortest-path distance to the outlet is converted into physical relief.
# The final flow direction is derived independently from the cell-mean DEM.
vr, vc = np.indices((ny+1,nx+1))
rng = np.random.default_rng(145)
roughness = np.zeros_like(vr, dtype=float)
for scale, amplitude in [(8,.65),(4,.6),(2.3,.33),(1.2,.15)]:
    for angle in rng.uniform(0, 2*np.pi, 5):
        roughness += amplitude * np.sin((vr*np.cos(angle)+vc*np.sin(angle))/scale +
                                        rng.uniform(0, 2*np.pi))/np.sqrt(5)
base_cost = .45 + np.exp(1.5*np.tanh(roughness) + .32*rng.normal(size=vr.shape))
centre = np.interp(vr[:,0]-.5,np.arange(ny),axis)[:,None]
span = np.interp(vr[:,0]-.5,np.arange(ny),width)[:,None]
valley = centre + .17*span*np.sin(vr/2.5+.2) + .08*span*np.sin(vr/1.5)
base_cost *= (1 - .72*np.exp(-((vc-valley)/1.5)**2)) * (1 + .35*(2*abs(vc-centre)/span)**2)
cost = base_cost.copy()
used = np.zeros_like(cost,dtype=bool)
for di,dj in [(0,0),(0,1),(1,0),(1,1)]:
    used[di:di+ny,dj:dj+nx] |= active
directions = [(0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1)]
# Contributing area lowers the cost along established valleys. Recompute the
# drainage potential to concentrate neighbouring paths into tributaries.
for iteration in range(4):
    distance = np.full(cost.shape,np.inf)
    parent = {}
    queue = []
    for j in [out[1],out[1]+1]:
        distance[ny,j] = 0.
        heappush(queue,(0., ny, j))
    while queue:
        d,i,j = heappop(queue)
        if d != distance[i,j]:
            continue
        for di,dj in directions:
            a,b = i+di,j+dj
            if not (0 <= a <= ny and 0 <= b <= nx and used[a,b]):
                continue
            step = np.hypot(di,dj) * (cost[i,j]+cost[a,b])/2
            if d+step < distance[a,b]:
                parent[a,b] = (i,j)
                distance[a,b] = d+step
                heappush(queue,(d+step,a,b))
    drainage = np.ones_like(cost)
    for v in sorted(parent, key=lambda v: distance[v], reverse=True):
        drainage[parent[v]] += drainage[v]
    cost = base_cost / (1 + .4 * np.sqrt(drainage))

def mean_corners(a):
    return (a[:-1,:-1]+a[:-1,1:]+a[1:,:-1]+a[1:,1:])/4

distance[~used] = np.nan
# Give the upper quarter of the catchment a steeper elevation gradient.
level = mean_corners(distance)
knee = np.quantile(level[active],.75)
relief = np.maximum(0,distance-knee)
vz = 480 + 65*distance/knee + 820*relief/np.nanmax(relief)
# Averaging corner heights can introduce small closed depressions. Find spill
# paths to the outlet, then condition shared vertices just enough to drain them.
def condition_for_outlet(vz, active, out, cell_m=1000):
    ny,nx = active.shape
    initial = mean_corners(vz)
    spill = np.full(active.shape,np.inf)
    spill[out] = initial[out]
    queue = [(spill[out],*out)]
    drain = {}
    while queue:
        h,i,j = heappop(queue)
        if h != spill[i,j]:
            continue
        for di,dj in directions:
            a,b = i+di,j+dj
            if 0 <= a < ny and 0 <= b < nx and active[a,b]:
                candidate = max(initial[a,b], h+.05*(cell_m/1000)*np.hypot(di,dj))
                if candidate < spill[a,b]:
                    spill[a,b] = candidate
                    drain[a,b] = (i,j)
                    heappush(queue,(candidate,a,b))

    def corners(i,j):
        return {i*(nx+1)+j,i*(nx+1)+j+1,(i+1)*(nx+1)+j,(i+1)*(nx+1)+j+1}

    constraints = []
    groups = {}
    for cell,down in drain.items():
        a,b = corners(*cell),corners(*down)
        constraints.append((list(a-b),list(b-a)))
        if cell_m < 1000:
            groups.setdefault((cell[0]%4,cell[1]%4,len(a-b)),[]).append(constraints[-1])
    if groups:
        # Within each group the vertex sets are disjoint, so the corrections
        # can be made simultaneously without cancelling neighbouring updates.
        groups = [np.array(group).transpose(1,0,2) for group in groups.values()]
        vertices = vz.reshape(-1)
        minimum_drop = .04*cell_m/1000
        for iteration in range(12000):
            changed = False
            for up,down in groups:
                gap = minimum_drop - (vertices[up].sum(1)-vertices[down].sum(1))/4
                adjust = gap > minimum_drop*.01
                if np.any(adjust):
                    shift = 2*gap[adjust,None]/up.shape[1]
                    vertices[up[adjust]] += shift
                    vertices[down[adjust]] -= shift
                    changed = True
            if not changed:
                return
        raise ValueError("Fine mesh vertex conditioning did not converge")
    for iteration in range(500):
        correction = 0.
        for up,down in constraints:
            gap = .04 - (vz.flat[up].sum()-vz.flat[down].sum())/4
            if gap > .0001:
                shift = 2*gap/len(up)
                vz.flat[up] += shift
                vz.flat[down] -= shift
                correction = max(correction,gap)
        if correction == 0:
            break
    else:
        raise ValueError("Unable to condition shared vertex elevations")

condition_for_outlet(vz, active, out)
z = mean_corners(vz)
mountain = active & (level >= knee)
gx = (vz[:-1,1:]+vz[1:,1:]-vz[:-1,:-1]-vz[1:,:-1])/2000
gy = (vz[:-1,:-1]+vz[:-1,1:]-vz[1:,:-1]-vz[1:,1:])/2000
slope = 100*np.hypot(gx,gy)
aspect = np.degrees(np.arctan2(-gx,-gy))%360
def route_dem(z, active, ids, out, cell_m):
    ny,nx = active.shape
    receiver = np.zeros_like(ids)
    fdir = np.zeros_like(ids)
    length = np.zeros_like(z)
    for i,j in zip(*np.where(active)):
        best = 0.
        for k,(di,dj) in enumerate(directions):
            a,b = i+di,j+dj
            if 0 <= a < ny and 0 <= b < nx and active[a,b]:
                metres = cell_m*np.hypot(di,dj)
                drop = (z[i,j]-z[a,b])/metres
                if drop > best:
                    best = drop
                    receiver[i,j], fdir[i,j], length[i,j] = ids[a,b], 2**k, metres
    assert list(zip(*np.where(active & (receiver==0)))) == [out], list(zip(*np.where(active & (receiver==0))))
    fdir[out] = 4
    assert z[out] == z[active].min()
    dest = receiver[active]
    area = np.ones(active.sum(),int)
    for i in np.argsort(-z[active]):
        if dest[i]:
            area[dest[i]-1] += area[i]
    assert area[ids[out]-1] == active.sum()
    return receiver,fdir,length,dest,area

receiver,fdir,length,dest,area = route_dem(z,active,ids,out,1000)
assert mountain.sum() == 150
summit = np.argmax(z[active])
trunk = [summit]
while dest[trunk[-1]]:
    trunk.append(dest[trunk[-1]]-1)
assert np.all(np.diff(z[active][trunk])<0)

if __name__ == "__main__":
    print("Outlet, summit, channel length (km), zonal slopes (%):",
          out, z[out], z[active].max(), length[active][trunk].sum()/1000,
          slope[mountain].mean(), slope[active & ~mountain].mean())
