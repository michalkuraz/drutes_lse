"""Divide each active parent quadrilateral into 64 equal 125 m quadrilaterals."""
import numpy as np
import terrain as parent

west, north = parent.west, parent.north
directions = parent.directions
factor = 8
cell_m = 1000 // factor
active = parent.active.repeat(factor,axis=0).repeat(factor,axis=1)
mountain = parent.mountain.repeat(factor,axis=0).repeat(factor,axis=1)
ny,nx = active.shape
row,col = np.indices(active.shape)
width = active.sum(axis=1)
ids = np.zeros_like(row)
ids[active] = np.arange(1,active.sum()+1)
# Bilinear interpolation within each original quadrilateral. Adjacent parents
# assign identical values to their common edge.
vz = np.full((ny+1,nx+1),np.nan)
sr,sc = np.indices((factor+1,factor+1))/factor
for i,j in zip(*np.where(parent.active)):
    block = parent.vz[i:i+2,j:j+2]
    north_edge = (1-sc)*block[0,0] + sc*block[0,1]
    south_edge = (1-sc)*block[1,0] + sc*block[1,1]
    vz[i*factor:i*factor+factor+1,j*factor:j*factor+factor+1] = (1-sr)*north_edge + sr*south_edge
used = np.isfinite(vz)
south = np.flatnonzero(active[-1])
out = (ny-1,south[np.argmin(parent.mean_corners(vz)[-1,south])])
parent.condition_for_outlet(vz,active,out,cell_m=cell_m)
z = parent.mean_corners(vz)
gx = (vz[:-1,1:]+vz[1:,1:]-vz[:-1,:-1]-vz[1:,:-1])/(2*cell_m)
gy = (vz[:-1,:-1]+vz[:-1,1:]-vz[1:,:-1]-vz[1:,1:])/(2*cell_m)
slope = 100*np.hypot(gx,gy)
aspect = np.degrees(np.arctan2(-gx,-gy))%360
receiver,fdir,length,dest,area = parent.route_dem(z,active,ids,out,cell_m)
assert active.sum()==38400 and mountain.sum()==9600
