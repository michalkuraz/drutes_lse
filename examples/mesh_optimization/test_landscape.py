import tempfile
import unittest
from pathlib import Path

import numpy as np
import shapely as shp

from landscape import Landscape


class LandTransfer(unittest.TestCase):
    def test_partial_upstream_cell_uses_conservative_mix(self):
        landscape = Landscape.__new__(Landscape)
        landscape.boxes = np.array([shp.box(0,0,50,50)])
        landscape.tree = shp.STRtree(landscape.boxes)
        landscape.fields = np.array([[.6,.1,.4,3.]])
        landscape.lowland = np.array([.03,1.8,.08,20.])
        xy = np.array([[0,0],[100,0],[100,50],[0,50]])
        triangles = np.array([[0,1,2],[0,2,3]])
        with tempfile.TemporaryDirectory() as work:
            path = Path(work)
            landscape.transfer(xy,triangles,path)
            with (path/"land_parameters.bin").open("rb") as stream:
                count, cells = np.fromfile(stream,dtype=np.int64,count=2)
                materials = np.fromfile(stream,dtype=np.float64,count=4*count).reshape(-1,4)
                ids = np.fromfile(stream,dtype=np.int64,count=cells)-1
            for value,wet_fraction in zip(materials[ids],[.25,.75]):
                np.testing.assert_allclose(value,wet_fraction*landscape.fields[0]+(1-wet_fraction)*landscape.lowland)
