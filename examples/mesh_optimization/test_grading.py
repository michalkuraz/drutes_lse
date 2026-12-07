import re
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from shapely.geometry import box

from geometry import background_mesh, check_neighbours, write_background


class MeshGrading(unittest.TestCase):
    def test_gmsh_view_is_continuous_across_fine_core(self):
        basin = SimpleNamespace(tiles=np.array([[0,0],[1000,0],[2000,0]]), outline=box(0,0,3000,1000))
        xy, triangles, sizes = background_mesh(basin, box(0,0,1000,1000), 250, 1000)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work)/"sizes.pos"
            write_background(path, xy, triangles, sizes)
            samples = {}
            for entry in path.read_text().splitlines()[1:-1]:
                coords, field = re.fullmatch(r"ST\((.*)\)\{(.*)\};", entry).groups()
                points = np.fromstring(coords, sep=",").reshape(3,3)
                for point, value in zip(points, np.fromstring(field, sep=","), strict=True):
                    key = tuple(point[:2])
                    self.assertEqual(value, samples.setdefault(key,value))
        self.assertEqual(samples[1000,500],250)
        self.assertLess(samples[1000,500],samples[1500,500])
        self.assertLess(samples[1500,500],samples[2000,500])

    def test_hanging_node(self):
        xy = np.array([[0,0],[1,0],[1,1],[0,1],[.5,.5]])
        domain = box(0,0,1,1)
        stats, _, _ = check_neighbours(xy, np.array([[0,1,2],[0,2,3]]), domain)
        self.assertEqual(stats["max_neighbour_ratio"],1)
        with self.assertRaisesRegex(ValueError,"Nonconforming edge"):
            check_neighbours(xy, np.array([[0,1,2],[0,4,3],[4,2,3]]), domain)


if __name__ == "__main__":
    unittest.main()
