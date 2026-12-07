import json
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from optimize import uniform_reference
from progress import Progress


class UniformConvergence(unittest.TestCase):
    def run_levels(self, out, scales, target=31.25):
        levels = len(scales)
        initial = scales
        calls = []

        def simulate(case,spec,basin,weather,ids,driver,log,parent,mesh_ready):
            case.mkdir()
            calls.append(case.name)
            series = np.column_stack([np.arange(1,25)]*6).astype(float)
            level = int(np.log2(250/spec[0]))
            cells = 100*4**level
            mesh_ready.set_result((case,cells))
            series[:,0] *= initial[level]
            return series, cells, {"over_limit":0}

        stations = [dict(station=str(i)) for i in range(6)]
        basin = SimpleNamespace(outline=SimpleNamespace(area=600e6))
        with patch("optimize.simulate",side_effect=simulate), patch.dict(os.environ,MAX_UNIFORM_LEVELS=str(levels),
                                                                       REFERENCE_MAX_H_M=str(target)):
            return uniform_reference(out,basin,[1],stations,range(6),None,Progress(out),False,[("test",100,24)])

    def test_stability_cannot_bypass_requested_mesh_size(self):
        with tempfile.TemporaryDirectory() as work:
            out = Path(work)
            _,ref = self.run_levels(out,[1.]*5,target=15.625)
            self.assertEqual(ref["target_m"],15.625)
            earlier = [json.loads(l) for l in (out/"progress.log").read_text().splitlines()]
            self.assertTrue(any(r.get("stable") and not r["accepted"] for r in earlier))
            self.assertEqual(json.loads((out/"reference.json").read_text()),ref)

    def test_small_successive_drift_at_one_gauge_blocks_reference(self):
        with tempfile.TemporaryDirectory() as work:
            out = Path(work)
            # Each 0.04% volume change passes; the two-level drift exceeds 0.05%.
            with self.assertRaisesRegex(RuntimeError,"convergence was not demonstrated"):
                self.run_levels(out,[1.,1.0004,1.0008,1.0012])
            self.assertFalse((out/"reference.json").exists())
            self.assertIn('"accepted": false',(out/"progress.log").read_text())


if __name__=="__main__":
    unittest.main()
