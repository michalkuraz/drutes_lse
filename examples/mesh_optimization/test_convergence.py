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
    def run_levels(self, out, scales):
        scales = iter(scales)
        calls = []

        def simulate(case,spec,basin,weather,ids,driver,log,parent):
            case.mkdir()
            calls.append(case.name)
            series = np.column_stack([np.arange(1,25)]*6).astype(float)
            series[:,0] *= next(scales)
            return series, 100*4**(len(calls)-1), {"over_limit":0}

        stations = [dict(station=str(i)) for i in range(6)]
        basin = SimpleNamespace(outline=SimpleNamespace(area=600e6))
        with patch("optimize.simulate",side_effect=simulate), patch.dict(os.environ,MAX_UNIFORM_LEVELS="3"):
            return uniform_reference(out,basin,[1],stations,range(6),None,Progress(out),False,[100])

    def test_selects_finest_after_two_stable_changes(self):
        with tempfile.TemporaryDirectory() as work:
            out = Path(work)
            _,ref = self.run_levels(out,[1.,1.,1.])
            self.assertEqual(ref["target_m"],62.5)
            self.assertEqual(json.loads((out/"reference.json").read_text()),ref)

    def test_small_successive_drift_at_one_gauge_blocks_reference(self):
        with tempfile.TemporaryDirectory() as work:
            out = Path(work)
            # Each 0.04% volume change passes; the two-level drift exceeds 0.05%.
            with self.assertRaisesRegex(RuntimeError,"convergence was not demonstrated"):
                self.run_levels(out,[1.,1.0004,1.0008])
            self.assertFalse((out/"reference.json").exists())
            self.assertIn('"accepted": false',(out/"progress.log").read_text())


if __name__=="__main__":
    unittest.main()
