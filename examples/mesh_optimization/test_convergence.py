import json
import io
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from optimize import peak_changes, uniform_reference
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
            (case/"channel").mkdir()
            np.savetxt(case/"channel/profile_peaks.csv",np.column_stack((ids,series.max(axis=0),[3600.]*6)),
                       delimiter=",",header="element,peak_m3s,time_seconds",comments="",fmt=["%d","%.15g","%d"])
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

    def test_unstable_successive_change_at_one_gauge_blocks_reference(self):
        with tempfile.TemporaryDirectory() as work:
            out = Path(work)
            with self.assertRaisesRegex(RuntimeError,"convergence was not demonstrated"):
                self.run_levels(out,[1.,1.1,1.2,1.3])
            self.assertFalse((out/"reference.json").exists())
            self.assertIn('"accepted": false',(out/"progress.log").read_text())

    def test_inclusive_peak_limits_at_each_gauge(self):
        def passes(peak,other,lag):
            return peak_changes([(peak,3600)],[(other,3600+lag)],[{"station":"W1"}])[0]["feasible"]

        self.assertTrue(passes(25,25.25,900))
        self.assertTrue(passes(25,24.75,-900))
        self.assertFalse(passes(25,25,-901))
        self.assertFalse(passes(25,25,901))
        self.assertTrue(passes(100,101.25,0))
        self.assertFalse(passes(100,101.26,0))
        self.assertFalse(passes(10,10.36,0))

    def test_previous_catchment_stops_at_125(self):
        finer = [1.232389,19.884397,5.614449,12.943106,44.305988,57.454972]
        coarser = [1.232389,19.658484,5.611029,12.876691,43.818312,56.740242]
        stations = [dict(station=i) for i in ("W1","W2","E1","E2","J","O")]
        rows = peak_changes(list(zip(finer,[3600]*6)),list(zip(coarser,[3600]*5+[3720])),stations)
        self.assertTrue(all(row["feasible"] for row in rows))
        with tempfile.TemporaryDirectory() as work:
            _,ref = self.run_levels(Path(work),[1.,1.01],target=125)
            self.assertEqual(ref["target_m"],125)

    def test_progress_lists_live_workers_and_throttles_repeated_reports(self):
        with tempfile.TemporaryDirectory() as work, redirect_stdout(io.StringIO()) as console:
            out = Path(work)
            log = Progress(out)
            coarse = log.trial("uniform-reference-15.625m",100,72)
            fine = log.trial("uniform-reference-7.8125m",400,72)
            driver = out/"land.log"
            driver.write_text("activity=solving hourly land runoff\nsimulated_hour=18/72\n")
            with coarse.stage("land",driver):
                with fine.stage("mesh"):
                    log.last_status["at"] -= 300
                    fine.report_active()
                    coarse.report_active()
                log.last_status["at"] -= 300
                coarse.report_active()
            snapshots = [json.loads(line)["running"] for line in log.path.read_text().splitlines()
                         if json.loads(line)["event"]=="progress"]
            self.assertEqual([[s["trial"] for s in shot] for shot in snapshots],
                             [[coarse.context["trial"],fine.context["trial"]],[coarse.context["trial"]]])
            self.assertEqual(snapshots[0][0]["completed_hours"],18)
            self.assertIn("hour=18/72",console.getvalue())


if __name__=="__main__":
    unittest.main()
