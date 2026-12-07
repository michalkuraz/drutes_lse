"""Append self-contained UTC progress records, including while a worker is quiet."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import re
import subprocess
import sys
import threading
import time
from pathlib import Path


PHASES = ("mesh", "weather", "land", "route")


class Progress:
    def __init__(self, out):
        self.path = out/"progress.log"
        self.started = time.time()
        if self.path.exists():
            with self.path.open() as stream:
                self.started = datetime.fromisoformat(json.loads(stream.readline())["utc"]).timestamp()
        self.lock = threading.RLock()
        self.rates = {}
        self.context = {}
        self.phase = "setup"
        self.phase_start = time.monotonic()
        self.driver_log = None
        self.future_min = self.future_max = []

    def trial(self, name, cells, hours, future_min, future_max):
        with self.lock:
            self.context = dict(trial=name, cells=int(cells), simulation_hours=hours)
            self.future_min, self.future_max = future_min, future_max

    def units(self, phase, cells):
        hours = self.context["simulation_hours"]
        if phase == "route":
            # Fixed 38,400-reach network, ~30 substeps per hour plus the land overlay.
            return hours*(38400*30+cells)
        if phase == "mesh":
            return cells+10000
        return cells*hours

    def emit(self, event, **details):
        with self.lock:
            elapsed = time.monotonic()-self.phase_start
            row = dict(utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), event=event,
                       elapsed_s=round(time.time()-self.started,1), stage=self.phase,
                       stage_elapsed_s=round(elapsed,1), **self.context)
            if self.driver_log and self.driver_log.exists():
                with self.driver_log.open("rb") as stream:
                    stream.seek(max(0,stream.seek(0,2)-2048))
                    hours = re.findall(rb"simulated_hour=(\d+)/(\d+)",stream.read())
                if hours:
                    step,total = map(int,hours[-1])
                    row.update(completed_hours=step,stage_eta_s=round(elapsed*(total-step)/step))
            if self.phase in PHASES and all(p in self.rates for p in PHASES):
                cells = self.context["cells"]
                def cost(p,n): return self.rates[p]*self.units(p,n)
                pending = sum(cost(p,cells) for p in PHASES[PHASES.index(self.phase)+1:])
                pending += row.get("stage_eta_s",max(0,cost(self.phase,cells)-elapsed))
                for label,counts in (("eta_earliest_s",self.future_min),("eta_long_scenario_s",self.future_max)):
                    row[label] = round(pending+sum(cost(p,n) for p in PHASES for n in counts))
                if self.future_min == self.future_max:
                    row["eta_remaining_s"] = row["eta_earliest_s"]
            row.update(details)
            with self.path.open("a",encoding="utf-8") as stream:
                print(json.dumps(row,allow_nan=False),file=stream,flush=True)
            print(f"{row['utc']} {event} {self.context.get('trial','')} {self.phase}",flush=True)

    @contextmanager
    def stage(self, name, driver_log=None):
        self.phase, self.phase_start, self.driver_log = name, time.monotonic(), driver_log
        self.emit("stage_started")
        stop = threading.Event()
        def heartbeat():
            while not stop.wait(30):
                self.emit("heartbeat")
        thread = threading.Thread(target=heartbeat,daemon=True)
        thread.start()
        try:
            yield
        except BaseException as exc:
            self.emit("stage_failed", reason=str(exc)[-2000:])
            raise
        else:
            if name in PHASES:
                sample = (time.monotonic()-self.phase_start)/self.units(name,self.context["cells"])
                self.rates[name] = (sample+self.rates.get(name,sample))/2
            self.emit("stage_finished")
        finally:
            stop.set()
            thread.join()
            self.driver_log = None


if __name__=="__main__":
    out = Path(sys.argv[1])
    log = Progress(out)
    if sys.argv[2:] == ["--check"]:
        with log.stage("dependencies"):
            import numpy, scipy, matplotlib, shapely
            if int(shapely.__version__.split(".")[0]) < 2:
                raise RuntimeError("Shapely >= 2 required")
            version = subprocess.check_output(["gmsh","-version"],stderr=subprocess.STDOUT,text=True)
            log.emit("gmsh_version",version=version.strip())
    else:
        with log.stage("compile"):
            with (out/"build.log").open("w") as stream:
                subprocess.run(sys.argv[2:],stdout=stream,stderr=subprocess.STDOUT,check=True)
