"""Append self-contained UTC progress records, including while a worker is quiet."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import copy
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path


PHASES = ("mesh", "weather", "land", "route")
STATUS_INTERVAL = 300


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
        self.workers = int(os.environ.get("MESH_WORKERS","10"))
        if not 1 <= self.workers <= 10:
            raise ValueError("MESH_WORKERS must be between 1 and 10")
        self.schedule = {}
        self.jobs = {}
        self.active = {}
        self.last_status = {"at": time.monotonic()}

    def trial(self, name, cells, hours):
        with self.lock:
            child = copy.copy(self)
            child.context = dict(trial=name,cells=int(cells),simulation_hours=hours)
            child.phase,child.driver_log = "queued", None
            return child

    def plan(self, earliest, extended):
        with self.lock:
            self.schedule.update(earliest=earliest,extended=extended)

    @staticmethod
    def units(phase, cells, hours):
        if phase == "route":
            # Fixed 38,400-reach network, ~30 substeps per hour plus the land overlay.
            return hours*(38400*30+cells)
        if phase == "mesh":
            return cells+10000
        return cells*hours

    def forecast(self, waves):
        seconds = 0.
        for wave in waves:
            loads = [0.]*self.workers
            pending = []
            for name,cells,hours in wave:
                state = self.jobs.get(name)
                if state and state[0]=="done":
                    continue
                phases = PHASES
                elapsed = 0.
                if state:
                    phase,start,cells = state
                    phases = PHASES[PHASES.index(phase):]
                    elapsed = time.monotonic()-start
                costs = [self.rates[p]*self.units(p,cells,hours) for p in phases]
                duration = max(0,costs[0]-elapsed)+sum(costs[1:])
                pending.append((state is None,duration))
            for _,duration in sorted(pending,key=lambda item:item[0]):
                slot = loads.index(min(loads))
                loads[slot] += duration
            seconds += max(loads)
        return round(seconds)

    def stage_status(self):
        elapsed = time.monotonic()-self.phase_start
        state = dict(stage=self.phase,stage_elapsed_s=round(elapsed,1),**self.context)
        if self.driver_log and self.driver_log.exists():
            with self.driver_log.open("rb") as stream:
                stream.seek(max(0,stream.seek(0,2)-2048))
                tail = stream.read()
            hours = re.findall(rb"simulated_hour=(\d+)/(\d+)",tail)
            activities = re.findall(rb"^activity=([^\r\n]+)",tail,re.M)
            if activities:
                state["activity"] = activities[-1].decode(errors="replace")
            if hours:
                step,total = map(int,hours[-1])
                state.update(completed_hours=step,stage_eta_s=round(elapsed*(total-step)/step))
        return state

    @staticmethod
    def describe(state):
        fields = [state.get("trial",""),state["stage"]]
        if "target_m" in state:
            fields.append(f"h={state['target_m']:g}m")
        if "cells" in state:
            label = "estimated_cells" if state["stage"] in ("queued","mesh") and not state.get("mesh_generated") else "cells"
            fields.append(f"{label}={state['cells']:,}")
        if "activity" in state:
            fields.append(state["activity"])
        if "completed_hours" in state:
            fields.append(f"hour={state['completed_hours']}/{state['simulation_hours']}")
            fields.append(f"stage_eta={state['stage_eta_s']}s")
        fields.append(f"elapsed={state['stage_elapsed_s']:.0f}s")
        return " ".join(filter(None,fields))

    def report_active(self):
        with self.lock:
            now = time.monotonic()
            if not self.active or now-self.last_status["at"] < STATUS_INTERVAL:
                return
            self.last_status["at"] = now
            stages = [worker.stage_status() for worker in self.active.values()]
            self.emit("progress",running=stages)

    def emit(self, event, **details):
        with self.lock:
            row = dict(utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), event=event,
                       elapsed_s=round(time.time()-self.started,1), **self.stage_status())
            if self.phase in PHASES and "trial" in self.context:
                name = self.context["trial"]
                if event == "stage_finished" and self.phase=="route":
                    self.jobs[name] = ("done",0,0)
                elif self.jobs.get(name,("",))[0]!="done":
                    self.jobs[name] = (self.phase,self.phase_start,self.context["cells"])
            row["active_trials"] = sum(state[0]!="done" for state in self.jobs.values())
            if self.schedule and all(p in self.rates for p in PHASES):
                row["eta_earliest_s"] = self.forecast(self.schedule["earliest"])
                row["eta_long_scenario_s"] = self.forecast(self.schedule["extended"])
                if self.schedule["earliest"] == self.schedule["extended"]:
                    row["eta_remaining_s"] = row["eta_earliest_s"]
            row.update(details)
            with self.path.open("a",encoding="utf-8") as stream:
                print(json.dumps(row,allow_nan=False),file=stream,flush=True)
            message = " | ".join(self.describe(state) for state in details["running"]) if event=="progress" else self.describe(row)
            if "gauges" in details:
                failed = [g["station"] for g in details["gauges"] if not g["feasible"]]
                message += " failed_gauges="+(",".join(failed) or "none")
            if "accepted" in details:
                message += f" accepted={details['accepted']}"
            if "reason" in details:
                message += " "+str(details["reason"])
            print(f"{row['utc']} {event} {message}",flush=True)

    @contextmanager
    def stage(self, name, driver_log=None):
        with self.lock:
            self.phase, self.phase_start, self.driver_log = name, time.monotonic(), driver_log
            self.active[id(self)] = self
            self.emit("stage_started")
        stop = threading.Event()
        def heartbeat():
            while not stop.wait(STATUS_INTERVAL):
                self.report_active()
        thread = threading.Thread(target=heartbeat,daemon=True)
        thread.start()
        try:
            yield
        except BaseException as exc:
            self.emit("stage_failed", reason=str(exc)[-2000:])
            raise
        else:
            if name in PHASES:
                sample = (time.monotonic()-self.phase_start)/self.units(name,self.context["cells"],self.context["simulation_hours"])
                with self.lock:
                    self.rates[name] = (sample+self.rates.get(name,sample))/2
            self.emit("stage_finished")
        finally:
            stop.set()
            thread.join()
            with self.lock:
                self.active.pop(id(self))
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
