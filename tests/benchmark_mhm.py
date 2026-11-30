"""Paired, hourly DRUtES/mHM process benchmarks. See mhm_reference/README.md."""

import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from test_hydrology import FORCING_HEADER, MATERIAL_EXAMPLE, ROOT, global_config, routing_config, rows


HERE = Path(__file__).resolve().parent / "mhm_reference"
MODULES = ("mo_canopy_interc", "mo_snow_accum_melt", "mo_soil_moisture", "mo_runoff")
LAND_FIELDS = (
    "canopy_storage_mm E_canopy throughfall_mm swe_mm snowfall_mm snowmelt_mm liquid_input_mm "
    "Ssurf E_surface q1 Ssoil E_soil soil_drainage Ssub Sgw q2 q3 pc bf LocalRunoff_mm"
).split()
LAYER_FIELDS = ("storage_mm", "drainage_mm", "evap_mm")
# The three triangles in the example mesh, in element order.
MATERIAL_IDS = (205, 101, 310)
AREAS = (12, 9, 12)
MM_TOL = 1e-10
Q_TOL = 1e-14


def warm(rain):
    return (rain, 30, 16, 3, 65, 30)


def uniform(rain, temperature):
    return (rain, temperature, temperature, 0, 100, 100)


# Each day is rainfall (mm/day), Tmax, Tmin, wind, RHmax, RHmin.
CASES = {
    "canopy wetting and drying": [uniform(0.6, 8), warm(12), warm(0), warm(0)],
    "threshold snow and rain-on-snow": [
        uniform(24, -4), uniform(12, 0), uniform(0, 1), uniform(24, 3), uniform(0, 10),
    ],
    "soil drought and rewetting": [warm(0)] * 10 + [warm(72)] + [warm(0)] * 15,
    "sealed storm and recession": [uniform(96, 8), uniform(72, 8)] + [warm(0)] * 8,
}


def checked(cmd, directory, stdin=None):
    run = subprocess.run(cmd, cwd=directory, input=stdin, capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(f"{cmd[0]} failed in {directory}\n{(run.stdout + run.stderr)[-5000:]}")
    return run.stdout


def include_excerpt(directory, name, source, pattern):
    matches = re.findall(pattern, source, re.MULTILINE | re.IGNORECASE)
    if len(matches) != 1:
        raise ValueError(f"Expected one {name} block in mRM source, found {len(matches)}. Check this mRM version.")
    # PUBLIC is a module attribute. The benchmark includes the declarations inside a program.
    (directory / name).write_text(matches[0].replace(", public", "") + "\n", encoding="utf-8")


def build(directory, mhm):
    shutil.copytree(ROOT / "src", directory / "src")
    shutil.copy2(ROOT / "makefile", directory)
    checked(["make", "-j2"], directory)
    suffix = ".exe" if os.name == "nt" else ""
    src = mhm / "src"
    modules = [src / "mHM" / (name + ".f90") for name in MODULES]
    tools_file = src / "mRM/mo_river_tools.f90"
    flow_file = src / "mRM/mo_river_flow.f90"
    # Record content identity even when the reference checkout has local modifications.
    digest = hashlib.sha256()
    for source in [*modules, tools_file, flow_file]:
        digest.update(source.read_bytes())
    print("Reference", (mhm / "version.txt").read_text().strip(), "source SHA256", digest.hexdigest())
    river = tools_file.read_text(encoding="utf-8")
    include_excerpt(directory, "cadence.inc", river,
                    r"^ *real\(dp\)[^\n]*:: routing_steps = &[\s\S]*?:: routing_space_weight = [^\n]+")
    include_excerpt(directory, "coefficients.inc", river,
                    r"^ *self%nu1\(n\) = self%routing_substep[^\n]*\n *self%nu2\(n\) = [^\n]+")
    include_excerpt(directory, "link_update.inc", flow_file.read_text(encoding="utf-8"),
                    r"^ *state%current_routed\(n\) = prev_routed [^\n]+")
    for name, sources in (("land", modules), ("reaches", [])):
        checked(["gfortran", "-fcheck=all", "-I.", HERE / "kinds.f90", *sources, HERE / (name + ".f90"),
                 "-o", name + suffix], directory)
    return tuple(directory / (name + suffix) for name in ("nour_model", "land", "reaches"))


def materials():
    records = iter(line.strip() for line in (HERE / "materials.conf").read_text().splitlines()
                   if line.strip() and not line.lstrip().startswith("#"))
    count, _ = map(int, next(records).split())
    result = {}
    for _ in range(count):
        first = next(records)
        material, layers = map(int, first.split()[:2])
        result[material] = (layers, [first] + [next(records) for _ in range(3 + layers)])
    if next(records, None) is not None:
        raise ValueError("Unexpected additional material records")
    return result


class Comparison:
    def __init__(self, tolerance):
        self.tolerance = tolerance
        self.worst = 0.0
        self.where = ""
        self.count = 0

    def add(self, actual, expected, location):
        if not math.isfinite(actual) or not math.isfinite(expected):
            raise ValueError(f"Non-finite value at {location}: {actual} vs {expected}")
        delta = abs(actual - expected)
        if delta > self.worst or not self.count:
            self.worst, self.where = delta, location
        self.count += 1

    def report(self, units):
        if not self.count:
            raise ValueError("No paired samples")
        passed = self.worst <= self.tolerance
        print(f"  {'PASS' if passed else 'DIFFER'}  {self.count} pairs; max |difference| "
              f"{self.worst:.6g} {units}; {self.where}")
        return passed


def create_case(directory, daily, travel):
    config = directory / "drutes.conf"
    config.mkdir(parents=True)
    shutil.copy2(MATERIAL_EXAMPLE / "mesh.msh", directory)
    shutil.copy2(MATERIAL_EXAMPLE / "terrain.asc", directory)
    shutil.copy2(MATERIAL_EXAMPLE / "drutes.conf/terrain.conf", config)
    (directory / "network.csv").write_text(
        "element,downstream,length_m,celerity_m_s\n"
        f"1,2,{travel[0]},1\n2,0,0,0\n3,2,{travel[1]},1\n")
    (config / "routing.conf").write_text(routing_config("mrm", "network.csv"))
    if daily is None:
        (config / "global.conf").write_text(global_config("replay", mesh="mesh.msh", runoff="runoff.csv"))
        return
    shutil.copy2(HERE / "materials.conf", config)
    (config / "global.conf").write_text(global_config(mesh="mesh.msh", materials="drutes.conf/materials.conf"))
    (directory / "meteo.csv").write_text(FORCING_HEADER + "".join(
        f"{day}," + ",".join(map(str, weather)) + ",0.28\n" for day, weather in enumerate(daily, 1)))


def read_series(directory, filename, hours, expected_ids, keys):
    data = iter(rows(directory, filename))
    result = {index: [] for index in expected_ids}
    for hour in range(1, hours + 1):
        for index in expected_ids:
            row = next(data)
            if tuple(row[key] for key in ("step", *keys)) != (hour, *index):
                raise ValueError(f"Unexpected {filename} key for hour {hour}, {index}")
            result[index].append(row)
    if next(data, None) is not None:
        raise ValueError(f"Extra {filename} rows")
    return result


def check_activity(name, land):
    forest, meadow, paved = (land[(element,)] for element in (1, 2, 3))
    if name == "canopy wetting and drying":
        active = (forest[23]["canopy_storage_mm"] > 0 and forest[23]["throughfall_mm"] == 0
                  and max(r["throughfall_mm"] for r in forest[24:48]) > 0
                  and sum(r["E_canopy"] for r in forest[48:]) > 0 and forest[-1]["canopy_storage_mm"] == 0)
    elif name == "threshold snow and rain-on-snow":
        active = (forest[47]["snowfall_mm"] > 0 and forest[48]["snowmelt_mm"] > 0 and meadow[48]["snowmelt_mm"] == 0
                  and forest[72]["snowmelt_mm"] > forest[48]["snowmelt_mm"] and forest[-1]["swe_mm"] == 0)
    elif name == "soil drought and rewetting":
        active = (sum(r["E_soil"] for r in meadow[:240]) == 0 and sum(r["E_soil"] for r in meadow[264:]) > 0
                  and max(r["soil_drainage"] for r in forest[240:264]) > 0 and meadow[-1]["Ssoil"] < meadow[263]["Ssoil"])
    else:
        active = (paved[0]["q1"] > 0 and max(r["q2"] for r in forest[:48]) > 0 and forest[48]["bf"] > 0
                  and forest[-1]["bf"] < forest[48]["bf"] and max(r["pc"] for r in forest) > 0)
    if not active:
        raise ValueError(f"Scenario did not exercise its intended processes: {name}")


def land_benchmark(directory, exe, daily, name, profiles):
    hours = 24 * len(daily)
    elements = [(i,) for i in range(1, 4)]
    land = read_series(directory, "water_balance_detailed.csv", hours, elements, ("element",))
    layout = [(el, h) for (el,), material in zip(elements, MATERIAL_IDS, strict=True)
              for h in range(1, profiles[material][0] + 1)]
    soil = read_series(directory, "soil_layer_balance.csv", hours, layout, ("element", "layer"))
    routed = read_series(directory, "routing_results.csv", hours, elements, ("element",))
    generated = [[] for _ in range(hours)]
    metrics = Comparison(MM_TOL)
    for (el,), material in zip(elements, MATERIAL_IDS, strict=True):
        layers, records = profiles[material]
        inputs = [*records, str(hours)]
        for i, row in enumerate(land[(el,)]):
            rain, tmax, tmin, *_ = daily[i // 24]
            inputs.append(f"{rain / 24:.17g} {(tmax + tmin) / 2:.17g} {row['pet_mm']:.17g}")
        output = checked([exe], directory, "\n".join(inputs) + "\n").splitlines()
        for i, (row, line) in enumerate(zip(land[(el,)], output, strict=True)):
            row = dict(row, LocalRunoff_mm=routed[(el,)][i]["LocalRunoff_mm"])
            actual = [(key, row[key]) for key in LAND_FIELDS]
            for h in range(1, layers + 1):
                layer = soil[(el, h)][i]
                if layer["material_id"] != material:
                    raise ValueError(f"Wrong material for element {el}")
                actual.extend((f"layer {h} {key}", layer[key]) for key in LAYER_FIELDS)
            reference = list(map(float, line.split()))
            for (key, value), expected in zip(actual, reference, strict=True):
                metrics.add(value, expected, f"hour {i+1}, element {el}, {key}")
            generated[i].append(reference[LAND_FIELDS.index("LocalRunoff_mm")])
    check_activity(name, land)
    return metrics.report("mm"), generated


def routing_benchmark(directory, exe, depths, travel, control_step=0):
    hours = len(depths)
    inputs = [" ".join(map(str, (hours, *AREAS, *travel, control_step)))] + [" ".join(map(str, row)) for row in depths]
    native = checked([exe], directory, "\n".join(inputs) + "\n").splitlines()
    nodes = read_series(directory, "routing_results.csv", hours, [(1,), (2,), (3,)], ("element",))
    outlets = read_series(directory, "outlet_hydrograph.csv", hours, [()], ())
    metrics = Comparison(Q_TOL)
    reference_outlet = []
    for t, (line, outlet) in enumerate(zip(native, outlets[()], strict=True)):
        dt, *q = map(float, line.split())
        for el, expected in zip(range(1, 4), q, strict=True):
            metrics.add(nodes[(el,)][t]["NodeDischarge_m3s"], expected, f"hour {t+1}, node {el}")
        metrics.add(outlet["outlet_Q_m3s"], q[1], f"hour {t+1}, outlet")
        reference_outlet.append(q[1])
    label = "matched-substep diagnostic" if control_step else "mRM reference"
    print(f"  {label} substep {dt:g} s")
    outlet_rates = [row["outlet_Q_m3s"] for row in outlets[()]]
    peak = max(reference_outlet)
    if peak <= 0:
        raise ValueError("Routing benchmark produced no outlet response")
    print(f"  outlet peak DRUtES {max(outlet_rates):.12g}, reference {peak:.12g} m3/s; "
          f"signed volume difference {3600 * math.fsum(a-b for a, b in zip(outlet_rates, reference_outlet, strict=True)):.4g} m3")
    return metrics.report("m3/s")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mhm", type=Path, help="mHM source checkout with src/mHM and src/mRM")
    args = parser.parse_args()
    results = []
    with tempfile.TemporaryDirectory(prefix="drutes-mhm-") as temp:
        work = Path(temp)
        model, land, reaches = build(work, args.mhm.resolve())
        profiles = materials()
        for name, daily in [*CASES.items(), ("confluence impulse", None), ("short reach impulse", None)]:
            travel = (45, 1400) if name == "short reach impulse" else (1800, 1400)
            directory = work / name
            create_case(directory, daily, travel)
            if daily is None:
                # Excite both links. The shortest reach sets the substep for the whole network.
                depths = [[12, 0, 12]] + [[0, 0, 0]] * 23
                with (directory / "runoff.csv").open("w", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(("step", "element", "runoff_mm"))
                    for t, row in enumerate(depths, 1):
                        writer.writerows((t, el, value) for el, value in enumerate(row, 1))
            log = checked([model], directory)
            print(f"\n{name} ({len(daily)*24 if daily else len(depths)} hours)")
            print(" ", next(line.strip() for line in log.splitlines() if "mRM routing step [s]" in line))
            if daily:
                passed, depths = land_benchmark(directory, land, daily, name, profiles)
                results.append(passed)
            results.append(routing_benchmark(directory, reaches, depths, travel))
            if name == "short reach impulse":
                results.append(routing_benchmark(directory, reaches, depths, travel, control_step=45))
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
