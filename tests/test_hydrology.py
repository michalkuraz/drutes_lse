"""Build the model and run hydrology scenarios with Python's standard library."""

import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
MATERIAL_EXAMPLE = ROOT / "examples" / "material_regions"
MATERIAL_CONFIG = MATERIAL_EXAMPLE / "drutes.conf" / "materials.conf"
FORCING_HEADER = "time_days,rainfall_mm_day,Tmax,Tmin,wind,RHmax,RHmin,soilcontent\n"
SINGLE_TRIANGLE = "3\n1 0 0 0\n2 6 0 0\n3 0 4 0\n1\n1 1 2 3\n"


def four_triangles(elevations):
    points = [(0, 0), (6, 0), (0, 4), (0, -3), (6, 4), (-5, 0)]
    nodes = [
        f"{i} {x} {y} {z}\n"
        for i, ((x, y), z) in enumerate(zip(points, elevations, strict=True), 1)
    ]
    return "6\n" + "".join(nodes) + "4\n1 1 2 3\n2 4 2 1\n3 2 3 5\n4 3 1 6\n"


def forcing(rainfall, soil):
    return FORCING_HEADER + "".join(
        f"{day},{rain},25,15,2,80,40,{soil}\n"
        for day, rain in enumerate(rainfall, 1)
    )


def global_config(mode="hydrology", mesh="mesh.txt", meteo="meteo.csv", materials=None, sealed=0, runoff=None):
    lines = ["# Run mode", mode, "# Mesh path", str(mesh)]
    if mode == "hydrology":
        lines.extend((str(meteo), "single" if materials is None else "regions", str(sealed if materials is None else materials)))
    elif mode == "replay":
        lines.append(str(runoff))
    return "\n".join([*lines, ""])


def routing_config(method, network=None, celerity=None, reservoir_seconds=None):
    lines = ["# Routing method", method, "", "\t# Use network CSV", "y" if network is not None else "n"]
    if network is not None:
        lines.append(str(network))
    elif method == "mrm":
        lines.append(str(1 if celerity is None else celerity))
    if reservoir_seconds is not None:
        lines.append(str(reservoir_seconds))
    return "\n".join([*lines, ""])


def rows(directory, filename):
    with (directory / filename).open(newline="") as stream:
        for row in csv.DictReader(stream):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Column count mismatch in {filename}")
            yield {key: float(value) for key, value in row.items()}


class HydrologyScenarios(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        workspace = tempfile.TemporaryDirectory(prefix="nour-hydrology-")
        cls.addClassCleanup(workspace.cleanup)
        cls.workspace = Path(workspace.name)
        build = cls.workspace / "build"
        build.mkdir()
        shutil.copytree(ROOT / "src", build / "src")
        shutil.copy2(ROOT / "makefile", build / "makefile")
        subprocess.run(["make", "-j2"], cwd=build, check=True)
        subprocess.run(["make", "-q"], cwd=build, check=True)
        cls.exe = build / ("nour_model.exe" if os.name == "nt" else "nour_model")

    def run_model(self, name, mesh=SINGLE_TRIANGLE, weather=None, args=(), error_line=None, error_text=None,
                  global_conf=None, routing_conf=None, materials_conf=None, mesh_name="mesh.txt", terrain_conf=None,
                  output_mode=None):
        directory = self.workspace / name
        directory.mkdir()
        (directory / mesh_name).write_text(mesh, encoding="ascii")
        if weather is not None:
            (directory / "meteo.csv").write_text(weather, encoding="ascii")
        if any(config is not None for config in (global_conf, routing_conf, materials_conf, terrain_conf, output_mode)):
            config_dir = directory / "drutes.conf"
            config_dir.mkdir()
            if global_conf is not None:
                (config_dir / "global.conf").write_text(global_conf, encoding="utf-8")
            if routing_conf is not None:
                (config_dir / "routing.conf").write_text(routing_conf, encoding="utf-8")
            if materials_conf is not None:
                shutil.copy2(materials_conf, config_dir / "materials.conf")
            if terrain_conf is not None:
                (config_dir / "terrain.conf").write_text(terrain_conf, encoding="utf-8")
            if output_mode is not None:
                (config_dir / "output.conf").write_text(output_mode+"\n", encoding="ascii")
        with (directory / "model.log").open("w", encoding="utf-8") as log:
            result = subprocess.run(
                [str(self.exe), *args], cwd=directory, stdout=log, stderr=subprocess.STDOUT
            )
        if error_line is not None:
            error_text = f"Invalid daily forcing on CSV line {error_line}\n"
        if error_text is None:
            if result.returncode != 0:
                self.fail((directory / "model.log").read_text(encoding="utf-8")[-5000:])
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(
                error_text,
                (directory / "model.log").read_text(encoding="utf-8"),
            )
        return directory

    def close(self, actual, expected, tolerance=1e-10):
        if not math.isclose(actual, expected, rel_tol=1e-11, abs_tol=tolerance):
            self.fail(f"{actual:.17g} != {expected:.17g} (absolute tolerance {tolerance:g})")

    def test_streamed_discharge_matches_detailed_history(self):
        case = dict(mesh=four_triangles((40,10,20,5,0,3)), weather=forcing([8,0,30],0.3),
                    routing_conf=routing_config("mrm"))
        full = self.run_model("history-full", **case)
        compact = self.run_model("history-compact", output_mode="profiles_daily\n4\n1", **case)
        history = {(int(r["step"]), int(r["element"])): r["NodeDischarge_m3s"]
                   for r in rows(full, "routing_results.csv")}
        profile = list(rows(compact, "closure_profiles.csv"))
        self.assertEqual(len(profile), 72 * 2)
        for record, (hour, element) in zip(profile, ((h,e) for h in range(1,73) for e in (4,1)), strict=True):
            self.assertEqual((record["hour_ending"], record["element"]), (hour, element))
            self.close(record["discharge_m3s"], history[hour, element])
        mesh = (compact/"daily_routed_runoff.msh").read_text().splitlines()
        self.assertEqual(mesh[:5], ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", "6"])
        self.assertEqual(mesh[mesh.index("$Elements")+1], "4")
        frames = [n for n, line in enumerate(mesh) if line == "$ElementData"]
        self.assertEqual(len(frames), 3)
        for day, n in enumerate(frames):
            self.assertEqual(mesh[n+4:n+9], [str(day+1), "3", str(day), "1", "4"])
            for element, line in enumerate(mesh[n+9:n+13], 1):
                tag, mean = line.split()
                self.assertEqual(int(tag), element)
                self.close(float(mean), math.fsum(history[h,element] for h in range(day*24+1, day*24+25))/24)
            self.assertEqual(mesh[n+13], "$EndElementData")
        self.assertEqual({f.name for f in compact.glob("*.csv")}, {"closure_profiles.csv", "meteo.csv"})

    def test_compact_run_log(self):
        case = self.run_model("logging", weather=forcing([0, 8, 0], 0.3))
        terminal = (case / "model.log").read_text()
        log = (case / "DRUtES.log").read_text()
        for text in (terminal, log):
            self.assertIn("Number of nodes:", text)
            self.assertIn("Writing storage_balance.csv", text)
            self.assertIn("100.0% done", text)
            self.assertIn("Elapsed wall time", text)
            self.assertIn("Model run completed successfully.", text)
            self.assertLessEqual(text.count("% done"), 21)
            self.assertNotIn("WATER BALANCE AT TIME STEP", text)
        self.assertRegex(log, r"\d{4}/\d{2}/\d{2}")

    def check_water_balance(self, directory, rainfall, initial_soil_mm):
        areas = [r["area"] for r in rows(directory, "element_properties.csv")]
        area_total = math.fsum(areas)
        upstream = [[] for _ in areas]
        boundary = set()
        for edge in rows(directory, "flow_graph.csv"):
            source = int(edge["element"]) - 1
            if edge["is_open_outlet"]:
                boundary.add(source)
            if edge["fraction"] > 0:
                target = int(edge["downstream_element"]) - 1
                upstream[target].append((source, edge["fraction"]))
        local_rows = rows(directory, "water_balance_detailed.csv")
        routed_rows = rows(directory, "routing_results.csv")
        exported_rows = rows(directory, "element_balance.csv")
        hourly_rows = iter(zip(local_rows, routed_rows, exported_rows, strict=True))
        previous_routing = [0.0] * len(areas)
        initial_soil = (
            [initial_soil_mm] * len(areas) if isinstance(initial_soil_mm, (int, float)) else list(initial_soil_mm)
        )
        previous_soil = initial_soil.copy()
        previous_local = previous_soil.copy()
        previous_canopy = [0.0] * len(areas)
        previous_snow = [0.0] * len(areas)
        precipitation, evaporation, discharge = [], [], []
        max_local, max_routing = 0.0, 0.0
        outlets = rows(directory, "outlet_hydrograph.csv")
        components = rows(directory, "outlet_components.csv")
        for step, (outlet, component) in enumerate(zip(outlets, components, strict=True), 1):
            day = (step - 1) // 24
            self.assertLess(day, len(rainfall))
            self.assertEqual(outlet["step"], step)
            self.close(component["time_mid_h"], step - 0.5)
            self.close(outlet["time_hours"], step)
            self.close(outlet["outlet_Q_m3s"] * 3600, outlet["outlet_volume_m3"])
            self.close(outlet["outlet_depth_mm"] * area_total / 1000, outlet["outlet_volume_m3"])
            self.close(component["Qtotal_m3s"], outlet["outlet_Q_m3s"], 1e-13)
            self.close(
                math.fsum(component[key] for key in ("Q1_m3s", "Q2_m3s", "Q3_m3s", "Qbf_m3s")),
                component["Qtotal_m3s"], 1e-13,
            )
            discharge.append(outlet["outlet_volume_m3"])
            generated, incoming, outgoing = [], [], []
            for i, area in enumerate(areas):
                local, routed, exported = next(hourly_rows)
                self.assertEqual((local["step"], local["element"]), (step, i + 1))
                self.assertEqual((routed["step"], routed["element"]), (step, i + 1))
                self.assertEqual((exported["step"], exported["element"]), (step, i + 1))
                self.close(exported["Ssoil"], local["Ssoil"])
                self.close(exported["Qout"], routed["Qout_m3"])
                self.close(local["P"], rainfall[day] / 24)
                volume_per_mm = area / 1000
                precipitation.append(local["P"] * volume_per_mm)
                evaporation.append(local["E"] * volume_per_mm)
                self.close(local["E"], local["E_surface"] + local["E_soil"] + local["E_canopy"])
                runoff = math.fsum(local[key] for key in ("q1", "q2", "q3", "bf"))
                self.close(routed["LocalRunoff_mm"], runoff)
                self.close(
                    routed["NodeDischarge_m3s"], (routed["Qin_m3"] + runoff * volume_per_mm) / 3600, 1e-13,
                )
                generated.append(runoff * volume_per_mm)
                incoming.append(routed["Qin_m3"])
                outgoing.append(routed["Qout_m3"])
                stores = [local[key] for key in ("Ssurf", "Ssoil", "Ssub", "Sgw", "canopy_storage_mm", "swe_mm")]
                self.assertGreaterEqual(min(stores), 0)
                self.assertGreaterEqual(min(local[key] for key in ("q1", "q2", "q3", "bf", "E")), 0)
                total_storage = math.fsum(stores)
                self.close(local["dSsoil"], local["Ssoil"] - previous_soil[i])
                self.close(local["change_canopy_mm"], local["canopy_storage_mm"] - previous_canopy[i])
                self.close(local["change_swe_mm"], local["swe_mm"] - previous_snow[i])
                self.close(local["P"], local["throughfall_mm"] + local["E_canopy"] + local["change_canopy_mm"])
                self.close(local["change_swe_mm"], local["snowfall_mm"] - local["snowmelt_mm"])
                self.close(local["liquid_input_mm"], local["throughfall_mm"] - local["change_swe_mm"])
                self.close(local["total_dS"], total_storage - previous_local[i])
                balance = local["P"] - local["E"] - runoff - (total_storage - previous_local[i])
                self.close(local["local_residual_mm"], balance)
                self.close(balance, 0)
                max_local = max(max_local, abs(balance))
                routing_balance = (
                    routed["Qin_m3"] + runoff * volume_per_mm - routed["Qout_m3"]
                    - (routed["RoutingStorage_m3"] - previous_routing[i])
                )
                self.close(routed["RoutingResidual_m3"], routing_balance)
                self.close(routing_balance, 0)
                max_routing = max(max_routing, abs(routing_balance))
                previous_local[i] = total_storage
                previous_soil[i] = local["Ssoil"]
                previous_canopy[i] = local["canopy_storage_mm"]
                previous_snow[i] = local["swe_mm"]
                previous_routing[i] = routed["RoutingStorage_m3"]
            for inflow, links in zip(incoming, upstream, strict=True):
                self.close(inflow, math.fsum(outgoing[source] * share for source, share in links))
            self.close(outlet["outlet_volume_m3"], math.fsum(outgoing[i] for i in boundary))
            self.close(component["generated_m3"], math.fsum(generated))
            self.close(component["remaining_routing_storage_m3"], math.fsum(previous_routing))
            self.close(component["step_balance_residual_m3"], 0)
        self.assertEqual(len(discharge), 24 * len(rainfall))
        self.assertIsNone(next(hourly_rows, None))
        self.close(math.fsum(precipitation), math.fsum(rainfall) * area_total / 1000)
        storage_change = math.fsum(
            (store - initial) * area / 1000
            for store, initial, area in zip(previous_local, initial_soil, areas, strict=True)
        ) + math.fsum(previous_routing)
        catchment_balance = math.fsum(precipitation) - math.fsum(evaporation) - math.fsum(discharge) - storage_change
        self.close(catchment_balance, 0, 1e-8)
        print(
            f"{directory.name}: {len(discharge)} steps, {math.fsum(precipitation):.9g} m3 rain, "
            f"{math.fsum(discharge):.9g} m3 discharged, catchment residual {catchment_balance:.3g} m3, "
            f"max local residual {max_local:.3g} mm, max element routing residual {max_routing:.3g} m3",
            flush=True,
        )

    def check_impulse(self, name, mesh, input_volume, retained=0):
        directory = self.run_model(name, mesh=mesh, global_conf=global_config("impulse"))
        graph = list(rows(directory, "flow_graph.csv"))
        response = list(rows(directory, "unit_hydrograph_1h.csv"))
        self.assertEqual(len(response), 355 * 24)
        for hour, row in enumerate(response):
            self.close(row["time_mid_h"], hour + 0.5)
            self.assertGreaterEqual(row["outlet_volume_m3"], 0)
            self.close(row["outlet_Q_m3s"] * 3600, row["outlet_volume_m3"])
            self.close(row["mass_balance_residual_m3"], 0)
        emitted = math.fsum(row["outlet_volume_m3"] for row in response)
        self.close(emitted, input_volume - retained)
        self.close(response[-1]["cumulative_outlet_m3"], emitted)
        self.close(response[-1]["remaining_storage_m3"], retained)
        print(f"{name}: {emitted:.9g} m3 discharged, {retained:.9g} m3 retained", flush=True)
        return graph, response[0]["outlet_volume_m3"]

    def test_supplied_year(self):
        weather = (ROOT / "meteo.csv").read_text(encoding="utf-8-sig")
        rainfall = [float(row["rainfall_mm_day"]) for row in csv.DictReader(weather.splitlines())]
        self.assertEqual(len(rainfall), 365)
        directory = self.run_model(
            "supplied-year", (ROOT / "mesh.msh").read_text(), weather, mesh_name="mesh.msh",
            global_conf=(ROOT / "drutes.conf" / "global.conf").read_text(),
            routing_conf=(ROOT / "drutes.conf" / "routing.conf").read_text(),
            terrain_conf=(ROOT / "drutes.conf" / "terrain.conf").read_text(),
        )
        self.check_water_balance(directory, rainfall, initial_soil_mm=320)

    def test_gmsh_nonuniform_triangles(self):
        # Regenerate with: gmsh graded.geo -2 -format msh2 -o graded.msh
        mesh = (ROOT / "tests" / "gmsh2_nonuniform" / "graded.msh").read_text()
        lines = mesh.splitlines()
        nodes = {}
        for line in lines[lines.index("$Nodes") + 2:lines.index("$EndNodes")]:
            tag, x, y, z = line.split()
            nodes[int(tag)] = (float(x), float(y), float(z))
        triangles = []
        for line in lines[lines.index("$Elements") + 2:lines.index("$EndElements")]:
            _, kind, tag_count, *fields = map(int, line.split())
            if kind == 2:
                triangles.append((fields[0], fields[tag_count:]))

        runoff = self.workspace / "graded-runoff.csv"
        runoff.write_text("step,element,runoff_mm\n" + "".join(
            f"1,{element},1\n" for element in range(1, len(triangles) + 1)))
        case = self.run_model("graded-gmsh", mesh, mesh_name="graded.msh",
                              global_conf=global_config("replay", mesh="graded.msh", runoff=runoff))
        cells = list(rows(case, "element_properties.csv"))
        areas = {11: [], 12: []}
        for element, ((material, vertices), cell) in enumerate(zip(triangles, cells, strict=True), 1):
            (x0, y0, z0), (x1, y1, z1), (x2, y2, z2) = (nodes[v] for v in vertices)
            area = abs((x1-x0)*(y2-y0) - (x2-x0)*(y1-y0)) / 2
            self.assertEqual(cell["element"], element)
            self.assertEqual(cell["material_id"], material)
            self.assertAlmostEqual(cell["area"], area, delta=5e-9 * area)
            self.assertAlmostEqual(cell["average_altitude"], (z0 + z1 + z2) / 3, places=6)
            self.assertAlmostEqual(cell["slope"], 0.01, places=8)
            areas[material].append(cell["area"])
        for region in areas.values():
            self.assertAlmostEqual(sum(region), 10000, places=4)
        self.assertGreater(max(areas[12]) / min(areas[11]), 10)

        across_interface = 0
        for edge in rows(case, "flow_graph.csv"):
            if edge["fraction"] > 0 and edge["downstream_element"] > 0:
                source = triangles[int(edge["element"]) - 1]
                target = triangles[int(edge["downstream_element"]) - 1]
                self.assertEqual(len(set(source[1]).intersection(target[1])), 2)
                across_interface += source[0] != target[0]
        self.assertGreater(across_interface, 0)
        outlet, = rows(case, "outlet_hydrograph.csv")
        stored = math.fsum(row["RoutingStorage_m3"] for row in rows(case, "routing_results.csv"))
        self.close(stored + outlet["outlet_volume_m3"], 20.0)

    def test_gmsh_sparse_ids_and_materials(self):
        mesh = """$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
1
2 205 "Forest patch"
$EndPhysicalNames
$Nodes
5
91 0 4 3
700000003 0 0 4
5 6 4 2
13 0 -3 1
22 6 0 5
$EndNodes
$Elements
6
50 15 0 13
300 2 4 205 4 1 -8 700000003 22 91
30 1 2 33 12 700000003 13
70 2 0 13 22 700000003
44 1 1 55 13 22
5 2 1 310 22 91 5
$EndElements
"""
        conf = global_config(mesh="test mesh.msh", meteo=MATERIAL_EXAMPLE / "meteo.csv",
                             materials="drutes.conf/materials.conf")
        gmsh = self.run_model("sparse-gmsh", mesh, mesh_name="test mesh.msh", global_conf=conf, materials_conf=MATERIAL_CONFIG)
        legacy = self.run_model("reference-triangles", (MATERIAL_EXAMPLE / "mesh.txt").read_text(),
                                global_conf=global_config(meteo=MATERIAL_EXAMPLE / "meteo.csv",
                                                          materials="drutes.conf/materials.conf"),
                                materials_conf=MATERIAL_CONFIG)
        for filename in ("element_properties.csv", "flow_graph.csv", "soil_layer_balance.csv",
                         "water_balance_detailed.csv", "routing_results.csv", "outlet_hydrograph.csv"):
            self.assertEqual((gmsh / filename).read_bytes(), (legacy / filename).read_bytes(), filename)

    def test_gmsh_invalid_files(self):
        mesh = (MATERIAL_EXAMPLE / "mesh.msh").read_text()
        cases = (
            ("version", "2.2 0 8", "4.1 0 8", "expected Gmsh MSH version 2"),
            ("binary", "2.2 0 8", "2.2 1 8", "export MSH2 in ASCII"),
            ("duplicate-node", "2 6 0 0", "1 6 0 0", "duplicate node ID"),
            ("unknown-node", "6 2 2 205 1 1 2 3", "6 2 2 205 1 1 2 99", "unknown node ID"),
            ("duplicate-element", "6 2 2 205", "5 2 2 205", "duplicate element ID"),
            ("tags", "6 2 2 205", "6 2 3 205", "wrong tag or vertex count"),
            ("mixed-quads", "8 2 2 310 3 2 3 5", "8 3 2 310 3 2 3 5 1", "unsupported element type"),
            ("truncated", "$EndElements", "", "unexpected end of mesh"),
        )
        for name, old, new, error in cases:
            with self.subTest(name=name):
                self.run_model("gmsh-" + name, mesh.replace(old, new).rstrip() + "\n", error_text=error)

    def test_terrain_switch_reverses_routing(self):
        mesh = """$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1 0.5 0.5 93
2 1.5 0.5 87
3 0.5 1.5 83
4 1.5 1.5 73
$EndNodes
$Elements
2
1 2 0 1 2 3
2 2 0 2 4 3
$EndElements
"""
        dem = self.workspace / "sloping terrain.asc"
        dem.write_text("NCOLS 3\nNROWS 3\nXLLCORNER -0.5\nYLLCORNER -0.5\nCELLSIZE 1\n16 28 40\n8 16 24\n0 4 8\n")
        for mode, config, heights, link in (
            ("mesh", "mesh_z\n", [263/3, 81], (1, 2)),
            ("dem", f"dem\n{dem}\n", [37/3, 19], (2, 1)),
        ):
            case = self.run_model("terrain-" + mode, mesh, weather=forcing([24], 0.2), terrain_conf=config)
            for props, expected in zip(rows(case, "element_properties.csv"), heights, strict=True):
                self.close(props["average_altitude"], expected, 1e-6)
            links = [(r["element"], r["downstream_element"]) for r in rows(case, "flow_graph.csv") if r["fraction"] > 0]
            self.assertEqual(links, [link])

    def test_dem_coverage_and_configuration(self):
        dem = self.workspace / "validation.asc"
        # Both outer edges sample valid cells. The unused middle NoData cell carries zero weight.
        dem.write_text("ncols 3\nnrows 1\nxllcenter 0\nyllcenter 0\ncellsize 1\n"
                       + " " * 8191 + "10 -9999 12")
        mesh = "3\n1 -0.5 -0.5 0\n2 0 0.5 0\n3 2.5 0.5 0\n1\n1 1 2 3\n"
        case = self.run_model("dem-edges", mesh, weather=forcing([0], 0.2), terrain_conf=f"dem\n{dem}\n")
        self.close(next(rows(case, "element_properties.csv"))["average_altitude"], 32/3, 1e-6)
        header = "ncols 2\nnrows 1\nxllcenter 0\nyllcenter 0\ncellsize 10\nNODATA_value -8888\n"
        for name, grid, expected in (
            ("nodata", header + "5 -8888\n", "NoData in DEM interpolation"),
            ("outside", header.replace("cellsize 10", "cellsize 1") + "5 6\n", "outside the DEM extent"),
            ("short", header + "5\n", "missing DEM raster values"),
            ("long", header + "5 6 7\n", "extra raster data"),
        ):
            dem.write_text(grid)
            self.run_model("dem-" + name, terrain_conf=f"dem\n{dem}\n", error_text=expected)
        for name, config, expected in (
            ("mode", "flat\n", "elevation source must be"),
            ("path", "dem\n", "expected DEM file path"),
            ("unused-path", "mesh_z\nterrain.asc\n", "unexpected extra terrain setting"),
            ("missing-file", "dem\nabsent.asc\n", "cannot open DEM"),
        ):
            self.run_model("terrain-" + name, terrain_conf=config, error_text=expected)

    def test_dry_soil_and_stored_water_evaporation(self):
        for soil in (0, 0.08, 0.20):
            with self.subTest(soil=soil):
                name = f"dry-soil-{soil}"
                directory = self.run_model(name, weather=forcing([0, 0], soil))
                self.check_water_balance(directory, [0, 0], initial_soil_mm=1000 * soil)
                detail = list(rows(directory, "water_balance_detailed.csv"))
                for row in detail:
                    self.close(sum(row[key] for key in ("q1", "q2", "q3", "bf")), 0)
                if soil <= 0.08:
                    self.close(math.fsum(row["E"] for row in detail), 0)
                else:
                    self.assertGreater(math.fsum(row["E_soil"] for row in detail), 0)
                    self.assertLess(detail[-1]["Ssoil"], 200)

    def test_storm_and_recession_at_sealed_fraction_endpoints_and_midpoint(self):
        rainfall = [240, 0, 0]
        for sealed in (0, 0.5, 1):
            with self.subTest(sealed=sealed):
                directory = self.run_model(
                    f"storm-sealed-{sealed}", weather=forcing(rainfall, 0.42),
                    global_conf=global_config(sealed=sealed),
                )
                self.check_water_balance(directory, rainfall, initial_soil_mm=(1 - sealed) * 420)
                detail = list(rows(directory, "water_balance_detailed.csv"))
                first = detail[0]
                self.close(first["q1"], 8 * sealed)
                self.close(first["If"], 10 * (1 - sealed))
                self.close(first["soil_drainage"], first["If"])
                self.close(first["q2"], 0)
                self.close(first["q3"], 0.05 * first["If"])
                self.close(first["Ssurf"] + first["E_surface"], 2 * sealed)
                previous_upper, previous_ground = 0, 0
                for row in detail:
                    upper = previous_upper + row["soil_drainage"]
                    self.close(row["q2"], 0.1 * max(0, upper - 20 * (1 - sealed)))
                    self.close(row["q3"], 0.05 * (upper - row["q2"]))
                    self.close(row["pc"], 0.03 * (upper - row["q2"] - row["q3"]))
                    self.close(row["bf"], 0.02 * (previous_ground + row["pc"]))
                    previous_upper, previous_ground = row["Ssub"], row["Sgw"]
                if sealed < 1:
                    self.assertGreater(max(row["q2"] for row in detail), 0)
                    self.assertGreater(detail[-1]["bf"], 0)
                else:
                    self.close(math.fsum(row["q2"] + row["q3"] + row["bf"] for row in detail), 0)

    def test_single_reservoir_impulse(self):
        _, first_outlet = self.check_impulse("single-reservoir", SINGLE_TRIANGLE, 0.012)
        self.close(first_outlet, (1 - math.exp(-1)) * 0.012)

    def test_branching_routing_on_unequal_triangles(self):
        graph, first_outlet = self.check_impulse("unequal-branch", four_triangles((3, 4, 5, 1, 2, 6)), 0.043)
        splits = {r["downstream_element"]: r["fraction"] for r in graph if r["element"] == 1 and r["fraction"] > 0}
        self.assertEqual(set(splits), {2, 3})
        self.close(splits[2], 24 / 31)
        self.close(splits[3], 7 / 31)
        release = 1 - math.exp(-1)
        central_out = release * (0.012 + release * 0.010)
        self.close(first_outlet, release * (0.009 + 0.012 + central_out))

    def test_flat_connection_to_boundary(self):
        mesh = four_triangles((0.3, 0.2, 0.1, 0.1, 1, 1))
        graph, _ = self.check_impulse("flat-to-boundary", mesh, 0.043)
        edges = [r for r in graph if r["element"] == 1 and r["fraction"] > 0]
        self.assertEqual(len(edges), 1)
        self.assertEqual(edges[0]["downstream_element"], 2)
        self.assertEqual(edges[0]["slope"], 0)
        self.assertEqual(edges[0]["fraction"], 1)

    def test_closed_sink_retains_impulse(self):
        self.check_impulse("closed-sink", four_triangles((0, 0, 0, 1, 1, 1)), 0.043, retained=0.043)

    def test_shared_reach_receives_unequal_triangle_contributions(self):
        mesh = four_triangles((3, 4, 5, 1, 2, 6))
        header = "element,downstream,length_m,celerity_m_s\n"
        network = self.workspace / "shared_network.csv"
        network.write_text(header + "1,3,1800,1\n2,1,0,0\n3,0,0,0\n4,3,0,0\n")
        # Triangle areas are 12, 9, 12 and 10 m2. Isolate a donor-only pulse
        # and a local outlet pulse to detect incorrect depth sums or extra lag.
        runoff = self.workspace / "shared_runoff.csv"
        depths = [(0, 4, 0, 3)] + [(0, 0, 0, 0)] * 23
        runoff.write_text("step,element,runoff_mm\n" + "".join(
            f"{h},{el},{v}\n" for h, row in enumerate(depths, 1) for el, v in enumerate(row, 1)))
        conf = global_config("replay", runoff=runoff)
        case = self.run_model("shared-reaches", mesh, global_conf=conf,
                              routing_conf=routing_config("mrm_shared", network))
        output = list(rows(case, "routing_results.csv"))
        for k in range(24):
            reach1, land2, reach3, land4 = output[k*4:k*4+4]
            self.close(reach1["NodeDischarge_m3s"], 0.036 / 3600 if k == 0 else 0)
            self.close(land2["NodeDischarge_m3s"], reach1["NodeDischarge_m3s"])
            self.close(land4["NodeDischarge_m3s"], reach3["NodeDischarge_m3s"])
            self.close(land2["Qout_m3"], 0.036 if k == 0 else 0)
            self.close(land4["Qout_m3"], 0.030 if k == 0 else 0)
            for cell in (reach1, land2, reach3, land4):
                self.close(cell["RoutingResidual_m3"], 0)
        self.close(sum(r["outlet_volume_m3"] for r in rows(case,"outlet_hydrograph.csv")) +
                   sum(r["RoutingStorage_m3"] for r in output[-4:]), 0.066)
        network.write_text(header + "1,3,1800,1\n2,1,0,0\n3,0,0,0\n4,2,0,0\n")
        self.run_model("invalid-group-chain", mesh, global_conf=conf,
                       routing_conf=routing_config("mrm_shared", network),
                       error_text="Network links must terminate at a routing reach")

    def test_mrm_matched_runoff_against_reference_recurrence(self):
        mesh = four_triangles((3, 4, 5, 1, 2, 6))
        areas = [12, 9, 12, 10]
        receivers = [1, -1, 1, 0]  # Zero-based indices internally, -1 is the outlet.
        travel_times = [1800, 0, 4200, 1000]
        network = self.workspace / "reference network.csv"
        network.write_text(
            "element,downstream,length_m,celerity_m_s\n"
            "1,2,2700,1.5\n2,0,0,0\n3,2,2100,0.5\n4,1,1000,1\n"
        )
        hourly_runoff = [[1, 3, 0, 4], [0, 0, 5, 0], [0, 0, 0, 0], [0, 0, 0, 2]] + [[0] * 4] * 92
        runoff = self.workspace / "reference_runoff.csv"
        runoff.write_text(
            "step,element,runoff_mm\n" + "".join(
                f"{step},{element},{depth}\n"
                for step, depths in enumerate(hourly_runoff, 1)
                for element, depth in enumerate(depths, 1)
            )
        )
        replay = global_config("replay", runoff=runoff)
        mrm = self.run_model("mrm-reference", mesh, global_conf=replay, routing_conf=routing_config("mrm", network))
        linear = self.run_model("linear-replay", mesh, global_conf=replay, routing_conf=routing_config("linear", network))
        self.assertEqual(list(rows(mrm, "flow_graph.csv")), list(rows(linear, "flow_graph.csv")))
        routed = list(rows(mrm, "routing_results.csv"))
        linear_routed = list(rows(linear, "routing_results.csv"))
        outlets = list(rows(mrm, "outlet_hydrograph.csv"))
        linear_outlets = list(rows(linear, "outlet_hydrograph.csv"))
        self.assertEqual(len(outlets), len(hourly_runoff))
        self.assertEqual(len(routed), len(hourly_runoff) * 4)
        self.assertFalse((mrm / "water_balance_detailed.csv").exists())
        self.assertFalse((mrm / "outlet_components.csv").exists())

        # mRM publishes the mean of current substep node inputs.
        # The shortest reach selects a 900 s substep from the reference cadence.
        substep = 900
        previous_in = [0.0] * 4
        previous_out = [0.0] * 4
        previous_storage = [0.0] * 4
        max_discharge_delta = 0.0
        all_runoff = 0.0
        reference_rows = ["step,element,discharge_m3s\n"]
        for hour, depths in enumerate(hourly_runoff):
            lateral = [depth * area / 1000 / 3600 for depth, area in zip(depths, areas, strict=True)]
            all_runoff += math.fsum(lateral) * 3600
            node_rates = [0.0] * 4
            link_volumes = [0.0] * 4
            for _ in range(4):
                current_in = lateral.copy()
                for i in (3, 0, 2, 1):
                    inflow = current_in[i]
                    node_rates[i] += inflow / 4
                    if receivers[i] != -1:
                        nu1 = substep / (travel_times[i] + substep / 2)
                        nu2 = 1 - nu1 * travel_times[i] / substep
                        outflow = previous_out[i] + nu1 * (previous_in[i] - previous_out[i]) + nu2 * (inflow - previous_in[i])
                        previous_in[i], previous_out[i] = inflow, outflow
                        current_in[receivers[i]] += outflow
                    else:
                        outflow = inflow
                    link_volumes[i] += outflow * substep
            self.close(outlets[hour]["outlet_volume_m3"], link_volumes[1])
            max_discharge_delta = max(max_discharge_delta, abs(outlets[hour]["outlet_Q_m3s"] - node_rates[1]))
            for i in range(4):
                row = routed[hour * 4 + i]
                self.close(row["NodeDischarge_m3s"], node_rates[i], 1e-14)
                reference_rows.append(f"{hour+1},{i+1},{node_rates[i]:.17g}\n")
                self.close(row["Qout_m3"], link_volumes[i])
                self.close(row["LocalRunoff_mm"], depths[i])
                self.close(linear_routed[hour * 4 + i]["LocalRunoff_mm"], depths[i])
                self.close(previous_storage[i] + node_rates[i] * 3600 - link_volumes[i], row["RoutingStorage_m3"])
                previous_storage[i] = row["RoutingStorage_m3"]
                self.close(row["RoutingResidual_m3"], 0)
        self.close(math.fsum(r["outlet_volume_m3"] for r in outlets) + math.fsum(previous_storage), all_runoff)
        self.close(
            math.fsum(r["outlet_volume_m3"] for r in linear_outlets)
            + math.fsum(row["RoutingStorage_m3"] for row in linear_routed[-4:]), all_runoff,
        )
        self.assertGreater(abs(outlets[0]["outlet_volume_m3"] - linear_outlets[0]["outlet_volume_m3"]), 1e-4)
        reference = self.workspace / "reference_discharge.csv"
        reference.write_text("".join(reference_rows))
        comparison = subprocess.run(
            [sys.executable, str(ROOT / "tests" / "compare_routing.py"), str(mrm / "routing_results.csv"),
             str(reference), "--tolerance", "1e-14"],
            check=True, capture_output=True, text=True,
        )
        self.assertEqual(len(comparison.stdout.splitlines()), 5)
        print(f"Matched routing runoff: {all_runoff:.6g} m3, maximum outlet difference to mRM recurrence "
              f"{max_discharge_delta:.3g} m3/s", flush=True)

    def test_mrm_mesh_network_with_short_substeps(self):
        mesh = four_triangles((3, 4, 5, 1, 2, 6))
        directory = self.run_model(
            "mrm-from-mesh", mesh, weather=forcing([24, 0], 0.32), routing_conf=routing_config("mrm", celerity=0.5),
        )
        graph = list(rows(directory, "flow_graph.csv"))
        links = [(r["element"], r["downstream_element"], r["fraction"]) for r in graph if r["fraction"] > 0]
        self.assertEqual(links, [(1, 2, 1), (4, 1, 1)])
        log = (directory / "model.log").read_text()
        self.assertIn("mRM routing step [s]: ", log)
        substep = float(log.split("mRM routing step [s]: ", 1)[1].split(",", 1)[0])
        self.assertGreater(substep, 0)
        self.assertLess(substep, 60)
        shortest_travel_time = 2 * 7 / 3
        self.close(substep, 3600 / math.ceil(3600 / shortest_travel_time))
        self.check_water_balance(directory, [24, 0], initial_soil_mm=320)

    def test_mrm_imported_junction_and_closed_sink(self):
        nodes = "".join(
            f"{i * 3 + node} {i * 10 + x} {y} 5\n"
            for i in range(6) for node, (x, y) in enumerate(((0, 0), (6, 0), (0, 4)), 1)
        )
        triangles = "".join(f"{i+1} {3*i+1} {3*i+2} {3*i+3}\n" for i in range(6))
        mesh = f"18\n{nodes}6\n{triangles}"
        network = self.workspace / "junction_network.csv"
        network.write_text(
            "element,downstream,length_m,celerity_m_s\n"
            "1,5,1200,1\n2,5,1200,1\n3,5,1200,1\n4,5,1200,1\n5,0,0,0\n6,-1,0,0\n"
        )
        runoff = self.workspace / "junction_runoff.csv"
        runoff.write_text("step,element,runoff_mm\n" + "".join(f"1,{i},1\n" for i in range(1, 7)))
        result = self.run_model(
            "mrm-junction", mesh, global_conf=global_config("replay", runoff=runoff),
            routing_conf=routing_config("mrm", network),
        )
        routed = list(rows(result, "routing_results.csv"))
        self.close(routed[4]["Qin_m3"], math.fsum(row["Qout_m3"] for row in routed[:4]))
        self.close(routed[5]["Qout_m3"], 0)
        self.close(routed[5]["RoutingStorage_m3"], 0.012)
        self.close(routed[4]["Qout_m3"] + math.fsum(row["RoutingStorage_m3"] for row in routed), 0.072)

    def test_mrm_invalid_network_and_runoff(self):
        mesh = four_triangles((3, 4, 5, 1, 2, 6))
        header = "element,downstream,length_m,celerity_m_s\n"
        cyclic = self.workspace / "cyclic_network.csv"
        cyclic.write_text(header + "1,2,1000,1\n2,1,1000,1\n3,0,0,0\n4,0,0,0\n")
        self.run_model(
            "mrm-cyclic", mesh, global_conf=global_config("impulse"), routing_conf=routing_config("mrm", cyclic),
            error_text="Routing graph contains a cycle",
        )
        invalid = self.workspace / "invalid_network.csv"
        invalid.write_text(header + "1,2,0,1\n2,0,0,0\n3,0,0,0\n4,0,0,0\n")
        self.run_model(
            "mrm-invalid-length", mesh, global_conf=global_config("impulse"), routing_conf=routing_config("mrm", invalid),
            error_text="Invalid mRM network row for element 1",
        )
        runoff = self.workspace / "invalid_runoff.csv"
        runoff.write_text("step,element,runoff_mm\n1,1,-0.1\n")
        self.run_model(
            "mrm-invalid-runoff", global_conf=global_config("replay", runoff=runoff), routing_conf=routing_config("mrm"),
            error_text="Invalid routing runoff at step 1, element 1",
        )

    def test_invalid_routing_configuration(self):
        for name, config, error in (
            ("unknown-router", routing_config("other"), "method must be 'linear', 'mrm' or 'mrm_shared'"),
            ("zero-celerity", routing_config("mrm", celerity=0), "mRM celerity must be finite and positive"),
            ("unknown-network-choice", "linear\nother\n", "network choice must be 'y' or 'n'"),
            ("extra-routing-record", "linear\nn\n3600\nextra\n", "unexpected extra routing record"),
            ("zero-linear-reservoir", routing_config("linear", reservoir_seconds=0),
             "linear reservoir time constant must be finite and positive"),
        ):
            with self.subTest(config=name):
                self.run_model(name, global_conf=global_config("impulse"), routing_conf=config, error_text=error)

    def test_invalid_global_configuration(self):
        for name, config, error in (
            ("unknown-mode", global_config("other"), "run mode must be 'hydrology', 'impulse' or 'replay'"),
            ("missing-runoff", "replay\nmesh.txt\n", "expected runoff CSV path"),
            ("invalid-sealed", global_config(sealed=1.1), "sealed fraction must be in [0,1]"),
            ("extra-model-setting", global_config() + "unexpected\n", "unexpected extra model setting"),
        ):
            with self.subTest(config=name):
                self.run_model(name, global_conf=config, error_text=error)
        for old_flag in ("--routing", "--mesh", "--materials", "--sealed-fraction", "--uh", "--route-runoff"):
            with self.subTest(old_flag=old_flag):
                self.run_model(
                    "old-option-" + old_flag[2:], args=(old_flag,),
                    error_text="Set model options in drutes.conf and run nour_model without arguments",
                )

    def test_configured_linear_reservoir(self):
        runoff = self.workspace / "one-hour prescribed runoff.csv"
        runoff.write_text("step,element,runoff_mm\n1,1,1\n")
        result = self.run_model(
            "linear-two-hours", global_conf=global_config("replay", runoff=runoff),
            routing_conf=routing_config("linear", reservoir_seconds=7200),
        )
        outlet = next(rows(result, "outlet_hydrograph.csv"))
        self.close(outlet["outlet_volume_m3"], (1 - math.exp(-0.5)) * 0.012)

    def test_malformed_forcing(self):
        valid = "1,1,25,15,2,80,40,0.32"
        cases = {
            "extra-field": (valid + ",unexpected", 2),
            "trailing-delimiter": (valid + ",", 2),
            "missing-field": ("1,1,25,15,2,80,40", 2),
            "empty-field": ("1,1,25,15,2,80,,0.32", 2),
            "multiple-values": ("1,1 2,25,15,2,80,40,0.32", 2),
            "nonfinite": ("1,NaN,25,15,2,80,40,0.32", 2),
            "bad-temperature": ("1,1,15,25,2,80,40,0.32", 2),
            "long-line": (valid + " " * 1024 + ",unexpected", 2),
            "skipped-day": (valid + "\n3" + valid[1:], 3),
            "duplicate-day": (valid + "\n" + valid, 3),
        }
        for name, (records, error_line) in cases.items():
            with self.subTest(case=name):
                self.run_model(name, weather=FORCING_HEADER + records + "\n", error_line=error_line)

    def test_numeric_forcing_with_spacing_and_no_final_newline(self):
        weather = FORCING_HEADER + "\t1, 2.4e1, 25, 15, 2, 80, 40, 3.2d-1\t"
        directory = self.run_model("spaced-forcing", weather=weather)
        self.check_water_balance(directory, [24], initial_soil_mm=320)

    def test_material_regions_freeze_thaw_and_layer_balances(self):
        directory = self.run_model(
            "material-regions",
            global_conf=global_config(mesh=MATERIAL_EXAMPLE / "mesh.msh", meteo=MATERIAL_EXAMPLE / "meteo.csv",
                                      materials="drutes.conf/materials.conf"),
            materials_conf=MATERIAL_CONFIG,
            terrain_conf=f"dem\n{MATERIAL_EXAMPLE / 'terrain.asc'}\n",
        )
        soil = [0.9 * (150 * 0.30 + 350 * 0.29 + 600 * 0.27), 700 * 0.28, 0]
        self.check_water_balance(directory, [24, 0, 24, 0], initial_soil_mm=soil)
        properties = list(rows(directory, "element_properties.csv"))
        self.assertEqual([r["material_id"] for r in properties], [205, 101, 310])
        detail = {
            (r["step"], r["element"]): r for r in rows(directory, "water_balance_detailed.csv")
        }
        for element, cold_swe, dry_melt, wet_melt in ((1, 23, 0.5, 1), (2, 23.75, 0.25, 0.625)):
            self.close(detail[24, element]["swe_mm"], cold_swe)
            self.close(detail[24, element]["liquid_input_mm"], 0)
            self.close(detail[25, element]["snowmelt_mm"], dry_melt)
            self.close(detail[49, element]["snowmelt_mm"], wet_melt)
            self.assertGreater(detail[73, element]["E_canopy"], 0)
        self.close(detail[24, 3]["swe_mm"], 0)
        self.close(detail[24, 3]["q1"], 1)
        self.close(detail[24, 3]["Ssoil"], 0)
        self.close(detail[72, 1]["swe_mm"], 0)
        self.assertGreater(detail[72, 2]["swe_mm"], 0)
        previous = {(1, 1): 40.5, (1, 2): 91.35, (1, 3): 145.8, (2, 1): 196}
        active = {(1, 205, 1), (1, 205, 2), (1, 205, 3), (2, 101, 1)}
        layer_rows = iter(rows(directory, "soil_layer_balance.csv"))
        for step in range(1, 97):
            output = [next(layer_rows) for _ in active]
            self.assertEqual({(r["element"], r["material_id"], r["layer"]) for r in output}, active)
            for element in (1, 2):
                layer_rows_for_element = [r for r in output if r["element"] == element]
                self.close(layer_rows_for_element[0]["input_mm"], detail[step, element]["If"])
                self.close(layer_rows_for_element[-1]["drainage_mm"], detail[step, element]["soil_drainage"])
                self.close(sum(r["storage_mm"] for r in layer_rows_for_element), detail[step, element]["Ssoil"])
                self.close(sum(r["evap_mm"] for r in layer_rows_for_element), detail[step, element]["E_soil"])
                for top, bottom in zip(layer_rows_for_element, layer_rows_for_element[1:]):
                    self.close(top["drainage_mm"], bottom["input_mm"])
                for row in layer_rows_for_element:
                    key = (element, row["layer"])
                    self.assertEqual(row["step"], step)
                    self.close(row["storage_mm"] - previous[key], row["change_mm"])
                    self.close(row["input_mm"], row["drainage_mm"] + row["evap_mm"] + row["change_mm"])
                    self.close(row["residual_mm"], 0)
                    previous[key] = row["storage_mm"]
        self.assertIsNone(next(layer_rows, None))
        self.close(detail[49, 1]["pc"], 0.02 * (detail[48, 1]["Ssub"] + detail[49, 1]["soil_drainage"]
                                                - detail[49, 1]["q2"] - detail[49, 1]["q3"]))
        self.close(detail[49, 2]["pc"], 0.04 * (detail[48, 2]["Ssub"] + detail[49, 2]["soil_drainage"]
                                                - detail[49, 2]["q2"] - detail[49, 2]["q3"]))

    def test_material_configuration_errors(self):
        config = MATERIAL_CONFIG.read_text()
        cases = {
            "duplicate": (config.replace("205 3 0.10", "101 3 0.10"), "duplicate material ID"),
            "root-fractions": (config.replace("2.0 0.55 0.30", "2.0 0.50 0.30"), "root fractions must sum to one"),
            "extra-layer": (
                config.replace("205 3 0.10", "205 2 0.10").replace("3.0 0.35 0.29", "3.0 0.45 0.29"),
                "invalid material ID, layer count and sealed surface",
            ),
        }
        for name, (invalid, error) in cases.items():
            with self.subTest(case=name):
                path = self.workspace / f"{name}.conf"
                path.write_text(invalid)
                self.run_model(name, global_conf=global_config(materials=path), error_text=error)
        self.run_model(
            "unknown-material", mesh=SINGLE_TRIANGLE.rstrip() + " 999\n",
            global_conf=global_config(materials=MATERIAL_CONFIG), error_text="Unknown material 999 on mesh element 1",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
