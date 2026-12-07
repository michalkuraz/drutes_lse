"""Package only executables, reproducible inputs, and verification files."""
from hashlib import sha256
from pathlib import Path
import tarfile


root = Path(__file__).resolve().parent
stage = root / "server"
target = root / "sumava-linux.tgz"
entries = {}


def include(path, name):
    if path.is_dir():
        for item in sorted(path.rglob("*")):
            if item.is_file():
                entries[name / item.relative_to(path)] = item
    elif path.is_file():
        entries[name] = path
    else:
        raise FileNotFoundError(path)


for relative in ("bin/mhm", "bin/drutes_lse", "source/mhm-src.tar", "source/forces-src.tar",
                 "source/drutes-src.tar", "licenses", "README.md", "rebuild-mhm.sh",
                 "rebuild-drutes.sh", "run-mhm.sh", "run-drutes.sh", "mhm/input",
                 "mhm/mhm.nml", "mhm/outputs.nml", "mhm/parameters.nml", "drutes/drutes.conf",
                 "drutes/weather.csv", "drutes/network.csv", "drutes/mesh.msh"):
    include(stage / relative, Path(relative))

for script in ("compare_outlet.py", "plot_catchment.py"):
    include(root / script, Path(script))
for figure in ("watershed_3d.png", "hydrological_grid.png", "weather.png"):
    include(root / figure, Path("figures") / figure)
for file in ("build-drutes/linux-run.time", "build-mhm/wsl-run.time", "comparison/metrics.txt",
             "comparison/hourly_outlet.csv", "comparison/outlet_comparison.png"):
    include(root / file, Path("reference") / Path(file).name)

with tarfile.open(target.with_suffix(".tmp"), "w:gz", compresslevel=6) as archive:
    for name, path in sorted(entries.items()):
        info = archive.gettarinfo(str(path), arcname=(Path("sumava-linux") / name).as_posix())
        info.mode = 0o755 if name.suffix == ".sh" or name.parent == Path("bin") else 0o644
        with path.open("rb") as data:
            archive.addfile(info, data)
target.with_suffix(".tmp").replace(target)
digest = sha256(target.read_bytes()).hexdigest()
target.with_suffix(".tgz.sha256").write_bytes(f"{digest}  {target.name}\n".encode("ascii"))
print(f"{len(entries)} files, {target.stat().st_size:,} bytes, SHA-256 {digest}")
