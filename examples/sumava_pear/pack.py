"""Pair the verified Linux binaries with this case's inputs and previews."""
from hashlib import sha256
from pathlib import Path
import tarfile

root = Path(__file__).resolve().parent
base = root.parent/"sumava_comparison"
server = base/"server"
target = root/"sumava-pear-linux.tgz"
entries = {}
for folder, names in [(server,["bin","source","licenses","run-drutes.sh","run-mhm.sh",
                                "rebuild-drutes.sh","rebuild-mhm.sh"]),
                      (base,["compare_outlet.py"]),
                      (root,["mhm/input","mhm/mhm.nml","mhm/outputs.nml","mhm/parameters.nml","drutes/drutes.conf",
                             "drutes/network.csv","drutes/weather.csv","drutes/mesh.msh","README.md",
                             "watershed_3d.png","hydrological_grid.png","weather.png","terrain.py","plot.py"])]:
    for name in names:
        path = folder/name
        files = sorted(path.rglob("*")) if path.is_dir() else [path]
        for item in files:
            if item.is_file():
                entries[item.relative_to(folder)] = item
assert {"bin/mhm","bin/drutes_lse","mhm/input/morph/effective.nc"} <= {p.as_posix() for p in entries}
with tarfile.open(target.with_suffix(".tmp"),"w:gz",compresslevel=6) as tar:
    for name,path in sorted(entries.items()):
        info = tar.gettarinfo(str(path),arcname=(Path("sumava-pear-linux")/name).as_posix())
        info.mode = 0o755 if name.suffix == ".sh" or name.parent == Path("bin") else 0o644
        with path.open("rb") as f:
            tar.addfile(info,f)
with tarfile.open(target.with_suffix(".tmp")) as tar:
    for name,path in entries.items():
        member = (Path("sumava-pear-linux")/name).as_posix()
        assert sha256(tar.extractfile(member).read()).digest() == sha256(path.read_bytes()).digest()
target.with_suffix(".tmp").replace(target)
digest = sha256(target.read_bytes()).hexdigest()
target.with_suffix(".tgz.sha256").write_bytes(f"{digest}  {target.name}\n".encode("ascii"))
