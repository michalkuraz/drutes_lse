"""Export independent, mergeable Linux archives for the 125 m comparison."""
import base64
import tempfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import tarfile
from zipfile import ZipFile, ZIP_DEFLATED

root = Path(__file__).resolve().parent
server = root.parent/"sumava_comparison/server"
common = {
    "drutes": ["bin/drutes_lse","run-drutes.sh","rebuild-drutes.sh","source/drutes-src.tar"],
    "mhm": ["bin/mhm","run-mhm.sh","rebuild-mhm.sh","source/mhm-src.tar","source/forces-src.tar","licenses"],
}
case = {
    "drutes":["drutes/mesh.msh","drutes/drutes.conf","drutes/network.csv","drutes/weather.csv"],
    "mhm":["mhm/input","mhm/mhm.nml","mhm/outputs.nml","mhm/parameters.nml","observations.py",
           "analyze.py","stations.csv","observation_times.txt","observation_grid.png","README.md"],
}
for model in common:
    target = root/f"sumava-125m-{model}-linux.tgz"
    manifest = []
    with tarfile.open(target.with_suffix(".tmp"),"w:gz",compresslevel=5) as tar:
        for folder,names in ((server,common[model]),(root,case[model])):
            for name in names:
                path = folder/name
                if not path.exists():
                    raise FileNotFoundError(path)
                for item in sorted(path.rglob("*")) if path.is_dir() else [path]:
                    if not item.is_file():
                        continue
                    relative = item.relative_to(folder).as_posix()
                    data = item.read_bytes()
                    info = tar.gettarinfo(str(item),arcname=relative)
                    info.mode = 0o755 if relative.startswith("bin/") or relative.endswith(".sh") else 0o644
                    tar.addfile(info,BytesIO(data))
                    manifest.append(f"{sha256(data).hexdigest()}  {relative}\n")
        data = "".join(manifest).encode()
        info = tarfile.TarInfo(f"{model}.sha256")
        info.size = len(data)
        tar.addfile(info,BytesIO(data))
    target.with_suffix(".tmp").replace(target)
    print(target.name, target.stat().st_size, "bytes")

# Keep the server entry point readable: the model commands and analysis
# precede a printable, compressed payload containing the original cases.
script = root/"sumava-125m-linux.sh"
launcher = (root/"run-comparison.sh").read_text(encoding="utf-8")
start = launcher.index("unpack_models() {")
end = launcher.index("# Dispatch", start)
observations = (root/"observations.py").read_text(encoding="utf-8").split('if __name__==', 1)[0]
analysis = (root/"analyze.py").read_text(encoding="utf-8")
dependency = "from observations import Grid,grid_plot"
if analysis.count(dependency) != 1:
    raise ValueError("Check the analysis imports before building the standalone script")
analysis = analysis.replace(dependency, observations)
functions = """unpack_models() {
    tail -n +PAYLOAD_LINE "$0" | base64 --decode | tar -xz -C "$1"
}

analyze() {
    "$python" - "$1" <<'SUMAVA_ANALYSIS_PY'
""" + analysis + "SUMAVA_ANALYSIS_PY\n}\n\n"
header = launcher[:start] + functions + launcher[end:]
header = header.replace("PAYLOAD_LINE", str(header.count("\n")+1))
with tempfile.TemporaryFile() as payload:
    with tarfile.open(fileobj=payload, mode="w:gz", compresslevel=5) as merged:
        for model in common:
            with tarfile.open(root/f"sumava-125m-{model}-linux.tgz") as source:
                for member in source:
                    merged.addfile(member,source.extractfile(member))
    payload.seek(0)
    with script.with_suffix(".tmp").open("wb") as out:
        out.write(header.encode("utf-8"))
        base64.encode(payload,out)
script.with_suffix(".tmp").replace(script)
bundle = root/"sumava-125m-linux-comparison.zip"
with ZipFile(bundle.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as archive:
    archive.write(script,script.name)
with ZipFile(bundle.with_suffix(".tmp")) as archive:
    if archive.namelist() != [script.name] or archive.read(script.name) != script.read_bytes():
        raise ValueError("Standalone script ZIP verification failed")
bundle.with_suffix(".tmp").replace(bundle)
print(bundle.name, bundle.stat().st_size, "bytes")
