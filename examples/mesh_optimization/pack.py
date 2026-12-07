"""Export the Linux experiment, including the independent benchmark profiles."""
import argparse
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


def pack(target):
    here = Path(__file__).resolve().parent
    root = here.parents[1]
    base = here.parent/"sumava_pear_fine"
    files = [root/"makefile", *sorted((root/"src").glob("*.f90")),
             *[here/name for name in ("optimize.py","geometry.py","mesh_experiment.f90")],
             base/"stations.csv", base/"server-results-20261204/verified/analysis/station_hourly.csv",
             *[base/"drutes"/name for name in ("mesh.msh","network.csv","weather.csv")],
             *sorted((base/"drutes/drutes.conf").glob("*.conf"))]
    with ZipFile(target,"x",compression=ZIP_DEFLATED,compresslevel=6) as archive:
        archive.write(here/"initialize.sh","initialize.sh")
        archive.write(here/"README.md","README.md")
        for path in files:
            archive.write(path,path.relative_to(root))
    with ZipFile(target) as archive:
        corrupt = archive.testzip()
        if corrupt:
            raise ValueError(f"ZIP verification failed at {corrupt}")
    print(target.resolve())


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target",type=Path)
    pack(parser.parse_args().target)
