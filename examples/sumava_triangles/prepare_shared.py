"""Build a triangular land mesh coupled to one channel reach per baseline cell."""
import csv
import shutil
import sys
from pathlib import Path

import numpy as np

from prepare import triangulate, write_forcing


def prepare_shared(baseline, case):
    source = baseline / "drutes"
    header, _, triangles, tags = triangulate(source / "mesh.msh")
    links = np.loadtxt(source / "network.csv", delimiter=",", skiprows=1)
    n = len(links)
    np.testing.assert_array_equal(links[:, 0], np.arange(1, n+1))
    assert len(triangles) == 2*n
    case.mkdir(parents=True, exist_ok=False)
    shutil.copytree(source / "drutes.conf", case / "drutes.conf")
    with (case / "mesh.msh").open("w") as out:
        out.write("\n".join(header) + f"\n$Elements\n{2*n}\n")
        for el, (nodes, tag) in enumerate(zip(triangles, tags), 1):
            print(el, 2, 2, *tag, *(nodes+1), file=out)
        print("$EndElements", file=out)
    write_forcing(source / "weather.csv", case / "weather.csv", n)
    with (case / "network.csv").open("w") as out:
        print("element,downstream,length_m,celerity_m_s", file=out)
        for parent, target, length, speed in links:
            reach = 2*int(parent)-1
            downstream = 2*int(target)-1 if target>0 else int(target)
            print(f"{reach},{downstream},{length:.12f},{speed:.12g}", file=out)
            print(f"{reach+1},{reach},0,0", file=out)
    (case / "drutes.conf/routing.conf").write_text("mrm_shared\ny\nnetwork.csv\n")
    with (baseline / "stations.csv").open() as inp, (case / "stations.csv").open("w", newline="") as out:
        rows = list(csv.DictReader(inp))
        w = csv.DictWriter(out, fieldnames=[*rows[0], "reach_element"])
        w.writeheader()
        for row in rows:
            row["reach_element"] = 2*int(row["element"])-1
            w.writerow(row)
    (case / "drutes.conf/output.conf").write_text("profiles_daily\n" + "".join(f"{r['reach_element']}\n" for r in rows))


if __name__ == "__main__":
    prepare_shared(Path(sys.argv[1]), Path(sys.argv[2]))
