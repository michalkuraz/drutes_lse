"""Compare hourly DRUtES_lse node discharge with an aligned reference CSV."""

import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path


def read_discharge(path, value_column):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"step", "element", value_column}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path} requires step, element and {value_column} columns")
        for row in reader:
            step, element = int(row["step"]), int(row["element"])
            value = float(row[value_column])
            if step < 1 or element < 1 or not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid discharge record in {path} on line {reader.line_num}")
            yield (step, element), value


def compare(model_file, reference_file):
    reference = {}
    for key, observed in read_discharge(reference_file, "discharge_m3s"):
        if key in reference:
            raise ValueError(f"Duplicate reference record for step and element {key}")
        reference[key] = observed
    if not reference:
        raise ValueError("The reference contains no discharge records")

    differences = defaultdict(list)
    matched = set()
    for key, model in read_discharge(model_file, "NodeDischarge_m3s"):
        if key not in reference:
            continue
        if key in matched:
            raise ValueError(f"Duplicate model record for step and element {key}")
        matched.add(key)
        differences[key[1]].append(model - reference[key])
    if len(matched) != len(reference):
        first_missing = min(reference.keys() - matched)
        raise ValueError(f"Missing model record for step and element {first_missing}")
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="DRUtES_lse routing_results.csv")
    parser.add_argument("reference", type=Path, help="Reference CSV with step,element,discharge_m3s")
    parser.add_argument("--tolerance", type=float, help="Maximum allowed absolute error in m3/s")
    args = parser.parse_args()
    if args.tolerance is not None and (not math.isfinite(args.tolerance) or args.tolerance < 0):
        parser.error("tolerance must be finite and nonnegative")
    try:
        differences = compare(args.model, args.reference)
    except (OSError, TypeError, ValueError) as exc:
        parser.error(str(exc))

    failed = False
    print("element,hours,max_abs_error_m3s,rmse_m3s,volume_bias_m3")
    for element, errors in sorted(differences.items()):
        maximum = max(map(abs, errors))
        rmse = math.sqrt(math.fsum(error**2 for error in errors) / len(errors))
        bias = math.fsum(errors) * 3600
        print(f"{element},{len(errors)},{maximum:.10g},{rmse:.10g},{bias:.10g}")
        failed |= args.tolerance is not None and maximum > args.tolerance
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
