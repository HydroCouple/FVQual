# SPDX-License-Identifier: MIT
"""Recompute the manual's summary from the registered phase5c comparison tables."""
import argparse
import csv
import hashlib
import json
import math
import statistics
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("phase5c", type=Path)
args = parser.parse_args()
root = args.phase5c
variants = {
    "Original solver": "original_seasonal/baseline",
    "Corrected solver": "qualified_seasonal/baseline",
    "Stable scalar mixing off": "qualified_seasonal/scalar_mixing_off",
    "Stable viscosity off": "qualified_seasonal/viscosity_off",
    "Wind stress off": "qualified_seasonal/no_wind_stress",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


registrations = {}
for name in ("original_seasonal", "qualified_seasonal"):
    path = root / name / "registration.json"
    registration = json.loads(path.read_text())
    registrations[name] = {
        "registration_sha256": digest(path),
        "observations_sha256": registration["observations"]["sha256"],
        "input_sha256": {k: v["sha256"] for k, v in registration["inputs"].items()},
    }
a, b = registrations.values()
assert a["observations_sha256"] == b["observations_sha256"] and a["input_sha256"] == b["input_sha256"]

tables = {}
sources = {}
for name, directory in variants.items():
    relative = f"{directory}/comparison.csv"
    path = root / relative
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    table = {(float(r["jday"]), float(r["depth_m"])): r for r in rows}
    assert len(table) == len(rows), f"Repeated time/depth pair in {path}"
    tables[name] = table
    sources[name] = {"file": relative, "sha256": digest(path)}

common = sorted(set.intersection(*(set(t) for t in tables.values())))
for key in common:
    assert len({(float(t[key]["observed_c"]), t[key]["split"]) for t in tables.values()}) == 1

summary = {}
archived = json.loads((root / "review/diagnosis.json").read_text())
for name, table in tables.items():
    summary[name] = {}
    for split in ("all", "development", "reserved_review"):
        errors = [float(table[k]["modeled_c"]) - float(table[k]["observed_c"])
                  for k in common if split == "all" or table[k]["split"] == split]
        stats = {"n": len(errors), "bias_c": statistics.mean(errors),
                 "rmse_c": math.sqrt(statistics.mean(e * e for e in errors))}
        for metric, value in stats.items():
            assert math.isclose(value, archived["errors"][name][split][metric], abs_tol=1e-10)
        summary[name][split] = stats

print(json.dumps({"study": "DeGray 1980, phase5c dam temperature comparison",
                  "registrations": registrations, "comparison_tables": sources,
                  "errors": summary}, indent=2))
