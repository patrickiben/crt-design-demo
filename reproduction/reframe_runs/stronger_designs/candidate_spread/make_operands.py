#!/usr/bin/env python3
"""Operands for the new derived-claim registrations (Claude, Opus 5.5, 5 December 2026).

Paths set for stronger_designs/candidate_spread/ on 7 December 2026; the computation is unchanged.
Usage, from this folder: python3 -B make_operands.py DIR PUBLISHED_CROSSINGS_CSV
  (run_all.zsh: DIR = this folder, PUBLISHED_CROSSINGS_CSV = ../grid/crossings.csv)
Reads   DIR/candidate_sets/crossings_by_catalog.csv     (216 crossings, eight candidate sets)
        DIR/spread_table.csv                             (per-set table, both runs)
        PUBLISHED_CROSSINGS_CSV                          (reframe_runs/stronger_designs/grid/crossings.csv)
Writes  DIR/crossings_operands.json
"""
import csv
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

qc, pub = Path(sys.argv[1]), Path(sys.argv[2])
cr_path = qc / "candidate_sets/crossings_by_catalog.csv"
tab_path = qc / "spread_table.csv"
cr = list(csv.DictReader(open(cr_path)))
tab = list(csv.DictReader(open(tab_path)))
pb = {(r["structure"], r["cluster"]): r for r in csv.DictReader(open(pub))}
assert len(cr) == 216 and all(r["status"] == "one switch" for r in cr) and len(tab) == 24 and len(pb) == 27

per = defaultdict(list)
for r in cr:
    per[r["cand_seed"]].append(float(r["interpolated"]))
orig = [r for r in cr if r["cand_seed"] == "20260610"]
changes = [abs(float(r["interpolated"]) - float(pb[(r["structure"], r["cluster"])]["interpolated"])) for r in orig]
inside = [float(pb[(r["structure"], r["cluster"])]["resolved_lower"]) <= float(r["interpolated"])
          <= float(pb[(r["structure"], r["cluster"])]["resolved_upper"]) for r in orig]
fields = ["independent", "shared10", "shared50"]
ops = {
    "all": [float(r["interpolated"]) for r in cr],
    "per_set_max": [max(v) for v in per.values()],
    "per_set_min": [min(v) for v in per.values()],
    "original_set_abs_change": changes,
    "original_set_inside_published_bracket": sum(inside),
    "unresolved_upper": sum(1 for r in cr if r["resolved_upper"] in ("", "NA")),
    "unresolved_upper_pools": sorted({r["cluster"] for r in cr if r["resolved_upper"] in ("", "NA")}),
    "grid_run_site_minus_best": {f: [float(r["grid_run_site_minus_best"]) for r in tab if r["structure"] == f] for f in fields},
    "sources": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (cr_path, tab_path, pub)},
}
out = qc / "crossings_operands.json"
out.write_text(json.dumps(ops, indent=1))
print(f"crossings {min(ops['all']):.6f} to {max(ops['all']):.6f}; per-set max {min(ops['per_set_max']):.6f} to "
      f"{max(ops['per_set_max']):.6f}; original set max change {max(changes):.6f}, inside brackets {sum(inside)} of 27; "
      f"unresolved upper {ops['unresolved_upper']} ({ops['unresolved_upper_pools']}); grid-run sets below all nine: "
      + ", ".join(f"{f} {sum(v < 0 for v in ops['grid_run_site_minus_best'][f])}" for f in fields))
