#!/usr/bin/env python3
"""Evidence for the Additional file 1 sentence "Sets whose searched design had less bias tended to cross later."
(Claude, Opus 5.5, 5 December 2026). The sentence has no digit, so the derived-claim checker does not test it.

Paths set for stronger_designs/candidate_spread/ on 7 December 2026; the computation is unchanged.
Usage, from this folder: python3 -B trend_check.py DIR   (run_all.zsh: DIR = this folder)
Reads   DIR/spread_table.csv                             (noise-free bias of the searched design, per candidate set)
        DIR/candidate_sets/crossings_by_catalog.csv      (27 interpolated crossings per candidate set)
Writes  DIR/trend_check.json                             (Spearman correlations between bias and the per-set
                                                          lowest, median, mean and highest crossing; eight sets)
"""
import csv
import hashlib
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

qc = Path(sys.argv[1])
tab_path = qc / "spread_table.csv"
cr_path = qc / "candidate_sets/crossings_by_catalog.csv"
bias = {r["cand_seed"]: float(r["noise_free_bias"]) for r in csv.DictReader(open(tab_path))}
cross = defaultdict(list)
for r in csv.DictReader(open(cr_path)):
    cross[r["cand_seed"]].append(float(r["interpolated"]))
assert len(bias) == 8 and set(cross) == set(bias) and all(len(v) == 27 for v in cross.values())


def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    out = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return out


def spearman(x, y):
    rx, ry = ranks(x), ranks(y)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    return num / (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5


seeds = sorted(bias)
x = [bias[s] for s in seeds]
summaries = {"lowest": min, "median": statistics.median, "mean": statistics.fmean, "highest": max}
out = {
    "per_set": {s: {"noise_free_bias": bias[s], **{k: f(cross[s]) for k, f in summaries.items()}} for s in seeds},
    "spearman_bias_vs_crossing": {k: spearman(x, [f(cross[s]) for s in seeds]) for k, f in summaries.items()},
    "sources": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (tab_path, cr_path)},
}
(qc / "trend_check.json").write_text(json.dumps(out, indent=1))
print("Spearman correlation of noise-free bias with the per-set crossing (eight sets): "
      + ", ".join(f"{k} {v:+.3f}" for k, v in out["spearman_bias_vs_crossing"].items()))
