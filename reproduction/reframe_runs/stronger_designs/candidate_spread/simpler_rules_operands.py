#!/usr/bin/env python3
"""Extract the first simulation's results for the two simpler site selections into an operands file (Claude, Opus 5.5).

The lines below wrote simpler_rules_operands.json on 5 December 2026. They were typed as a shell command and saved
here as a script on 7 December 2026. The 16 lines of code are unchanged; the command's opening comment became the
first line of this docstring, and the first line of the file was added.

Usage, from stronger_designs/candidate_spread/: python3 -B simpler_rules_operands.py STRONGER_DESIGNS_DIR OUT_DIR
  (run_all.zsh: STRONGER_DESIGNS_DIR = .., OUT_DIR = this folder)
Reads   STRONGER_DESIGNS_DIR/direct_results.csv and candidate_search.csv (written by stronger.R)
Writes  OUT_DIR/simpler_rules_operands.json
"""
import csv, hashlib, json, sys
from pathlib import Path
src, out = Path(sys.argv[1]), Path(sys.argv[2])
dr = list(csv.DictReader(open(src / "direct_results.csv")))
cs = [r for r in csv.DictReader(open(src / "candidate_search.csv")) if r["seed"] == "20260610"]
fields = ["independent", "shared10", "shared50"]
rmse = {d: [float(next(r["rmse"] for r in dr if r["design"] == d and r["structure"] == f)) for f in fields]
        for d in ("saturated", "exposure_only", "local_search", "CRR")}
mcse = {d: [float(next(r["mcse_rmse"] for r in dr if r["design"] == d and r["structure"] == f)) for f in fields]
        for d in ("saturated", "exposure_only", "local_search", "CRR")}
cand = {r["design"]: {k: float(r[k]) for k in ("mean_balance", "mean_exposure", "fair_noise_free_bias")} for r in cs}
ops = {"rmse": rmse, "mcse_rmse": mcse, "candidates_seed_20260610": cand,
       "sources": {f: hashlib.sha256((src / f).read_bytes()).hexdigest() for f in ("direct_results.csv", "candidate_search.csv")}}
(out / "simpler_rules_operands.json").write_text(json.dumps(ops, indent=1))
for d, v in rmse.items(): print(f"{d:14} RMSE {min(v):.6f} to {max(v):.6f}   MCSE up to {max(mcse[d]):.6f}")
for d, v in cand.items(): print(f"{d:14} balance {v['mean_balance']:.6f} exposure {v['mean_exposure']:.6f} nf-bias {v['fair_noise_free_bias']:.6f}")
