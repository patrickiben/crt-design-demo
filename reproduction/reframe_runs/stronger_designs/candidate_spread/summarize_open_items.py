#!/usr/bin/env python3
"""Summarize the runs of 7 December 2026 (Claude, Opus 5.5; paths set for the package layout the same day). Reads
only the run outputs named below and writes OPEN_ITEMS_RESULTS.json in DIR plus a printout. Each part runs only if
its outputs exist.

Usage, from stronger_designs/candidate_spread/: python3 -B summarize_open_items.py DIR RUNS_DIR
  (run_all.zsh: DIR = this folder, RUNS_DIR = ../.., the package's reframe_runs)
  RUNS_DIR holds the published files the results are compared with, the original candidate set's calibration
  (stronger_designs/calibration/) and the rerun in crossover_check/with_balance_only/.
"""
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

qc, runs = Path(sys.argv[1]), Path(sys.argv[2])
oi = qc
out = {"sources": {}}


def rows(p):
    p = Path(p)
    out["sources"][str(p.relative_to(qc)) if str(p).startswith(str(qc)) else str(p)] = \
        hashlib.sha256(p.read_bytes()).hexdigest()
    return list(csv.DictReader(open(p)))


def fnum(x):
    return float(x) if x not in ("", "NA") else float("nan")


# ---------------- 1. calibration on the sixteen designs ----------------
ids_A = ["A_20260610", "A_101", "A_202", "A_303", "A_404", "A_505", "A_606", "A_707"]
ids_B = [f"B_cat{i}" for i in range(1, 9)]
folder = {i: (runs / "stronger_designs/calibration" if i == "A_20260610" else oi / "calibration" / i) for i in ids_A + ids_B}
if all((folder[i] / "rates.csv").exists() for i in ids_A + ids_B):
    print("1. Calibration (100,000 trials per cell) on the sixteen searched designs")
    cal = {}
    for i in ids_A + ids_B:
        r = rows(folder[i] / "rates.csv")
        lat = {x["structure"]: fnum(x["ratio"]) for x in rows(folder[i] / "latent_variance.csv")}
        geo = [x for x in rows(folder[i] / "geometry.csv") if x["design"] == "local_search"]
        g5 = [x for x in geo if x["max_distance_km"] == "5"][0]
        cell = {}
        for x in r:
            key = f'{x["structure"]}:{x["scenario"]}'
            cell[key] = {k: fnum(x[k]) for k in ("trials", "reject", "ordinary_rejection", "mcse_rejection", "cover",
                                                "ordinary_coverage", "mcse_coverage", "exact_reject",
                                                "exact_rejection", "mcse_exact", "bias", "rmse")}
            cell[key]["seed"] = int(x["seed"])
        cal[i] = {"cells": cell, "latent_ratio": lat, "pairs_within_5km_mean_prob_same": fnum(g5["mean_prob_same"]),
                  "always_same_within_5km": int(g5["always_same"]),
                  "mean_saturated_exposure": fnum(geo[0]["mean_saturated_exposure"]),
                  "always_same_all_pairs": int([x for x in geo if x["max_distance_km"] == "Inf"][0]["always_same"])}
    # The original set's calibration is the deposited one, so this check cannot fail here;
    # check_calibration_control.zsh checks the deposited calibration itself.
    dep = {f'{x["structure"]}:{x["scenario"]}': x for x in rows(runs / "stronger_designs/calibration/rates.csv")}
    assert all(int(dep[k]["reject"]) == cal["A_20260610"]["cells"][k]["reject"] for k in dep)
    measures = [("sharp null, ordinary test", "sharp_null", "ordinary_rejection", "mcse_rejection"),
                ("sharp null, allocation-based test", "sharp_null", "exact_rejection", "mcse_exact"),
                ("zero target at c = 0.35, ordinary test", "zero_target", "ordinary_rejection", "mcse_rejection"),
                ("coverage, delta = log 0.5, c = 0.35", "alternative", "ordinary_coverage", "mcse_coverage")]
    spread = {}
    for label, scen, col, mc in measures:
        for s in ("independent", "shared10", "shared50"):
            for grp, ids in (("A", ids_A), ("B", ids_B)):
                v = [cal[i]["cells"][f"{s}:{scen}"][col] for i in ids]
                m = [cal[i]["cells"][f"{s}:{scen}"][mc] for i in ids]
                key = f"{scen}:{col}:{s}:{grp}"
                spread[key] = {"min": min(v), "max": max(v), "between_sd": statistics.stdev(v),
                               "mean_mcse": statistics.fmean(m),
                               "argmin": ids[v.index(min(v))], "argmax": ids[v.index(max(v))]}
            a, b = spread[f"{scen}:{col}:{s}:A"], spread[f"{scen}:{col}:{s}:B"]
            print(f"   {label:40s} {s:11s} candidate sets {100*a['min']:6.2f} to {100*a['max']:6.2f} "
                  f"(SD {100*a['between_sd']:.2f}, MCSE {100*a['mean_mcse']:.2f}); rebuilt catalogs "
                  f"{100*b['min']:6.2f} to {100*b['max']:6.2f} (SD {100*b['between_sd']:.2f})")
    for s in ("shared10", "shared50"):
        for grp, ids in (("A", ids_A), ("B", ids_B)):
            v = [cal[i]["latent_ratio"][s] for i in ids]
            spread[f"latent_ratio:{s}:{grp}"] = {"min": min(v), "max": max(v)}
            print(f"   latent variance ratio {s} {grp}: {min(v):.3f} to {max(v):.3f}")
    for grp, ids in (("A", ids_A), ("B", ids_B)):
        v = [cal[i]["pairs_within_5km_mean_prob_same"] for i in ids]
        w = [cal[i]["always_same_all_pairs"] for i in ids]
        e = [cal[i]["mean_saturated_exposure"] for i in ids]
        spread[f"geometry:{grp}"] = {"prob_same_5km": [min(v), max(v)], "always_same": [min(w), max(w)],
                                     "mean_saturated_exposure": [min(e), max(e)]}
        print(f"   {grp}: 16 pairs within 5 km share an arm {100*min(v):.1f}% to {100*max(v):.1f}%; "
              f"pairs always together {min(w)} to {max(w)}; mean saturated exposure {min(e):.3f} to {max(e):.3f}")
    out["calibration"] = {"per_design": cal, "spread": spread}

# ---------------- 2. balance-only selection (CR) through the crossover comparison ----------------
cb = runs / "crossover_check/with_balance_only/with_CR_crossing_brackets.csv"
if cb.exists():
    print("2. Crossover comparison with balance-only selection added (run_with_CR.R, package seeds, 200 x 100)")
    br = [x for x in rows(cb) if x["denom"] == "distinct_children"]
    res = {}
    for site in ("SR", "CR", "CRR"):
        v = [x for x in br if x["design_site"] == site]
        roots = [fnum(x["linear_descriptive_root"]) for x in v if x["raw_changes"] == "1"]
        res[site] = {"n": len(v), "one_change": sum(x["raw_changes"] == "1" for x in v),
                     "simultaneous_negative_to_positive_only": sum(x["simultaneous_negative_to_positive_only"] == "TRUE" for x in v),
                     "min": min(roots), "max": max(roots),
                     "by_structure": {s: [min(fnum(x["linear_descriptive_root"]) for x in v if x["structure"] == s),
                                          max(fnum(x["linear_descriptive_root"]) for x in v if x["structure"] == s)]
                                      for s in ("independent", "shared10", "shared50")}}
        print(f"   {site:3s}: {res[site]['one_change']} of {res[site]['n']} with one sign change; roots "
              f"{res[site]['min']:.6f} to {res[site]['max']:.6f}; by structure " +
              "; ".join(f"{s} {a:.3f}-{b:.3f}" for s, (a, b) in res[site]["by_structure"].items()))
    pub = [x for x in rows(runs / "crossover_check/crossing_ranges.csv") if x["denom"] == "distinct_children"]
    p = [fnum(x["min_linear_root"]) for x in pub] + [fnum(x["max_linear_root"]) for x in pub]
    print(f"   published SR and CRR range (distinct children): {min(p):.6f} to {max(p):.6f}")
    pc = [x for x in rows(runs / "crossover_check/with_balance_only/with_CR_paired_comparisons.csv")
          if x["denom"] == "distinct_children" and x["design_site"] == "CR"]
    at0 = [x for x in pc if abs(fnum(x["strength"])) < 1e-9]
    at35 = [x for x in pc if abs(fnum(x["strength"]) - 0.35) < 1e-9]
    res["CR_at_0"] = {"n": len(at0), "site_lower": sum(fnum(x["mse_diff"]) < 0 for x in at0),
                      "resolved_site_lower": sum(fnum(x["simultaneous_upper"]) < 0 for x in at0)}
    res["CR_at_035"] = {"n": len(at35), "cluster_lower": sum(fnum(x["mse_diff"]) > 0 for x in at35),
                        "resolved_cluster_lower": sum(fnum(x["simultaneous_lower"]) > 0 for x in at35)}
    dp = [x for x in rows(runs / "crossover_check/with_balance_only/with_CR_design_performance.csv")
          if x["denom"] == "distinct_children" and abs(fnum(x["strength"]) - 0.35) < 1e-9]
    res["bias_at_035"] = {d: [min(fnum(x["bias"]) for x in dp if x["design"] == d),
                              max(fnum(x["bias"]) for x in dp if x["design"] == d)] for d in ("SR", "CR", "CRR")}
    print(f"   CR at c = 0: lower MSE than all {res['CR_at_0']['site_lower']} of {res['CR_at_0']['n']} pools "
          f"({res['CR_at_0']['resolved_site_lower']} resolved); at 0.35, clusters lower in "
          f"{res['CR_at_035']['cluster_lower']} of {res['CR_at_035']['n']} ({res['CR_at_035']['resolved_cluster_lower']} resolved)")
    print("   bias at 0.35 by site design:", {d: [round(a, 4), round(b, 4)] for d, (a, b) in res["bias_at_035"].items()})
    out["crossover_with_CR"] = res

# ---------------- 3. Part B with fresh outcome draws ----------------
pf = oi / "rebuilt_catalogs/partB_fresh_all_nine.csv"
if pf.exists():
    print("3. Part B (both sides redrawn) at c = 0.35, 400 batches, fresh seeds")
    a9 = rows(pf)
    per = rows(oi / "rebuilt_catalogs/partB_fresh_per_catalogue.csv")
    res = {}
    for s in ("independent", "shared10", "shared50"):
        v = [x for x in a9 if x["structure"] == s]
        fails = [x["catalogue"] for x in v if x["lower_than_all9"] != "TRUE"]
        worst = {x["catalogue"]: (x["max_diff_pool"], fnum(x["max_diff"])) for x in v if x["lower_than_all9"] != "TRUE"}
        res[s] = {"below_all_nine": len(v) - len(fails), "of": len(v), "failing": fails,
                  "failing_detail": worst}
        print(f"   {s:11s}: below all nine in {len(v)-len(fails)} of {len(v)}; failing catalogs {fails} "
              f"{worst}")
    for s in ("independent", "shared10", "shared50"):
        for c in res[s]["failing"]:
            lost = [(x["other"], round(fnum(x["local_minus_other"]), 6), round(fnum(x["paired_mcse"]), 6))
                    for x in per if x["structure"] == s and x["catalogue"] == c and x["measure"] == "rmse"
                    and fnum(x["local_minus_other"]) >= 0]
            print(f"      {s} catalog {c}: pools with lower RMSE (difference, paired MCSE): {lost}")
            res[s].setdefault("lost_to", {})[c] = lost
    out["partB_fresh"] = res

# ---------------- 4. Part B crossings ----------------
pc = oi / "rebuilt_catalogs/crossings_by_catalog.csv"
if pc.exists():
    print("4. Part B crossings on the 29-strength grid (eight rebuilt catalogs, 100 batches)")
    cr = rows(pc)
    one = [fnum(x["interpolated"]) for x in cr if x["status"] == "one switch"]
    status = defaultdict(int)
    for x in cr:
        status[x["status"]] += 1
    per_cat = {}
    for c in sorted({x["catalog"] for x in cr}, key=int):
        v = [fnum(x["interpolated"]) for x in cr if x["catalog"] == c and not math.isnan(fnum(x["interpolated"]))]
        per_cat[c] = [min(v), max(v)]
    by_s = {s: [min(fnum(x["interpolated"]) for x in cr if x["structure"] == s and x["status"] == "one switch"),
                max(fnum(x["interpolated"]) for x in cr if x["structure"] == s and x["status"] == "one switch")]
            for s in ("independent", "shared10", "shared50")}
    unresolved_upper = sum(1 for x in cr if x["resolved_upper"] in ("", "NA"))
    res = {"series": len(cr), "status": dict(status), "range_one_switch": [min(one), max(one)], "by_structure": by_s,
           "per_catalog": per_cat, "unresolved_upper": unresolved_upper,
           "unresolved_upper_pools": sorted({x["cluster"] for x in cr if x["resolved_upper"] in ("", "NA")})}
    print(f"   {len(cr)} series; status {dict(status)}; one-switch crossings {min(one):.6f} to {max(one):.6f}")
    print("   by structure:", {s: [round(a, 4), round(b, 4)] for s, (a, b) in by_s.items()})
    print("   per catalog:", {c: [round(a, 4), round(b, 4)] for c, (a, b) in per_cat.items()})
    print(f"   comparisons not resolved as worse for the site design at any grid strength up to 1: {unresolved_upper} "
          f"({res['unresolved_upper_pools']})")
    out["partB_crossings"] = res

(oi / "OPEN_ITEMS_RESULTS.json").write_text(json.dumps(out, indent=1))
print("written: OPEN_ITEMS_RESULTS.json")
