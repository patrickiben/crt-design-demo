#!/usr/bin/env python3
"""Operands for the 7 December text: every value in full digits, read from the raw run outputs (Claude, Opus 5.5).

Paths set for stronger_designs/candidate_spread/ on 7 December 2026; the computation is unchanged.
Usage, from this folder: python3 -B make_open_item_operands.py DIR REFRAME_RUNS_DIR
  (run_all.zsh: DIR = this folder, REFRAME_RUNS_DIR = ../..)
Reads   DIR/calibration/<design>/{rates,latent_variance,geometry}.csv   (15 searched designs; for the original
        set, "control", REFRAME_RUNS_DIR/stronger_designs/calibration/, the deposited files)
        REFRAME_RUNS_DIR/crossover_check/with_balance_only/with_CR_{crossing_brackets,paired_comparisons}.csv
                                                                           (rerun with balance alone)
        REFRAME_RUNS_DIR/seed_stability/summary/crossings.csv              (design-seed runs, deposited)
        DIR/rebuilt_catalogs/partB_fresh_per_catalogue.csv                 (rebuilt catalogs, 400 batches at 0.35)
        DIR/rebuilt_catalogs/{crossings_by_catalog.csv,crossing_batches.csv.gz}  (rebuilt catalogs, grid)
        DIR/rebuilt_catalogs/moderate_by_catalog.csv                       (rebuilt catalogs, grid, at 0.35; round 2)
        REFRAME_RUNS_DIR/stronger_designs/grid/performance.csv             (original set, grid, bias at 0.35; round 2)
Writes  DIR/open_items_operands.json
Percentages are stored as percentages (count / trials x 100), so a stated 9.3% is compared with 9.272, not 0.09272.
"""
import csv
import gzip
import hashlib
import json
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

qc, runs = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
used = []
def rows(p):
    p = Path(p)
    used.append(p)
    return list(csv.DictReader(open(p, encoding="utf-8")))

FIELDS = ["independent", "shared10", "shared50"]
A = ["control", "A_101", "A_202", "A_303", "A_404", "A_505", "A_606", "A_707"]   # eight candidate sets, original first
B = [f"B_cat{i}" for i in range(1, 9)]                                            # eight rebuilt catalogs
def cdir(d):
    return runs / "stronger_designs/calibration" if d == "control" else qc / "calibration" / d
ops = {}

# ---- 1. calibration on the 16 searched designs ---------------------------------------------------------------------
cal = {}
for d in A + B:
    r = {(x["structure"], x["scenario"]): x for x in rows(cdir(d) / "rates.csv")}
    assert len(r) == 9 and all(int(x["trials"]) == 100000 for x in r.values()), d
    lv = {x["structure"]: float(x["ratio"]) for x in rows(cdir(d) / "latent_variance.csv")}
    g = [x for x in rows(cdir(d) / "geometry.csv") if x["design"] == "local_search"]
    g5 = [x for x in g if x["max_distance_km"] == "5"]
    gall = [x for x in g if x["max_distance_km"] == "Inf"]
    assert len(g5) == 1 and g5[0]["pairs"] == "16" and len(gall) == 1 and gall[0]["pairs"] == "1596", d
    cal[d] = dict(
        sharp_ordinary={f: 100 * int(r[(f, "sharp_null")]["reject"]) / 100000 for f in FIELDS},
        sharp_ordinary_mcse={f: 100 * float(r[(f, "sharp_null")]["mcse_rejection"]) for f in FIELDS},
        sharp_exact={f: 100 * int(r[(f, "sharp_null")]["exact_reject"]) / 100000 for f in FIELDS},
        zero_target={f: 100 * int(r[(f, "zero_target")]["reject"]) / 100000 for f in FIELDS},
        coverage={f: 100 * int(r[(f, "alternative")]["cover"]) / 100000 for f in FIELDS},
        latent_ratio={f: lv[f] for f in ("shared10", "shared50")},
        share_arm_5km=100 * float(g5[0]["mean_prob_same"]),
        always_same_all_pairs=int(gall[0]["always_same"]),
    )
dep = {(x["structure"], x["scenario"]): x for x in rows(runs / "stronger_designs/calibration/rates.csv")}
# The original set's calibration is the deposited one, so this check cannot fail here;
# check_calibration_control.zsh checks the deposited calibration itself.
for f in FIELDS:
    assert int(dep[(f, "sharp_null")]["reject"]) == round(cal["control"]["sharp_ordinary"][f] * 1000)

def by(group, key, f=None):
    return [cal[d][key][f] if f else cal[d][key] for d in group]
calib = {}
for key in ("sharp_ordinary", "sharp_ordinary_mcse", "sharp_exact", "zero_target", "coverage"):
    for f in FIELDS:
        calib[f"{key}.{f}.A"] = by(A, key, f)
        calib[f"{key}.{f}.B"] = by(B, key, f)
        calib[f"{key}.{f}.AB"] = by(A + B, key, f)
for f in ("shared10", "shared50"):
    calib[f"latent_ratio.{f}.A"] = by(A, "latent_ratio", f)
    calib[f"latent_ratio.{f}.B"] = by(B, "latent_ratio", f)
    calib[f"latent_ratio.{f}.AB"] = by(A + B, "latent_ratio", f)
calib["share_arm_5km.A"] = by(A, "share_arm_5km")
calib["share_arm_5km.B"] = by(B, "share_arm_5km")
calib["share_arm_5km.AB"] = by(A + B, "share_arm_5km")
calib["always_same_all_pairs.A"] = by(A, "always_same_all_pairs")
calib["always_same_all_pairs.B"] = by(B, "always_same_all_pairs")
calib["sharp_exact.all.AB"] = sum((by(A + B, "sharp_exact", f) for f in FIELDS), [])
for f in FIELDS:
    calib[f"between_set_sd.sharp_ordinary.{f}.A"] = st.stdev(by(A, "sharp_ordinary", f))
    calib[f"between_set_sd.sharp_ordinary.{f}.B"] = st.stdev(by(B, "sharp_ordinary", f))
ops["calibration"] = {k.replace(".", "_"): v for k, v in calib.items()}

# ---- 2. the direct comparison rerun with balance-only selection (CR) added -------------------------------------
br = [x for x in rows(runs / "crossover_check/with_balance_only/with_CR_crossing_brackets.csv") if x["denom"] == "distinct_children"]
assert len(br) == 81
cr = {}
for site in ("SR", "CR", "CRR"):
    s = [x for x in br if x["design_site"] == site]
    assert len(s) == 27 and all(x["raw_changes"] == "1" for x in s), site
    assert all(x["simultaneous_negative_to_positive_only"] == "TRUE" for x in s), site
    cr[f"roots_{site}"] = [float(x["linear_descriptive_root"]) for x in s]
    for f in FIELDS:
        cr[f"roots_{site}_{f}"] = [float(x["linear_descriptive_root"]) for x in s if x["structure"] == f]
cr["roots_SR_and_CRR"] = cr["roots_SR"] + cr["roots_CRR"]
pc = [x for x in rows(runs / "crossover_check/with_balance_only/with_CR_paired_comparisons.csv")
      if x["denom"] == "distinct_children" and x["design_site"] == "CR"]
at0 = [x for x in pc if float(x["strength"]) == 0]
at35 = [x for x in pc if abs(float(x["strength"]) - 0.35) < 1e-9]
assert len(at0) == 27 and len(at35) == 27
cr["CR_resolved_site_lower_at_0"] = sum(float(x["simultaneous_upper"]) < 0 for x in at0)
cr["CR_resolved_cluster_lower_at_035"] = sum(float(x["simultaneous_lower"]) > 0 for x in at35)
cr["CR_one_sign_change"] = sum(x["raw_changes"] == "1" for x in br if x["design_site"] == "CR")
ops["crossover_with_balance_only"] = cr

# ---- 3. balance-only selection in the deposited design-seed runs ----------------------------------------------------
ss = rows(runs / "seed_stability/summary/crossings.csv")
denoms = sorted({x["denom"] for x in ss})
assert denoms == ["deposited", "one_per_paired_assay"], denoms
ssr = [x for x in ss if x["denom"] == "one_per_paired_assay" and x["draw"] != "0"]
seed = {}
for site in ("SR", "CR", "CRR"):
    s = [x for x in ssr if x["site"] == site]
    assert len(s) == 216, (site, len(s))
    seed[f"roots_{site}"] = [float(x["root"]) for x in s]
    seed[f"endpoint0_z_min_{site}"] = min(float(x["endpoint0_z"]) for x in s)
    seed[f"endpoint35_z_min_{site}"] = min(float(x["endpoint35_z"]) for x in s)
seed["roots_SR_and_CRR"] = seed["roots_SR"] + seed["roots_CRR"]
ops["design_seed_runs"] = seed

# ---- 4. rebuilt catalogs at c = 0.35, 400 batches ------------------------------------------------------------------
pf = [x for x in rows(qc / "rebuilt_catalogs/partB_fresh_per_catalogue.csv") if x["measure"] == "rmse"]
assert len(pf) == 8 * 3 * 9
fresh = {}
for f in FIELDS:
    diffs, worst = [], []
    for c in range(1, 9):
        s = [x for x in pf if x["structure"] == f and int(x["catalogue"]) == c]
        assert len(s) == 9
        m = max(s, key=lambda x: float(x["local_minus_other"]))
        diffs.append(float(m["local_minus_other"]))
        worst.append(m)
    fresh[f"site_minus_best_{f}"] = diffs
    lost = [x for x in pf if x["structure"] == f and float(x["local_minus_other"]) > 0]
    fresh[f"lost_diffs_{f}"] = [float(x["local_minus_other"]) for x in lost]
    fresh[f"lost_mcse_{f}"] = [float(x["paired_mcse"]) for x in lost]
    fresh[f"lost_catalogs_{f}"] = sorted({int(x["catalogue"]) for x in lost})
    for c in fresh[f"lost_catalogs_{f}"]:
        fresh[f"lost_diffs_{f}_cat{c}"] = [float(x["local_minus_other"]) for x in lost if int(x["catalogue"]) == c]
        fresh[f"lost_mcse_{f}_cat{c}"] = [float(x["paired_mcse"]) for x in lost if int(x["catalogue"]) == c]
bias = [x for x in rows(qc / "rebuilt_catalogs/partB_fresh_per_catalogue.csv") if x["measure"] == "bias"]
fresh["site_bias_035"] = sorted({round(float(x["local"]), 15) for x in bias})
ops["rebuilt_catalogs_fresh"] = fresh

# ---- 5. rebuilt catalogs on the 29-strength grid --------------------------------------------------------------------
cb = rows(qc / "rebuilt_catalogs/crossings_by_catalog.csv")
assert len(cb) == 216
one = [x for x in cb if x["status"] == "one switch"]
other = [x for x in cb if x["status"] != "one switch"]
grid = {"one_switch": len(one), "other": len(other), "roots_one_switch": [float(x["interpolated"]) for x in one],
        "other_catalogs": sorted({int(x["catalog"]) for x in other}),
        "other_pools": sorted({x["cluster"] for x in other})}
mse = defaultdict(dict); bia = defaultdict(dict)
p = qc / "rebuilt_catalogs/crossing_batches.csv.gz"
used.append(p)
with gzip.open(p, "rt") as fh:
    for x in csv.DictReader(fh):
        k = (x["catalog"], x["structure"], x["batch"], x["strength"])
        mse[k][x["design"]] = float(x["mse"]); bia[k][x["design"]] = float(x["bias"])
strengths = sorted({k[3] for k in mse}, key=float)
assert len(strengths) == 29 and float(strengths[-1]) == 1.0
neg_counts, at_zero, not_lower, inverted = [], [], [], []
for x in other:
    means, mcses = [], []
    for s in strengths:
        d = [v["local_search"] - v[x["cluster"]] for k, v in mse.items()
             if k[0] == x["catalog"] and k[1] == x["structure"] and k[3] == s]
        assert len(d) == 100
        means.append(st.mean(d)); mcses.append(st.stdev(d) / len(d) ** 0.5)
    neg_counts.append(sum(m < 0 for m in means[1:]))          # strengths 0.025 to 1
    at_zero.append(means[0])
    not_lower.append(sum(m >= 0 for m in means))              # grid strengths 0 to 1 where the site is not lower
    if not_lower[-1]:
        k = [i for i, m in enumerate(means) if m >= 0]
        inverted.append(dict(catalog=int(x["catalog"]), structure=x["structure"], pool=x["cluster"],
                             strengths=[float(strengths[i]) for i in k], diffs=[means[i] for i in k],
                             mcse=[mcses[i] for i in k]))
grid["other_site_lower_at_positive_strengths"] = neg_counts     # 28 each if lower at every strength above zero
grid["other_mse_diff_at_zero"] = at_zero
grid["other_strengths_not_lower"] = not_lower                  # 0 means lower at all 29 grid strengths
grid["positive_strengths"] = len(strengths) - 1
assert len(inverted) == 1
grid["inverted"] = inverted[0]
grid["inverted_diffs"] = inverted[0]["diffs"]
grid["inverted_mcse"] = inverted[0]["mcse"]
fb = [x for x in rows(qc / "rebuilt_catalogs/partB_fresh_per_catalogue.csv") if x["measure"] == "bias"]
cats = {str(c) for c in grid["other_catalogs"]}
grid["other_pool_bias_035"] = [float(x["other_estimate"]) for x in fb
                               if x["catalogue"] in cats and x["other"] in grid["other_pools"]]
grid["other_site_bias_035"] = sorted({float(x["local"]) for x in fb if x["catalogue"] in cats})
assert len(grid["other_pool_bias_035"]) == 18 and len(grid["other_site_bias_035"]) == 6
ops["rebuilt_catalogs_grid"] = grid

# ---- 6. added 7 December (repair round 1): margins in paired MCSEs, and the crossings above 0.8 ---------------------
# abs_z = |site minus best cluster RMSE| / paired MCSE; "unresolved" = no grid strength up to c = 1 where the
# simultaneous interval put the cluster MSE below the site MSE (resolved_upper is NA).
rep = {}
sp = rows(qc / "spread_table.csv")
assert len(sp) == 24 and len({x["cand_seed"] for x in sp}) == 8
for f in FIELDS:
    s = [x for x in sp if x["structure"] == f]
    assert len(s) == 8
    rep[f"candidate_site_minus_best_{f}"] = [float(x["site_minus_best"]) for x in s]
    rep[f"candidate_abs_z_{f}"] = [abs(float(x["site_minus_best"]) / float(x["paired_mcse"])) for x in s]
rep["candidate_exceptions_mcse_shared10"] = [float(x["paired_mcse"]) for x in sp
                                             if x["structure"] == "shared10" and float(x["site_minus_best"]) > 0]
for f in FIELDS:
    for c in fresh[f"lost_catalogs_{f}"]:
        rep[f"rebuilt_lost_z_{f}_cat{c}"] = [d / m for d, m in zip(fresh[f"lost_diffs_{f}_cat{c}"], fresh[f"lost_mcse_{f}_cat{c}"])]
def above_08(rs):
    hi = [x for x in rs if float(x["interpolated"]) > 0.8]
    lo = [x for x in rs if float(x["interpolated"]) <= 0.8]
    return dict(above_08=len(hi), above_08_unresolved=sum(x["resolved_upper"] == "NA" for x in hi),
                above_08_SR_cluster=sum(x["cluster"] == "SR-cluster" for x in hi),
                above_08_n_catalogs=len({x["catalog"] for x in hi}),
                at_or_below_08_unresolved=sum(x["resolved_upper"] == "NA" for x in lo),
                max_resolved=max(float(x["interpolated"]) for x in lo if x["resolved_upper"] != "NA"))
cs = rows(qc / "candidate_sets/crossings_by_catalog.csv")
assert len(cs) == 216 and all(x["status"] == "one switch" for x in cs)
rep.update({f"candidate_crossings_{k}": v for k, v in above_08(cs).items()})
rep.update({f"rebuilt_crossings_{k}": v for k, v in above_08(one).items()})
ops["repairs_2026_12_07"] = rep

# ---- 7. added 7 December (repair round 2): the grid run at c = 0.35 in the rebuilt catalogs; the rebuilt catalog that
#         failed at 10 km; the candidate sets that favored a cluster pool with independent risks; and the original set's
#         estimated biases at 0.35 on the grid. "Failing" = some cluster pool had RMSE at or below the site design's.
rep2 = {}
mo = rows(qc / "rebuilt_catalogs/moderate_by_catalog.csv")
assert len(mo) == 8 * 3 * 9
all9 = [c for c in fresh["lost_catalogs_independent"] if len(fresh[f"lost_diffs_independent_cat{c}"]) == 9]
rep2["fresh_all_pools_lower_independent_catalogs"] = all9
for f in FIELDS:
    best = []
    for c in range(1, 9):
        s = [x for x in mo if x["structure"] == f and int(x["catalog"]) == c]
        assert len(s) == 9
        best.append(max(float(x["site_minus_cluster"]) for x in s))
    failing = [c for c, b in zip(range(1, 9), best) if b >= 0]
    rep2[f"rebuilt_grid_site_minus_best_{f}"] = best
    rep2[f"rebuilt_grid_failing_catalogs_{f}"] = failing
    rep2[f"rebuilt_grid_same_failing_as_fresh_{f}"] = int(failing == fresh[f"lost_catalogs_{f}"])
    rep2[f"rebuilt_grid_failing_is_all_pools_catalog_{f}"] = int(failing == all9)
f10 = fresh["lost_catalogs_shared10"]
assert len(f10) == 1
c10 = f10[0]
rep2["fresh_failed10_catalog"] = c10
rep2["fresh_failed10_n_lower_shared10"] = len(fresh[f"lost_diffs_shared10_cat{c10}"])
rep2["fresh_failed10_n_beyond2_shared10"] = sum(z > 2 for z in rep[f"rebuilt_lost_z_shared10_cat{c10}"])
rep2["fresh_failed10_n_lower_independent"] = len(fresh.get(f"lost_diffs_independent_cat{c10}", []))
fav = [x for x in sp if x["structure"] == "independent" and float(x["site_minus_best"]) > 0]
rep2["candidate_failing_seeds_independent"] = [x["cand_seed"] for x in fav]
rep2["candidate_failing_diffs_independent"] = [float(x["site_minus_best"]) for x in fav]
rep2["candidate_failing_mcse_independent"] = [float(x["paired_mcse"]) for x in fav]
pe = rows(runs / "stronger_designs/grid/performance.csv")
g35 = [x for x in pe if abs(float(x["strength"]) - 0.35) < 1e-9]
SITES = {"SR", "CRR", "local_search"}
pools = sorted({x["design"] for x in g35} - SITES)
assert len(pools) == 9 and len(g35) == 3 * 12, (pools, len(g35))
rep2["grid_pools"] = pools
rep2["grid_searched_bias_035"] = [float(x["bias"]) for x in g35 if x["design"] == "local_search"]
rep2["grid_pool_bias_035"] = [float(x["bias"]) for x in g35 if x["design"] in pools]
ops["repairs_2026_12_07_round2"] = rep2

# ---- 8. added 7 December (finish batch, Gemini 4, Antigravity): alternative kernels (all 108 contrasts), cluster
#         sharp-null exact randomization test (g4_calibration), counted-once gravity weight share, seed-606 distinct
#         assignment count, and balance-only simultaneous family size. All inputs live in the shipped package/deposit.
fb = {}
# 8a. All 12 kernel x structure cells of stronger_kernel/ (108 paired MSE contrasts and 108+12 RMSE point estimates)
sk_pd = rows(runs / "stronger_kernel/paired_differences.csv")
sk_pt = rows(runs / "stronger_kernel/points.csv")
assert len(sk_pd) == 108
SK_SITES = {"local", "SR", "CRR"}
for k in ("square", "inverse", "cube", "exponential"):
    for f in FIELDS:
        sub = [x for x in sk_pd if x["kernel"] == k and x["field"] == f]
        sp_loc = [x for x in sk_pt if x["kernel"] == k and x["field"] == f and x["design"] == "local"]
        sp_cl = [x for x in sk_pt if x["kernel"] == k and x["field"] == f and x["design"] not in SK_SITES]
        assert len(sub) == 9 and len(sp_loc) == 1 and len(sp_cl) == 9, (k, f)
        fb[f"kernel_{k}_{f}_diff"] = [float(x["diff"]) for x in sub]
        fb[f"kernel_{k}_{f}_lower"] = [float(x["lower"]) for x in sub]
        fb[f"kernel_{k}_{f}_upper"] = [float(x["upper"]) for x in sub]
        fb[f"kernel_{k}_{f}_neg_lower"] = [-float(x["lower"]) for x in sub]   # < 0 iff simultaneous interval puts cluster lower
        fb[f"kernel_{k}_{f}_site_rmse"] = float(sp_loc[0]["rr"])
        fb[f"kernel_{k}_{f}_cluster_rmse"] = [float(x["rr"]) for x in sp_cl]
core_exp50 = [x for x in sk_pd if x["kernel"] == "exponential" and x["field"] == "shared50" and x["design_cluster"] == "CORE"]
assert len(core_exp50) == 1
fb["kernel_exponential_shared50_core_diff"] = float(core_exp50[0]["diff"])
fb["kernel_exponential_shared50_core_lower"] = float(core_exp50[0]["lower"])
fb["kernel_exponential_shared50_core_upper"] = float(core_exp50[0]["upper"])
core_pt50 = [x for x in sk_pt if x["kernel"] == "exponential" and x["field"] == "shared50" and x["design"] == "CORE"]
fb["kernel_exponential_shared50_core_rmse"] = float(core_pt50[0]["rr"])

# 8b. Cluster sharp-null studentized exact randomization test rates (g4_calibration/out/calibration.csv, delta=0, cc=0)
g4 = rows(runs / "g4_calibration/out/calibration.csv")
MULTI_CLUST = {"FULL", "SR-K8", "SR-cluster", "SR-FULLmix"}
g4_multi = [x for x in g4 if float(x["delta"]) == 0 and float(x["cc"]) == 0 and x["method"] == "randomization_t" and x["design"] in MULTI_CLUST]
g4_spec8 = [x for x in g4 if float(x["delta"]) == 0 and float(x["cc"]) == 0 and x["method"] == "randomization_t" and x["design"] == "SR-Spec8"]
assert len(g4_multi) == 9 and len(g4_spec8) == 4, (len(g4_multi), len(g4_spec8))
fb["g4_cluster_sharp_null_exact_t_pct"] = [100.0 * float(x["rate"]) for x in g4_multi]
fb["g4_spec8_sharp_null_exact_t_pct"] = [100.0 * float(x["rate"]) for x in g4_spec8]

# 8c. Counted-once gravity weight share of pairs involving the three paired-assay sites
geo = rows(runs.parent / "data/map_uganda_sites_frozen_20260905.csv")
sd_rows = rows(runs / "design_survey_numbers/out/site_denominators.csv")
sd_map = {r["key"]: int(r["examined"]) for r in sd_rows}
dup_keys = {r["key"] for r in sd_rows if int(r["eligible_records"]) != int(r["records_counted_once"])}
assert len(geo) == 57 and len(dup_keys) == 3
def _hav_km(lat1, lon1, lat2, lon2):
    p1, l1, p2, l2 = map(math.radians, (lat1, lon1, lat2, lon2))
    a = math.sin((p2 - p1) / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin((l2 - l1) / 2.0) ** 2
    return 2.0 * 6371.0 * math.asin(math.sqrt(a))
tot_once = sub_once = 0.0
for i in range(len(geo)):
    ki = f"{round(float(geo[i]['lat']), 3):g} {round(float(geo[i]['lon']), 3):g}"
    mi = float(sd_map[ki])
    di = ki in dup_keys
    for j in range(i + 1, len(geo)):
        kj = f"{round(float(geo[j]['lat']), 3):g} {round(float(geo[j]['lon']), 3):g}"
        mj = float(sd_map[kj])
        dj = kj in dup_keys
        d = max(_hav_km(float(geo[i]["lat"]), float(geo[i]["lon"]), float(geo[j]["lat"]), float(geo[j]["lon"])), 0.05)
        w = mi * mj / (d * d)
        tot_once += w
        if di or dj:
            sub_once += w
fb["gravity_paired_assay_share_counted_once_pct"] = 100.0 * sub_once / tot_once

# 8d. Distinct local-minimum count across candidate sets (build_A.csv) and balance-only contrast family size
ba = rows(qc / "designs/build_A.csv")
assert len(ba) == 8
fb["candidate_sets_distinct"] = [int(x["distinct"]) for x in ba]
fb["A_606_distinct"] = int([x for x in ba if x["seed"] == "606"][0]["distinct"])
pc_all_cr = rows(runs / "crossover_check/with_balance_only/with_CR_paired_comparisons.csv")
fb["with_balance_only_n_contrasts"] = len(pc_all_cr)
ops["finish_batch_2026_12_07"] = fb

# ---- 9. added 8 December (Astra API QC text & transparency revision, Gemini 4, Antigravity):
#         mean c*s_i at c = 0.35, reversal threshold, CRR noise-free tilts across 8 rebuilt catalogs,
#         post-deduplication single-partition panel sizes, cluster exclusion fit-rate range, and min-fit
#         conditional vs unconditional rejection rates. All inputs live in the shipped package/deposit.
aq = {}
st_rows = rows(runs / "design_survey_numbers/out/site_exposure_tilt.csv")
ct_rows = rows(runs / "design_survey_numbers/out/cluster_exposure_tilt.csv")
ge_rows = rows(runs / "stronger_designs/calibration/geometry.csv")
sr_exp = float([x for x in st_rows if x["pool"] == "SR"][0]["exposure"])
k8_exp = float([x for x in ct_rows if x["pool"] == "SR-K8"][0]["exposure"])
loc_exp = float([x for x in ge_rows if x["design"] == "local_search" and x["max_distance_km"] == "Inf"][0]["mean_saturated_exposure"])
aq["mean_cs_035_sr"] = 0.35 * sr_exp
aq["mean_cs_035_searched"] = 0.35 * loc_exp
aq["mean_cs_035_k8"] = 0.35 * k8_exp
aq["max_cs_035"] = 0.35 * (1.0 - math.exp(-2.0))
aq["reversal_threshold_c"] = 0.5 / (1.0 - math.exp(-2.0))

crr_tilts = []
for i in range(1, 9):
    r_ex = rows(runs / f"seed_stability/results/seed_0{i}_exact.csv")
    crr_tilts.append(float([x for x in r_ex if x["design"] == "CRR"][0]["tilt"]))
assert len(crr_tilts) == 8
aq["crr_rebuilt_tilts"] = crr_tilts

pp_rows = rows(runs / "step4/out/step4_pools_panel.csv")
aq["panel_k8_sizes"] = [int(x["size"]) for x in pp_rows if x["pool"].startswith("P-") and x["pool"].endswith("-8")]
aq["panel_k12_sizes"] = [int(x["size"]) for x in pp_rows if x["pool"].startswith("P-") and x["pool"].endswith("-12")]
aq["panel_k16_sizes"] = [int(x["size"]) for x in pp_rows if x["pool"].startswith("P-") and x["pool"].endswith("-16")]
assert len(aq["panel_k8_sizes"]) == 4 and len(aq["panel_k12_sizes"]) == 2 and len(aq["panel_k16_sizes"]) == 2

fit_rates = []
for fn in (
    "step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv",
    "step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv",
    "step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv",
):
    for x in rows(runs / fn):
        if x["estimator"] == "corezone" and abs(float(x["delta"]) - math.log(0.5)) < 1e-3 and abs(float(x["c"]) - 0.35) < 1e-9:
            fit_rates.append(100.0 * int(x["n_anc"]) / 1500.0)
assert len(fit_rates) == 27, len(fit_rates)
aq["cluster_excl_alt_fit_rate_pct"] = fit_rates

ze_rows = rows(runs / "zero_effect/rejections.csv")
min_cl = min([x for x in ze_rows if x["group"] == "cluster" and float(x["contamination"]) == 0.0], key=lambda x: int(x["successful"]))
assert int(min_cl["successful"]) == 972 and int(min_cl["rejected"]) == 49 and int(min_cl["attempted"]) == 1500
aq["zero_effect_min_fit_cond_pct"] = 100.0 * int(min_cl["rejected"]) / int(min_cl["successful"])
aq["zero_effect_min_fit_uncond_pct"] = 100.0 * int(min_cl["rejected"]) / int(min_cl["attempted"])
ops["astra_qc_2026_12_08"] = aq

ops["sources"] ={str(q.relative_to(qc) if q.is_relative_to(qc) else q.relative_to(runs.parent)): hashlib.sha256(q.read_bytes()).hexdigest()
                  for q in dict.fromkeys(used)}
out = qc / "open_items_operands.json"
out.write_text(json.dumps(ops, indent=1))

def rng(v): return f"{min(v):.6f} to {max(v):.6f}"
print("calibration, percent, full digits:")
for k, v in ops["calibration"].items():
    print(f"  {k:40s} " + (rng(v) if isinstance(v, list) else f"{v:.6f}"))
print("rerun with balance alone:", {k: (rng(v) if isinstance(v, list) else v) for k, v in cr.items()})
print("design-seed runs:", {k: (rng(v) if isinstance(v, list) else round(v, 3)) for k, v in seed.items()})
print("rebuilt catalogs, fresh:", {k: (rng(v) if isinstance(v, list) and v and isinstance(v[0], float) else v) for k, v in fresh.items()})
print("rebuilt catalogs, grid:", {k: (rng(v) if k.startswith("roots") else v) for k, v in grid.items()})
print("repairs of 7 December:", {k: (rng(v) if isinstance(v, list) else v) for k, v in rep.items()})
print("repairs of 7 December, round 2:", {k: (rng(v) if isinstance(v, list) and v and isinstance(v[0], float) else v) for k, v in rep2.items()})
print("finish batch of 7 December:", {k: (rng(v) if isinstance(v, list) and v and isinstance(v[0], float) else v) for k, v in fb.items() if not k.endswith(("_diff", "_lower", "_upper", "_neg_lower"))})
print("written:", out)
