#!/usr/bin/env python3
"""Text numbers from the survey records, the site geography, the design tables and the primary cells.

Claude (Opus 5.5), 7 December 2026. The rules are those of the 4 December validation code that computed these numbers
for the text (validation/BMC_2026-12-04/citations/main_af1_regression/evidence.py and audit.py), rewritten for the
Python 3 standard library so that they run in the package.
Run from the package root, after design_inputs.R has written out/ (run_all.zsh runs both):
    python3 -B reframe_runs/design_survey_numbers/text_numbers.py
Reads   out/{cluster_exposure_tilt,eligible_survey,k8_complements,site_exposure_tilt,variance_ratio,cluster_geometry,
            composite_weights}.csv (design_inputs.R)
        supporting/PROPOSED_icc_site_MAP.csv; step2/out/step2_site_spatial_spatial_range{10,50}_nrep1000.csv;
        step4/out/step4_cluster_*_nrep1500.csv (five files); armswap_check/out/site_noisefree_null_and_flip.csv;
        data/map_uganda_sites_frozen_20260905.csv
Writes  out/primary_cells.csv               primary cells (icc 0.05; c = 0 and 0.35) with the zero-effect tilt removed
        out/site_denominators.csv           the 57 survey sites: records and examinations, repeated assays counted once
        out/nearest_neighbors.csv           each frozen site's nearest neighbor, great-circle km (Earth radius 6371 km)
        out/gravity_top_pairs.csv           the five site pairs with the largest gravity weight
        out/sharp_null_vs_approximation.csv sharp-null rejection rate of each site design against its approximation
        out/summary.csv                     the single numbers the text reports from these files, with their rules
"""
import csv
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
R = ROOT / "reframe_runs"
OUT = HERE / "out"


def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def num(s):
    """A CSV field as a float; NA or empty is NaN."""
    return math.nan if s in ("", "NA") else float(s)


def cell(v):
    """Floats in shortest round-trip form and NaN as an empty field."""
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, float):
        return "" if math.isnan(v) else repr(v)
    return str(v)


def write(name, header, rows):
    with open(OUT / name, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([cell(v) for v in r])


# ---- 1. Primary cells with the tilt removed -------------------------------------------------------------------------
# bias and RMSE of each primary cell as simulated; tilt = the design's own noise-free bias under no effect (site
# designs: armswap_check; cluster pools: design_inputs.R), zero at c = 0 and for the adjusted analysis;
# bc = bias - tilt; rc = sqrt(rmse^2 - bias^2 + bc^2). Partition rows carry no tilt.
SITE_FILES = [(ROOT / "supporting/PROPOSED_icc_site_MAP.csv", "iid")] + \
             [(R / f"step2/out/step2_site_spatial_spatial_range{i}_nrep1000.csv", str(i)) for i in (10, 50)]
CLUSTER_FILES = [(R / "step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv", "iid")] + \
                [(R / f"step4/out/step4_cluster_spatial_spatial_range{i}_nrep1500.csv", str(i)) for i in (10, 50)]
site_tilt = {(r["design"], r["estimator"]): float(r["null_drawn"])
             for r in read(R / "armswap_check/out/site_noisefree_null_and_flip.csv")}
cluster_tilt = {r["pool"]: r for r in read(OUT / "cluster_exposure_tilt.csv")}
cells = []


def add(path, unit, design_col, structure, est):
    for i, r in enumerate(read(path)):
        if float(r["icc"]) != 0.05 or float(r["c"]) not in (0.0, 0.35):
            continue
        cells.append(dict(path=path.relative_to(ROOT).as_posix(), source_row=i + 1, unit=unit, design=r[design_col],
                          structure=structure, estimator=r["estimator"], c=float(r["c"]), alt=float(r["delta"]) != 0,
                          bias=num(r[f"bias_{est}"]), rmse=num(r[f"rmse_{est}"]), cover=num(r[f"cover_{est}"]),
                          reject=num(r[f"reject_{est}"]), n=int(r[f"n_{est}"])))


for path, s in SITE_FILES:
    add(path, "site", "design", s, "lm")
for path, s in CLUSTER_FILES:
    add(path, "cluster", "pool", s, "anc")
add(R / "step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv", "cluster", "pool", "iid", "anc")
add(R / "step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv", "partition", "pool", "iid", "anc")
keys = [(x["unit"], x["design"], x["structure"], x["estimator"], x["c"], x["alt"]) for x in cells]
assert len(set(keys)) == len(keys), "duplicate primary cell"
for x in cells:
    if x["unit"] == "partition":
        t = math.nan
    elif x["c"] == 0 or x["estimator"] == "adjusted":
        t = 0.0
    elif x["unit"] == "site":
        t = site_tilt[(x["design"], x["estimator"])]
    else:
        t = float(cluster_tilt[x["design"]][x["estimator"]])
    x["tilt"] = t
    x["bc"] = x["bias"] - t
    x["rc"] = math.sqrt(x["rmse"] * x["rmse"] - x["bias"] * x["bias"] + x["bc"] * x["bc"])
    x["rejected"] = round(x["n"] * x["reject"])
    assert abs(x["rejected"] / x["n"] - x["reject"]) <= .000050000001, "rejection count not recovered"
    x["rate"] = x["rejected"] / x["n"]
    x["pse"] = math.sqrt(x["rate"] * (1 - x["rate"]) / x["n"])
    x["bse"] = math.sqrt((x["rmse"] * x["rmse"] - x["bias"] * x["bias"]) / (x["n"] - 1))
COLS = ["path", "source_row", "unit", "design", "structure", "estimator", "c", "alt", "bias", "rmse", "cover", "reject",
        "n", "tilt", "bc", "rc", "rejected", "rate", "pse", "bse"]
write("primary_cells.csv", COLS, [[x[k] for k in COLS] for x in cells])

# ---- 2. Survey records: one denominator per site, repeated assays of the same samples counted once -------------------
sur = read(OUT / "eligible_survey.csv")
DEDUP = ("month_start", "year_start", "month_end", "year_end", "lower_age", "upper_age", "examined")
seen, once = set(), []
for r in sur:
    k = (r["key"],) + tuple(None if r[c] in ("", "NA") else float(r[c]) for c in DEDUP)
    if k not in seen:
        seen.add(k)
        once.append(r)


def young(r):
    return r["upper_age"] not in ("", "NA") and float(r["upper_age"]) <= 15


site_rows = []
for key in sorted({r["key"] for r in sur}):
    a = [r for r in sur if r["key"] == key]
    b = [r for r in once if r["key"] == key]
    site_rows.append([key, len(a), len(b), sum(int(r["examined"]) for r in b),
                      sum(int(r["examined"]) for r in b if young(r))])
write("site_denominators.csv", ["key", "eligible_records", "records_counted_once", "examined", "examined_upper_age_15_or_less"],
      site_rows)
per_site = [r[3] for r in site_rows]

# ---- 3. Frozen geography: nearest neighbors and the heaviest gravity pairs --------------------------------------------
geo = read(ROOT / "data/map_uganda_sites_frozen_20260905.csv")
lat = [math.radians(float(s["lat"])) for s in geo]
lon = [math.radians(float(s["lon"])) for s in geo]
mass = [float(s["examined"]) for s in geo]
n = len(geo)


def km(i, j):
    si, sj = math.sin((lat[i] - lat[j]) / 2), math.sin((lon[i] - lon[j]) / 2)
    return 2 * 6371 * math.asin(min(1.0, math.sqrt(si * si + math.cos(lat[i]) * math.cos(lat[j]) * (sj * sj))))


def in_order(xs):
    """Left-to-right sum, as the 4 December code summed (numpy, and sum() over numpy values); Python's own sum() of
    floats is compensated from version 3.12 on and can differ in the last digit."""
    s = 0.0
    for x in xs:
        s += x
    return s


D = [[math.inf if i == j else km(i, j) for j in range(n)] for i in range(n)]
nearest = []
for i in range(n):
    j = min(range(n), key=lambda k: D[i][k])
    nearest.append([geo[i]["site"], geo[j]["site"], D[i][j]])
write("nearest_neighbors.csv", ["site", "nearest_site", "km"], nearest)
pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]


def gravity(i, j):
    d = max(D[i][j], .05)
    return mass[i] * mass[j] / (d * d)


weight = [gravity(i, j) for i, j in pairs]
top = sorted(range(len(pairs)), key=lambda k: -weight[k])[:5]
total = in_order(weight)
write("gravity_top_pairs.csv", ["rank", "site_i", "site_j", "km", "weight", "percent_of_all_pairs"],
      [[r + 1, geo[pairs[k][0]]["site"], geo[pairs[k][1]]["site"], D[pairs[k][0]][pairs[k][1]], weight[k], 100 * weight[k] / total]
       for r, k in enumerate(top)])
top_share = 100 * in_order(weight[k] for k in top) / total
top_sites = len({pairs[k][0] for k in top} | {pairs[k][1] for k in top})

# ---- 4. Sharp-null rejection of each site design against the approximation (variance_ratio.csv) ----------------------
vr = read(OUT / "variance_ratio.csv")
rate = {(x["structure"], x["design"], x["estimator"]): x["rate"] for x in cells
        if x["unit"] == "site" and not x["alt"] and x["c"] == 0 and x["structure"] != "iid"}
cmp_rows = [[v["range"], v["pool"], v["analysis"], float(v["ratio"]), float(v["approx"]), rate[(v["range"], v["pool"], v["analysis"])],
             rate[(v["range"], v["pool"], v["analysis"])] - float(v["approx"])] for v in vr]
write("sharp_null_vs_approximation.csv", ["range_km", "pool", "analysis", "variance_ratio", "approximation", "sharp_null_rate",
                                          "rate_minus_approximation"], cmp_rows)

# ---- 5. Single numbers ----------------------------------------------------------------------------------------------
sp = {r["pool"]: r for r in read(OUT / "site_exposure_tilt.csv")}
k8 = read(OUT / "k8_complements.csv")
geom = read(OUT / "cluster_geometry.csv")
wts = read(OUT / "composite_weights.csv")
wmax = max(float(w["weight"]) for w in wts)
naive = [float(v["ratio"]) for v in vr if v["analysis"] == "naive"]
other = [r for r in cmp_rows if r[2] != "naive"]
differ = sum(r["same_partition"] == "FALSE" for r in k8)
assert differ % 2 == 0, "K8 complements not in pairs"
all_exams = sum(int(r["examined"]) for r in sur)
S = [
    ("survey records", len(sur), "rows of eligible_survey.csv"),
    ("survey sources", len({r["citation1"] for r in sur if r["citation1"] not in ("", "NA")}),
     "distinct citation1 in eligible_survey.csv"),
    ("survey sites", len(site_rows), "distinct key in eligible_survey.csv"),
    ("microscopy records", sum(r["method"] == "Microscopy" for r in sur), "method Microscopy"),
    ("rapid diagnostic test records", sum(r["method"] == "RDT" for r in sur), "method RDT"),
    ("records with upper age 15 or less", sum(young(r) for r in sur), "upper_age <= 15"),
    ("examinations, all records", all_exams, "sum of examined"),
    ("examinations, repeated assays counted once", sum(per_site), "sum of site_denominators.csv examined"),
    ("examinations of the same samples under a second assay", all_exams - sum(per_site),
     "all records minus repeated assays counted once"),
    ("examinations counted once, upper age 15 or less", sum(r[4] for r in site_rows),
     "sum of site_denominators.csv examined_upper_age_15_or_less"),
    ("sites with a record of upper age 15 or less", len({r["key"] for r in once if young(r)}), "distinct key, counted-once records"),
    ("paired-assay sites", len({r["key"] for r in sur if r["citation1"].startswith("(2021)")}),
     "distinct key of the records of the source with both assays (citation1 starting (2021))"),
    ("examinations per site, median", statistics.median(per_site), "median of site_denominators.csv examined"),
    ("examinations per site, minimum", min(per_site), "minimum of site_denominators.csv examined"),
    ("examinations per site, maximum", max(per_site), "maximum of site_denominators.csv examined"),
    ("nearest-neighbor distance, median km", statistics.median(r[2] for r in nearest), "median of nearest_neighbors.csv km"),
    ("sites whose nearest neighbor is within 1 km", sum(r[2] < 1 for r in nearest), "nearest_neighbors.csv km < 1"),
    ("sites whose nearest neighbor is within 3 km", sum(r[2] < 3 for r in nearest), "nearest_neighbors.csv km < 3"),
    ("gravity weight of the five heaviest pairs, percent of all 1,596 pairs", top_share,
     "100 x sum of the five largest examined_i x examined_j / max(km, 0.05)^2 over the sum for all pairs"),
    ("five heaviest pairs closer than 1.5 km", sum(D[pairs[k][0]][pairs[k][1]] < 1.5 for k in top), "gravity_top_pairs.csv km < 1.5"),
    ("sites in the five heaviest pairs", top_sites, "distinct site_i and site_j in gravity_top_pairs.csv"),
    ("K8 complement pairs whose two allocations use different clusterings", differ // 2,
     "k8_complements.csv: rows with same_partition FALSE, halved (each pair appears twice)"),
    ("CRR site allocations", int(sp["CRR"]["n"]), "site_exposure_tilt.csv n, CRR"),
    ("CR site allocations", int(sp["CR"]["n"]), "site_exposure_tilt.csv n, CR"),
    ("SR site allocations", int(sp["SR"]["n"]), "site_exposure_tilt.csv n, SR"),
    ("CRR null coefficient SD across allocations", float(sp["CRR"]["sd_null"]), "site_exposure_tilt.csv sd_null, CRR"),
    ("CRR null coefficient SD / sqrt(allocations)", float(sp["CRR"]["sd_null"]) / math.sqrt(int(sp["CRR"]["n"])),
     "sd_null / sqrt(n), CRR"),
    ("K8 within-cluster pair distance, median km", statistics.median(float(g["d_km"]) for g in geom if g["k"] == "8"),
     "median of cluster_geometry.csv d_km, k = 8"),
    ("smallest cluster, sites", min(int(g["minimum_size"]) for g in geom), "minimum of cluster_geometry.csv minimum_size"),
    ("largest cluster, sites", max(int(g["maximum_size"]) for g in geom), "maximum of cluster_geometry.csv maximum_size"),
    ("metrics with the largest composite weight", sum(float(w["weight"]) == wmax for w in wts),
     "composite_weights.csv; the metric is " + next(w["metric"] for w in wts if float(w["weight"]) == wmax)),
    ("unadjusted variance ratio, minimum", min(naive), "variance_ratio.csv ratio, analysis naive"),
    ("unadjusted variance ratio, maximum", max(naive), "variance_ratio.csv ratio, analysis naive"),
    ("core-zone or adjusted variance ratio, minimum", min(r[3] for r in other), "variance_ratio.csv ratio, analysis not naive"),
    ("core-zone or adjusted variance ratio, maximum", max(r[3] for r in other), "variance_ratio.csv ratio, analysis not naive"),
    ("core-zone or adjusted cells with the sharp-null rate below the approximation", sum(r[6] < 0 for r in other),
     f"sharp_null_vs_approximation.csv rate_minus_approximation < 0, of {len(other)}"),
]
write("summary.csv", ["quantity", "value", "rule"], S)
print(f"primary cells {len(cells)}; survey sites {len(site_rows)}; frozen sites {n}; summary rows {len(S)}")
