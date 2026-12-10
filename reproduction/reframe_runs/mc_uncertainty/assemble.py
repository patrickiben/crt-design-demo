"""Join trial-level precision replays to the released operating-characteristic records."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GRID = ("cluster-ladder", "cluster-c0", "cluster-panel", "cluster-10", "cluster-50",
        "site-independent", "site-10", "site-50", "af44")
LEGACY = ("estimand_and_calibration_MAP", "cc_baseline_MAP", "objectives_oc_MAP",
          "sensitivity_MAP", "pool_seed_stability_MAP", "third_trial_cholera",
          "third_trial_cholera_c0", "cc_baseline_cholera", "covid_directional",
          "covid_directional_c0", "cc_baseline_covid")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    fields = list(dict.fromkeys(col for row in rows for col in row))
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def corrected(row, tilt):
    n = int(row["successful"])
    b, r = (float(row[k]) for k in ("bias", "rmse"))
    m3, m4 = (float(row[k]) for k in ("mean_error_cubed", "mean_error_fourth"))
    s2 = r*r - 2*tilt*b + tilt**2
    s4 = m4 - 4*tilt*m3 + 6*tilt**2*r*r - 4*tilt**3*b + tilt**4
    assert s2 > 0 and s4 >= s2*s2
    return {"noise_free_tilt":tilt, "bias_after_fixed_shift":b-tilt,
            "rmse_after_fixed_shift":math.sqrt(s2),
            "mcse_rmse_after_fixed_shift":math.sqrt((s4 - s2*s2)/((n-1)*4*s2))}


def aggregate(work, dest):
    dest.mkdir(parents=True, exist_ok=True)
    s = ROOT/"reframe_runs/armswap_check/out"
    s_tilt = {(r["design"],r["estimator"]):float(r["null_drawn"])
              for r in read(s/"site_noisefree_null_and_flip.csv")}
    c_tilt = {r["pool"]:float(r["nf_null_drawn"]) for r in read(s/"pools_complement_tilt_noisefree.csv")}
    data = []
    inputs = set()
    for group in GRID:
        cells = sorted((work/"replicates"/group).glob("[0-9][0-9][0-9][0-9].csv"))
        assert cells, group
        sample = read(cells[0])[0]
        source = ROOT/sample["source"]
        inputs.update([source, ROOT/sample["source_program"]])
        reference = read(source)
        expected = {i for i,r in enumerate(reference,1)
                    if (group!="af44" or (r["estimator"]=="adjusted" and float(r["delta"])!=0))
                    and (not group.startswith("site-") or float(r["icc"])==0.05)}
        assert {int(f.stem) for f in cells}==expected,group
        for f in cells:
            rows = read(f)
            fits = {"binom","glmm"} if group=="af44" else {"lm"} if group.startswith("site-") else {"cl","anc"}
            assert {r["fit"] for r in rows}==fits
            for r in rows:
                i = int(r["row"])
                assert i==int(f.stem)
                source_row = reference[i-1]
                assert r["design"]==(source_row.get("design") or source_row["pool"])
                assert r["analysis"]==source_row["estimator"] and float(r["c"])==float(source_row["c"])
                r = {"grid":group,**r}
                # The historical main corrected performance table uses unadjusted cluster
                # ANCOVA and all-site or exposure-excluded site least squares at c=0.35.
                if float(r["c"])==.35 and float(r["delta"])!=0:
                    if r["fit"]=="lm" and (r["design"],r["analysis"]) in s_tilt:
                        r.update(corrected(r,s_tilt[r["design"],r["analysis"]]))
                    if r["fit"]=="anc" and r["analysis"]=="naive" and r["design"] in c_tilt:
                        r.update(corrected(r,c_tilt[r["design"]]))
                data.append(r)
    # AF4.4 reports null rejection for the two estimators at the same ICC and contamination.
    # At 1,500 trials a four-decimal fraction identifies a unique integer count.
    split = ROOT/"supporting/PROPOSED_icc_objectives_MAP.csv"
    null = []
    for i, row in enumerate(read(split),1):
        if row["estimator"]!="adjusted" or float(row["delta"])!=0:
            continue
        for fit in ("binom","glmm"):
            n = int(row["n_"+fit])
            rr = float(row["reject_"+fit])
            candidates = [k for k in range(n+1) if abs(k/n-rr)<=.00005+1e-14]
            assert len(candidates)==1
            k = candidates[0]; rate=k/n
            null.append(dict(source=str(split.relative_to(ROOT)),row=i,seed=880000+i,design=row["pool"],fit=fit,
                             c=row["c"],icc=row["icc"],delta=0,successful=n,rejected=k,
                             rejection=rate,mcse_rejection=math.sqrt(rate*(1-rate)/n)))
    assert len(null)==162
    legacy = []
    for job in LEGACY:
        batch=read(work/"legacy"/(job+".csv"))
        assert batch and all(r["run"]==job for r in batch)
        assert [int(r["call_index"]) for r in batch]==list(range(1,len(batch)+1))
        for r in batch:
            assert int(r["successful"])<=int(r["attempted"])
            assert 0<=int(r["rejected"])<=int(r["successful"])
            inputs.add(ROOT/r["source_program"])
        legacy.extend(batch)
    finite=read(work/"finite/finite_cluster_uncertainty.csv")
    assert len(finite)==len(read(ROOT/"reframe_runs/check3/neon_df_check.csv"))
    inputs.update([ROOT/"reframe_runs/check3/neon_df_check.csv", ROOT/"reframe_runs/check3/neon_df_check.R",
                   s/"site_noisefree_null_and_flip.csv",s/"pools_complement_tilt_noisefree.csv"])
    write(dest/"primary_and_split_variance.csv",data)
    write(dest/"split_variance_null.csv",null)
    write(dest/"historical_sensitivities.csv",legacy)
    write(dest/"finite_cluster.csv",finite)
    print(f"Joined {len(data)} primary and split-variance fit rows, {len(null)} split-variance null rows, "
          f"{len(legacy)} sensitivity fit rows and {len(finite)} finite-cluster rows.")
    return sorted(inputs)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    sources=aggregate(args.work,args.destination)
    manifest={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    (args.destination/"source_hashes.json").write_text(json.dumps(manifest,indent=2)+"\n")
