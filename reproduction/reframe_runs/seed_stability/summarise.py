"""Run from this directory following the eight independent design redraws and the archived-draw replay."""
from pathlib import Path
from statistics import NormalDist
import numpy as np
import pandas as pd

results=Path("results")
out=Path("summary")
out.mkdir(exist_ok=True)
def retrieve(suffix):
    files=[results/f"seed_{i:02}_{suffix}.csv" for i in range(9)]
    return pd.concat([pd.read_csv(f) for f in files],ignore_index=True)

def bounds(data,keys,metrics,filename):
    # Each seed estimates its own population cell; observed spread includes outcome Monte Carlo error.
    rows=[]
    for metric,se in metrics.items():
        view=data[keys+["draw",metric]+([se] if se else [])].copy()
        view["estimate"]=view[metric]
        view["within_mcse"]=view[se] if se else 0.
        for which,sub in view.groupby(keys,sort=True):
            if not isinstance(which,tuple): which=(which,)
            f=sub[sub.draw>0];hist=sub[sub.draw==0]
            if not len(f): continue
            assert not f.draw.duplicated().any()
            lo,hi=f.estimate.min(),f.estimate.max()
            bsd=f.estimate.std() if len(f)>1 else np.nan
            rss=np.mean(f.within_mcse**2)
            h=hist.estimate.iloc[0] if len(hist) else np.nan
            rows.append(dict(zip(keys,which))|dict(metric=metric,fresh_draws=len(f),fresh_min=lo,fresh_max=hi,
                observed_range=hi-lo,between_draw_sd=bsd,within_mcse_min=f.within_mcse.min(),
                within_mcse_max=f.within_mcse.max(),within_mcse_rms=rss**.5,
                estimated_design_sd=max(0,bsd**2-rss)**.5 if len(f)>1 else np.nan,
                historical_catalogue=h,historical_catalogue_mcse=hist.within_mcse.iloc[0] if len(hist) else np.nan,
                historical_location=("unavailable" if not np.isfinite(h) else "below fresh minimum" if h<lo else
                                     "above fresh maximum" if h>hi else "within fresh range")))
    pd.DataFrame(rows).to_csv(out/filename,index=False)

exact=retrieve("exact")
direct=retrieve("direct")
difference=retrieve("contrasts")
within=retrieve("within_contrasts")
fitted=retrieve("fitted")
assert direct.groupby("draw").size().eq(3*2*12*17).all()
assert difference.groupby("draw").size().eq(3*2*3*9*17).all()
assert fitted.attempted.eq(10000).all() and direct.pairs.eq(10000).all()
assert (fitted.coverage_n <= fitted.n).all() and (fitted.rejection_n <= fitted.n).all()
bounds(exact,["design"],{m:None for m in ["bias_fair","tilt","bias_drawn","mean_exposure"]},"exact_spread.csv")
bounds(direct,["field","denom","design","strength"],{"bias":"mcse_bias","rmse":"mcse_rmse"},"direct_spread.csv")
bounds(within,["field","denom","first","second"],{"delta_bias":"mcse"},"within_unit_spread.csv")
bounds(fitted,["field","design","analysis","delta","strength"],{k:"mcse_"+k for k in ["bias","rmse","coverage","rejection"]},"fitted_spread.csv")
bounds(difference,["field","denom","site","cluster","strength"],{"mse_site_minus_cluster":"mcse"},"cross_design_spread.csv")

# Crossings interpolate adjacent grid points, with a first-order MCSE upper bound
# from Cauchy-Schwarz for the unavailable neighboring-strength covariance.
rows=[]
for (i,field,denom,site,cluster),cell in difference.groupby(["draw","field","denom","site","cluster"]):
    q=cell.sort_values("strength"); y=q.mse_site_minus_cluster.to_numpy(); se=q.mcse.to_numpy(); x=q.strength.to_numpy()
    cuts=np.flatnonzero(np.diff(np.sign(y)))
    assert len(cuts)==1 and y[0]<0 and np.all(np.diff(x)>0)
    j=cuts[0]; step=x[j+1]-x[j]; den=y[j+1]-y[j]
    root=x[j]-step*y[j]/den
    se_bound=step*(abs(y[j+1])*se[j]+abs(y[j])*se[j+1])/den**2
    # One simultaneous signal family over the complete fresh set, including both denominator variants and CR.
    nc=8*3*2*3*9*17
    crit=NormalDist().inv_cdf(1-.05/(2*nc))
    neg=x[y+crit*se<0]; pos=x[y-crit*se>0]
    assert len(neg)>0 and len(pos)>0 and neg.max()<pos.min()
    rows.append(dict(draw=i,field=field,denom=denom,site=site,cluster=cluster,root=root,
            paired_interval_halfwidth_bound=1.96*se_bound,local_linear_mcse_upper_bound=se_bound,
            family_grid_tests=nc,simultaneous_left=neg.max(),simultaneous_right=pos.min(),
            endpoint0_z=-y[0]/se[0],endpoint35_z=y[14]/se[14]))
cross=pd.DataFrame(rows);cross.to_csv(out/"crossings.csv",index=False)
bounds(cross,["field","denom","site","cluster"],{"root":"local_linear_mcse_upper_bound"},"crossing_spread_conservative.csv")


# One short supplement table. Bias is from fair labels; both tests use the original pool orientation.
body=[]
for name,label in zip(["independent","shared10","shared50"],["Independent","Shared at 10 km","Shared at 50 km"]):
    d=direct.query('draw>0 and field==@name and strength==.35 and denom=="deposited"')
    t=fitted.query('draw>0 and field==@name and strength==.35 and delta==0 and analysis=="ordinary"')
    cr=cross.query('draw>0 and field==@name and denom=="one_per_paired_assay" and site!="CR"')
    def span(q,p=3,factor=1):
        return f"{q.min()*factor:.{p}f}--{q.max()*factor:.{p}f}"
    site=["SR","CR","CRR"];cl=sorted(set(d.design)-set(site))
    body.append(" & ".join([label,span(d[d.design.isin(["SR","CR"])].bias),span(d[d.design=="CRR"].bias),span(d[d.design.isin(cl)].bias),
                            span(cr.root),span(t[t.design.isin(site)].rejection,1,100),span(t[t.design.isin(cl)].rejection,1,100)])+r" \\")
(out/"seed_ranges_rows.tex").write_text("\n".join(body)+"\n")
