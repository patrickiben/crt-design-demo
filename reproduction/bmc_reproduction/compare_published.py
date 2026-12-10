"""Check manuscript estimator columns, trial scenarios, denominators and threshold counts."""
import csv
from decimal import Decimal, InvalidOperation
from itertools import zip_longest
import math


def verify(generated, frozen, cluster, strict=False):
    if cluster:
        identity=['pool','estimator','delta','c','tau','icc','seed','varstruct','range_km','nrep']
        prefixes=['anc','cl']
    else:
        identity=['design','estimator','delta','c','sigma','icc']
        prefixes=['lm']
    with generated.open(newline='') as src,frozen.open(newline='') as saved:
        actual=csv.DictReader(src);expected=csv.DictReader(saved)
        if not cluster: identity.extend(k for k in ('seed','varstruct','range_km','nrep') if k in expected.fieldnames)
        metrics=[f'{measure}_{fit}' for fit in prefixes for measure in ('bias','rmse','cover','reject','n')]
        fields=identity+metrics
        for names in (actual.fieldnames,expected.fieldnames):
            if not set(fields)<=set(names):raise ValueError(f'missing published fields in {names}')
        indices=set();maxdiff=0.0;rows=0
        for rows,(a,b) in enumerate(zip_longest(actual,expected),1):
            if a is None or b is None:raise ValueError('number of published rows differs')
            key=tuple(b[k] for k in identity)
            if key in indices:raise ValueError(f'duplicate scenario: {key}')
            indices.add(key)
            for k in fields:
                x,y=a[k],b[k]
                if x==y: continue
                if strict: raise ValueError(f'published row {rows}, {k}: {x} vs {y}')
                try:
                    dx,dy=Decimal(x),Decimal(y)
                    if dx.is_finite() and dy.is_finite() and dx==dy:continue
                except InvalidOperation:pass
                if k.startswith(('bias_','rmse_')):
                    try: u,v=float(x),float(y)
                    except ValueError: pass
                    else:
                        if math.isfinite(u) and math.isfinite(v) and math.isclose(u,v,rel_tol=1e-10,abs_tol=1e-9):
                            maxdiff=max(abs(u-v),maxdiff);continue
                raise ValueError(f'published row {rows}, {k}: {x!r} vs {y!r}')
        if not rows: raise ValueError('published CSV is empty')
        return rows,fields,maxdiff
