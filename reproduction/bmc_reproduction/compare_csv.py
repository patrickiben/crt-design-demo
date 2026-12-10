"""Cross-platform numerical comparisons. Unlisted fields, labels and row order are exact."""
import csv
import gzip
from decimal import Decimal, InvalidOperation
import math
from itertools import zip_longest

FLOAT_COLUMNS = set('''conditional_target equal_site_marginal examined_weighted_marginal mcse
    bias rmse mse diff_stand_in distinct_interp distinct_minus_orig identity_gap largest_bracket_width
    linear_descriptive_root max_linear_root mean_D min_linear_root noisefree_null orig_interp
    pointwise_lower pointwise_upper simultaneous_lower simultaneous_upper rmse_diff sub_minus_fair
    tilt composite_score optimality_index'''.split())
FLOAT_PREFIXES = ('bias_','mcse_','mse_','nf_','rmse_','sim_','d_')


def compare(actual, reference, continuous_fields=()):
    def op(path):
        return gzip.open(path,'rt',newline='') if path.suffix=='.gz' else path.open(newline='')
    largest=0.0
    with op(actual) as af, op(reference) as rf:
        a=csv.reader(af); b=csv.reader(rf); header=next(b)
        if next(a)!=header or len(set(header))!=len(header): raise ValueError('CSV header differs or is ambiguous')
        for i,(left,right) in enumerate(zip_longest(a,b),2):
            if left is None or right is None or len(left)!=len(header) or len(right)!=len(header): raise ValueError(f'CSV dimensions at row {i}')
            for field,l,r in zip(header,left,right):
                if l==r: continue
                if field in ('rate','typeI','share_D_positive') or field.startswith(('cover_','reject_')):
                    try:
                        x,y=Decimal(l),Decimal(r)
                        if x.is_finite() and x==y: continue
                    except InvalidOperation: pass
                if field in continuous_fields or field in FLOAT_COLUMNS or field.startswith(FLOAT_PREFIXES):
                    try: x,y=float(l),float(r)
                    except ValueError: pass
                    else:
                        if math.isfinite(x) and math.isfinite(y) and math.isclose(x,y,abs_tol=1e-9,rel_tol=1e-10):
                            largest=max(largest,abs(x-y)); continue
                raise ValueError(f'CSV mismatch on row {i}, {field}: {l!r} vs {r!r}')
    return largest
