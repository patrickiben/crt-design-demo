"""Reconcile two published sources with the frozen MAP extract and all unordered site pairs."""
import argparse
import csv
from fractions import Fraction
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FROZEN = {
    'cache/map_pr_uganda.rds': 'af35283836339090ec15a87c6f922d17fc1639c350db5fbfc59720d09e3c0b99',
    'data/map_uganda_sites_frozen_20260905.csv': '806c9185bf6436fd7250e5c3173c9c56ebad596d79a2264c27c0723f007298e3',
}
R_EXTRACT = """
x <- as.data.frame(readRDS(commandArgs(TRUE)[1]))
w <- grepl('mind the gap', x$citation1, ignore.case=TRUE)
n <- grepl('deletions of pfhrp2', x$citation1, ignore.case=TRUE)
x$source <- ifelse(w,'Wanzirah','Nsobya')
fields <- c('source','site_name','latitude','longitude','method','examined','positive',
            'year_start','year_end','month_start','month_end','lower_age','upper_age')
write.csv(x[w|n,fields], stdout(), row.names=FALSE)
"""


def distance(a, b):
    lat1, lon1, lat2, lon2 = map(math.radians, (*a, *b))
    h = math.sin((lat1-lat2)/2)**2 + math.cos(lat1)*math.cos(lat2)*math.sin((lon1-lon2)/2)**2
    return 2*6371*math.asin(math.sqrt(h))


def dms(value):
    d, m, s, direction = value.split()
    degrees = int(d) + int(m)/60 + float(s)/3600
    return -degrees if direction in ('S','W') else degrees


def coordinate(row):
    return (float(row['latitude']), float(row['longitude']))


def calculate():
    for name, expected in FROZEN.items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'Frozen input checksum mismatch: {name}')
    with (HERE/'published_operands.csv').open() as stream:
        published = list(csv.DictReader(stream))
    with (ROOT/'data/map_uganda_sites_frozen_20260905.csv').open() as stream:
        sites = list(csv.DictReader(stream))
    site_at = {(float(r['lat']), float(r['lon'])):r for r in sites}
    response = subprocess.run(['Rscript','--vanilla','-e',R_EXTRACT,str(ROOT/'cache/map_pr_uganda.rds')],
                              check=True, capture_output=True, text=True)
    raw = list(csv.DictReader(io.StringIO(response.stdout)))
    if (len(sites), len(site_at), len(raw), len(published)) != (57,57,9,3):
        raise ValueError('Unexpected size for the 57-site table or two source studies')
    output = []
    for row in published:
        name = row['subcounty']
        assay_rows = [r for r in raw if r['source']=='Nsobya' and r['site_name']==row['map_nsobya_name']]
        micro, = [r for r in assay_rows if r['method']=='Microscopy']
        rdt, = [r for r in assay_rows if r['method']=='RDT']
        other, = [r for r in raw if r['source']=='Wanzirah' and r['site_name'].split()[0]==name]
        fields = ('latitude','longitude','year_start','year_end','month_start','month_end','lower_age','upper_age','examined')
        if any(micro[k]!=rdt[k] for k in fields) or len(assay_rows)!=2:
            raise ValueError(f'Paired assay descriptors disagree in {name}')
        sampled = int(row['nsobya_samples'])
        positive = int(row['nsobya_microscopy_positive'])
        discordant = int(row['nsobya_microscopy_positive_rdt_negative'])
        double_positive = positive-discordant
        if (sampled,positive,double_positive)!=(int(micro['examined']),int(micro['positive']),int(rdt['positive'])):
            raise ValueError(f'Published counts do not match frozen microscopy and RDT rows for {name}')
        archived = coordinate(micro)
        reference = (dms(row['wanzirah_latitude_dms']),dms(row['wanzirah_longitude_dms']))
        older = coordinate(other)
        retained = site_at[archived]
        baseline = Fraction(positive+double_positive,2*sampled)
        if int(retained['examined'])!=2*sampled or abs(float(retained['prevalence'])-float(baseline))>1e-14:
            raise ValueError(f'Aggregated baseline or denominator disagrees for {name}')
        if distance(older,reference)>=.001:
            raise ValueError(f'Published and archived Wanzirah positions disagree by one metre or more for {name}')
        output.append(dict(subcounty=name,district=row['district'],map_nsobya_name=micro['site_name'],
            nsobya_map_site=int(retained['site']),wanzirah_map_site=int(site_at[older]['site']),
            nsobya_map_lat_lon=list(archived),wanzirah_map_lat_lon=list(older),wanzirah_published_lat_lon=list(reference),
            great_circle_km=distance(archived,reference),wanzirah_map_vs_reference_m=1000*distance(older,reference),
            paired_map_period=[int(micro[k]) for k in ('year_start','month_start','year_end','month_end')],
            paired_map_age_years=[float(micro['lower_age']),float(micro['upper_age'])],
            sample_n=sampled,microscopy_positive=positive,microscopy_positive_rdt_negative=discordant,
            map_rdt_positive=double_positive,merged_examinations=2*sampled,merged_baseline=str(baseline),
            microscopy_positive_fraction=str(Fraction(positive,sampled))))
    implicated = {p['nsobya_map_site'] for p in output}
    pairs = []
    for (ac,a),(bc,b) in itertools.combinations(site_at.items(),2):
        d = distance(ac,bc)
        w = int(a['examined'])*int(b['examined'])/max(.05,d)**2
        touched = int(a['site']) in implicated or int(b['site']) in implicated
        pairs.append((w,touched))
    total = math.fsum(w for w,touched in pairs)
    incident = math.fsum(w for w,touched in pairs if touched)
    sampled = sum(p['sample_n'] for p in output)
    mass = sum(int(s['examined']) for s in sites)
    return dict(frozen_input_sha256=FROZEN,pairs=output,all_unordered_pairs=len(pairs),
                incident_pairs=sum(t for w,t in pairs),all_pair_weight=total,incident_weight=incident,
                frozen_gravity_weight_incident_to_Nsobya_sites=incident/total,
                paired_sample_examinations=sampled,archived_total_assay_examinations=mass,
                examinations_counting_paired_assays_once=mass-sampled)


def compare(observed, expected, key='result'):
    if type(observed) is not type(expected):
        raise ValueError(f'Type changed at {key}')
    if isinstance(observed,dict):
        if observed.keys()!=expected.keys():
            raise ValueError(f'Fields changed at {key}')
        for k, v in observed.items():
            compare(v,expected[k],f'{key}.{k}')
    elif isinstance(observed,list):
        if len(observed)!=len(expected):
            raise ValueError(f'Array size changed at {key}')
        for i,(av,bv) in enumerate(zip(observed,expected)):
            compare(av,bv,f'{key}[{i}]')
    elif isinstance(observed,float):
        if not math.isclose(observed,expected,rel_tol=1e-12,abs_tol=1e-10):
            raise ValueError(f'Value changed at {key}: {observed} vs {expected}')
    elif observed!=expected:
        raise ValueError(f'Value changed at {key}: {observed} vs {expected}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='write recalculated JSON to this file instead of checking the deposited result')
    args = parser.parse_args()
    result = calculate()
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+'\n')
    else:
        compare(result,json.loads((HERE/'result.json').read_text()))
        print('Verified three paired-assay sites, 1,596 unordered gravity weights, and the recorded assay and position fields.')
