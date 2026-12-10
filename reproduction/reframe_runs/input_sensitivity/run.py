"""Fixed-pool source-input sensitivities for the 57-coordinate crossover.
Run python3 run.py control|smear|mass|both benchmark|production [workers].
The original driver performs its own literal lm and exposure checks for each run.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

here = Path(__file__).resolve().parent
reference = here.parent / 'crossover_check'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('scenario', choices=['control', 'smear', 'mass', 'both'])
parser.add_argument('mode', choices=['benchmark', 'production'])
parser.add_argument('workers', type=int, default=2, nargs='?')
args = parser.parse_args()
out = here / args.scenario
out.mkdir(exist_ok=True)
hashes = {
    'run.R': '18c9f4cd65f20882d30fa56d684d4f1fb9d1959000dd6e6750f9128d27669c1a',
    'direct.cpp': 'afb8852bb27edc0b7dd33381fe4b85668162097947e9cbd179b54227a27e96df',
    'summarise.R': '049884a7e1475bd11251bd363213058fe9a12ab5db90700d9a436fe99d8fed7f',
}
for name, expected in hashes.items():
    assert hashlib.sha256((reference / name).read_bytes()).hexdigest() == expected, name
anchor = 'arm <- unname(cbind(S$A, C$A_ds))'
original = (reference / 'run.R').read_text()
assert original.count(anchor) == 1
inject = (here / 'inputs.R').read_text()
with tempfile.TemporaryDirectory(prefix='crt-g4-') as td:
    sandbox = Path(td)
    run = sandbox / 'reframe_runs' / 'crossover_check'
    run.mkdir(parents=True)
    (sandbox / 'cache').symlink_to(here.parents[1] / 'cache')
    for name in ['step2', 'step4']:
        (run.parent / name).symlink_to(here.parent / name)
    (run / 'direct.cpp').write_bytes((reference / 'direct.cpp').read_bytes())
    (run / 'run.R').write_text(original.replace(anchor,inject + '\n' + anchor))
    env = dict(os.environ, CRT_INPUT_SCENARIO=args.scenario)
    size, batches = (200, 100) if args.mode == 'production' else (16, 4)
    with (out / (args.mode + '.log')).open('w') as log:
        subprocess.run(['/usr/bin/time', '-l', 'Rscript','--vanilla','run.R',args.mode,
                        str(size),str(batches),str(args.workers)],cwd=run,stdout=log,
                       stderr=subprocess.STDOUT,env=env,check=True)
    data = run / (args.mode + '_batches.csv')
    digest = hashlib.sha256(data.read_bytes()).hexdigest()
    if args.scenario == 'control' and args.mode == 'production':
        with gzip.open(reference / 'production_batches.csv.gz','rb') as prior:
            assert hashlib.sha256(prior.read()).hexdigest() == digest
    if args.mode == 'production':
        with (out / 'summary.log').open('w') as log:
            subprocess.run(['Rscript','--vanilla',str(reference/'summarise.R'),'production'],
                           cwd=run,stdout=log,stderr=subprocess.STDOUT,check=True)
        for name in ['crossing_brackets.csv','paired_comparisons.csv','design_performance.csv']:
            shutil.copyfile(run / name,out / name)
        with data.open('rb') as src, (out/'production_batches.csv.gz').open('wb') as dst:
            with gzip.GzipFile(filename='',mode='wb',fileobj=dst,mtime=0) as zipped:
                shutil.copyfileobj(src,zipped)
    (out / (args.mode + '_batch_sha256.txt')).write_text(digest + '\n')
