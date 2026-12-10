#!/usr/bin/env python3
"""Reproduce selected BMC results in a clean temporary copy; leave reference files untouched."""
import argparse
import json
import datetime as dt
import hashlib
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import tempfile
import time

sys.dont_write_bytecode=True
from compare_csv import compare
from compare_published import verify as verify_published

PKG = Path(__file__).resolve().parents[1]
PRIMARY_SETS = (
    'cluster-ladder', 'cluster-c0', 'cluster-panel', 'cluster-10km', 'cluster-50km',
    'site-10km', 'site-50km', 'site-independent',
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['tables', 'calibration', 'crossover', 'design', 'figures', 'primary', 'published-primary', 'build'])
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--byte-identical',action='store_true',help='require exact CSV bytes on full-file replays and exact PDF bytes for build')
    parser.add_argument('--primary-set',choices=PRIMARY_SETS,help='rerun one complete primary scenario file; by default all eight run')
    opts = parser.parse_args()
    if opts.primary_set and opts.mode not in ('primary','published-primary'): parser.error('--primary-set requires primary or published-primary')
    for rel,digest in json.loads((PKG/'bmc_reproduction/reference_sha256.json').read_text()).items():
        if not (PKG/rel).is_file() or sha(PKG/rel)!=digest:
            raise ValueError(f'frozen reference checksum mismatch: {rel}')
    if not 1 <= opts.workers <= (os.cpu_count() or 1):
        parser.error('workers must be between one and the local CPU count')
    with tempfile.TemporaryDirectory(prefix='crt-bmc-v2-') as name:
        work = (Path(name)/'package').resolve()
        def ignore(directory, names):
            return set(names) & {'.git','.DS_Store','__pycache__','validation','_reports','runs','superseded_build'}
        # Copy only the data and producers used by the published BMC analyses.
        for folder in ('cache','data','reframe_runs','supporting','figures','bmc_reproduction','manuscript_BMC'):
            shutil.copytree(PKG/folder, work/folder, ignore=ignore)
        for bib in PKG.glob('*.bib'):
            shutil.copy2(bib, work/bib.name)
        runbase = work/'reframe_runs'
        env = dict(os.environ, PKG=str(work), P=str(work), CCR_CACHE=str(work/'cache'),
                   CCR_OUT=name, CCR_CORES=str(opts.workers), OMP_NUM_THREADS='1',
                   VECLIB_MAXIMUM_THREADS='1', OPENBLAS_NUM_THREADS='1', TZ='UTC')
        def run(args, cwd, extra=None, capture=None):
            start=time.monotonic(); print(dt.datetime.now(dt.timezone.utc).isoformat(), ' '.join(map(str,args)), flush=True)
            with tempfile.TemporaryFile() as logs, tempfile.TemporaryFile() as warnings:
                result=subprocess.run(args,cwd=cwd,env={**env,**(extra or {})},stdout=logs,stderr=warnings)
                logs.seek(0); data=logs.read(); warnings.seek(0); messages=warnings.read()
            if result.returncode:
                raise RuntimeError((data+messages).decode(errors='replace')[-8000:])
            if capture:
                capture.write_bytes(data)
                if messages: print(messages.decode(errors='replace').strip(),file=sys.stderr)
            print(' elapsed seconds %.2f' % (time.monotonic()-start),flush=True)
        def check(output, reference=None, continuous_fields=()):
            ref=reference or PKG/output.relative_to(work)
            if not output.is_file() or not ref.is_file(): raise FileNotFoundError(f'missing result {ref.name}')
            if sha(output)==sha(ref):
                print(f' MATCH bytes {sha(ref)} {ref.relative_to(PKG)}',flush=True)
            elif not opts.byte_identical and ref.name.endswith(('.csv','.csv.gz')):
                largest=compare(output,ref,continuous_fields)
                print(f' MATCH numeric max_abs={largest:.4g} {ref.relative_to(PKG)}',flush=True)
            else: raise ValueError(f'regenerated result differs: {ref.relative_to(PKG)}')
        def r(script, cwd=runbase, args=(), **kw):
            run(['Rscript','--vanilla',script,*map(str,args)],cwd,**kw)
        def calibration():
            folder = runbase / 'stronger_designs/calibration'
            generated = Path(name) / 'calibration-results'
            r('run.R', folder, ['production', generated])
            continuous = {
                'geometry.csv': {'mean_saturated_exposure'},
                'latent_variance.csv': {'mean_latent_true_variance', 'mean_latent_ordinary_variance', 'ratio'},
                'rates.csv': {'delta'},
                'table.tex': set(),
            }
            for filename, fields in continuous.items():
                check(generated / filename, PKG / 'reframe_runs/stronger_designs/calibration' / filename, fields)

        if opts.mode=='tables':
            outputs=runbase/'additional_files_numbers/out'; expected=list(outputs.glob('*.csv'))+list(outputs.glob('*.tex'))
            expected+=list((runbase/'zero_effect').glob('*.csv'))+list((runbase/'zero_effect').glob('*.tex'))
            for path in expected: path.unlink()
            r('additional_files_numbers/check_conditional_estimand.R'); r('zero_effect/extract.R')
            for stem in ('af1_numbers','af2_numbers','af3_numbers','af4_tilt','af4_numbers'):
                r(f'additional_files_numbers/{stem}.R')
            report=runbase/'results_numbers/results_numbers_output.txt'; report.unlink()
            r('results_numbers/results_numbers.R',capture=report)
            for out in expected+[report]: check(out)
            calibration()
        elif opts.mode=='calibration':
            calibration()
        elif opts.mode=='crossover':
            folder=runbase/'crossover_check'; hashes={}
            for line in (folder/'replay_expected.sha256').read_text().splitlines():
                digest, file = line.split(); hashes[file]=digest; (folder/file).unlink(missing_ok=True)
            for line in (folder/'sources_sha256.txt').read_text().splitlines():
                digest,file=line.split()
                if sha(folder/file)!=digest: raise ValueError(f'crossover source mismatch {file}')
            r('run.R',folder,['validation']); r('run.R',folder,['production',200,100,opts.workers]); r('summarise.R',folder,['production']); r('denominator.R',folder)
            for file,digest in hashes.items():
                if sha(folder/file)==digest:
                    print(' MATCH bytes',digest,file)
                elif opts.byte_identical: raise ValueError(f'crossover mismatch {file}')
                else:
                    ref=PKG/'reframe_runs/crossover_check'/file
                    if not ref.is_file(): ref=ref.with_suffix(ref.suffix+'.gz')
                    check(folder/file,ref)
        elif opts.mode in ('figures','design'):
            scratch=Path(name)/'figure-output'; scratch.mkdir(); cache=Path(name)/'figure-cache'; cache.mkdir()
            for file in ('map_pr_uganda.rds','map_elev.rds'): shutil.copy2(work/'cache'/file,cache/file)
            r('bmc_reproduction/rebuild_design.R',work,[work],extra={'CCR_CACHE':str(cache),'CCR_OUT':str(scratch),'CCR_FIGS':str(scratch)})
            design_log=scratch/'design_check.txt'
            r('bmc_reproduction/check_design.R',work,[work,cache,scratch],capture=design_log)
            print(design_log.read_text(),end='')
            if opts.mode=='design' and not opts.byte_identical:
                print('Completed',opts.mode,dt.datetime.now(dt.timezone.utc).isoformat()); return
            if opts.mode=='figures':
                for f in ('composite_boxplot_MAP.png','metric_tradeoffs_heatmap_MAP.png','optimization_profile_MAP.png'):
                    check(scratch/f,PKG/'figures'/f)
            for f in ('ds_foundation.rds','ds_results.rds'): check(cache/f,PKG/'cache'/f)
            check(scratch/'PROPOSED_design_selection_MAP.csv', PKG/'supporting/PROPOSED_design_selection_MAP.csv')
            if opts.mode=='figures':
                r('bmc_reproduction/terrain_figure.R',work,[work,scratch]); check(scratch/'PROPOSED_map_vignette_3D_figure.png',PKG/'figures/map_directed_3D_uganda.png')
        elif opts.mode in ('primary','published-primary'):
            scratch=Path(name)/'generated'; scratch.mkdir()
            sets = (opts.primary_set,) if opts.primary_set else PRIMARY_SETS
            for scenario in sets:
                print(' PRIMARY SET', scenario, flush=True)
                settings={'CCR_OUT':str(scratch)}
                if scenario.startswith('cluster-'):
                    kind=scenario.removeprefix('cluster-')
                    spatial=kind.endswith('km')
                    km=kind.removesuffix('km') if spatial else 'none'
                    var='spatial' if spatial else 'site'
                    cells='spatial' if spatial else kind
                    settings.update(NREP='1500',CCR_VARSTRUCT=var,CCR_CELLS=cells,CCR_RANGE_KM=km if spatial else 'NA')
                    name=f'step4_cluster_{var}_{cells}_range{km}_nrep1500.csv'
                    reference=PKG/'reframe_runs/step4/out'/name
                    if opts.mode=='published-primary':
                        r('bmc_reproduction/published_step4.R',work,[work],extra=settings)
                    else:
                        r('step4/icc_objectives_step4.R',extra=settings)
                elif scenario=='site-independent':
                    name='PROPOSED_icc_site_MAP.csv'; reference=PKG/'supporting'/name
                    settings['NREP']='1000'
                    r('supporting/PROPOSED_icc_site_MAP.R',work,extra=settings)
                else:
                    km=scenario.removeprefix('site-').removesuffix('km')
                    name=f'step2_site_spatial_spatial_range{km}_nrep1000.csv'
                    reference=PKG/'reframe_runs/step2/out'/name
                    settings.update(NREP='1000',CCR_VARSTRUCT='spatial',CCR_CELLS='spatial',CCR_RANGE_KM=km)
                    r('step2/icc_site_step2.R',extra=settings)
                if opts.mode=='published-primary':
                    count,fields,diff=verify_published(scratch/name,reference,scenario.startswith('cluster-'),opts.byte_identical)
                    print(f' MATCH published {count} rows, max floating discrepancy {diff:.4g}; '+','.join(fields),flush=True)
                else:
                    check(scratch/name,reference)
        else:
            paper=work/'manuscript_BMC'; extra=paper/'additional_files'
            lens=Path(name)/'tex-recorder';lens.mkdir()
            for program in ('pdflatex','lualatex'):
                exe=shutil.which(program)
                if not exe: raise RuntimeError(f'missing tool {program}')
                wrapper=lens/program;wrapper.write_text('#!/bin/sh\nexec '+shlex.quote(exe)+' -recorder "$@"\n');wrapper.chmod(0o755)
            env['PATH']=str(lens)+os.pathsep+env['PATH']
            for junk in ('*.pdf','*.aux','*.bbl','*.blg','*.out','*.log'):
                for product in paper.rglob(junk): product.unlink()
            run(['python3','-I','make_verified_bib.py',work],paper)
            check(paper/'BMC_verified_references.bib')
            run(['python3','make_bmc_bib.py',work],paper); run(['python3','make_sn_version.py',paper],paper)
            check(paper/'CRT_BMC_references.bib'); check(paper/'CRT_BMC_manuscript_sn.tex')
            run(['zsh','build_sn.zsh'],paper)
            for src in sorted(extra.glob('AF*.tex')): run(['zsh','build_af.zsh',src.stem],extra)
            for pdf in [paper/'CRT_BMC_manuscript_sn.pdf',*sorted(extra.glob('AF*.pdf'))]:
                produced=subprocess.check_output(['pdftotext','-layout',pdf,'-']); ref=PKG/pdf.relative_to(work)
                if produced!=subprocess.check_output(['pdftotext','-layout',ref,'-']): raise ValueError(f'PDF text mismatch: {pdf.name}')
                print(' MATCH PDF text', pdf.name, hashlib.sha256(produced).hexdigest())
                for label,doc in [('built',pdf),('reference',ref)]:
                    out=Path(name)/label/pdf.stem; out.mkdir(parents=True)
                    subprocess.run(['pdftoppm','-scale-to','750','-png',doc,out/'page'],check=True)
                built=sorted((Path(name)/'built'/pdf.stem).glob('page-*.png')); published=sorted((Path(name)/'reference'/pdf.stem).glob('page-*.png'))
                if not built or len(built)!=len(published) or any(sha(a)!=sha(b) for a,b in zip(built,published)):
                    raise ValueError(f'page render mismatch: {pdf.name}')
                print(' MATCH PDF page renders',pdf.name,len(built))
                if sha(pdf)==sha(ref):
                    print(' MATCH PDF bytes',sha(pdf),pdf.name)
                elif opts.byte_identical:
                    raise ValueError(f'whole PDF bytes differ: {pdf.name}')
                else:
                    print(' Different PDF file bytes under this toolchain:',pdf.name)
            loaded=set()
            for fls in paper.rglob('*.fls'):
                for entry in fls.read_text(errors='replace').splitlines():
                    if not entry.startswith('INPUT '): continue
                    path=(fls.parent/entry[6:]).resolve()
                    if work in path.parents and path.suffix not in ('.bbl','.aux','.out'):
                        rel=path.relative_to(work);loaded.add(str(rel))
                        if not (PKG/rel).is_file(): raise ValueError(f'typeset input absent from reference package: {rel}')
            required={'manuscript_BMC/CRT_BMC_manuscript_sn.tex','manuscript_BMC/sn-jnl.cls','figures/map_directed_3D_uganda.png',
                      'reframe_runs/zero_effect/site_rejections.tex','reframe_runs/crossover_check/crossover_ranges_table.tex',
                      'reframe_runs/stronger_designs/calibration/table.tex'}
            required.update(str(f.relative_to(work)) for f in extra.glob('AF*.tex'))
            if not required <= loaded: raise ValueError(f'TeX recorder coverage missing: {sorted(required-loaded)}')
            for path in sorted(loaded): print(' LOCAL TEX INPUT',path)
        print('Completed', opts.mode, dt.datetime.now(dt.timezone.utc).isoformat())


if __name__=='__main__':
    main()
