"""Fresh, complete reproduction. No cached result is read to generate an experiment."""
from pathlib import Path
import argparse,subprocess,sys,os,json,time,hashlib,platform,importlib.metadata
ROOT=Path(__file__).resolve().parent

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,default=ROOT/'rerun');ap.add_argument('--quick',action='store_true',help='Pipeline smoke test: Sobol N=256, one graph/family; NOT paper estimates. Core unchanged.');a=ap.parse_args()
    out=a.out.resolve()
    if out.exists() and any(out.iterdir()):raise SystemExit('Choose an empty output directory: cached and fresh results must not be mixed.')
    out.mkdir(parents=True,exist_ok=True);(out/'logs').mkdir();start=time.time();stages=[]
    os.environ.setdefault('MPLCONFIGDIR',str(out/'.mplconfig'));os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ['PYTHONHASHSEED']='0'
    N=256 if a.quick else 4096;graphs=1 if a.quick else 12
    def call(name,script,*args):
        t=time.time();print(name,flush=True)
        with (out/'logs'/f'{name}.log').open('w') as f:subprocess.run([sys.executable,str(ROOT/script),*map(str,args)],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True,env=os.environ)
        stages.append(dict(stage=name,seconds=round(time.time()-t,3)))
    call('01_core','src/core/run_all.py','--out',out/'core')
    os.environ['PAPER1_R_TEST_ARTIFACTS']=str(out/'core')
    call('02_model_tests','src/core/tests/test_model.py')
    call('03_R_figure_tests','src/core/tests/test_r_figures.py')
    call('04_repair_validation','src/robustness/validate_repair.py')
    call('05_appendices','src/appendices.py','--core',out/'core','--out',out/'appendices')
    for seed in [813,1813]:call(f'06_sobol_{seed}','src/robustness/sobol_repaired.py','--N',N,'--seed',seed,'--out',out/'robustness')
    call('07_network','src/robustness/network_repaired.py','--graphs',graphs,'--out',out/'robustness')
    call('08_robustness_figures','src/robustness/summarize_results.py','--N',N,'--out',out/'robustness')
    call('09_assemble','src/assemble.py','--out',out,'--N',N,'--graphs',graphs)
    call('09b_publication_figures','src/finalize_figures.py',out)
    call('10_validate_release','src/validate_release.py','--out',out,'--N',N,'--graphs',graphs)
    meta=dict(mode='smoke' if a.quick else 'full',N=N,graphs_per_family=graphs,python=sys.version,platform=platform.platform(),versions={n:importlib.metadata.version(n) for n in ['numpy','scipy','pandas','matplotlib','networkx','SALib']},elapsed_seconds=time.time()-start,stages=stages)
    (out/'run_metadata.json').write_text(json.dumps(meta,indent=2))
    hashes={str(f.relative_to(out)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(out.rglob('*')) if f.is_file() and '.mplconfig' not in f.parts and f.name!='manifest.json'}
    (out/'manifest.json').write_text(json.dumps(hashes,indent=2));print('PASS: complete fresh reproduction',out,flush=True)
if __name__=='__main__':main()
