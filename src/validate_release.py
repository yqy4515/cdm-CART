"""Coverage, integration regression and new appendix convergence checks."""
from pathlib import Path
import argparse,json,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
def main(out,N,graphs):
    out=Path(out);checks={};ref=ROOT/'reference_results'
    files=list((out/'core/results').glob('*.csv'));maxdiff=0
    for f in files:
        r=ref/'core/results'/f.name
        if not r.exists():continue
        a=pd.read_csv(f);b=pd.read_csv(r);pd.testing.assert_frame_equal(a,b,check_exact=False,atol=1e-10,rtol=1e-10)
        for c in a.select_dtypes(include=np.number):
            aa=a[c].to_numpy();bb=b[c].to_numpy();mask=np.isfinite(aa)&np.isfinite(bb);finite=np.abs(aa[mask]-bb[mask])
            if len(finite):maxdiff=max(maxdiff,float(finite.max()))
    checks['core_reference_csvs']=len(files);checks['core_max_abs_difference']=maxdiff
    mf=pd.read_csv(out/'submission/evidence_manifest.csv');assert mf.id.is_unique
    for r in mf.to_dict('records'):assert (out/r['output']).is_file(),r
    assert (mf.kind=='figure').sum()==16 and (mf.kind=='table').sum()==11
    checks['figure_count']=16;checks['table_count']=11
    rb=out/'robustness';nodes=pd.read_csv(rb/'network_node_all.csv');assert len(nodes)==3*graphs*11
    checks['node_rows']=len(nodes)
    if N==4096:
        for f in rb.glob('*.csv'):
            r=ref/'robustness'/f.name
            if r.exists():pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(r),check_exact=False,atol=1e-10,rtol=1e-10)
        checks['repaired_csv_regression']='passed at 1e-10 absolute/relative tolerance'
    for seed in [813,1813]:
        d=pd.read_csv(rb/f'sobol_samples_N{N}_s{seed}.csv');assert len(d)==N*11;assert not d.empty_success.any()
    sys.path.insert(0,str(ROOT/'src'));from appendices import sensitivity
    half,_=sensitivity(.25);full=pd.read_csv(out/'appendices/sensitivity_definitions.csv');error=float(np.max(abs(half.lower-full.lower)));assert error<=.00390625+1e-12
    checks['new_definition_sensitivity_half_dt_max_lower_difference']=error
    rr=ROOT/'verification/R_sensitivity_reference.csv'
    if rr.exists():
        r=pd.read_csv(rr);np.testing.assert_allclose(r.lower,full.lower,atol=1e-12,rtol=0);assert r.monotone.tolist()==full.monotone.tolist();checks['new_C1_original_R_comparison']='all 11 lower endpoints and monotonicity flags agree'
    assert (ROOT/'src/core/paper1_model.py').read_bytes()==(ROOT/'src/robustness/paper1_model.py').read_bytes()
    checks['duplicated_core_equations_identical']=True;checks['status']='passed'
    (out/'release_validation.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks,indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--N',type=int,default=4096);ap.add_argument('--graphs',type=int,default=12);a=ap.parse_args();main(a.out,a.N,a.graphs)
