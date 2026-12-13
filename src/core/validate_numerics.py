"""Numerical audit of the retained results; not an empirical validation."""
from pathlib import Path
import argparse,json,time
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from paper1_model import Model,baseline,changed,integrate,shock_states

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--artifacts',type=Path,default=Path(__file__).resolve().parent/'artifacts')
    parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'validation');args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True);csv=args.artifacts/'results';checks=[];p=baseline();m=Model(p)
    def record(name,passed,**extra): checks.append(dict(check=name,passed=bool(passed),**extra));print(name,passed,flush=True)
    old=pd.read_csv(csv/'formation_slice.csv');y=old[['initial_M','initial_O','initial_R','initial_e']].values
    fine=integrate(m,y,2000,.05,sample_dt=1.)
    labels=np.where(fine['recovered'],'near_high',np.where(fine['near_low'],'near_low','unresolved'))
    diff=float(np.max(np.abs(fine['final']-old[['final_M','final_O','final_R','final_e']].values)))
    record('formation_dt_halving',np.all(labels==old.classification.values) and diff<1e-5,
           changed_labels=int((labels!=old.classification.values).sum()),max_final_state_difference=diff)
    old=pd.read_csv(csv/'shock_metrics.csv');y,_=shock_states(m,old.magnitude.values,[1,1,1,1]);r=integrate(m,y,1000,.05,sample_dt=1.)
    recerr=float(np.nanmax(np.abs(r['recovery_time']-old.recovery_time.values)))
    record('shock_dt_halving',np.all(r['recovered']==old.recovered.values) and recerr<=.100001,
           max_recovery_time_difference=recerr,max_min_e_difference=float(np.max(abs(r['min_e']-old.min_e.values))))
    prows=[]
    for row in pd.read_csv(csv/'policy_response.csv').to_dict('records'):
        if row['status']!='bracketed':continue
        mm=Model(changed(p,P=row['P']));y,_=shock_states(mm,[row['lower'],row['upper']],[1,1,1,1])
        r=integrate(mm,y,1000,.05,sample_dt=1.)
        ok=r['recovered']&(r['min_e']>=.5-1e-12)&mm.endpoints()['high_stable']
        prows.append(dict(P=row['P'],lower_success=bool(ok[0]),upper_success=bool(ok[1]),
                          lower=row['lower'],upper=row['upper'],width=row['upper']-row['lower']))
    pd.DataFrame(prows).to_csv(args.out/'policy_brackets_dt_half.csv',index=False)
    record('policy_brackets_dt_halving',all(r['lower_success'] and not r['upper_success'] for r in prows),n=len(prows))
    # Two different solvers at identical output times, including a long transient.
    sols=[]
    for label,y0 in [('formation',[.075,.075,.075,.5]),('heavy_shock',list(m.high-.83))]:
        T=1000.;t=np.arange(0,T+1,1.)
        rk=integrate(m,y0,T,.1,sample_dt=1.)
        sol=solve_ivp(lambda t,y:m.rhs(y),(0,T),y0,method='DOP853',rtol=1e-11,atol=1e-13,t_eval=t)
        err=float(np.max(abs(sol.y.T-rk['trajectory'][:,0,:])))
        sols.append(dict(scenario=label,success=sol.success,max_state_difference=err))
    pd.DataFrame(sols).to_csv(args.out/'independent_solver.csv',index=False)
    record('independent_adaptive_solver',all(s['success'] and s['max_state_difference']<2e-5 for s in sols),scenarios=sols)
    # Sensitivity of a finite observation window is reported, not treated as a bug.
    rows=[]
    for P in [.075,.1,.175,.8]:
        mm=Model(changed(p,P=P));yy,_=shock_states(mm,[.25],[1,1,1,1]);r=integrate(mm,yy,2000,.1,sample_dt=1.,checkpoints=[1000.,2000.])
        for T,s in r['snapshots'].items():rows.append(dict(P=P,shock=.25,horizon=T,near_high=bool(s['high'][0]),near_low=bool(s['low'][0])))
    pd.DataFrame(rows).to_csv(args.out/'observation_window_sensitivity.csv',index=False)
    record('domain_violation_not_hidden',fine['max_domain_violation']<=1e-8,max_violation=fine['max_domain_violation'])
    (args.out/'numerical_checks.json').write_text(json.dumps(checks,indent=2))
    if not all(c['passed'] for c in checks):raise SystemExit('Numerical checks failed: inspect report')
    print('ALL NUMERICAL CHECKS PASSED',flush=True)
if __name__=='__main__':main()
