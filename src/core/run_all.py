"""Regenerate all retained Paper 1 CSVs and figures; no R installation required."""
from pathlib import Path
import argparse, hashlib, json, time, platform, sys
import numpy as np
import pandas as pd
from scipy.stats import qmc
from paper1_model import Model, baseline, changed, mixing_random, integrate, shock_states, summarize_threshold, ROLES

HERE=Path(__file__).resolve().parent
BOUNDS={'delta':(1.4,2.6),'kappa':(.1,.6),'b':(0,.05),'psi_scale':(.7,1.3),'cost_scale':(.8,1.2),
        'rho':(.7,1.3),'gamma':(.35,.7),'theta':(.5,.9),'mu':(.5,.8)}
DIRECTIONS={'M_only':[1,0,0,0],'O_only':[0,1,0,0],'R_only':[0,0,1,0],
            'environment':[0,0,0,1],'cooperation':[1,1,1,0],'joint':[1,1,1,1],
            'M_environment':[1,0,0,1],'O_environment':[0,1,0,1]}
DEFAULT=dict(dt=.1,formation_T=2000.,shock_T=1000.,epsilon=.02,dwell=20.,sample_dt=1.,
             safety_line=.5,seed=813,lhs_n=400,basin_n=17,threshold_grid_n=41,refine_steps=10,
             threshold_semantics='finite-window safe return; grid monotonicity checked; bracket resolution is not a proof',
             shock_semantics='instantaneous feasible additive loss from exact high equilibrium; no pre-run or clipping')

def write_manifest(out):
    out=Path(out)
    files=[f for f in out.rglob('*') if f.is_file() and f.name not in ['manifest.json','run_metadata.json']]
    (out/'manifest.json').write_text(json.dumps({str(f.relative_to(out)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(files)},indent=2))

class Experiment:
    def __init__(self,out,config):
        self.out=Path(out);self.csv=self.out/'results';self.csv.mkdir(parents=True,exist_ok=True)
        self.c=config;self.log=[];self.started=time.monotonic()
    def save(self,name,rows):
        df=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
        df.to_csv(self.csv/(name+'.csv'),index=False,float_format='%.17g')
    def progress(self,s):
        print(s,flush=True);self.log.append(dict(stage=s,elapsed_seconds=round(time.monotonic()-self.started,3)))
    def run(self,m,y,T,checkpoints=()):
        return integrate(m,y,T,self.c['dt'],self.c['epsilon'],self.c['dwell'],self.c['sample_dt'],checkpoints)
    def traces(self,res,labels,extra=None):
        rows=[]
        for j,label in enumerate(labels):
            for i,t in enumerate(res['times']):
                rows.append(dict(series=label,time=t,**dict(zip(['M','O','R','e'],res['trajectory'][i,j])),**(extra or {})))
        return rows
    def metrics(self,res,labels):
        return [dict(series=s,min_e=res['min_e'][i],recovered=bool(res['recovered'][i]),
                     near_low=bool(res['near_low'][i]),recovery_time=res['recovery_time'][i],
                     residual=res['residual'][i],**dict(zip(['final_M','final_O','final_R','final_e'],res['final'][i]))) for i,s in enumerate(labels)]
    def threshold(self,m,direction,tag):
        _,upper=shock_states(m,[0],direction)
        grid=np.linspace(0,upper,self.c['threshold_grid_n'])
        # Include the analytic safety ceiling as a check, not as an assumed answer.
        if direction[3]>0:
            bound=(m.eH-self.c['safety_line'])/direction[3]
            if 0<bound<upper:grid=np.unique(np.r_[grid,bound])
        allrows=[]
        def evaluate(values,phase):
            y,_=shock_states(m,values,direction);r=self.run(m,y,self.c['shock_T'])
            target_stable=m.endpoints()['high_stable']
            ok=(r['min_e']>=self.c['safety_line']-1e-12)&r['recovered']&target_stable
            for i,v in enumerate(values):
                allrows.append(dict(test=tag,phase=phase,P=m.p['P'],magnitude=v,success=bool(ok[i]),
                    high_target_stable=target_stable,min_e=r['min_e'][i],recovered=bool(r['recovered'][i]),
                    recovery_time=r['recovery_time'][i],residual=r['residual'][i]))
            return ok
        ok=evaluate(grid,'grid');ans=summarize_threshold(grid,ok)
        if ans['status']=='bracketed':
            lo,hi=ans['lower'],ans['upper']
            for _ in range(self.c['refine_steps']):
                mid=(lo+hi)/2
                if evaluate([mid],'refinement')[0]:lo=mid
                else:hi=mid
            ans.update(lower=lo,upper=hi)
        ans.update(test=tag,P=m.p['P'],feasible_upper=upper,grid_points=len(grid),
                   analytic_immediate_ceiling=(m.eH-self.c['safety_line'])/direction[3] if direction[3]>0 else np.nan)
        return ans,allrows

    def execute(self):
        p=baseline();m=Model(p);em=m.endpoints();th,ph,bn=m.maintenance()
        self.progress('01 baseline, parameters and corner stability')
        self.save('baseline',[dict(role=a,eL=m.eL,eH=m.eH,C=m.C,Q_ref=p['Q_ref'],low_margin=em['low_margin'][i],
                                   high_margin=em['high_margin'][i],P_H_role=th[i],P_H=ph,binding_role=bn) for i,a in enumerate(ROLES)])
        par={k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in p.items()}
        (self.out/'parameters.json').write_text(json.dumps(par,indent=2))
        corners=[]
        from itertools import product
        for x in product([0.,1.],repeat=3):
            e=m.env_root(float(m.A(x)));y=np.r_[x,e];eig=np.linalg.eigvals(m.jacobian(y))
            corners.append(dict(corner=''.join(str(int(v)) for v in x),e=e,max_real_eigen=float(eig.real.max()),
                                stable=bool(eig.real.max()<-1e-10),residual=float(np.abs(m.rhs(y)).max())))
        self.save('corners',corners)

        self.progress('02 structure/output experiment (fixed population and role resources)')
        structural=[];curves=[]
        for name,d in [('Baseline',[12,8,4]),('Manager degree 8',[8,8,4]),('Resident hubs',[4,8,12])]:
            q=changed(p,degree=np.array(d,float));q['Omega']=mixing_random(q['nu'],q['degree']);m1=Model(q)
            x=np.array([.2,.5,.5]); tt,pp,bb=m1.maintenance()
            structural.append(dict(scenario=name,degree_M=d[0],degree_O=d[1],degree_R=d[2],C=m1.C,H=float(m1.H(x)),
                                   A=float(m1.A(x)),headcount=float(q['nu']@x),P_H=pp,binding_role=bb))
            for f in np.linspace(0,1,101):curves.append(dict(scenario=name,common_x=f,A=float(m1.A(np.full(3,f))),C=m1.C))
        self.save('structure_summary',structural);self.save('structure_curves',curves)

        self.progress('03 initial-condition slice and finite seeding')
        grid=np.linspace(.05,.95,self.c['basin_n'])
        y=np.array([[x,x,x,e] for e in grid for x in grid])
        checks=[100.,200.,500.,1000.,1500.,2000.]
        r=self.run(m,y,self.c['formation_T'],checks)
        rows=[]
        for i,z in enumerate(y):
            lab='near_high' if r['recovered'][i] else 'near_low' if r['near_low'][i] else 'unresolved'
            rows.append(dict(initial_M=z[0],initial_O=z[1],initial_R=z[2],initial_e=z[3],classification=lab,
                residual=r['residual'][i],**dict(zip(['final_M','final_O','final_R','final_e'],r['final'][i]))))
        self.save('formation_slice',rows)
        self.save('formation_window_check',[dict(horizon=t,n=len(y),near_high=int(s['high'].sum()),near_low=int(s['low'].sum()),
                   unresolved=int((~(s['high']|s['low'])).sum()),high_share=float(s['high'].mean())) for t,s in r['snapshots'].items()])
        rep=self.run(m,[[.075,.075,.075,.5],[.141,.141,.141,.5]],self.c['formation_T'])
        self.save('formation_trajectories',self.traces(rep,['x0=0.075','x0=0.141']))
        eta=np.linspace(0,.99,34); repairs=[0,.25,.5,1.]
        yy=np.array([[.01+s]*3+[m.eL+h*(m.eH-m.eL)] for h in repairs for s in eta])
        rr=self.run(m,yy,self.c['formation_T']);seedrows=[];seedsummary=[]
        for j,h in enumerate(repairs):
            oo=rr['recovered'][j*len(eta):(j+1)*len(eta)]
            good=np.flatnonzero(oo); first=int(good[0]) if len(good) else None
            seedsummary.append(dict(repair_fraction=h,e0=m.eL+h*(m.eH-m.eL),
                first_success_seed=eta[first] if first is not None else np.nan,
                preceding_tested_failure=eta[first-1] if first is not None and first>0 else np.nan,
                nondecreasing_success=bool(np.all(np.diff(oo.astype(int))>=0)),grid_step=float(eta[1]-eta[0])))
            for i,s in enumerate(eta):seedrows.append(dict(repair_fraction=h,seed=s,initial_common_x=.01+s,success=bool(oo[i])))
        self.save('seed_repair_trials',seedrows);self.save('seed_repair_summary',seedsummary)

        self.progress('04 role maintenance envelope')
        rows=[]
        for k in np.linspace(0,1,61):
            mk=Model(changed(p,kappa=float(k)));tt,pp,bb=mk.maintenance()
            for a,t in zip(ROLES,tt):rows.append(dict(kappa=k,role=a,threshold=t,system=pp,binding_role=bb))
        self.save('maintenance_envelope',rows)

        self.progress('05 finite shocks and policy response')
        mags=[.25,.45,.83]; yy,_=shock_states(m,mags,DIRECTIONS['joint']);r=self.run(m,yy,self.c['shock_T'])
        labels=[f'joint loss {v:.2f}' for v in mags]
        self.save('shock_trajectories',self.traces(r,labels))
        self.save('shock_metrics',[dict(**row,magnitude=s,safe=bool(row['min_e']>=self.c['safety_line']-1e-12)) for row,s in zip(self.metrics(r,labels),mags)])
        responses=[];trials=[]
        for P in [.05,.075,.1,.175,.25,.4,.6,.8,1.]:
            self.progress(f'   policy P={P}')
            mm=Model(changed(p,P=P));ans,rr=self.threshold(mm,DIRECTIONS['joint'],f'policy_{P}')
            y,_=shock_states(mm,[.25],DIRECTIONS['joint']);rz=self.run(mm,y,self.c['shock_T'])
            row=dict(**ans,fixed_shock=.25,fixed_shock_recovered=bool(rz['recovered'][0]),
                fixed_shock_safe=bool(rz['min_e'][0]>=self.c['safety_line']-1e-12),
                fixed_shock_recovery_time=rz['recovery_time'][0],high_target_stable=mm.endpoints()['high_stable'])
            responses.append(row);trials.extend(rr)
        self.save('policy_response',responses)
        directional=[]
        for name,v in DIRECTIONS.items():
            self.progress(f'   direction {name}')
            a,rr=self.threshold(m,v,name);directional.append(a);trials.extend(rr)
        self.save('directional_thresholds',directional);self.save('threshold_trials',trials)

        self.progress('06 parameter neighbourhood (400 LHS draws, no Sobol)')
        names=list(BOUNDS);U=qmc.LatinHypercube(d=len(names),seed=self.c['seed']).random(self.c['lhs_n'])
        rows=[]
        for i,u in enumerate(U):
            vals={k:BOUNDS[k][0]+u[j]*(BOUNDS[k][1]-BOUNDS[k][0]) for j,k in enumerate(names)}
            q=changed(p,delta=vals['delta'],kappa=vals['kappa'],b=np.full(3,vals['b']),
                      psi=p['psi']*vals['psi_scale'],cost=p['cost']*vals['cost_scale'],
                      **{k:vals[k] for k in ['rho','gamma','theta','mu']})
            row=dict(draw=i,**vals,**{'u_'+k:u[j] for j,k in enumerate(names)})
            try: mm=Model(q)
            except ValueError as exc:
                if 'mu*C' not in str(exc):raise
                row.update(regime='inadmissible',reason=str(exc));rows.append(row);continue
            ep=mm.endpoints();tt,pp,bb=mm.maintenance()
            reg='bistable' if ep['low_stable'] and ep['high_stable'] else 'high_corner_only' if ep['high_stable'] else 'low_corner_only' if ep['low_stable'] else 'neither_corner'
            row.update(regime=reg,P_fixed=q['P'],P_H=pp,binding_role=bb,raw_margin_min_role=ROLES[int(np.argmin(ep['high_margin']))],
                       high_stable_at_fixed_policy=ep['high_stable'],low_stable_at_fixed_policy=ep['low_stable'],
                       high_stable_at_P1=Model(changed(q,P=1.)).endpoints()['high_stable'],C=mm.C)
            rows.append(row)
        self.save('parameter_samples',rows)
        dd=pd.DataFrame(rows)
        self.save('parameter_summary',dd.groupby('regime').size().rename('n').reset_index().assign(fraction=lambda d:d.n/len(U)))

        self.progress('07 coverage alternatives (scoped diagnostics)')
        rows=[]
        for name,w in [('manager',[1,0,0]),('equal',[1/3]*3),('resident_led',[0,.3,.7]),('operator_led',[0,.7,.3])]:
            mm=Model(changed(p,P=.5,coverage_weights=np.array(w)));tt,pp,bb=mm.maintenance()
            z,_=shock_states(mm,[.25],DIRECTIONS['joint']);rz=self.run(mm,z,self.c['shock_T'])
            rows.append(dict(coverage=name,w_M=w[0],w_O=w[1],w_R=w[2],coverage_mid=float(mm.coverage([.2,.5,.5])),
                manager_policy_mid=float(mm.coverage([.2,.5,.5])*.5*p['psi'][0]),P_H=pp,binding_role=bb,
                shock=.25,min_e=rz['min_e'][0],recovered=bool(rz['recovered'][0]),recovery_time=rz['recovery_time'][0]))
        self.save('coverage_checks',rows)

        self.progress('08 brief synthetic illustration')
        df=pd.read_csv(HERE/'data'/'simulated_field_inputs.csv');nu=np.array([(df.role==a).mean() for a in ROLES])
        deg=np.array([df.loc[df.role==a,'named_contacts_30d'].mean() for a in ROLES])
        xx=np.array([df.loc[df.role==a,'active_strategy'].mean() for a in ROLES])
        q=changed(p,nu=nu,degree=deg,Omega=mixing_random(nu,deg));mc=Model(q);tt,pp,bb=mc.maintenance()
        current=self.run(mc,[np.r_[xx,.5]],self.c['formation_T']);ys,_=shock_states(mc,[.25],DIRECTIONS['joint']);rs=self.run(mc,ys,self.c['shock_T'])
        self.save('synthetic_case',[dict(N=len(df),C=mc.C,H=float(mc.H(xx)),A=float(mc.A(xx)),P_H=pp,binding_role=bb,
            initial_e_assumed=.5,current_returns_high=bool(current['recovered'][0]),eH=mc.eH,
            shock=.25,shock_min_e=rs['min_e'][0],shock_returns_high=bool(rs['recovered'][0]),shock_recovery_time=rs['recovery_time'][0],
            **{f'n_{a}':int((df.role==a).sum()) for a in ROLES},**{f'degree_{a}':deg[i] for i,a in enumerate(ROLES)},**{f'x0_{a}':xx[i] for i,a in enumerate(ROLES)})])
        self.save('case_shock_trajectory',self.traces(rs,['synthetic joint loss 0.25']))
        self.progress('09 original-R protocols for the three revised main-figure groups')
        from r_figure_protocol import generate
        generate(self.out)
        self.progress('10 figures from newly generated CSVs')
        from make_figures import build_figures
        build_figures(self.out)
        protocol = dict(self.c, scope='Long-window auxiliary experiments; main figures 03, 05, 06 use r_figure_protocol.json')
        (self.out/'protocol.json').write_text(json.dumps(protocol,indent=2))
        import scipy,matplotlib
        meta=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,
                  stages=self.log,elapsed_seconds=round(time.monotonic()-self.started,2),
                  input_sha256=hashlib.sha256((HERE/'data'/'simulated_field_inputs.csv').read_bytes()).hexdigest())
        (self.out/'run_metadata.json').write_text(json.dumps(meta,indent=2))
        write_manifest(self.out)
        self.progress('COMPLETE')

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,default=HERE/'artifacts')
    parser.add_argument('--figures-only',action='store_true');args=parser.parse_args()
    if args.figures_only:
        from make_figures import build_figures
        build_figures(args.out);write_manifest(args.out);return
    Experiment(args.out,DEFAULT.copy()).execute()

if __name__=='__main__': main()
