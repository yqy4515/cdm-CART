"""Faithful Python port of the three requested R figure experiments.

Source contracts: R/simulation.R, scripts/07_build_integrated_v5_figures.R
(formation and policy data), scripts/09_build_v6_figures.R (shock and plot style).
The existing Model equations are unchanged. No reference CSV is read here.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from paper1_model import Model, baseline, changed, mixing_random

SEEDS=['管理者定向','经营者定向','居民定向','三角色联合','联合+环境修复']
SCENARIOS=['基准结构','三类等度','居民为高度角色']
PROTOCOL={
 'authority':'Original R scripts 07 and 09; only previously identified figure differences',
 'formation':{'x_grid':[.01,.99,31],'e_grid':[.05,.95,31], 'initial_horizon':180,'mixed_extended_horizon':900,'dt':.5,
              'high_x':.90,'high_e':.72,'low_x':.10,'low_e':.50,'trajectory_T':300,'trajectory_dt':.25,
              'seed_grid':[.01,.99,33],'repair_fraction':.55},
 'shock':{'T':120,'dt':.2,'event_time':1,'cooperation_environment_losses':[[.22,.12],[.80,.40]],'epsilon':.03,'ecrit':.5},
 'policy':{'P_grid':[.10,1,13],'T':180,'threshold_dt':.5,'shock_grid':[0,.75,.075],'refine_steps':5,
           'threshold_epsilon':.02,'endpoint_tolerance':.05,'recovery_dt':.25,'recovery_epsilon':.03,'recovery_losses':[.20,.12],
           'recovery_rule':'first entry remaining within epsilon until end; time measured from event t=1; no added dwell requirement'},
 'integration':'RK4 with R-compatible state clipping and event splitting; exact high equilibrium before t=1',
 'interpretation':'Finite observation windows; a mean trajectory is a plot only, recovery checks all four coordinates.'}

def rk4(model,y0,horizon,dt,losses=None):
    y=np.atleast_2d(y0).astype(float).copy();n=round(horizon/dt)
    times=np.arange(n+1,dtype=float)*dt
    states=np.empty((n+1,len(y),4));states[0]=y
    loss=None if losses is None else np.broadcast_to(np.asarray(losses,float),y.shape)
    def step(z,h):
        if h<=0:return z
        a=model.rhs(z);b=model.rhs(z+h*a/2);c=model.rhs(z+h*b/2);d=model.rhs(z+h*c)
        return np.clip(z+h*(a+2*b+2*c+d)/6,0,1)
    done=False
    for k in range(1,n+1):
        t0,t1=times[k-1:k+1]
        if loss is not None and not done and t0<1<=t1:
            y=step(y,1-t0);y=np.maximum(0,y-loss);done=True;y=step(y,t1-1)
        else:y=step(y,t1-t0)
        states[k]=y
    return times,states

def classify(y):
    y=np.atleast_2d(y)
    hi=(y[:,:3]>=.9).all(1)&(y[:,3]>=.72)
    lo=(y[:,:3]<=.1).all(1)&(y[:,3]<=.5)
    return np.where(hi,'high',np.where(lo,'low','mixed'))

def destination(model,y0):
    y=np.atleast_2d(y0); _,tr=rk4(model,y,180,.5);fin=tr[-1].copy();lab=classify(fin)
    ix=lab=='mixed'
    if ix.any():
        _,ext=rk4(model,y[ix],900,.5);fin[ix]=ext[-1];lab[ix]=classify(fin[ix])
    return lab,fin

def resilience(model,losses,T,dt,epsilon=.02):
    losses=np.atleast_2d(losses);times,tr=rk4(model,np.tile(model.high,(len(losses),1)),T,dt,losses)
    distance=np.max(np.abs(tr-model.high),axis=2)
    permanent=np.logical_and.accumulate((distance<=epsilon)[::-1],axis=0)[::-1]
    after=times>=1;recovery=[]
    for j in range(len(losses)):
        ix=np.flatnonzero(after&permanent[:,j]);recovery.append(float(times[ix[0]]-1) if len(ix) else np.inf)
    return dict(times=times,trajectory=tr,min_environment=tr[after,:,3].min(0),
                recovered_high=distance[-1]<=max(epsilon,.05),
                threshold_safe=tr[after,:,3].min(0)>=.5,recovery_time=np.array(recovery))

def critical(model):
    grid=np.arange(11)*.075
    def success(s):
        met=resilience(model,np.repeat(np.atleast_1d(s)[:,None],4,axis=1),180,.5)
        return met['recovered_high']&met['threshold_safe']
    ok=success(grid);monotone=bool(np.all(np.diff(ok.astype(int))<=0))
    lo=float(grid[ok].max()) if ok.any() else 0.
    if monotone and ok.any() and (~ok).any():
        higher=grid[(~ok)&(grid>lo)]
        if len(higher):
            hi=float(higher.min())
            for _ in range(5):
                mid=(lo+hi)/2
                if success([mid])[0]:lo=mid
                else:hi=mid
    return lo,monotone

def scenario_parameters():
    p=baseline();answer=[]
    for name,nu,deg in [(SCENARIOS[0],p['nu'],p['degree']),
                        (SCENARIOS[1],[.4,.25,.35],[8,8,8]),(SCENARIOS[2],[.05,.25,.70],[4,8,12])]:
        nu=np.asarray(nu);deg=np.asarray(deg)
        answer.append((name,changed(p,nu=nu,degree=deg,Omega=mixing_random(nu,deg))))
    return answer

def traces(times,tr,labels):
    return pd.DataFrame([dict(series=lab,time=t,**dict(zip(['M','O','R','e'],tr[i,j]))) for j,lab in enumerate(labels) for i,t in enumerate(times)])

def generate(out):
    out=Path(out);res=out/'results';res.mkdir(parents=True,exist_ok=True)
    def save(n,d):pd.DataFrame(d).to_csv(res/(n+'.csv'),index=False,float_format='%.17g')
    m=Model(baseline());print('R-aligned formation: 31 x 31 slice, five seed types',flush=True)
    xgrid=np.linspace(.01,.99,31);egrid=np.linspace(.05,.95,31)
    y=np.array([[x,x,x,e] for e in egrid for x in xgrid]);labs,_=destination(m,y)
    basin=pd.DataFrame({'x0':y[:,0],'e0':y[:,3],'state':labs});save('r_formation_slice',basin)
    probe=basin[np.isclose(basin.e0,.5)];low=probe.loc[probe.state=='low','x0'];hi=probe.loc[probe.state=='high','x0']
    xlo,xhi=(low.max(),hi.min()) if len(low) and len(hi) else (.3,.7)
    times,tr=rk4(m,[[xlo]*3+[.5],[xhi]*3+[.5]],300,.25)
    save('r_formation_trajectories',traces(times,tr,['low_side','high_side']))
    etas=np.linspace(.01,.99,33);ys=[]
    for seed in SEEDS:
        for eta in etas:
            x=np.full(3,.01)
            if seed in SEEDS[:3]:x[SEEDS.index(seed)]=eta
            else:x[:]=eta
            e=m.eL+.55*(m.eH-m.eL) if seed==SEEDS[-1] else m.eL
            ys.append(np.r_[x,e])
    labs,_=destination(m,ys);summary=[];trials=[]
    for j,seed in enumerate(SEEDS):
        ok=labs[j*len(etas):(j+1)*len(etas)]=='high'
        summary.append(dict(seed_type=seed,minimum_seed=float(etas[ok].min()) if ok.any() else np.nan))
        trials.extend(dict(seed_type=seed,seed=eta,state=lab) for eta,lab in zip(etas,labs[j*len(etas):(j+1)*len(etas)]))
    save('r_seed_type_thresholds',summary);save('r_seed_trials',trials)
    print('R-aligned two shocks: event at 1, end at 120',flush=True)
    met=resilience(m,[[.22,.22,.22,.12],[.8,.8,.8,.4]],120,.2,.03)
    save('r_shock_trajectories',traces(met['times'],met['trajectory'],['moderate','severe']))
    save('r_shock_metrics',[dict(series=s,**{k:met[k][i] for k in ['min_environment','recovered_high','threshold_safe','recovery_time']}) for i,s in enumerate(['moderate','severe'])])
    responses=[]
    for name,p in scenario_parameters():
        print('R-aligned policy: '+name,flush=True)
        for P in np.linspace(.1,1,13):
            model=Model(changed(p,P=float(P)));crit,mono=critical(model)
            met=resilience(model,[[.2,.2,.2,.12]],180,.25,.03)
            recovery=met['recovery_time'][0] if met['recovered_high'][0] and met['threshold_safe'][0] else np.nan
            responses.append(dict(scenario=name,P=P,critical_joint_shock=crit,monotone=mono,recovery_time=recovery))
    save('r_policy_resilience_response',responses)
    (out/'r_figure_protocol.json').write_text(json.dumps(PROTOCOL,ensure_ascii=False,indent=2))
    print('R-aligned data complete',flush=True)
