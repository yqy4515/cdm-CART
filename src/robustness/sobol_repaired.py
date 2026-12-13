"""B4 repaired: actual SALib inputs, current equations, explicit finite-window QoIs.
No historical cache or CSV is read. Vectorization is tested against Model.
"""
import argparse, json, time, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from SALib.sample import sobol as sampler
from SALib.analyze import sobol as analyzer
from paper1_model import baseline, Model, changed

NAMES=['delta','kappa','b','psi_scale','cost_scale','rho','gamma','theta','mu']
BOUNDS=np.array([[1.4,2.6],[.1,.6],[0,.05],[.7,1.3],[.8,1.2],[.7,1.3],[.35,.7],[.5,.9],[.5,.8]])
PROBLEM={'num_vars':9,'names':NAMES,'bounds':BOUNDS.tolist()}
ROOT=Path(__file__).resolve().parent

def parameter_dict(v,P=.8):
    """v is ALREADY in physical parameter bounds. Never scale it here."""
    v=np.asarray(v);p=baseline()
    if v.shape!=(9,) or np.any(v<BOUNDS[:,0]) or np.any(v>BOUNDS[:,1]):
        raise ValueError('actual input outside declared bounds')
    return changed(p,delta=v[0],kappa=v[1],b=np.full(3,v[2]),psi=p['psi']*v[3],
                   cost=p['cost']*v[4],rho=v[5],gamma=v[6],theta=v[7],mu=v[8],P=P)

class Batch:
    def __init__(self,V,P=.5):
        self.V=np.atleast_2d(V);models=[Model(parameter_dict(v,P)) for v in self.V]
        self.n=len(models);self.P=P
        self.f0=np.array([m.fzero for m in models]);self.fl=np.array([m.flinear for m in models])
        self.ql=np.array([m.qlinear/m.p['Q_ref'] for m in models])
        self.qc=np.array([m.qcross/m.p['Q_ref'] for m in models])
        self.psi=np.array([m.p['psi'] for m in models]);self.cost=np.array([m.p['cost'] for m in models])
        self.eH=np.array([m.eH for m in models]);self.eL=np.array([m.eL for m in models]);self.C=np.array([m.C for m in models])
        self.high=np.column_stack([np.ones((self.n,3)),self.eH])
        self.models=models

    def rhs(self,y):
        # dimensions: input-row, within-row shock, state
        x=y[...,:3];e=y[...,3];v=self.V
        F=self.f0[:,None,:]+np.einsum('nkj,nij->nki',x,self.fl,optimize=False)
        D=e[...,None]*F+v[:,2,None,None]+(.2+.7*x[...,0])[...,None]*self.P*self.psi[:,None,:]-self.cost[:,None,:]
        dx=x*(1-x)*D
        A=np.sum(x*self.ql[:,None,:],axis=-1)+np.einsum('nki,nij,nkj->nk',x,self.qc,x,optimize=False)
        de=v[:,5,None]*e*(1-e)+v[:,6,None]*A*(1-e)-v[:,7,None]*e*(1-v[:,8,None]*A)
        return np.concatenate([dx,de[...,None]],axis=-1)

    def paths(self,s,dt=.5,T=180):
        s=np.asarray(s,float)
        if s.ndim==1:s=np.broadcast_to(s,(self.n,len(s)))
        feasible=(s>=0)&(s<=np.minimum(1,self.eH)[:,None])
        # Infeasible cells are placeholders only, masked out of success.
        y=self.high[:,None,:]-np.where(feasible,s,0)[...,None]
        mine=y[...,3].copy()
        for _ in range(round((T-1)/dt)):
            a=self.rhs(y);b=self.rhs(y+dt*a/2);c=self.rhs(y+dt*b/2);d=self.rhs(y+dt*c)
            y+=dt*(a+2*b+2*c+d)/6;mine=np.minimum(mine,y[...,3])
        if not np.isfinite(y).all() or y.min()<-1e-8 or y.max()>1+1e-8:
            raise FloatingPointError('invalid integrated state; no clipping')
        dist=np.max(abs(y-self.high[:,None,:]),axis=-1)
        return dict(success=feasible&(mine>=.5)&(dist<=.05),final=y,min_e=mine,distance=dist)

    def evaluate(self,dt=.5,refinements=5):
        grid=np.arange(11)*.075;met=self.paths(grid,dt);ok=met['success']
        mono=np.all(np.diff(ok.astype(int),axis=1)<=0,axis=1)
        if not mono.all():raise ValueError('nonmonotone coarse shock response; bisection not authorized')
        empty=~ok[:,0];lower=np.max(np.where(ok,grid,0),axis=1)
        upper=np.min(np.where(~ok,grid,np.inf),axis=1)
        active=(~empty)&np.isfinite(upper)
        for _ in range(refinements):
            mid=np.where(active,(lower+upper)/2,0)
            yes=self.paths(mid[:,None],dt)['success'][:,0]
            lower=np.where(active&yes,mid,lower);upper=np.where(active&~yes,mid,upper)
        rows=[]
        for i,m in enumerate(self.models):
            ep=Model(changed(m.p,P=.8)).endpoints();th,ph,bind=m.maintenance()
            rows.append(dict(bistable=int(ep['low_stable'] and ep['high_stable']),P_H=ph,binding=bind,
                critical_joint_score=lower[i],critical_upper=upper[i],empty_success=bool(empty[i]),
                high_stable_P05=m.endpoints()['high_stable'],eH=m.eH,C=m.C,
                immediate_safety_bound=max(0,m.eH-.5),monotone=bool(mono[i]),
                low_stable_P08=ep['low_stable'],high_stable_P08=ep['high_stable']))
        return pd.DataFrame(rows)

def analyze_frame(Y,N,seed):
    rows=[]
    for q in ['bistable','P_H','critical_joint_score']:
        vals=Y[q].to_numpy(float)
        if np.var(vals)==0:
            rows.extend(dict(qoi=q,parameter=p,N=N,seed=seed,S1=np.nan,ST=np.nan,
                             S1_conf=np.nan,ST_conf=np.nan,status='zero_variance') for p in NAMES)
            continue
        r=analyzer.analyze(PROBLEM,vals,calc_second_order=False,num_resamples=500,seed=seed,print_to_console=False)
        rows.extend(dict(qoi=q,parameter=p,N=N,seed=seed,S1=r['S1'][j],ST=r['ST'][j],
                         S1_conf=r['S1_conf'][j],ST_conf=r['ST_conf'][j],
                         interaction_gap=r['ST'][j]-r['S1'][j],status='ok') for j,p in enumerate(NAMES))
    return pd.DataFrame(rows)

def run(N,seed,out,chunk=128):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    X=sampler.sample(PROBLEM,N,calc_second_order=False,scramble=True,seed=seed)
    assert np.all(X>=BOUNDS[:,0]) and np.all(X<=BOUNDS[:,1])
    frames=[];start=time.time()
    for i in range(0,len(X),chunk):
        f=Batch(X[i:i+chunk]).evaluate();f.insert(0,'row',np.arange(i,i+len(f)))
        frames.append(f)
        print(f'Sobol seed={seed} N={N} rows {i+len(f)}/{len(X)} elapsed={time.time()-start:.1f}s',flush=True)
    yy=pd.concat(frames,ignore_index=True);xx=pd.DataFrame(X,columns=NAMES)
    data=pd.concat([xx,yy],axis=1);data.to_csv(out/f'sobol_samples_N{N}_s{seed}.csv',index=False,float_format='%.17g')
    dfs=[]
    for n in [256,512,1024,2048,4096]:
        if n<=N:dfs.append(analyze_frame(yy.iloc[:n*11],n,seed))
    if not dfs:dfs=[analyze_frame(yy,N,seed)]
    pd.concat(dfs).to_csv(out/f'sobol_indices_N{N}_s{seed}.csv',index=False,float_format='%.17g')
    (out/f'sobol_run_N{N}_s{seed}.json').write_text(json.dumps(dict(N=N,seed=seed,rows=len(X),seconds=time.time()-start,
         problem=PROBLEM,dt=.5,T=180,refinements=5,empty_count=int(yy.empty_success.sum()),
         code_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--N',type=int,default=1024);ap.add_argument('--seed',type=int,default=813)
    ap.add_argument('--out',default=str(ROOT/'results'));ap.add_argument('--chunk',type=int,default=128);a=ap.parse_args()
    run(a.N,a.seed,a.out,a.chunk)
