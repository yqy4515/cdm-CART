"""Generate retained appendix experiments, tables, and English figures from equations.
Original R contracts: scripts 03/04/05/07; no reference output is read.
"""
import sys,json,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'core'))
import numpy as np
import pandas as pd
from itertools import product
from paper1_model import Model,baseline,changed,mixing_random,ROLES
from r_figure_protocol import rk4
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
COL=['#0072B2','#D55E00','#009E73']
CORNERS=list(product([0.,1.],repeat=3))

class ValueModel(Model):
    """R nonlinear V extension changes BOTH payoff valuation and environmental pressure."""
    def __init__(self,p,form='Linear'):self.form=form;super().__init__(p)
    def V(self,e):
        e=np.asarray(e);return e if self.form=='Linear' else e/(.70+.30*e) if self.form=='Concave' else .5*e+.5*e**2
    def Vp(self,e):
        e=np.asarray(e);return np.ones_like(e) if self.form=='Linear' else .70/(.70+.30*e)**2 if self.form=='Concave' else .5+e
    def payoff(self,x,e):
        p=self.p;return p['B']*self.V(e)[...,None]*self.F(x)+p['b']+self.coverage(x)[...,None]*p['P']*p['psi']-p['cost']
    def rhs(self,y):
        y=np.asarray(y);x=y[...,:3];e=y[...,3];p=self.p;A=self.A(x)
        dx=x*(1-x)*self.payoff(x,e);de=p['rho']*e*(1-e)+p['gamma']*A*(1-e)-p['theta']*self.V(e)*(1-p['mu']*A)
        return np.concatenate([dx,de[...,None]],axis=-1)
    def env_root(self,A):
        if self.form=='Linear':return super().env_root(A)
        from scipy.optimize import brentq
        p=self.p
        def f(e):return p['rho']*e*(1-e)+p['gamma']*A*(1-e)-p['theta']*self.V(e)*(1-p['mu']*A)
        grid=np.linspace(0,1,1001);v=f(grid);roots=list(grid[abs(v)<1e-9]);roots.extend(brentq(f,grid[i],grid[i+1],xtol=1e-13) for i in np.flatnonzero(v[:-1]*v[1:]<0));roots=np.unique(np.round(roots,10))
        if not len(roots):raise ValueError('No environmental equilibrium')
        stable=roots[p['rho']*(1-2*roots)-p['gamma']*A-p['theta']*self.Vp(roots)*(1-p['mu']*A)<-1e-8]
        return float(max(stable if len(stable) else roots))
    def jacobian(self,y):
        y=np.asarray(y);x=y[:3];e=y[3];p=self.p;D=self.payoff(x,e)
        dD=p['B']*self.V(e)*self.flinear+np.outer(p['psi']*p['P']*(p['rH']-p['rL']),p['coverage_weights'])
        J=np.zeros((4,4));J[:3,:3]=np.diag((1-2*x)*D)+(x*(1-x))[:,None]*dD;J[:3,3]=x*(1-x)*p['B']*self.Vp(e)*self.F(x)
        grad=(self.qlinear+x@(self.qcross+self.qcross.T))/p['Q_ref'];J[3,:3]=grad*(p['gamma']*(1-e)+p['theta']*p['mu']*self.V(e));J[3,3]=p['rho']*(1-2*e)-p['gamma']*self.A(x)-p['theta']*self.Vp(e)*(1-p['mu']*self.A(x))
        return J

def sensitivity(dt=.5):
    rows=[];trials=[]
    design=[('Linear',ec,T) for T in [120,180,260] for ec in [.4,.5,.6]]+[('Concave',.5,180),('Mild convex',.5,180)]
    for form,ec,T in design:
        m=ValueModel(baseline(),form)
        def check(values,phase):
            s=np.atleast_1d(values);loss=np.c_[s,s,s,np.zeros(len(s))]
            t,y=rk4(m,np.tile(m.high,(len(s),1)),T,dt,loss)
            mi=y[t>=1,:,3].min(0);dist=np.max(np.abs(y[-1]-m.high),axis=1);ok=(mi>=ec)&(dist<=.05)
            trials.extend(dict(form=form,safety_line=ec,T=T,dt=dt,phase=phase,loss=float(v),success=bool(o),min_e=float(e),final_distance=float(d)) for v,o,e,d in zip(s,ok,mi,dist))
            return ok
        grid=np.array([0,.25,.5,.75,.95]);ok=check(grid,'grid');mono=bool(np.all(np.diff(ok.astype(int))<=0));lo=float(grid[ok].max()) if ok.any() else np.nan;hi=np.nan
        if mono and ok.any() and (~ok).any():
            hi=float(grid[(~ok)&(grid>lo)].min())
            for _ in range(6):
                mid=(lo+hi)/2
                if check([mid],'refinement')[0]:lo=mid
                else:hi=mid
        rows.append(dict(form=form,safety_line=ec,T=T,dt=dt,lower=lo,upper=hi,monotone=mono,empty=not ok.any()))
    return pd.DataFrame(rows),pd.DataFrame(trials)

def corner_rows(m):
    rows=[]
    for x in CORNERS:
        e=m.env_root(m.A(x));y=np.r_[x,e];eig=np.linalg.eigvals(m.jacobian(y));p=m.p
        alpha=m.payoff(x,e)-m.coverage(x)*p['P']*p['psi'];s=m.coverage(x)*p['psi'];lo,hi=0.,1.;feasible=True
        for j in range(3):
            if s[j]>0:
                bound=-alpha[j]/s[j]
                if x[j]==1:lo=max(lo,bound)
                else:hi=min(hi,bound)
            elif (x[j]==1 and alpha[j]<0) or (x[j]==0 and alpha[j]>0):feasible=False
        rows.append(dict(corner=''.join(str(int(z)) for z in x),e=e,max_real_eigen=float(eig.real.max()),stable=bool(eig.real.max()<-1e-10),P_lower=lo,P_upper=hi,weak_feasible=feasible and lo<=hi))
    return pd.DataFrame(rows)

def run(out,core):
    out=Path(out);core=Path(core);out.mkdir(parents=True,exist_ok=True);fig=out/'figures';fig.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':300,'pdf.fonttype':42,'svg.hashsalt':'paper1-es-appendices'})
    manifest=[]
    def save(name,df):df.to_csv(out/(name+'.csv'),index=False,float_format='%.17g');return df
    def read(n):return pd.read_csv(core/'results'/(n+'.csv'))
    def plot(name,f,sources,caption):
        if not getattr(type(f).savefig,'_paper1_publication',False):
            sys.path.insert(0,str(Path(__file__).resolve().parent/'publication'))
            from figure_clarity import apply_fixes
            apply_fixes(f,name.split('_')[0],'en',core.parent)
        for ext in ['png','pdf','svg']:f.savefig(fig/(name+'.'+ext),bbox_inches='tight',metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else None)
        plt.close(f);manifest.append(dict(figure=name,sources=';'.join(sources),caption=caption,generator='src/appendices.py'))
    p=baseline();m=Model(p);corners=save('corner_stability_policy_intervals',corner_rows(m));ep=m.endpoints()
    comp=save('payoff_components',pd.DataFrame([dict(role=a,low_margin=ep['low_margin'][i],high_margin=ep['high_margin'][i],environmental=m.eH*m.F(np.ones(3))[i],direct_net=p['b'][i]+p['P']*p['psi'][i]*p['rH']-p['cost'][i],P_H=m.maintenance()[0][i]) for i,a in enumerate(ROLES)]))
    f,ax=plt.subplots(1,3,figsize=(14,4.7),layout='constrained')
    ax[0].bar(corners.corner,corners.max_real_eigen,color=np.where(corners.stable,COL[0],'#BBBBBB'));ax[0].axhline(0,color='black',lw=.6);ax[0].tick_params(axis='x',rotation=60);ax[0].set(title='A. Local corner stability',ylabel='Largest real eigenvalue',xlabel='Role strategy corner')
    xx=np.arange(3);ax[1].bar(xx-.18,comp.environmental,.36,label='Environmental benefit',color=COL[2]);ax[1].bar(xx+.18,comp.direct_net,.36,label='Direct net benefit',color=COL[1]);ax[1].plot(xx,comp.high_margin,'ko',label='Total margin');ax[1].axhline(0,color='black',lw=.6);ax[1].set(xticks=xx,xticklabels=ROLES,title='B. Signed high-state components',ylabel='Payoff difference');ax[1].legend(fontsize=8)
    for j,r in corners.iterrows():
        if r.weak_feasible:ax[2].plot([r.P_lower,r.P_upper],[j,j],'-o',color=COL[0],mfc='white',lw=4)
        else:ax[2].plot(.5,j,'x',color='grey')
    ax[2].axvline(.8,ls=':',c='grey');ax[2].set(yticks=range(8),yticklabels=corners.corner,xlim=(0,1),xlabel='Policy P',title='C. Weak role-incentive intervals')
    plot('A1_endpoints',f,['corner_stability_policy_intervals.csv','payoff_components.csv'],'Eight corners at their nonnegative environmental branch; intervals concern weak role inequalities. Open markers do not establish strict stability at equality.')
    scenarios=[('Baseline',p),('Managers 40%',changed(p,nu=np.array([.4,.25,.35]))),('Equal degree',changed(p,nu=np.array([.4,.25,.35]),degree=np.array([8.,8.,8.]))),('Resident hubs',changed(p,degree=np.array([4.,8.,12.])))]
    sc=[];cc=[]
    for name,q in scenarios:
        q['Omega']=mixing_random(q['nu'],q['degree']);mm=Model(q);th,ph,bn=mm.maintenance();z=corner_rows(mm);z['scenario']=name;cc.append(z)
        for i,a in enumerate(ROLES):sc.append(dict(scenario=name,role=a,C=mm.C,high_margin=mm.endpoints()['high_margin'][i],role_threshold=th[i],P_H=ph,binding_role=bn,raw_weakest=ROLES[int(np.argmin(mm.endpoints()['high_margin']))]))
    sc=save('structural_scenarios',pd.DataFrame(sc));cc=save('structural_corner_stability',pd.concat(cc,ignore_index=True));f,ax=plt.subplots(1,2,figsize=(11,4.5),layout='constrained');mat=cc.pivot(index='corner',columns='scenario',values='stable').reindex(columns=[s[0] for s in scenarios])
    ax[0].imshow(mat.astype(float),aspect='auto',cmap=ListedColormap(['#eeeeee',COL[0]]),vmin=0,vmax=1);ax[0].set(xticks=range(4),xticklabels=mat.columns,yticks=range(8),yticklabels=mat.index,title='A. Stable corners at P=0.8');ax[0].tick_params(axis='x',rotation=25)
    for j,a in enumerate(ROLES):ax[1].bar(np.arange(4)+(j-1)*.23,sc[sc.role==a].high_margin,.23,label=a,color=COL[j])
    ax[1].axhline(0,c='grey',lw=.7);ax[1].set(xticks=range(4),xticklabels=mat.columns,ylabel='High-state payoff margin',title='B. Role margins, not policy bottlenecks');ax[1].tick_params(axis='x',rotation=25);ax[1].legend()
    plot('A2_structural_scenarios',f,['structural_scenarios.csv','structural_corner_stability.csv'],'Original four structural scenarios; fixed Qref. Population and degree jointly change in the equal-degree scenario; these are not isolated causal effects.')
    rows=[]
    for degree in np.linspace(2,24,30):
        for nu in np.linspace(.03,.6,30):
            q=changed(p,nu=np.array([nu,.25,.75-nu]),degree=np.array([degree,8,4]));q['Omega']=mixing_random(q['nu'],q['degree']);mm=Model(q);z=corner_rows(mm);th,ph,bn=mm.maintenance()
            rows.append(dict(nu_M=nu,degree_M=degree,extra_stable_corner=bool(z.loc[~z.corner.isin(['000','111']),'stable'].any()),binding_role=bn,raw_weakest=ROLES[int(np.argmin(mm.endpoints()['high_margin']))],P_H=ph))
    surface=save('structure_map',pd.DataFrame(rows));f,ax=plt.subplots(1,3,figsize=(13,4.2),layout='constrained')
    for a,key,title in zip(ax,['extra_stable_corner','raw_weakest','binding_role'],['A. Additional stable corner','B. Smallest raw margin','C. Largest role policy threshold']):
        z=surface.copy();z[key]=z[key].map({'M':0,'O':1,'R':2}) if key!='extra_stable_corner' else z[key].astype(int);pv=z.pivot(index='degree_M',columns='nu_M',values=key)
        im=a.pcolormesh(pv.columns,pv.index,pv,cmap=ListedColormap(COL) if key!='extra_stable_corner' else ListedColormap(['#eeeeee','#CC6677']),vmin=-.5,vmax=2.5 if key!='extra_stable_corner' else 1.5,shading='nearest');a.set(xlabel='Manager share',ylabel='Manager mean degree',title=title)
        cb=f.colorbar(im,ax=a,ticks=[0,1,2] if key!='extra_stable_corner' else [0,1]);cb.ax.set_yticklabels(ROLES if key!='extra_stable_corner' else ['No','Yes'])
    plot('A3_structure_map',f,['structure_map.csv'],'Original population-degree domain; added policy-threshold panel distinguishes the correct binding role from the raw margin diagnostic. No complete attractor census.')
    for name,source,prefix in [('A4_role_formation','r_formation_trajectories','Formation'),('A5_role_shocks','r_shock_trajectories','Shock')]:
        tr=read(source);f,ax=plt.subplots(1,2,figsize=(11,4.2),layout='constrained')
        for a,(series,z) in zip(ax,tr.groupby('series',sort=False)):
            for i,r in enumerate(ROLES):a.plot(z.time,z[r],color=COL[i],label=r)
            a.plot(z.time,z.e,'k--',label='Environment');a.set(xlabel='Time',ylabel='State',ylim=(-.02,1.02),title=prefix+' '+str(series));a.legend(fontsize=8)
        plot(name,f,['core/results/'+source+'.csv'],'Role-level decomposition of the main plot; same original R times and initial states. No new experiment.')
    d=read('directional_thresholds');f,ax=plt.subplots(figsize=(9,4),layout='constrained');xx=np.arange(len(d));ax.plot(xx,d.lower,'o',label='Successful lower endpoint',color=COL[0]);ax.set(xticks=xx,xticklabels=d.test,ylabel='Shock magnitude',title='Directional critical-loss estimates at T=1000');span=float(d.upper.max()-d.lower.min());ax.set_ylim(float(d.lower.min())-.05*span,float(d.upper.max())+.05*span);ax.tick_params(axis='x',rotation=25);ax.legend(fontsize=8)
    plot('A6_directional_thresholds',f,['core/results/directional_thresholds.csv'],'Auxiliary protocol T=1000, dt=.1, epsilon=.02, dwell=20. Circles show successful lower endpoints; full brackets remain in CSV. Search resolution is not integration error. These estimates do not replace main T=180 thresholds.')
    sens,trials=sensitivity();save('sensitivity_definitions',sens);save('sensitivity_trials',trials);f,ax=plt.subplots(1,2,figsize=(11,4.2),layout='constrained')
    for T,z in sens[sens.form=='Linear'].groupby('T'):ax[0].plot(z.safety_line,z.lower,'o-',label=f'T={T}')
    ax[0].set(xlabel='Safety line',ylabel='Critical common participation loss',title='A. Safety definition and time window');ax[0].legend()
    z=sens[sens['T']==180];z=z[z.safety_line==.5];ax[1].bar(z.form,z.lower,color=COL);ax[1].set(ylabel='Critical common participation loss',title='B. Environmental value function')
    plot('A7_definition_sensitivity',f,['sensitivity_definitions.csv'],'Original R C1 protocol: cooperation-only loss; grid 0,.25,.50,.75,.95, six refinements, dt=.5, event t=1, terminal tolerance .05. V(e) forms are declared extensions.')
    save('appendix_figure_manifest',pd.DataFrame(manifest))
    params=[]
    for key,value in p.items():params.append(dict(parameter=key,value=json.dumps(value.tolist() if isinstance(value,np.ndarray) else value),status='assumed or fixed normalization',source='src/core/paper1_model.py:baseline'))
    save('Table_A1_parameters',pd.DataFrame(params));save('Table_1_endpoint_diagnostics',read('baseline'));save('Table_A2_synthetic_case',read('synthetic_case'));save('Table_A3_LHS',read('parameter_summary'));save('Table_A4_coverage',read('coverage_checks'))
    (out/'protocol.json').write_text(json.dumps(dict(corners='8 corners on the reported nonnegative environmental branch; weak role intervals are not strict stability at endpoints',structure_map=dict(nu_M=[.03,.6,30],degree_M=[2,24,30],nu_O=.25,degree_O=8,degree_R=4),sensitivity=dict(event=1,dt=.5,grid=[0,.25,.50,.75,.95],refinements=6,terminal_distance=.05,kind='cooperation only',functions={'Linear':'e','Concave':'e/(.70+.30*e)','Mild convex':'.5*e+.5*e**2'})),indent=2))
    print('Appendix experiments, tables and 7 figures complete',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--core',required=True);a=ap.parse_args();run(a.out,a.core)
