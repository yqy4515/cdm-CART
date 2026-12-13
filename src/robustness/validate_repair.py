"""Meaningful equation, estimator, numerical and deterministic-repeat checks."""
from pathlib import Path
import sys,json,time
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from SALib.sample import sobol as sampler
from SALib.analyze import sobol as analyzer
from sobol_repaired import Batch,PROBLEM,BOUNDS,parameter_dict
from network_repaired import make_graph,NodeModel,continuous
from paper1_model import baseline,changed,g
ROOT=Path(__file__).resolve().parent

def run():
    out={};rng=np.random.default_rng(29813);V=BOUNDS[:,0]+rng.random((32,9))*np.ptp(BOUNDS,axis=1)
    ba=Batch(V);yy=rng.uniform(.05,.95,(32,3,4));errs=[]
    for i,m in enumerate(ba.models):errs.append(np.max(abs(ba.rhs(yy)[i]-m.rhs(yy[i]))))
    out['batched_rhs_vs_core_max_error']=float(max(errs));assert max(errs)<1e-12
    for v in BOUNDS.T:parameter_dict(v)
    try:parameter_dict(np.full(9,2.));raise AssertionError('out-of-range input accepted')
    except ValueError:pass
    out['actual_input_bounds_checks']='passed'
    pr={'num_vars':3,'names':['x1','x2','x3'],'bounds':[[-np.pi,np.pi]]*3}
    X=sampler.sample(pr,16384,calc_second_order=False,seed=321)
    Y=np.sin(X[:,0])+7*np.sin(X[:,1])**2+.1*X[:,2]**4*np.sin(X[:,0])
    si=analyzer.analyze(pr,Y,calc_second_order=False,num_resamples=100,seed=321)
    out['Ishigami_S1']=si['S1'].tolist();out['Ishigami_ST']=si['ST'].tolist()
    assert np.max(abs(si['S1']-[.313905,.442411,0]))<.02
    assert np.max(abs(si['ST']-[.557589,.442411,.243684]))<.02
    print('Equations, input mapping and Ishigami passed',flush=True)
    d1=ba.evaluate();d2=ba.evaluate(dt=.25);fine=ba.evaluate(refinements=10)
    out['threshold_dt_half_max_difference']=float(np.max(abs(d1.critical_joint_score-d2.critical_joint_score)))
    out['threshold_refinement_max_difference']=float(np.max(abs(d1.critical_joint_score-fine.critical_joint_score)))
    assert out['threshold_dt_half_max_difference']<=.075/32+1e-12
    assert out['threshold_refinement_max_difference']<=.075/32+1e-12
    probe=pd.concat([pd.DataFrame(V,columns=PROBLEM['names']),d1.add_prefix('base_'),d2.add_prefix('halfdt_'),fine.add_prefix('fine_')],axis=1)
    probe.to_csv(ROOT/'validation_thresholds.csv',index=False,float_format='%.17g')
    s=np.column_stack([np.full(32,.15),d1.critical_joint_score.to_numpy()]);rr=ba.paths(s);odeerrs=[]
    for i,m in enumerate(ba.models[:12]):
        for j in range(2):
            y0=m.high-s[i,j];z=solve_ivp(lambda t,y:m.rhs(y),[0,179],y0,method='DOP853',rtol=1e-10,atol=1e-12)
            assert z.success
            odeerrs.append(np.max(abs(rr['final'][i,j]-z.y[:,-1])))
    out['shock_RK4_vs_DOP853_max_final_error']=float(max(odeerrs));assert max(odeerrs)<1e-4
    print('Sobol trajectory and threshold numerical checks passed',flush=True)
    nd=[];direct=[]
    for fam in ['random','assortative','clustered']:
        G,r=make_graph(300,fam,9013);G2,r2=make_graph(300,fam,9013)
        assert sorted(G.edges())==sorted(G2.edges()) and np.array_equal(r,r2)
        m=NodeModel(G,r);x=rng.uniform(.05,.95,(3,3));e=rng.uniform(.3,.9,3);P=np.array([.1,.5,.8])
        node=m.rhs(np.column_stack([x[:,r],e]),P);mf=m.mf_rhs(np.column_stack([x,e]),P)
        err=np.max(abs(np.column_stack([node[:,:300]@m.Ravg,node[:,-1]])-mf));assert err<1e-12
        Aerr=np.max(abs(m.A(x[:,r])-m.reference.A(x)));assert Aerr<1e-12
        # Full-edge output includes g(chi_i+chi_j), not g(g(chi_i)+g(chi_j)).
        for delta in [1.,1.7,2.6]:
            mm=NodeModel(G,r,changed(baseline(),delta=delta));expected=np.sum(g(mm.chi[mm.u]+mm.chi[mm.v],delta))/(300*mm.p['Q_ref'])
            assert abs(mm.C-expected)<1e-12
        a,_=continuous(m,trace=False);b,_=continuous(m,dt=.25,trace=False)
        cols=['node_M','node_O','node_R','node_e','mf_M','mf_O','mf_R','mf_e']
        maxerr=float(np.max(abs(a[cols].to_numpy()-b[cols].to_numpy())));assert maxerr<1e-4
        nd.append(dict(family=fam,rhs_error=float(err),output_error=float(Aerr),halfdt_error=maxerr))
    out['network_checks']=nd
    out['scope']='Equation identities, estimator benchmark, fixed-seed graph repeat and half-step integration checks.'
    out['status']='passed';(ROOT/'validation.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':run()
