"""Read repaired raw results, export summaries and figures; never read old results."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from SALib.analyze import sobol as analyzer
from sobol_repaired import PROBLEM,NAMES
ROOT=Path(__file__).resolve().parent
COLORS={'random':'#2374AB','assortative':'#DD8452','clustered':'#3B8C72'}

def run(out,N=4096):
    out=Path(out);fig=out/'figures';fig.mkdir(exist_ok=True)
    d=pd.concat([pd.read_csv(out/f'sobol_indices_N{N}_s{s}.csv') for s in [813,1813]],ignore_index=True)
    d.to_csv(out/'sobol_indices_all.csv',index=False)
    fin=d[d.N==N];stats=fin.groupby(['qoi','parameter'])[['S1','ST','interaction_gap']].agg(['mean','min','max'])
    stats.columns=['_'.join(c) for c in stats.columns];stats.reset_index().to_csv(out/'sobol_final_summary.csv',index=False)
    # Diagnostic of the safety-bound component; not an additional simulation.
    bound=[];diag=[];nonnegative=[];metric_def=[]
    for seed in [813,1813]:
        data=pd.read_csv(out/f'sobol_samples_N{N}_s{seed}.csv')
        r=analyzer.analyze(PROBLEM,data.immediate_safety_bound.to_numpy(),calc_second_order=False,num_resamples=500,seed=seed)
        bound.extend(dict(seed=seed,parameter=p,S1=r['S1'][j],ST=r['ST'][j]) for j,p in enumerate(NAMES))
        for metric,values in [('signed_PH',data.P_H.to_numpy()),('nonnegative_PH',np.maximum(0,data.P_H.to_numpy())),('joint_shock_score',data.critical_joint_score.to_numpy())]:
            rd=analyzer.analyze(PROBLEM,values,calc_second_order=False,num_resamples=500,seed=seed,keep_resamples=True)
            # Paired resampling of design rows across parameters preserves sums.
            sums=rd['S1_conf_all'].sum(axis=1);lo,hi=np.quantile(sums,[.025,.975])
            metric_def.append(dict(seed=seed,metric=metric,sum_S1=rd['S1'].sum(),sum_S1_boot_lo=lo,sum_S1_boot_hi=hi))
            if metric=='nonnegative_PH':
                nonnegative.extend(dict(seed=seed,parameter=p,S1=rd['S1'][j],ST=rd['ST'][j],S1_conf=rd['S1_conf'][j],ST_conf=rd['ST_conf'][j]) for j,p in enumerate(NAMES))
        diag.append(dict(seed=seed,rows=len(data),bistable_fraction=data.bistable.mean(),
            immediate_bound_limited_fraction=((data.immediate_safety_bound-data.critical_joint_score)<=.075/32+1e-10).mean(),
            high_unstable_P05_fraction=1-data.high_stable_P05.mean(),
            zero_tolerance_fraction=(data.critical_joint_score==0).mean(),empty_fraction=data.empty_success.mean(),
            sum_S1_critical=fin[(fin.seed==seed)&(fin.qoi=='critical_joint_score')].S1.sum(),
            sum_S1_PH=fin[(fin.seed==seed)&(fin.qoi=='P_H')].S1.sum()))
    pd.DataFrame(bound).to_csv(out/'sobol_safety_bound_diagnostic.csv',index=False);pd.DataFrame(diag).to_csv(out/'sobol_output_diagnostics.csv',index=False)
    pd.DataFrame(nonnegative).to_csv(out/'sobol_nonnegative_PH_diagnostic.csv',index=False)
    pd.DataFrame(metric_def).to_csv(out/'sobol_metric_definition_diagnostics.csv',index=False)
    nodes=pd.concat([pd.read_csv(f) for f in sorted(out.glob('*_N300_g*_node.csv'))],ignore_index=True)
    graphs=pd.DataFrame(json.loads(f.read_text()) for f in sorted(out.glob('*_N300_g*_diagnostics.json')))
    nodes.to_csv(out/'network_node_all.csv',index=False);graphs.to_csv(out/'network_graph_diagnostics.csv',index=False)
    node_summary=nodes.groupby(['family','case','kind','P']).agg(n_graphs=('graph','nunique'),node_high=('node_high','mean'),mf_high=('mf_high','mean'),
        node_return=('node_return','mean'),mf_return=('mf_return','mean'),node_safe=('node_safe','mean'),mf_safe=('mf_safe','mean'),
        mean_max_role_error=('max_role_error','mean'),max_role_error=('max_role_error','max'),mean_environment_error=('environment_error','mean')).reset_index()
    node_summary.to_csv(out/'network_node_summary.csv',index=False)
    plot_results(out,N)

def plot_results(out,N=None):
    """Draw the current figures from generated summaries, without rerunning estimators."""
    out=Path(out);fig=out/'figures';fig.mkdir(exist_ok=True)
    d=pd.read_csv(out/'sobol_indices_all.csv')
    N=int(d.N.max()) if N is None else N
    fin=d[d.N==N]
    graphs=pd.read_csv(out/'network_graph_diagnostics.csv')
    node_summary=pd.read_csv(out/'network_node_summary.csv')
    def clarity(f,key):
        if not getattr(type(f).savefig,'_paper1_publication',False):
            import sys
            sys.path.insert(0,str(ROOT.parent/'publication'))
            from figure_clarity import apply_fixes
            apply_fixes(f,key,'en',out.parent)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
    fig1,axs=plt.subplots(1,3,figsize=(15,5.6),constrained_layout=True)
    titles={'P_H':'A  Signed maintenance threshold','bistable':'B  Both designated corners stable','critical_joint_score':'C  Safe joint-shock tolerance'}
    for ax,q in zip(axs,['P_H','bistable','critical_joint_score']):
        z=fin[fin.qoi==q].groupby('parameter')[['S1','ST']].mean().sort_values('ST');order=z.index;y=np.arange(len(z))
        ax.barh(y-.18,z.S1,.34,label='First-order S1',color='#ABC5D8');ax.barh(y+.18,z.ST,.34,label='Total-order ST',color='#2374AB')
        for offset,seed in [(-.04,813),(.04,1813)]:
            zz=fin[(fin.qoi==q)&(fin.seed==seed)].set_index('parameter').loc[order]
            ax.scatter(zz.ST,y+.18+offset,s=13,color='black',alpha=.65)
        ax.set_yticks(y,order);ax.set_title(titles[q],loc='left',fontsize=11);ax.set_xlabel('Variance-based sensitivity');ax.axvline(0,color='grey',lw=.7)
    axs[0].legend(loc='lower right',fontsize=9);fig1.suptitle(f'Repaired Sobol analysis | two independent scrambles, N={N} each\nDots show separate total-order estimates; rankings are conditional on declared ranges',fontsize=12)
    clarity(fig1,'A8');fig1.savefig(fig/'S1_repaired_sobol.png');fig1.savefig(fig/'S1_repaired_sobol.pdf');plt.close(fig1)
    fig2,axs=plt.subplots(1,3,figsize=(15,4.7),constrained_layout=True)
    for ax,q in zip(axs,['P_H','bistable','critical_joint_score']):
        top=fin[fin.qoi==q].groupby('parameter').ST.mean().nlargest(4).index
        for j,p in enumerate(top):
            z=d[(d.qoi==q)&(d.parameter==p)]
            for seed,style in [(813,'-'),(1813,'--')]:
                a=z[z.seed==seed];ax.plot(a.N,a.ST,style,marker='o',ms=3,color=f'C{j}',label=p if seed==813 else None)
        ax.set_xscale('log',base=2);ax.set_xlabel('Base sample N');ax.set_ylabel('Total-order ST');ax.set_title(titles[q],loc='left',fontsize=10);ax.legend(fontsize=8)
    clarity(fig2,'A9');fig2.suptitle('Sample-size and independent-scramble checks | dashed: seed 1813');fig2.savefig(fig/'S2_sobol_convergence.png');fig2.savefig(fig/'S2_sobol_convergence.pdf');plt.close(fig2)
    fig4,axs=plt.subplots(1,3,figsize=(15,4.7),constrained_layout=True)
    for i,(fam,col) in enumerate(COLORS.items()):
        zz=graphs[graphs.family==fam]
        axs[0].scatter(np.full(len(zz),i)-.08,zz.mf_PH,color=col,marker='o',s=26)
        axs[0].scatter(np.full(len(zz),i)+.08,zz.node_PH,color=col,marker='x',s=26)
        for _,r in zz.iterrows():axs[0].plot([i-.08,i+.08],[r.mf_PH,r.node_PH],color=col,alpha=.3)
    axs[0].set_xticks(range(3),list(COLORS),rotation=15);axs[0].set_ylabel('Signed local maintenance threshold');axs[0].set_title('A  Role-system (o) vs maximum node (x)',loc='left',fontsize=10)
    for fam,col in COLORS.items():
        zz=node_summary[(node_summary.family==fam)&(node_summary.kind=='maintenance')].sort_values('P')
        axs[1].plot(zz.P,zz.mean_max_role_error,'o-',color=col,label=fam)
    axs[1].set_xlabel('Policy P');axs[1].set_ylabel('Mean maximum role error at T=180');axs[1].set_title('B  Matched node ODE vs role model',loc='left',fontsize=10);axs[1].legend(fontsize=8)
    tr=pd.read_csv(out/'assortative_N300_g0_trajectories.csv');tr=tr[tr.case=='formation_0.14']
    for r,col in zip('MOR',['#2374AB','#DD8452','#3B8C72']):
        axs[2].plot(tr.time,tr['node_'+r],color=col,label=r+' node');axs[2].plot(tr.time,tr['mf_'+r],'--',color=col,label=r+' role')
    axs[2].set_xlabel('Time');axs[2].set_ylabel('Role participation');axs[2].set_title('C  Near-boundary example | fixed graph 0',loc='left',fontsize=10);axs[2].legend(fontsize=7,ncol=2)
    clarity(fig4,'A10');fig4.suptitle('Mechanism-matched node audit | topology changes require a matched mixing matrix\nFinite-window classifications are distinct from asymptotic local stability');fig4.savefig(fig/'S4_matched_node_audit.png');fig4.savefig(fig/'S4_matched_node_audit.pdf');plt.close(fig4)
    print('Summaries and three figures saved to',out,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',default=str(ROOT/'results'));ap.add_argument('--N',type=int,default=4096);a=ap.parse_args();run(a.out,a.N)
