"""Check the canonical figure builders, including the single-point A6 contract.

Uses archived numerical arrays for drawing only; does not replace a numerical rerun.
No source result file is modified. Run from the repository root.
"""
from pathlib import Path
import sys,tempfile,shutil,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure
ROOT=Path(__file__).resolve().parents[1]
for path in [ROOT/'src/robustness',ROOT/'src/core',ROOT/'src']:sys.path.insert(0,str(path))
import make_figures,appendices,summarize_results

def main():
    seen=set();checks={};original=Figure.savefig
    def inspect(fig,path,*args,**kwargs):
        stem=Path(path).stem
        if stem in seen:return
        seen.add(stem)
        axes=[a for a in fig.axes if a.get_label()!='<colorbar>']
        labels=lambda a:[t.get_text() for t in a.get_legend().get_texts()] if a.get_legend() else []
        if stem=='figure_06':
            assert [a.get_title().split('.')[0] for a in axes]==['A','B']
            checks['figure_6_panels']='A, B'
        if stem=='A2_structural_scenarios':
            assert labels(axes[0])==['Locally asymptotically stable','Unstable']
            checks['A2_stability_legend']='passed'
        if stem=='A6_directional_thresholds':
            d=pd.read_csv(ROOT/'results/core/results/directional_thresholds.csv');a=axes[0]
            assert len(a.lines)==1
            np.testing.assert_array_equal(a.lines[0].get_ydata(),d.lower)
            np.testing.assert_array_equal(a.lines[0].get_xdata(),np.arange(8))
            assert len(a.texts)==8 and [t.get_text() for t in a.texts]==[f'{v:.5f}' for v in d.lower]
            assert 'Threshold estimate (successful lower endpoint)' in labels(a)
            checks['A6']='8 exact successful lower endpoints, one series, five-decimal labels'
        if stem=='S1_repaired_sobol':
            assert 'Total-order per scramble' in labels(axes[0]);checks['A8_dot_legend']='passed'
        if stem=='S2_sobol_convergence':
            assert all(t in labels(axes[0]) for t in ['Seed 813','Seed 1813']);checks['A9_seed_legend']='passed'
        if stem=='S4_matched_node_audit':
            assert labels(axes[0])==['Role-model threshold','Maximum across all nodes']
            t=pd.read_csv(ROOT/'results/robustness/assortative_N300_g0_trajectories.csv');z=t[t.case=='formation_0.14'].iloc[-1]
            gap=max(abs(z['node_'+r]-z['mf_'+r]) for r in 'MOR');assert abs(gap-.168690)<.0000005
            checks['A10_graph_0_endpoint_gap']=float(gap)
    try:
        Figure.savefig=inspect
        with tempfile.TemporaryDirectory(prefix='paper1-figures-') as tmp:
            out=Path(tmp)
            for name in ['core','appendices','robustness']:shutil.copytree(ROOT/'results'/name,out/name)
            appendices.sensitivity=lambda dt=.5:(pd.read_csv(ROOT/'results/appendices/sensitivity_definitions.csv'),pd.read_csv(ROOT/'results/appendices/sensitivity_trials.csv'))
            make_figures.build_figures(out/'core');appendices.run(out/'appendices',out/'core');summarize_results.plot_results(out/'robustness')
        assert len(seen)==16 and len(checks)==6,(seen,checks)
        print(json.dumps(dict(status='passed',figure_count=len(seen),checks=checks),indent=2))
    finally:Figure.savefig=original
if __name__=='__main__':main()
