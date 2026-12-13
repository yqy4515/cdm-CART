"""Figure-only clarifications. Model inputs and numerical values are unchanged."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.font_manager import FontProperties

def apply_fixes(fig,key,lang,source):
    axes=[a for a in fig.axes if a.get_label()!='<colorbar>'];cn=lang=='cn';notes=[]
    font=axes[0].xaxis.label.get_fontproperties().copy();font.set_size(7)
    def legend(ax,handles,labels):
        ax.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,1.08),frameon=False,prop=font)
    if key=='6':
        for ax,s in zip(axes,['A','B']):ax.set_title(s,loc='left',fontsize=9)
        notes.append('Independent figure panels relabeled A and B; numerical axes unchanged.')
    if key=='A1':
        legend(axes[0],[Patch(color='#0072B2'),Patch(color='#BBBBBB')],['局部渐近稳定','不稳定'] if cn else ['Locally asymptotically stable','Unstable'])
        legend(axes[2],[Line2D([],[],color='#0072B2',marker='o',mfc='white'),Line2D([],[],color='grey',marker='x',ls=''),Line2D([],[],color='grey',ls=':')],['弱激励可行区间','无可行区间','基准 P=0.8'] if cn else ['Weak-incentive interval','No feasible interval','Baseline P=0.8'])
        notes.append('Legends explain stability colors, interval markers, infeasible crosses and baseline line.')
    if key=='A2':
        colors=axes[0].images[0].cmap.colors
        legend(axes[0],[Patch(facecolor=colors[1]),Patch(facecolor=colors[0],edgecolor='#888888')],['局部渐近稳定','不稳定'] if cn else ['Locally asymptotically stable','Unstable'])
        axes[0].set_ylabel('角色角点（M O R）' if cn else 'Role corner (M O R)',fontproperties=font)
        notes.append('Panel A stability legend and role-code axis added; colors are distinct from panel B role categories.')
    if key=='A6':
        ax=axes[0];assert len(ax.lines)==1;lo=ax.lines[0];oldlim=(ax.get_xlim(),ax.get_ylim())
        d=pd.read_csv(source/'core/results/directional_thresholds.csv')
        np.testing.assert_array_equal(lo.get_ydata(),d.lower.to_numpy())
        np.testing.assert_array_equal(lo.get_xdata(),np.arange(len(d)))
        lo.set_markersize(5);lo.set_markerfacecolor('white');lo.set_markeredgewidth(1.2)
        legend(ax,[lo],['阈值估计（成功下端点）'] if cn else ['Threshold estimate (successful lower endpoint)'])
        ax.set_xlabel('冲击方向' if cn else 'Shock direction',fontproperties=font)
        ax.set_ylabel('标准化冲击幅度' if cn else 'Normalized shock magnitude',fontproperties=font)
        # A rounded plot annotation does not replace the full-precision CSV.
        for i,value in enumerate(d.lower):
            ax.annotate(f'{value:.3f}',(i,value),xytext=(0,-15 if value>.95 else 9),textcoords='offset points',ha='center',fontproperties=font)
        np.testing.assert_array_equal(lo.get_ydata(),d.lower.to_numpy())
        assert oldlim==(ax.get_xlim(),ax.get_ylim())
        assert len(ax.lines)==1 and len(lo.get_ydata())==8
        notes.append('One point per direction: exact successful lower endpoint at the category center. Upper endpoints remain in directional_thresholds.csv; bracket width <=2.45e-5 is search resolution, not an integration-error bound or confidence interval. Single-role annotations round to 1.000; complete withdrawal remains unsuccessful.')
    if key=='A8':
        ax=axes[0];leg=ax.get_legend();h=list(leg.legend_handles);labels=[t.get_text() for t in leg.get_texts()]
        h.append(Line2D([],[],color='black',marker='o',ms=3,ls=''));labels.append('单次扰乱的总效应' if cn else 'Total-order per scramble');legend(ax,h,labels)
        notes.append('Black-dot legend added; dots are individual scramble estimates, not confidence bounds.')
    if key=='A9':
        ax=axes[0];leg=ax.get_legend();h=list(leg.legend_handles);labels=[t.get_text() for t in leg.get_texts()]
        h.extend([Line2D([],[],color='black',ls='-'),Line2D([],[],color='black',ls='--')]);labels.extend(['种子 813','种子 1813'] if cn else ['Seed 813','Seed 1813']);legend(ax,h,labels)
        notes.append('Solid/dashed scramble legend restored after abbreviated panel titles.')
    if key=='A10':
        legend(axes[0],[Line2D([],[],marker='o',color='black',ls=''),Line2D([],[],marker='x',color='black',ls='')],['角色平均模型阈值','全部节点中的最大阈值'] if cn else ['Role-model threshold','Maximum across all nodes'])
        tr=pd.read_csv(source/'robustness/assortative_N300_g0_trajectories.csv');z=tr[tr.case=='formation_0.14'].iloc[-1];err=max(abs(z['node_'+r]-z['mf_'+r]) for r in 'MOR')
        notes.append(f'Legend distinguishes role-model and all-node thresholds. Graph 0 endpoint gap is {err:.9f}, distinct from the across-graph maximum.')
    return notes
