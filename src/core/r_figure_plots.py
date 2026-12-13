"""Match original R panel content, axes, ranges, scenarios and graphical types."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from r_figure_protocol import SEEDS,SCENARIOS

SOCIAL='#2C6EAA'; ENV='#3A8F5D';POLICY='#D07A28'
SCOL=['#0072B2','#666666','#009E73'];STATE=['#D9E2E8','#F3C969','#4477AA']

def font_setup():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.unicode_minus':False,
                         'axes.spines.top':True,'axes.spines.right':True,'pdf.fonttype':42,
                         'svg.fonttype':'path','svg.hashsalt':'paper1-es-v1','savefig.dpi':300})

def build_target_figures(out):
    out=Path(out);fd=out/'figures';fd.mkdir(parents=True,exist_ok=True);font_setup()
    def read(name):return pd.read_csv(out/'results'/(name+'.csv'))
    def save(fig,name):
        for ext in ['png','pdf','svg']:
            meta={'Creator':'Paper1 R-aligned Python','CreationDate':None,'ModDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else None
            fig.savefig(fd/(name+'.'+ext),metadata=meta)
        plt.close(fig)
    basin=read('r_formation_slice');tr=read('r_formation_trajectories');seeds=read('r_seed_type_thresholds')
    fig,ax=plt.subplots(1,3,figsize=(13,5.8));fig.subplots_adjust(left=.075,right=.985,bottom=.24,top=.91,wspace=.52)
    d=basin.assign(code=basin.state.map({'low':0,'mixed':1,'high':2})).pivot(index='e0',columns='x0',values='code')
    ax[0].pcolormesh(d.columns,d.index,d,cmap=ListedColormap(STATE),vmin=-.5,vmax=2.5,shading='nearest')
    ax[0].contour(d.columns,d.index,d.to_numpy()==2,levels=[.5],colors=['#202020'],linewidths=1.4)
    ax[0].set(xlabel='Initial common participation',ylabel='Initial environmental condition',title='A. Initial-condition slice',xlim=(d.columns[0]-(d.columns[1]-d.columns[0])/2,d.columns[-1]+(d.columns[1]-d.columns[0])/2),ylim=(.035,.965))
    ax[0].legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(STATE,['Low','Unclassified','High'])],loc='upper left',fontsize=6,frameon=False)
    for j,(_,g) in enumerate(tr.groupby('series',sort=False)):
        ax[1].plot(g.time,g[['M','O','R']].mean(axis=1),color=SOCIAL,lw=1.8)
        ax[1].plot(g.time,g.e,color=ENV,ls='--',lw=1.8)
        ax[1].plot(0,g.M.iloc[0],'o',mfc='none' if j==0 else 'black',mec='black',ms=5)
    ax[1].set(xlabel='Time',ylabel='Participation or environment',title='B. Neighboring initial conditions',xlim=(-12,312),ylim=(-.04,1.04),xticks=np.arange(0,301,50))
    ax[1].legend(handles=[Line2D([],[],color=SOCIAL,label='Mean participation'),Line2D([],[],color=ENV,ls='--',label='Environment'),Line2D([],[],color='black',marker='o',mfc='none',ls='',label='Low-side initial state'),Line2D([],[],color='black',marker='o',ls='',label='High-side initial state')],loc='center right',fontsize=6,frameon=False)
    shown=seeds.minimum_seed.fillna(1.03);x=np.arange(5)
    ax[2].bar(x,shown,color=['#0072B2','#D55E00','#009E73','#6A51A3','#CC79A7'],edgecolor='black',width=.8)
    ax[2].set_xticks(x,['Manager','Operator','Resident','Joint','Joint + repair'],rotation=60,ha='right',fontsize=8)
    ax[2].set(ylabel='First successful grid seed',title='C. Formation by seed type',ylim=(0,1.144))
    for i,v in enumerate(seeds.minimum_seed):ax[2].text(i,min(shown.iloc[i]+.035,1.075),'Not reached' if pd.isna(v) else f'{v:.2f}',ha='center',fontsize=8)
    save(fig,'figure_03')
    shock=read('r_shock_trajectories');policy=read('r_policy_resilience_response')
    def shock_panels(axes):
        for j,(name,g) in enumerate(shock.groupby('series',sort=False)):
            ls='-' if j==0 else '--';label=['Moderate shock','Severe shock'][j]
            axes[0].plot(g.time,g[['M','O','R']].mean(axis=1),ls=ls,color=SOCIAL,lw=1.9,label=label)
            axes[1].plot(g.time,g.e,ls=ls,color=ENV,lw=1.9,label=label)
        for a in axes:a.set(xlabel='Time (shock at t=1)',xlim=(-4.8,124.8),ylim=(-.04,1.04),xticks=np.arange(0,121,20));a.axvline(1,color=POLICY,ls=':',lw=1)
        axes[0].set(ylabel='Unweighted mean participation',title='A. Participation after joint shocks');axes[1].set(ylabel='Environmental condition',title='B. Environmental safety and recovery')
        axes[1].axhline(.5,color='#595959',ls=':',lw=1,label='Safety line')
        for a in axes:a.legend(loc='lower right',fontsize=8,frameon=False)
    def policy_panels(axes):
        lo,hi=policy.critical_joint_shock.min(),policy.critical_joint_shock.max();pad=(hi-lo)*.04
        rt=policy.recovery_time.replace([np.inf,-np.inf],np.nan);yl=rt.min();yh=rt.max()*1.08;dp=(yh-yl)*.04
        for name,color in zip(SCENARIOS,SCOL):
            g=policy[policy.scenario==name]
            axes[0].step(g.P,g.critical_joint_shock,where='post',color=color,lw=1.8,label=dict(zip(SCENARIOS,['Baseline','Equal degree','Resident hubs']))[name])
            axes[0].plot(g.P,g.critical_joint_shock,'o',color=color,ms=3)
            axes[1].plot(g.P,g.recovery_time,'o-',color=color,lw=1.6,ms=3,label=dict(zip(SCENARIOS,['Baseline','Equal degree','Resident hubs']))[name])
            miss=~np.isfinite(g.recovery_time)
            axes[1].plot(g.loc[miss,'P'],np.repeat(yh,miss.sum()),'x',color=color,ms=6,mew=1.5)
        axes[0].set(ylabel='Critical joint loss (grid lower bound)',title='A. Policy and shock tolerance',ylim=(lo-pad,hi+pad))
        axes[1].set(ylabel='Recovery time within window',title='B. Policy and recovery time',ylim=(yl-dp,yh+dp))
        for a in axes:a.set(xlabel='Policy P',xlim=(.064,1.036),xticks=np.arange(.2,1.01,.2))
        axes[0].legend(loc='lower right',fontsize=8,frameon=False)
        handles,labels=axes[1].get_legend_handles_labels();handles.append(Line2D([],[],color='black',marker='x',ls=''));labels.append('No recovery within window')
        axes[1].legend(handles,labels,loc='upper right',fontsize=7,frameon=False)
    # Current manuscript presents shock and policy results as two separate figures.
    fig,ax=plt.subplots(1,2,figsize=(2500/220,950/220));fig.subplots_adjust(left=.095,right=.985,bottom=.16,top=.9,wspace=.24)
    shock_panels(ax);save(fig,'figure_05')
    fig,ax=plt.subplots(1,2,figsize=(2500/220,950/220));fig.subplots_adjust(left=.095,right=.985,bottom=.16,top=.9,wspace=.24)
    policy_panels(ax);save(fig,'figure_06')
    pd.DataFrame([
        {'python_figure':'figure_03','original_R_figure':'图04','panels':'A B C','data':'r_formation_slice;r_formation_trajectories;r_seed_type_thresholds'},
        {'python_figure':'figure_05','original_R_figure':'图07','panels':'A B','data':'r_shock_trajectories'},
        {'python_figure':'figure_06','original_R_figure':'图07','panels':'A B','data':'r_policy_resilience_response'},
    ]).to_csv(out/'r_figure_manifest.csv',index=False)
