"""All main-text figures are drawn only from regenerated CSV files."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import ListedColormap

COLORS=['#0072B2','#D55E00','#009E73','#CC79A7']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'paper1-v1','savefig.dpi':300})

def build_figures(out):
    out=Path(out);fdir=out/'figures';fdir.mkdir(exist_ok=True);rows=[]
    def read(name):return pd.read_csv(out/'results'/(name+'.csv'))
    def save(fig,number,title,sources):
        name=f'figure_{number:02d}'
        for ext in ['png','pdf','svg']:
            fig.savefig(fdir/(name+'.'+ext),bbox_inches='tight',metadata={'Creator':'Paper1 Python reproduction','CreationDate':None,'ModDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else None)
        plt.close(fig)
        rows.append(dict(figure=name,title=title,data_sources=';'.join(sources),generator='make_figures.py'))
    fig,ax=plt.subplots(figsize=(11,3.4));ax.set(xlim=(0,12),ylim=(0,4));ax.axis('off')
    positions=[(.2,2),(3.2,2),(6.2,2),(9.2,2)]
    labels=['Role participation\n$x_M,x_O,x_R$','Relational output\n$Q$, $A=CH$','Environmental state\n$e$','Payoff differences\n$\\Delta_M,\\Delta_O,\\Delta_R$']
    for (x,y),s in zip(positions,labels):
        ax.add_patch(FancyBboxPatch((x,y),2.5,1,boxstyle='round,pad=.12',facecolor='#EAF3F8',edgecolor=COLORS[0]))
        ax.text(x+1.25,y+.5,s,ha='center',va='center')
    for i in range(3):ax.annotate('',xy=(positions[i+1][0]-.15,2.5),xytext=(positions[i][0]+2.65,2.5),arrowprops=dict(arrowstyle='->',lw=1.5))
    ax.annotate('',xy=(1.45,1.85),xytext=(10.45,1.85),arrowprops=dict(arrowstyle='->',connectionstyle='arc3,rad=-.22',lw=1.5))
    ax.text(6,.55,'Payoff-dependent strategy adjustment',ha='center')
    ax.text(4.45,3.65,'Fixed role structure and resources',ha='center',fontsize=10)
    ax.text(10.45,3.65,'Given policy P',ha='center',fontsize=10)
    save(fig,1,'Model feedback and analytical objects',[])

    df=read('structure_curves');ss=read('structure_summary');fig,ax=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
    for i,(name,g) in enumerate(df.groupby('scenario',sort=False)):ax[0].plot(g.common_x,g.A,color=COLORS[i],ls=['-','--',':'][i],label=name)
    ax[0].set(xlabel='Common participation',ylabel='Output A (fixed reference)',title='A. Structure and output');ax[0].legend(fontsize=8)
    ix=np.arange(len(ss))
    for j,key in enumerate(['C','H','A']):ax[1].bar(ix+(j-1)*.23,ss[key],.23,label={'C':'Capacity','H':'Utilization','A':'Action'}[key],color=COLORS[j])
    ax[1].set_xticks(ix,ss.scenario,rotation=12,ha='right');ax[1].set(title='B. Same role participation (0.2, 0.5, 0.5)',ylabel='Normalized quantity');ax[1].legend()
    save(fig,2,'Participation and relational output',['structure_curves.csv','structure_summary.csv'])

    df=read('maintenance_envelope');fig,ax=plt.subplots(figsize=(6.5,4),layout='constrained')
    for i,(role,g) in enumerate(df.groupby('role',sort=False)):ax.plot(g.kappa,g.threshold,label=f'Role {role}',color=COLORS[i])
    sys=df.drop_duplicates('kappa');ax.plot(sys.kappa,sys.system,'k--',lw=2,label='Upper envelope');ax.axhline(0,c='#777777',lw=.8)
    ax.axvline(.35,color='#999999',ls=':',label='Baseline allocation');ax.set(xlabel='Equal-share weight kappa',ylabel='Role policy threshold',title='Role-specific maintenance constraints');ax.legend(fontsize=8)
    save(fig,4,'Role-specific maintenance envelope',['maintenance_envelope.csv'])

    from r_figure_plots import build_target_figures
    build_target_figures(out)
    for number,title,sources in [
        (3,'Original R formation slice, 300-time trajectories and five seed types',['r_formation_slice.csv','r_formation_trajectories.csv','r_seed_type_thresholds.csv']),
        (5,'Original R moderate and severe shocks through time 120',['r_shock_trajectories.csv']),
        (6,'Original R policy response in three structures through time 180',['r_policy_resilience_response.csv'])]:
        rows.append(dict(figure=f'figure_{number:02d}',title=title,data_sources=';'.join(sources),generator='r_figure_plots.py'))
    rows.sort(key=lambda r:r['figure'])
    pd.DataFrame(rows).to_csv(out/'figure_manifest.csv',index=False)
