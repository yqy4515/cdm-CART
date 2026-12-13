"""Assemble submission figures/tables and a machine-readable evidence map."""
from pathlib import Path
import argparse,json,shutil
import pandas as pd

NOTATION=[('x_M,x_O,x_R','Role participation shares','State variables; not latent attitudes'),('e','Environmental condition','Normalized stock, not observed water quality'),('nu,d,Omega','Role shares, degrees and mixing','Fixed baseline structure; undirected edge balance'),('R,chi','Role resource and per-edge resource','chi=R/d; baseline R=1'),('delta,kappa','Production curvature and allocation','Baseline convex production; kappa blends equal sharing'),('Q,Q_ref,C,H,A','Output, reference, capacity, utilization, action','Q_ref fixed across comparisons; A=C H'),('P,r,psi','Policy intensity, coverage and responsiveness','P exogenous; baseline manager-mediated coverage'),('B,b,c','Environmental valuation, private benefit, cost','Assumed normalized parameters'),('rho,gamma,theta,mu','Regeneration, restoration, pressure and action effectiveness','Environmental feedback; mu C <= 1'),('P_H,a and P_H','Role and system maintenance thresholds','Signed role thresholds; system maximum'),('e_crit,T,epsilon','Safety line, time window and return tolerance','Protocol-specific operational choices')]
GOVERNANCE=[('Relational output','Same participation can produce different output','Structure and task resources','Task-specific resources and productivity'),('Formation','Negative local margins coexist with finite-seed success','Coordinated mobilization and initial environmental repair','Initial conditions and mobilization costs'),('Maintenance','All role margins must support participation','Role-specific threshold diagnosis','Role-specific deficits and policy responses'),('Safety','Immediate environmental loss imposes a ceiling','Environmental protection and shock mitigation','Locally agreed environmental safety indicator'),('Recovery speed','Time can improve after tolerance plateaus','Sustained incentives during recovery','Recovery horizon and support costs')]
PROTOCOLS=[('Main formation slice','180; unresolved rerun from same start to 900','.5','31 x 31; high every x>=.9 and e>=.72; low every x<=.1 and e<=.5'),('Main formation paths','300','.25','Two neighboring states; trajectories are illustrations'),('Seed scans','180/900','.5','33 points .01-.99; 5 directions; repair .55 of environmental gap'),('Main shock paths','120','.2','Event t=1; role/environment losses .22/.12 and .80/.40; return .03 until end'),('Main policy tolerance','180','.5','Event t=1; equal four-state loss; terminal distance .05; e>=.5; grid .075 plus 5 refinements'),('Main policy recovery','180','.25','Loss .20/.12; recovery .03 until end; 13 P values, 3 structures'),('Auxiliary directional thresholds','1000','.1','8 directions; lower-endpoint estimates; brackets in CSV; tolerance .02; dwell20; no clipping; separate from main'),('Definition sensitivity','120/180/260','.5','Cooperation-only; grid 0,.25,.50,.75,.95; six refinements; terminal .05'),('Sobol','180','.5','2 scrambles; base N4096; 9 independent uniform inputs; 45056 rows/seed'),('Matched node maintenance/formation/shock','180/300/119','.5','300 nodes; 12 graphs/family; random/assortative/clustered; all-role classification')]

def run(out,N=4096,graphs=12):
    out=Path(out);sub=out/'submission';fig=sub/'figures';tab=sub/'tables';fig.mkdir(parents=True,exist_ok=True);tab.mkdir(exist_ok=True)
    rows=[]
    def add(fid,source,generator,data,section,role):
        for ext in ['png','pdf','svg']:
            f=out/(source+'.'+ext)
            if f.exists():shutil.copy2(f,fig/(fid+'.'+ext))
        rows.append(dict(id=fid,kind='figure',section=section,source=source,generator=generator,data=data,role=role,output='submission/figures/'+fid+'.png'))
    titles=['Feedback model','Relational output','Formation','Maintenance envelope','Shock trajectories','Policy tolerance and recovery']
    for i,title in enumerate(titles,1):
        src=f'core/figures/figure_{i:02d}';mf=pd.read_csv(out/'core/figure_manifest.csv');r=mf[mf.figure==f'figure_{i:02d}'].iloc[0]
        add(f'Figure_{i}',src,'src/core/'+r.generator,str(r.data_sources),'Methods' if i==1 else 'Results',title)
    amap=[('Figure_A1','A1_endpoints','Appendix 1'),('Figure_A2','A2_structural_scenarios','Appendix 2'),('Figure_A3','A3_structure_map','Appendix 2'),('Figure_A4','A4_role_formation','Appendix 2'),('Figure_A5','A5_role_shocks','Appendix 2'),('Figure_A6','A6_directional_thresholds','Appendix 2'),('Figure_A7','A7_definition_sensitivity','Appendix 3')]
    af=pd.read_csv(out/'appendices/appendix_figure_manifest.csv')
    for fid,name,section in amap:
        r=af[af.figure==name].iloc[0];add(fid,'appendices/figures/'+name,'src/appendices.py',r.sources,section,r.caption)
    for fid,name,data in [('Figure_A8','S1_repaired_sobol','sobol_final_summary.csv'),('Figure_A9','S2_sobol_convergence','sobol_indices_all.csv'),('Figure_A10','S4_matched_node_audit','network_node_all.csv;network_graph_diagnostics.csv;assortative_N300_g0_trajectories.csv')]:
        add(fid,'robustness/figures/'+name,'src/robustness/summarize_results.py',data,'Appendix 3' if fid!='Figure_A10' else 'Appendix 4','Sensitivity' if fid!='Figure_A10' else 'Matched node closure audit')
    tables={
    'Table_1_notation':pd.DataFrame(NOTATION,columns=['symbol','meaning','interpretation']),
    'Table_2_governance_diagnosis':pd.DataFrame(GOVERNANCE,columns=['stage','finding','conditional_response','application_information']),
    'Table_A1_parameters':pd.read_csv(out/'appendices/Table_A1_parameters.csv'),
    'Table_A3_protocols':pd.DataFrame(PROTOCOLS,columns=['experiment','horizon','dt','definition']),
    'Table_A4_synthetic_case':pd.read_csv(out/'core/results/synthetic_case.csv'),
    'Table_A5_LHS':pd.read_csv(out/'core/results/parameter_summary.csv'),
    'Table_A6_coverage':pd.read_csv(out/'core/results/coverage_checks.csv'),
    'Table_A7_sensitivity':pd.read_csv(out/'appendices/sensitivity_definitions.csv'),
    'Table_A8_Sobol':pd.read_csv(out/'robustness/sobol_final_summary.csv'),
    'Table_A9_node':pd.read_csv(out/'robustness/network_node_summary.csv'),
    'Table_A2_endpoints':pd.read_csv(out/'core/results/baseline.csv')}
    for name,df in tables.items():
        df.to_csv(tab/(name+'.csv'),index=False,float_format='%.17g');df.to_html(tab/(name+'.html'),index=False,border=0)
        rows.append(dict(id=name,kind='table',section='Main' if name.startswith(('Table_1_','Table_2_')) else 'Appendix',source='src/assemble.py:tables',generator='src/assemble.py',data='See tables dictionary in generator; fixed wording or regenerated CSVs',role=name,output='submission/tables/'+name+'.csv'))
    table_sources={
        'Table_1_notation':'src/assemble.py:NOTATION', 'Table_2_governance_diagnosis':'src/assemble.py:GOVERNANCE',
        'Table_A1_parameters':'appendices/Table_A1_parameters.csv','Table_A3_protocols':'src/assemble.py:PROTOCOLS',
        'Table_A4_synthetic_case':'core/results/synthetic_case.csv','Table_A5_LHS':'core/results/parameter_summary.csv',
        'Table_A6_coverage':'core/results/coverage_checks.csv','Table_A7_sensitivity':'appendices/sensitivity_definitions.csv',
        'Table_A8_Sobol':'robustness/sobol_final_summary.csv','Table_A9_node':'robustness/network_node_summary.csv',
        'Table_A2_endpoints':'core/results/baseline.csv'}
    for row in rows:
        if row['kind']=='table':
            row['source']=row['data']=table_sources[row['id']]
        elif row['data']=='nan':row['data']='src/core/make_figures.py:conceptual diagram'
        else:
            prefix='core/results/' if row['source'].startswith('core/') else 'appendices/' if row['source'].startswith('appendices/') else 'robustness/'
            row['data']=';'.join(x if '/' in x else prefix+x for x in row['data'].split(';'))
    pd.DataFrame(rows).to_csv(sub/'evidence_manifest.csv',index=False)
    baseline=pd.read_csv(out/'core/results/baseline.csv');surface=pd.read_csv(out/'appendices/structure_map.csv');sl=pd.read_csv(out/'core/results/r_formation_slice.csv')
    evidence=dict(eL=float(baseline.eL.iloc[0]),eH=float(baseline.eH.iloc[0]),P_H=float(baseline.P_H.iloc[0]),formation_counts=sl.state.value_counts().to_dict(),structure_grid_points=len(surface),raw_margin_vs_threshold_disagreements=int((surface.raw_weakest!=surface.binding_role).sum()),binding_role_counts=surface.binding_role.value_counts().to_dict(),sobol_base_N=N,graphs_per_family=graphs,expected_node_rows=3*graphs*11)
    (sub/'key_results.json').write_text(json.dumps(evidence,indent=2))
    print('Submission assembly complete: 16 figures, 11 tables.',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--N',type=int,default=4096);ap.add_argument('--graphs',type=int,default=12);a=ap.parse_args();run(a.out,a.N,a.graphs)
