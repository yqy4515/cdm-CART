"""Rerun only the three previously discrepant figure groups, entirely in Python."""
from pathlib import Path
import argparse
from r_figure_protocol import generate
from r_figure_plots import build_target_figures

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path(__file__).parent/'artifacts');ap.add_argument('--figures-only',action='store_true');a=ap.parse_args()
    if not a.figures_only:generate(a.out)
    build_target_figures(a.out)
    import pandas as pd, json, platform, sys
    manifest = a.out/'figure_manifest.csv'
    if manifest.exists():
        table=pd.read_csv(manifest).fillna('')
        mapping=pd.read_csv(a.out/'r_figure_manifest.csv')
        for _,row in mapping.iterrows():
            hit=table.figure==row.python_figure
            table.loc[hit,'data_sources']=';'.join(x+'.csv' for x in row.data.split(';'))
            table.loc[hit,'generator']='r_figure_plots.py'
            table.loc[hit,'title']='Original R '+row.original_R_figure+' panels '+row.panels
        table.to_csv(manifest,index=False)
    import numpy,matplotlib
    (a.out/'r_run_metadata.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),numpy=numpy.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__,scope='Only the three requested R figure groups were rerun'),indent=2))
    from run_all import write_manifest
    write_manifest(a.out)
    print('Three R-aligned figure groups complete',flush=True)
if __name__=='__main__':main()
