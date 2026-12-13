from pathlib import Path
import sys,json,numpy as np,pandas as pd
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'src/core'))
from paper1_model import Model,baseline,shock_states,integrate
from run_all import DIRECTIONS
m=Model(baseline());d=pd.read_csv(root/'results/core/results/directional_thresholds.csv');ys=[];meta=[]
for r in d.itertuples():
 for bound in ['lower','upper']:
  amp=getattr(r,bound);y,_=shock_states(m,[amp],DIRECTIONS[r.test]);ys.append(y[0]);meta.append(dict(test=r.test,bound=bound,amplitude=amp))
rr=integrate(m,ys,1000,.1,.02,20.,1.)
for i,row in enumerate(meta):
 row.update(min_e=float(rr['min_e'][i]),returned=bool(rr['recovered'][i]),success=bool(rr['min_e'][i]>=.5-1e-12 and rr['recovered'][i] and m.endpoints()['high_stable']))
 assert row['success']==(row['bound']=='lower'),row
import argparse
ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
pd.DataFrame(meta).to_csv(args.out,index=False)
print('PASS: all 8 lower endpoints succeed; all 8 upper endpoints fail under original protocol')
print('bracket width', (d.upper-d.lower).min(),(d.upper-d.lower).max())
