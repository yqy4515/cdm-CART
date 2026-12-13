"""Targeted regression checks against supplied/freshly rerun original R outputs.
Run run_r_figures.py first. These tests do not rerun unrelated experiments.
"""
from pathlib import Path
import os,sys,unittest
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(HERE))
from r_figure_protocol import Model,baseline,rk4,classify
RES=Path(os.environ.get('PAPER1_R_TEST_ARTIFACTS',str(HERE/'artifacts')))/'results'
REF=HERE/'tests/fixtures/r_figures'
class RFigures(unittest.TestCase):
 def test_slice(self):
  r=pd.read_csv(REF/'v5_basin_slice.csv');p=pd.read_csv(RES/'r_formation_slice.csv')
  np.testing.assert_allclose(r[['x0','e0']],p[['x0','e0']],rtol=0,atol=1e-12)
  self.assertEqual(r.state.tolist(),p.state.tolist())
 def test_seed_types(self):
  r=pd.read_csv(REF/'v5_seed_type_thresholds.csv');p=pd.read_csv(RES/'r_seed_type_thresholds.csv')
  self.assertEqual(r.seed_type.tolist(),p.seed_type.tolist());np.testing.assert_allclose(r.minimum_seed,p.minimum_seed,atol=1e-12,rtol=0)
 def test_formation_curves(self):self.compare_traces('r_formation_trajectories')
 def test_shock_curves(self):self.compare_traces('r_shock_trajectories')
 def compare_traces(self,name):
  r=pd.read_csv(REF/(name+'.csv'));p=pd.read_csv(RES/(name+'.csv'))
  self.assertEqual(r.series.tolist(),p.series.tolist())
  np.testing.assert_allclose(r[['time','M','O','R','e']],p[['time','M','O','R','e']],atol=1e-10,rtol=0)
 def test_policy_all_structures(self):
  r=pd.read_csv(REF/'v5_policy_resilience_response.csv');p=pd.read_csv(RES/'r_policy_resilience_response.csv')
  self.assertEqual(r.scenario.tolist(),p.scenario.tolist());self.assertEqual(r.monotone.tolist(),p.monotone.tolist())
  np.testing.assert_allclose(r[['P','critical_joint_shock','recovery_time']],p[['P','critical_joint_shock','recovery_time']],atol=1e-10,rtol=0,equal_nan=True)
 def test_event_time(self):
  m=Model(baseline());t,y=rk4(m,m.high,2,.2,[[.22,.22,.22,.12]])
  np.testing.assert_allclose(y[4,0],m.high,atol=1e-14,rtol=0)
  np.testing.assert_allclose(y[5,0],m.high-np.array([.22,.22,.22,.12]),atol=1e-14,rtol=0)
 def test_rolewise_classification(self):
  self.assertEqual(classify([[0,1,1,.85]])[0],'mixed')
if __name__=='__main__':unittest.main()
