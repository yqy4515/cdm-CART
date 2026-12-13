import sys,unittest
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from paper1_model import *
FIX=Path(__file__).resolve().parent/'fixtures'

class ModelTests(unittest.TestCase):
    def test_known_baseline_and_equilibrium_residuals(self):
        m=Model(baseline());ep=m.endpoints()
        np.testing.assert_allclose([m.eL,m.eH,m.maintenance()[1]],[.3,.84600974245,.06451875],atol=5e-8,rtol=0)
        self.assertTrue(ep['low_stable'] and ep['high_stable'])
        np.testing.assert_allclose(m.rhs(m.low),0,atol=1e-14)
        np.testing.assert_allclose(m.rhs(m.high),0,atol=1e-14)

    def test_against_original_R_equations_80_parameter_state_pairs(self):
        for r in pd.read_csv(FIX/'r_equations.csv').to_dict('records'):
            p=changed(baseline(),delta=r['delta'],kappa=r['kappa'],P=r['P'])
            p['degree'][0]=r['degree_M'];p['Omega']=mixing_random(p['nu'],p['degree']);m=Model(p)
            y=np.array([r[k] for k in ['M','O','R','e']])
            np.testing.assert_allclose(m.rhs(y),[r['rhs_'+str(i)] for i in range(1,5)],atol=3e-13,rtol=0)
            np.testing.assert_allclose(m.payoff(y[:3],y[3]),[r['payoff_'+str(i)] for i in range(1,4)],atol=3e-13,rtol=0)
            np.testing.assert_allclose([m.output(y[:3]),m.A(y[:3]),m.H(y[:3]),m.eL,m.eH],[r[k] for k in ['Q','A','H','eL','eH']],atol=3e-13,rtol=0)
            J=np.array([[r[f'J_{a}_{b}'] for b in range(1,5)] for a in range(1,5)])
            np.testing.assert_allclose(m.jacobian(y),J,atol=3e-13,rtol=0)

    def test_R_trajectory_same_RK4_protocol(self):
        ref=pd.read_csv(FIX/'r_trajectory.csv');y0=ref[['M','O','R','e']].iloc[0].values
        got=integrate(Model(baseline()),y0,100,.1,sample_dt=.1)
        np.testing.assert_allclose(got['trajectory'][:,0,:],ref[['M','O','R','e']],atol=2e-12,rtol=0)

    def test_edge_strategy_enumeration(self):
        m=Model(baseline());x=np.array([.2,.4,.8]);total=0.
        for a in range(3):
            for b in range(3):
                for sa in [0,1]:
                    for sb in [0,1]:
                        prob=(x[a] if sa else 1-x[a])*(x[b] if sb else 1-x[b])
                        total+=m.W[a,b]*prob*g(sa*m.chi[a]+sb*m.chi[b],m.p['delta'])
        self.assertAlmostEqual(total,m.output(x),places=14)
        self.assertAlmostEqual(m.C*m.H(x),m.A(x),places=14)

    def test_bottleneck_uses_policy_threshold_not_raw_margin(self):
        p=baseline();p['cost'][1]=.33;m=Model(p)
        self.assertEqual(ROLES[np.argmin(m.endpoints()['high_margin'])],'O')
        self.assertEqual(m.maintenance()[2],'M')

    def test_state_domain_and_undirected_edge_validation(self):
        p=baseline();p['Omega'][0]=[1,0,0]
        with self.assertRaises(ValueError):Model(p)
        p=baseline();p['R']=np.full(3,10.)
        with self.assertRaises(ValueError):Model(p)
        m=Model(baseline())
        with self.assertRaises(ValueError):shock_states(m,[.85],[1,1,1,1])
        with self.assertRaises(ValueError):integrate(m,[.5,.5,.5,-.01],100)

    def test_zero_policy_slope_zero_margin_not_strictly_stable(self):
        p=baseline();p['psi'][0]=0;m=Model(p)
        p['cost'][0]=p['B']*m.eH*m.F(np.ones(3))[0]+p['b'][0]
        self.assertTrue(np.isposinf(Model(p).maintenance()[0][0]))

    def test_threshold_edge_cases(self):
        self.assertEqual(summarize_threshold([0,.1,.2],[False]*3)['status'],'zero_shock_fails')
        self.assertEqual(summarize_threshold([0,.1,.2],[True]*3)['status'],'no_failure_within_tested_domain')
        self.assertEqual(summarize_threshold([0,.1,.2],[True,False,True])['status'],'nonmonotone')
        r=summarize_threshold([0,.1,.2],[True,True,False]);self.assertEqual((r['lower'],r['upper']),(.1,.2))

    def test_jacobian_against_finite_difference(self):
        m=Model(baseline());y=np.array([.2,.5,.7,.6]);h=1e-6;I=np.eye(4)
        numerical=np.column_stack([(m.rhs(y+h*v)-m.rhs(y-h*v))/(2*h) for v in I])
        np.testing.assert_allclose(m.jacobian(y),numerical,atol=1e-9,rtol=0)

    def test_RK4_against_independent_adaptive_integrator(self):
        m=Model(baseline());y0=np.array([.25,.3,.4,.55])
        r=integrate(m,y0,100,.1,sample_dt=1)
        sol=solve_ivp(lambda t,y:m.rhs(y),(0,100),y0,method='DOP853',rtol=1e-11,atol=1e-13,t_eval=r['times'])
        self.assertTrue(sol.success)
        np.testing.assert_allclose(r['trajectory'][:,0,:],sol.y.T,atol=2e-7,rtol=0)

    def test_immediate_safety_includes_time_zero(self):
        m=Model(baseline());y,_=shock_states(m,[.45],[1,1,1,1]);r=integrate(m,y,100,.1)
        self.assertLess(r['min_e'][0],.5)
        self.assertLessEqual(r['min_e'][0],m.eH-.45)

    def test_recovery_requires_all_roles_and_dwell(self):
        m=Model(baseline());r=integrate(m,[0.,1.,1.,m.eH],100,.1)
        self.assertFalse(r['recovered'][0])
        r=integrate(m,m.high,20,.1)
        self.assertTrue(r['recovered'][0]);self.assertEqual(r['recovery_time'][0],0.)

if __name__=='__main__':unittest.main(verbosity=2)
