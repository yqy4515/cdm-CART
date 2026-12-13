"""Paper 1 core equations. Role order is M, O, R; V(e)=e, no recruitment.

Equations port the supplied model_core_port.py / R/model_core.R. Vectorized
polynomial evaluation is algebraically equivalent to four edge strategies.
No historical ABM, Sobol or nonlinear-value extensions are implicitly enabled.
"""
from copy import deepcopy
import numpy as np

ROLES = ('M', 'O', 'R')

def mixing_random(nu, degree):
    stub = np.asarray(nu) * np.asarray(degree)
    return np.tile(stub / stub.sum(), (3, 1))

def g(z, delta):
    if delta <= 0 or not np.isfinite(delta):
        raise ValueError('delta must be positive')
    z = np.asarray(z, float)
    return z.copy() if delta == 1 else np.expm1(np.log(delta)*z)/(delta-1)

def baseline():
    p = dict(nu=np.array([.05,.25,.70]), degree=np.array([12.,8.,4.]),
             R=np.ones(3), B=1., delta=2., kappa=.35, P=.8, rL=.2, rH=.9,
             b=np.full(3,.02), psi=np.array([.22,.15,.08]),
             cost=np.array([.30,.25,.20]), rho=1., gamma=.5, theta=.7, mu=.65,
             coverage_weights=np.array([1.,0.,0.]), Q_ref=1.)
    p['Omega'] = mixing_random(p['nu'],p['degree'])
    p['Q_ref'] = Model(p, validate=False).output(np.ones(3)).item()
    return p

def changed(p, **kwargs):
    q = deepcopy(p)
    q.update(kwargs)
    return q

class Model:
    def __init__(self, p, validate=True):
        self.p = deepcopy(p)
        for k in ['nu','degree','R','b','psi','cost','coverage_weights','Omega']:
            self.p[k] = np.asarray(self.p[k], float)
        p = self.p
        if validate:
            self._check_inputs()
        chi = p['R']/p['degree']
        ga = g(chi, p['delta'])
        self.chi, self.ga = chi, ga
        self.G = g(chi[:,None]+chi[None,:],p['delta'])-ga[:,None]-ga[None,:]
        self.m = (1-p['kappa'])*chi[:,None]/(chi[:,None]+chi[None,:])+p['kappa']/2
        self.W = .5*(p['nu']*p['degree'])[:,None]*p['Omega']
        self.qlinear = (self.W.sum(0)+self.W.sum(1))*ga
        self.qcross = self.W*self.G
        self.fzero = p['degree']*np.sum(p['Omega']*self.m*ga[:,None],axis=1)
        self.flinear = p['degree'][:,None]*p['Omega']*self.m*self.G
        self.C = float(self.output(np.ones(3))/p['Q_ref'])
        if validate and p['mu']*self.C > 1+1e-10:
            raise ValueError('inadmissible: mu*C > 1')
        self.eL, self.eH = self.env_root(0.), self.env_root(self.C)
        self.low = np.array([0.,0.,0.,self.eL])
        self.high = np.array([1.,1.,1.,self.eH])

    def _check_inputs(self):
        p=self.p
        for key in ['nu','degree','R','b','psi','cost','coverage_weights']:
            if p[key].shape != (3,) or not np.isfinite(p[key]).all():
                raise ValueError(f'invalid {key}')
        if np.any(p['nu']<=0) or not np.isclose(p['nu'].sum(),1,atol=1e-12,rtol=0):
            raise ValueError('nu must be positive and sum to 1')
        if np.any(p['degree']<=0) or np.any(p['R']<=0):
            raise ValueError('positive degree and R required')
        om=p['Omega']; edge=(p['nu']*p['degree'])[:,None]*om
        if om.shape!=(3,3) or not np.isfinite(om).all() or np.any(om<0) or not np.allclose(om.sum(1),1,atol=1e-10,rtol=0):
            raise ValueError('Omega rows must be probabilities')
        if not np.allclose(edge,edge.T,atol=1e-9,rtol=0):
            raise ValueError('undirected edge balance violated')
        for k in ['B','P','rL','rH','gamma','theta','mu']:
            if not np.isfinite(p[k]) or p[k]<0: raise ValueError(f'invalid {k}')
        if not (p['rho']>0 and p['Q_ref']>0 and p['delta']>0 and 0<=p['kappa']<=1 and p['mu']<=1 and p['rL']<=p['rH']<=1):
            raise ValueError('parameter outside supported domain')
        if np.any(p['psi']<0) or np.any(p['cost']<0): raise ValueError('negative psi or cost')
        w=p['coverage_weights']
        if np.any(w<0) or not np.isclose(w.sum(),1,atol=1e-12,rtol=0):
            raise ValueError('coverage weights must be a probability vector')

    def output(self,x):
        x=np.asarray(x,float)
        return x@self.qlinear+np.sum((x@self.qcross)*x,axis=-1)

    def A(self,x): return self.output(x)/self.p['Q_ref']
    def H(self,x): return self.A(x)/self.C
    def F(self,x): return np.asarray(x)@self.flinear.T+self.fzero
    def coverage(self,x):
        return self.p['rL']+(self.p['rH']-self.p['rL'])*(np.asarray(x)@self.p['coverage_weights'])

    def payoff(self,x,e):
        p=self.p; x=np.asarray(x); e=np.asarray(e)
        return p['B']*e[...,None]*self.F(x)+p['b']+self.coverage(x)[...,None]*p['P']*p['psi']-p['cost']

    def rhs(self,y):
        y=np.asarray(y); x=y[...,:3]; e=y[...,3]; p=self.p
        dx=x*(1-x)*self.payoff(x,e)
        A=self.A(x)
        de=p['rho']*e*(1-e)+p['gamma']*A*(1-e)-p['theta']*e*(1-p['mu']*A)
        return np.concatenate([dx,de[...,None]],axis=-1)

    def env_root(self,A):
        p=self.p
        b=p['rho']-p['gamma']*A-p['theta']*(1-p['mu']*A)
        disc=np.sqrt(b*b+4*p['rho']*p['gamma']*A)
        # Stable positive root; avoid cancellation when b < 0.
        e=(b+disc)/(2*p['rho']) if b>=0 else (2*p['gamma']*A/(disc-b))
        if e < -1e-10 or e > 1+1e-10: raise ValueError('environment root out of domain')
        return float(e)

    def jacobian(self,y):
        p=self.p; y=np.asarray(y); x=y[:3]; e=y[3]; D=self.payoff(x,e)
        dD=p['B']*e*self.flinear+np.outer(p['psi']*p['P']*(p['rH']-p['rL']),p['coverage_weights'])
        J=np.zeros((4,4)); J[:3,:3]=np.diag((1-2*x)*D)+(x*(1-x))[:,None]*dD
        J[:3,3]=x*(1-x)*p['B']*self.F(x)
        gradA=(self.qlinear+x@(self.qcross+self.qcross.T))/p['Q_ref']
        J[3,:3]=gradA*(p['gamma']*(1-e)+p['theta']*p['mu']*e)
        J[3,3]=p['rho']*(1-2*e)-p['gamma']*self.A(x)-p['theta']*(1-p['mu']*self.A(x))
        return J

    def endpoints(self):
        le=np.linalg.eigvals(self.jacobian(self.low)).real
        he=np.linalg.eigvals(self.jacobian(self.high)).real
        return dict(eL=self.eL,eH=self.eH,C=self.C,
                    low_margin=self.payoff(self.low[:3],self.eL),
                    high_margin=self.payoff(self.high[:3],self.eH),
                    low_eigen=le,high_eigen=he,
                    low_stable=bool(np.max(le)<-1e-10),high_stable=bool(np.max(he)<-1e-10))

    def maintenance(self):
        p=self.p; non=p['B']*self.eH*self.F(np.ones(3))+p['b']-p['cost']
        slope=p['psi']*p['rH']; th=np.empty(3)
        for a in range(3):
            # A zero slope and zero margin is not strict stability.
            th[a]=-non[a]/slope[a] if slope[a]>0 else (-np.inf if non[a]>0 else np.inf)
        ph=float(th.max()); binding=ROLES[int(np.argmax(th))]
        return th,ph,binding


def integrate(model,y0,horizon=1000.,dt=.1,epsilon=.02,dwell=20.,sample_dt=1.,checkpoints=()):
    """Batched fixed-step RK4, without state clipping or early termination.

    Report finite-window terminal persistence: after the last sampled exit from
    the target epsilon box, require >= dwell time before T. Minima and distances
    use every integration step. Stored plotting traces can be less frequent.
    """
    y=np.atleast_2d(np.asarray(y0,float)).copy()
    if y.shape[1]!=4 or not np.isfinite(y).all() or np.any(y<0) or np.any(y>1):
        raise ValueError('initial state outside [0,1]^4')
    if dt<=0 or horizon<dwell or dwell<0 or epsilon<=0 or sample_dt<dt:
        raise ValueError('invalid integration protocol')
    n=round(horizon/dt); stride=round(sample_dt/dt)
    if abs(n*dt-horizon)>1e-9 or abs(stride*dt-sample_dt)>1e-9:
        raise ValueError('horizon and sample_dt must be multiples of dt')
    kcheck={round(float(t)/dt):float(t) for t in checkpoints}
    if any(k<0 or k>n or abs(k*dt-t)>1e-9 for k,t in kcheck.items()):
        raise ValueError('invalid checkpoint')
    def dist(target): return np.max(np.abs(y-target),axis=1)
    last_high=np.where(dist(model.high)>epsilon,0.,-dt)
    last_low=np.where(dist(model.low)>epsilon,0.,-dt)
    mine=y[:,3].copy(); violation=0.; times=[0.]; hist=[y.copy()]; snapshots={}
    def status(t):
        high=(t-last_high>=dwell+dt-1e-8)&(dist(model.high)<=epsilon)
        low=(t-last_low>=dwell+dt-1e-8)&(dist(model.low)<=epsilon)
        return high,low
    for k in range(1,n+1):
        f1=model.rhs(y); f2=model.rhs(y+.5*dt*f1)
        f3=model.rhs(y+.5*dt*f2); f4=model.rhs(y+dt*f3)
        y=y+dt*(f1+2*f2+2*f3+f4)/6
        if not np.isfinite(y).all(): raise FloatingPointError('nonfinite trajectory')
        violation=max(violation,float(np.max(-y)),float(np.max(y-1)))
        if violation>1e-8: raise FloatingPointError('state left invariant domain; refine dt')
        t=k*dt; mine=np.minimum(mine,y[:,3])
        last_high=np.where(dist(model.high)>epsilon,t,last_high)
        last_low=np.where(dist(model.low)>epsilon,t,last_low)
        if k%stride==0 or k==n: times.append(t); hist.append(y.copy())
        if k in kcheck:
            hh,ll=status(t)
            snapshots[kcheck[k]]=dict(high=hh.copy(),low=ll.copy(),final=y.copy())
    hh,ll=status(horizon)
    return dict(final=y,min_e=mine,recovered=hh,near_low=ll,
                recovery_time=np.where(hh,np.maximum(0,last_high+dt),np.nan),
                residual=np.max(np.abs(model.rhs(y)),axis=1),
                times=np.array(times),trajectory=np.stack(hist),snapshots=snapshots,
                max_domain_violation=violation)


def shock_states(model,magnitudes,direction):
    s=np.atleast_1d(np.asarray(magnitudes,float)); v=np.asarray(direction,float)
    if v.shape!=(4,) or np.any(v<0) or not np.any(v>0): raise ValueError('invalid direction')
    upper=float(np.min(model.high[v>0]/v[v>0]))
    if np.any(s<0) or np.any(s>upper+1e-12): raise ValueError('infeasible shock, no implicit clipping')
    # Remove machine rounding at the exact feasible endpoint only.
    y=model.high-s[:,None]*v
    y[np.abs(y)<1e-14]=0.
    return y,upper


def summarize_threshold(grid,success):
    grid=np.asarray(grid); ok=np.asarray(success,bool)
    if len(grid)!=len(ok) or len(grid)<2 or grid[0]!=0 or np.any(np.diff(grid)<=0):
        raise ValueError('threshold requires ordered grid starting at zero')
    monotone=bool(np.all(np.diff(ok.astype(int))<=0))
    if not ok[0]: return dict(status='zero_shock_fails',lower=np.nan,upper=np.nan,monotone=monotone)
    if not monotone: return dict(status='nonmonotone',lower=np.nan,upper=np.nan,monotone=False)
    if ok.all(): return dict(status='no_failure_within_tested_domain',lower=float(grid[-1]),upper=np.nan,monotone=True)
    i=int(np.flatnonzero(~ok)[0]);return dict(status='bracketed',lower=float(grid[i-1]),upper=float(grid[i]),monotone=True)
