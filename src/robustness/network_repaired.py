"""Mechanism-matched continuous node model for the manuscript appendix."""
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx
from scipy.sparse import csr_matrix
from scipy.special import expit
from paper1_model import Model,baseline,changed,g
ROOT=Path(__file__).resolve().parent
POLICIES=[.025,.065,.1,.3,.5,.8]

def make_graph(N,family,seed):
    if N%20:raise ValueError('N must be a multiple of 20 for exact roles')
    roles=np.repeat(np.arange(3),[N//20,N//4,N*7//10]);deg=np.array([12,8,4])[roles]
    G=nx.havel_hakimi_graph(deg.tolist());nx.double_edge_swap(G,nswap=20*G.number_of_edges(),max_tries=1000*G.number_of_edges(),seed=seed)
    rng=np.random.default_rng(seed+100000);edges=list(G.edges());m=len(edges)
    if family=='assortative':
        for _ in range(15*m):
            i,j=rng.integers(m,size=2);u,v=edges[i];a,b=edges[j]
            if rng.random()<.5:a,b=b,a
            if len({u,v,a,b})<4 or G.has_edge(u,a) or G.has_edge(v,b):continue
            old=int(roles[u]==roles[v])+int(roles[a]==roles[b]);new=int(roles[u]==roles[a])+int(roles[v]==roles[b])
            if new>old:
                G.remove_edges_from([(u,v),(a,b)]);G.add_edges_from([(u,a),(v,b)]);edges[i]=(u,a);edges[j]=(v,b)
    elif family=='clustered':
        # Degree-preserving triad closure. No preceding role assortativity step.
        for _ in range(30*m):
            w=int(rng.integers(N));nb=list(G[w])
            if len(nb)<2:continue
            u,v=rng.choice(nb,2,replace=False)
            if G.has_edge(u,v):continue
            a=int(rng.choice(list(G[u])));b=int(rng.choice(list(G[v])))
            if len({u,v,a,b})<4 or G.has_edge(a,b):continue
            old=len(set(G[u])&set(G[a]))+len(set(G[v])&set(G[b]))
            new=len(set(G[u])&set(G[v]))+len(set(G[a])&set(G[b]))
            if new>old:
                G.remove_edges_from([(u,a),(v,b)]);G.add_edges_from([(u,v),(a,b)])
    elif family!='random':raise ValueError(family)
    assert all(G.degree(i)==deg[i] for i in range(N))
    nx.set_node_attributes(G,dict(enumerate(map(int,roles))),'role')
    return G,roles

class NodeModel:
    def __init__(self,G,roles,p=None):
        self.G=G;self.roles=np.asarray(roles);self.N=len(roles);self.p=baseline() if p is None else p
        p=self.p;self.degree=np.array([G.degree(i) for i in range(self.N)],float)
        if np.any(self.degree<=0):raise ValueError('isolated nodes require an explicit allocation convention')
        self.chi=p['R'][roles]/self.degree;self.ga=g(self.chi,p['delta'])
        edges=np.asarray(sorted(tuple(sorted(e)) for e in G.edges()),int);self.edges=edges
        self.u,self.v=edges.T;u,v=self.u,self.v
        self.Guv=g(self.chi[u]+self.chi[v],p['delta'])-self.ga[u]-self.ga[v]
        m=(1-p['kappa'])*self.chi[u]/(self.chi[u]+self.chi[v])+p['kappa']/2
        self.f0=np.bincount(u,weights=m*self.ga[u],minlength=self.N)+np.bincount(v,weights=(1-m)*self.ga[v],minlength=self.N)
        self.W=csr_matrix((np.r_[m*self.Guv,(1-m)*self.Guv],(np.r_[u,v],np.r_[v,u])),shape=(self.N,self.N))
        self.psi=p['psi'][roles];self.cost=p['cost'][roles];self.b=p['b'][roles]
        self.count=np.bincount(roles,minlength=3);self.Ravg=np.zeros((self.N,3))
        self.Ravg[np.arange(self.N),roles]=1/self.count[roles]
        counts=np.zeros((3,3));np.add.at(counts,(roles[u],roles[v]),1);np.add.at(counts,(roles[v],roles[u]),1)
        d=np.bincount(roles,weights=self.degree)/self.count;om=counts/counts.sum(1)[:,None]
        self.reference=Model(changed(p,nu=self.count/self.N,degree=d,Omega=om))
        self.C=float(self.A(np.ones((1,self.N)))[0]);self.eH=self.reference.env_root(self.C)
        assert abs(self.C-self.reference.C)<1e-12
        non=p['B']*self.eH*(self.f0+self.W@np.ones(self.N))+self.b-self.cost
        self.node_threshold=-non/(self.psi*p['rH'])

    def A(self,x):
        return np.sum(x[:,self.u]*self.ga[self.u]+x[:,self.v]*self.ga[self.v]+x[:,self.u]*x[:,self.v]*self.Guv,axis=1)/(self.N*self.p['Q_ref'])
    def de(self,e,A):
        p=self.p;return p['rho']*e*(1-e)+p['gamma']*A*(1-e)-p['theta']*e*(1-p['mu']*A)
    def payoff(self,x,e,P):
        cov=self.p['rL']+(self.p['rH']-self.p['rL'])*((x@self.Ravg)@self.p['coverage_weights'])
        F=self.f0+(self.W@x.T).T
        return self.p['B']*e[:,None]*F+self.b+P[:,None]*cov[:,None]*self.psi-self.cost
    def rhs(self,y,P):
        x=y[:,:self.N];e=y[:,self.N];D=self.payoff(x,e,P)
        return np.column_stack([x*(1-x)*D,self.de(e,self.A(x))])
    def mf_rhs(self,y,P):
        x=y[:,:3];e=y[:,3];m=self.reference
        D=m.p['B']*e[:,None]*m.F(x)+m.p['b']+P[:,None]*m.coverage(x)[:,None]*m.p['psi']-m.p['cost']
        return np.column_stack([x*(1-x)*D,self.de(e,m.A(x))])

def cases(layer):
    a=[dict(name=f'maintain_{P}',kind='maintenance',P=P,T=180,x=.99 if layer=='node' else 1.,loss_e=0) for P in POLICIES]
    if layer=='node':a += [dict(name=f'formation_{x}',kind='formation',P=.8,T=300,x=x,e=.5,loss_e=0) for x in [.08,.14,.20]]
    a += [dict(name='shock_moderate',kind='shock',P=.8,T=119,x=.78,loss_e=.12),dict(name='shock_severe',kind='shock',P=.8,T=119,x=.20,loss_e=.40)]
    return a

def rk4(rhs,y,h,*args):
    a=rhs(y,*args);b=rhs(y+h*a/2,*args);c=rhs(y+h*b/2,*args);d=rhs(y+h*c,*args)
    return y+h*(a+2*b+2*c+d)/6

def continuous(model,dt=.5,trace=True):
    cc=cases('node');P=np.array([c['P'] for c in cc]);T=np.array([c['T'] for c in cc])
    y=np.array([np.r_[np.full(model.N,c['x']),c.get('e',model.eH-c['loss_e'])] for c in cc])
    z=np.array([np.r_[np.full(3,c['x']),c.get('e',model.eH-c['loss_e'])] for c in cc])
    mine=y[:,-1].copy();minm=z[:,-1].copy();res={};hist=[]
    def record(k):
        t=k*dt;av=y[:,:model.N]@model.Ravg
        if trace and k%round(2/dt)==0:
            for i,c in enumerate(cc):
                if t<=T[i]:hist.append(dict(case=c['name'],time=t,**{f'node_{r}':av[i,j] for j,r in enumerate('MOR')},node_e=y[i,-1],**{f'mf_{r}':z[i,j] for j,r in enumerate('MOR')},mf_e=z[i,-1]))
        for i in np.flatnonzero(np.isclose(T,t)):
            c=cc[i];dist=max(np.max(abs(av[i]-1)),abs(y[i,-1]-model.eH));dm=np.max(abs(z[i]-model.reference.high))
            res[i]=dict(case=c['name'],kind=c['kind'],P=P[i],T=T[i],**{f'node_{r}':av[i,j] for j,r in enumerate('MOR')},node_e=y[i,-1],
                **{f'mf_{r}':z[i,j] for j,r in enumerate('MOR')},mf_e=z[i,-1],
                node_high=bool(np.all(av[i]>=.9) and y[i,-1]>=.72),mf_high=bool(np.all(z[i,:3]>=.9) and z[i,-1]>=.72),
                node_return=bool(dist<=.05),mf_return=bool(dm<=.05),node_safe=bool(mine[i]>=.5),mf_safe=bool(minm[i]>=.5),
                node_min_e=mine[i],mf_min_e=minm[i],max_role_error=float(np.max(abs(av[i]-z[i,:3]))),environment_error=abs(y[i,-1]-z[i,-1]),
                node_mean=float(np.mean(y[i,:model.N])),min_node=float(np.min(y[i,:model.N])))
    record(0)
    for k in range(1,round(T.max()/dt)+1):
        y=rk4(model.rhs,y,dt,P);z=rk4(model.mf_rhs,z,dt,P)
        if y.min()<-1e-8 or y.max()>1+1e-8 or not np.isfinite(y).all():raise FloatingPointError('node trajectory invalid')
        active=k*dt<=T;mine=np.where(active,np.minimum(mine,y[:,-1]),mine);minm=np.where(active,np.minimum(minm,z[:,-1]),minm)
        record(k)
    return pd.DataFrame([res[i] for i in range(len(cc))]),pd.DataFrame(hist)

def run(out,graphs=12,N=300,start=0,only='node'):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);gd=out/'graphs';gd.mkdir(exist_ok=True)
    for fam in ['random','assortative','clustered']:
        for j in range(start,start+graphs):
            seed=9013+j;tag=f'{fam}_N{N}_g{j}';t=time.time();G,roles=make_graph(N,fam,seed);m=NodeModel(G,roles)
            np.savez_compressed(gd/(tag+'.npz'),edges=m.edges,roles=roles,degree=m.degree,Omega=m.reference.p['Omega'])
            diag=dict(family=fam,graph=j,seed=seed,N=N,edges=G.number_of_edges(),components=nx.number_connected_components(G),
                transitivity=nx.transitivity(G),assortativity=nx.attribute_assortativity_coefficient(G,'role'),C=m.C,eH=m.eH,
                mf_PH=m.reference.maintenance()[1],node_PH=float(m.node_threshold.max()),node_binding_role=int(roles[np.argmax(m.node_threshold)]),
                **{f'node_PH_{r}':float(m.node_threshold[roles==i].max()) for i,r in enumerate('MOR')})
            (out/(tag+'_diagnostics.json')).write_text(json.dumps(diag,indent=2))
            if only in ['all','node']:
                df,tr=continuous(m,trace=j==0);df=df.assign(family=fam,graph=j,N=N);df.to_csv(out/(tag+'_node.csv'),index=False,float_format='%.17g')
                if len(tr):tr.to_csv(out/(tag+'_trajectories.csv'),index=False,float_format='%.17g')
            print(f'Network {tag} {only} complete in {time.time()-t:.1f}s',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',default=str(ROOT/'results'));ap.add_argument('--graphs',type=int,default=12)
    ap.add_argument('--N',type=int,default=300);ap.add_argument('--start',type=int,default=0);ap.add_argument('--only',choices=['node'],default='node');a=ap.parse_args()
    run(a.out,a.graphs,a.N,a.start,a.only)
