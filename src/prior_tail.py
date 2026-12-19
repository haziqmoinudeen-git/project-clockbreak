from pathlib import Path
import numpy as np, networkx as nx
from scipy.integrate import cumulative_trapezoid
from scipy.stats import gamma
ROOT=Path(__file__).resolve().parents[1]
G=nx.DiGraph(); cal={}
R=247; L=248
for line in (ROOT/'evidence/temporal-prior/calibration_graph.txt').read_text().splitlines():
 fields=line.split();j=int(fields[0]);parents=list(map(int,fields[6:]));G.add_node(j)
 G.add_edges_from((p,j) for p in parents)
 values=list(map(float,fields[1:5]))
 if values[1]>0:cal[j]=values
order=list(nx.topological_sort(G))
C=set(cal)-{L}
closure=set.union(*(nx.descendants(G,j)|{j} for j in C))
m=len(G)-1-len(closure)
assert len(G)==124 and len(closure)==46 and m==77 and order[0]==R and order[1]==L
def prepare(C):
 d={};lut={}
 for j in order[:0:-1]:
  d[j]=1+sum(d[k]/G.in_degree(k) for k in G[j] if k not in C)
  if j in C:
   a,b,l,r=cal[j];z=(1-l-r)/(b-a)
   x=np.linspace(a if l<1e-90 else .0001,b if r<1e-90 else b+60*r/z,20001)
   f=np.exp(np.minimum(0,np.log(x/a))*(z*a/l-1)-np.maximum(0,x-b)*(z/r))*x**(d[j]-1)
   F=cumulative_trapezoid(f,x,initial=0);lut[j]=(x,F/F[-1])
 return d,lut
def integrate(T,seed,d,lut,n=8192,tail=False):
 rng=np.random.default_rng(seed);x={R:np.full(n,float(T))};w=np.ones(n);scale=0
 for j in order[1:]:
  pars=list(G.predecessors(j));A=np.minimum.reduce([x[k] for k in pars]);u=rng.random(n)
  if j in lut:
   v,F=lut[j];p=np.interp(A,v,F);w*=p;x[j]=np.interp(u*p,F,v)
  else:
   x[j]=A*u**(1/d[j])
   if len(pars)>1:
    for k in pars:w*=(A/x[k])**(d[j]/len(pars))
  if tail and j==L:w*=(4.52-x[j])*(x[j]>=3.347)
  if w.sum()**2<.35*n*(w@w):
   scale+=np.log(w.mean());idx=np.searchsorted(np.cumsum(w)/w.sum(),(np.arange(n)+rng.random())/n)
   x={k:v[idx] for k,v in x.items() if any(c not in x for c in G[k])};w[:]=1
 return scale+np.log(w.mean())

if __name__=='__main__':
 args=prepare(C)
 x=np.array([[m*np.log(t)+integrate(t,777011+j,*args,n=16384,tail=True) for t in [4,4.52]] for j in range(32)])
 y=np.exp(x);a,b=y.mean(0);ratio=a/b;se=ratio*np.std(y[:,0]/a-y[:,1]/b,ddof=1)/np.sqrt(len(y))
 print('P(LUCA <= 4 Ga)',ratio,'MCSE',se,'P(>4)',1-ratio)
 assert abs(ratio-9.117310851198938e-5)<5*np.hypot(se,1.9392603363613056e-6)
