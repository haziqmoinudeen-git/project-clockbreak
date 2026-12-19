"""Joint 490-dimensional log branch-rate updates, conditional on dates and hyperparameters."""
from clock_moves import *
import torch as th
import time
th.set_num_threads(1)
th.set_default_dtype(th.float64)
def tensor(v):return th.as_tensor(v,dtype=th.float64)
parents=np.arange(246,491);left,right=np.array([np.where(dad==i)[0] for i in parents]).T
class Locus:
 def __init__(self,record,S,c,k):
  _,tree,ed,b,g,h,seq,obs,alpha,path=record
  self.M=M=Protein(tree,ed,seq,alpha);self.path=path;self.k=k
  self.V,self.fac,self.e,self.p=map(tensor,[M.V,M.fac,M.e,M.p])
  self.tip={name:tensor(x) for name,x in M.leaves.items()}
  self.idx=th.as_tensor(path[edges],dtype=th.long)
  self.c=c;self.ref=M.score(b)
  T,Y,m,w=S;d=T[dad]-T;d[246]=0
  self.step=tensor(1/np.sqrt(10+np.exp(-w[k])*(1 if c==2 else 5/np.maximum(.001,d[edges]))+len(next(iter(seq.values())))*d[edges]*np.exp(Y[edges,k])))
 def score(self,y,S):
  T,_,mu,logv=S;k=self.k;v=np.exp(logv[k]);u=float(mu[k])
  dt=T[dad]-T;dt[246]=0
  Y=th.cat((y[:246],tensor([u]),y[246:]))
  if self.c==2:pr=-.5*((y-u+v/2)**2).sum()/v
  else:
   a,b,d=[tensor(dt[x]/2) for x in (parents,left,right)]
   x=Y[left]-Y[parents]+v*(a+b)/2;z=Y[right]-Y[parents]+v*(a+d)/2
   pr=-.5*(((a+d)*x*x+(a+b)*z*z-2*a*x*z)/(a*b+a*d+b*d)).sum()/v
  B=th.zeros(489).index_add(0,self.idx,tensor(dt[edges])*y.exp())
  mat=((self.V*th.exp(B[:,None,None,None]*self.e[:,None,:]))@self.V.T)*self.fac;mat=mat.unbind(0)
  def walk(n):
   if n.is_terminal():return self.tip[n.name],0.
   r=1.;h=0.
   for ch in n:
    z,s=walk(ch);r=r*(z@mat[self.M.idx[ch]].transpose(1,2));h=h+s
   norm=r.amax(2).detach();return r/norm[:,:,None],h+norm.log()
  part,off=walk(self.M.root);del walk,mat
  ell=(th.logsumexp((part@self.p).log()+off,dim=0)-np.log(4)).sum()-self.ref
  return ell,pr
 def grad(self,y,S):
  y=y.detach().requires_grad_(True);e,p=self.score(y,S);f=e+p
  return float(f),th.autograd.grad(f,y)[0],float(e)
 def flow(self,y,r,S,h,L):
  f,g,e=self.grad(y,S);initial=f-float(r@r)/2
  for step in range(L):
   r=r+.5*h*g*self.step;y=y+h*r*self.step
   f,g,e=self.grad(y,S);r=r+.5*h*g*self.step
  return y,-r,f-float(r@r)/2-initial,e
