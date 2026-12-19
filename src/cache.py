from profiles import *
import ast
class Cache:
 def __init__(self,block):
  l,t,e,b,g,h,seq,obs,alpha,path=block
  self.path=path;self.M=M=Protein(t,e,seq,alpha);self.cf=coef(b,g,h);self.ref=M.score(b)
  self.pa=np.array([next((j for j,p in enumerate(e) if u in p.clades),489) for u in e])
  self.sons=[[M.idx[ch] for ch in node] for node in e+[t.root]]
  self.up={j:(M.leaves[ch.name],0) for j,ch in enumerate(e) if ch.is_terminal()}
  self.sent={};self.x=np.full(489,-1.)
 def trial(self,x,commit=False):
  M=self.M;u={};s={};diff=np.where(self.x!=x)[0];todo=set(diff)
  for k in diff:
   while k!=489:
    k=self.pa[k];todo.add(k)
  if not todo:return self.E
  for k in [*sorted(todo-{489},reverse=True),489]:
   if self.sons[k]:
    y=1;d=0
    for i0 in self.sons[k]:
     z,h=s[i0] if i0 in s else self.sent[i0];y=y*z;d=d+h
    scale=y.max(2);u[k]=(y/scale[:,:,None],d+np.log(scale))
   if k!=489:
    z,h=u[k] if k in u else self.up[k]
    s[k]=(transition(M,z,x[k]),h)
  y,d=u[489];E=(logsumexp(np.log(y@M.p)+d,axis=0)-np.log(4)).sum()-self.ref
  if commit:self.x=x;self.up.update(u);self.sent.update(s);self.E=E
  else:self.pending=x,u,s,E
  return E
 def accept(self):
  x,u,s,E=self.pending;self.x=x;self.up.update(u);self.sent.update(s);self.E=E
