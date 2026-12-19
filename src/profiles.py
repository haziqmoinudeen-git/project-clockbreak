from model import *
import networkx as nx
text=input_text("tree").splitlines()[1]
tag=parse(re.sub(r"\[(#\d+).*?\]|'[^']+'",r"\1",text))
groups={}
for k,node in enumerate(tag.get_nonterminals(),247):groups.setdefault(node.name or str(k),[]).append(k)
cal={groups[k][0]:list(map(float,p.split(","))) for k,p in re.findall(r"\[(#\d+) B\{(.*?)\}\]",text)}
assert len(cal)==13
from scipy.special import softmax
# Conditional LUCA-age likelihood using scaled partials at four grandchild clades
sons=[[k for k in np.where(dad==p)[0]] for p in [247,367]]
children=np.ravel(sons)
def partial(M,k,T,r):
 if k<246:return M.leaves[nodes[k].name],0
 y=1;sc=0
 for child in np.where(dad==k)[0]:
  x,d=partial(M,child,T,r)
  y=y*transition(M,x,(T[k]-T[child])*r[child]);sc+=d
 z=y.max(2);return y/z[:,:,None],sc+np.log(z)
def transition(M,x,b):
 P=(M.V*np.exp(M.e[:,None,:]*b))@M.V.T*M.fac
 return x@P.transpose(0,2,1)
def function(M,T,r):
 parts=[partial(M,k,T,r) for k in children]
 offset=sum(d for x,d in parts)
 def ell(a):
  w=[transition(M,x,(a-T[k])*r[k]) for (x,d),k in zip(parts,children)]
  y=w[0]*w[1]*transition(M,w[2]*w[3],(T[246]-a)*(r[247]+r[367]))
  return (logsumexp(np.log(y@M.p)+offset,axis=0)-np.log(4)).sum()
 return ell
edges=np.delete(np.arange(491),246)
a=np.arange(246,491);i,j=np.array([np.where(dad==p)[0] for p in a]).T
def prior(T,Y,m,w,c):
 d=T[dad]-T;d[246]=0
 if T[246]<=0 or min(d[edges])<=0:return [-np.inf,0,0]
 B=float(os.environ.get("BOUNDARY_GA","4.52"))
 if T[246]>=B:return [-np.inf,0,0]
 t=-np.log(B)
 for key,(l,u,h,f) in cal.items():
  k=key-1
  s=(1-h-f)/(u-l);t+=np.log(s)
  if T[k]<l:t+=(s*l/h-1)*np.log(T[k]/l)
  elif T[k]>u:t-=s/f*(T[k]-u)
 v=np.exp(w);Y=Y.copy();Y[246]=m
 if c==2:r=-.5*np.sum(w+(Y[edges]-m+v/2)**2/v)
 else:
  A,B,C=[d[x,None]/2 for x in (a,i,j)]
  det=A*(B+C)+B*C
  z=Y[i]-Y[a]+(A+B)*v/2;y=Y[j]-Y[a]+(A+C)*v/2
  r=-.5*np.sum(np.log(det)+2*w+((A+C)*z*z+(A+B)*y*y-2*A*z*y)/(det*v))
 n=len(m)
 def hyp(x,a,b):
  z=np.exp(x).sum();return (a-n)*np.log(z)-b/n*z+x.sum()
 return [t,r,hyp(m,2,2.5)+hyp(w,1,10)]
