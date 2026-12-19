from profiles import *
import pandas as pd,sys,time
OUT=ROOT/"build/likelihood";OUT.mkdir(parents=True,exist_ok=True)
def save(name,rows):pd.DataFrame(rows).to_csv(OUT/(name+".tsv"),sep="\t",index=False)
from scipy.special import roots_legendre
def kernels(T,r,M):
 parts=[partial(M,k,T,r) for k in children];offset=sum(d for x,d in parts)
 def score(u,roots):
  w=[transition(M,x,(u-T[k])*r[k]) for (x,d),k in zip(parts,children)]
  left=(w[0]*w[1]*np.sqrt(M.p))@M.V
  right=(w[2]*w[3]*np.sqrt(M.p))@M.V
  b=(roots-u)*(r[247]+r[367])
  e=np.exp(b[:,None,None]*M.e)
  prob=np.einsum('rki,ksi->rks',e,left*right,optimize=True)
  assert prob.min()>0
  return (logsumexp(np.log(prob)+offset,axis=1)-np.log(4)).sum(1)
 return score
def run(c):
 rows=[];checks=[]
 for j0 in range(4):
  name=f'regenerated_{c}_{j0}'
  for gen,q,T,rate,mu,v in states(c,j0):
   rate[246]=1;Y=np.log(rate);m=np.log(mu);w=np.log(v)
   ages=np.array([4.,4.3]) if '--endpoints' in sys.argv else np.arange(max(380,int(max(T[children])*100)+1),452)/100
   weights=[];roots=[]
   for n in [16,32]:
    z,g=roots_legendre(n);weights.extend(g/2);roots.extend((z+1)/2)
   roots=ages[:,None]+(4.52-ages[:,None])*np.array(roots)
   W=np.log((4.52-ages[:,None])*np.array(weights))
   E=np.zeros_like(W);Q=E.copy();lp=E.copy()
   U=T.copy()
   for k,u in enumerate(ages):
    U[[247,367]]=u
    for h,root in enumerate(roots[k]):
     U[246]=root;lp[k,h]=sum(prior(U,Y,m,w,c))
   for l,t,e,b,g,h,seq,obs,a0,path in blocks():
    r=rate[:,l-1];M=Protein(t,e,seq,a0);ell=kernels(T,r,M);co=coef(b,g,h);x=lengths(path,T,r)
    ll=M.score(x);err=abs(ell(T[247],T[246:247])[0]-ll);assert err<1e-5
    ix=np.unique(path[np.r_[247,367,children]])
    z=transform(x)-co[0];z[ix]=0;H=co[2][np.ix_(ix,ix)];G=(co[1]+co[2]@z)[ix];off=z@(co[1]+.5*co[2]@z)
    start=time.perf_counter()
    for k,u in enumerate(ages):
     U[[247,367]]=u;U[246]=roots[k,0]
     y=lengths(path,U,r);p=np.tile(y,(len(roots[k]),1));p[:,path[247]]=(roots[k]-u)*(r[247]+r[367])
     d=transform(p[:,ix])-co[0][ix];qs=off+d@G+.5*np.sum((d@H)*d,axis=1)
     es=ell(u,roots[k]);Q[k]+=qs;E[k]+=es-ll
     if k==len(ages)//2:
      assert abs(qs[0]-quadratic(y,co))<1e-5
      err=max(err,abs(es[0]-M.score(y)));assert err<1e-5
    checks.append(dict(chain=name,gen=gen,locus=l,error=err,n=roots.size,seconds=time.perf_counter()-start))
   for sl in [slice(0,16),slice(16,None)]:
    def integrate(x):return logsumexp((x+lp+W)[:,sl],axis=1)
    den=integrate(0);A=integrate(Q);D=integrate(E)
    for k,u in enumerate(ages):rows.append(dict(chain=name,gen=gen,N=sl.stop or 32,T=u,prior=den[k],A=A[k],E=D[k],logRA=A[k]-den[k],logRE=D[k]-den[k]))
   print(name,gen,flush=True)
   save('integral'+str(c),rows);save('kernel'+str(c),checks)
if __name__=='__main__':run(int(sys.argv[1]))
