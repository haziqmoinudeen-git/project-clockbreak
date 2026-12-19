from gradient import Locus,tensor
from clock_moves import *
import sys
import json,time,gc
from functools import lru_cache
# Each blank terminal has its exact full conditional given the adjacent log rates.
@lru_cache(None)
def blank(k):
 z=records[k];seq=z[6]
 ids=np.array([h for h in range(246) if not set(seq[nodes[h].name])-set('-X')],int)
 sib=np.array([next(l for l in np.where(dad==dad[h])[0] if l!=h) for h in ids])
 return [(ids[mask],sib[mask]) for mask in [ids<sib,ids>sib]]
def gibbs(state,c,k,rng):
 T,Y,u,w=state;v=np.exp(w[k])
 for h,sib in blank(k):
  if c==2:Y[h,k]=rng.normal(u[k]-v/2,np.sqrt(v),len(h));continue
  p=dad[h];assert min(p)>246
  a=(T[dad[p]]-T[p])/2;b=T[p]/2;d=(T[p]-T[sib])/2
  cond=Y[p,k]-v*(a+b)/2+a/(a+d)*(Y[sib,k]-Y[p,k]+v*(a+d)/2)
  Y[h,k]=rng.normal(cond,np.sqrt(v*(a+b-a*a/(a+d))))
def sample(c,j,m,N):
 path=K/f'direct_{os.environ.get("BOUNDARY_GA","4.52")}_{c}_{j}_{m}.npz';rng=np.random.default_rng(78500+10*c+j)
 S=init(c,j);target=[3.72,4.0,4.23,4.38][j]
 target=min(target,float(os.environ.get('BOUNDARY_GA','4.52'))-.085)
 S=move(S,[247,367],target-S[0][247]);assert S is not None
 B=float(os.environ.get('BOUNDARY_GA','4.52'))
 if S[0][246]>=B:S=move(S,[246],B-.007-S[0][246]);assert S is not None
 fixed=[Locus(z,S,c,k) for k,z in enumerate(records)]
 rows=[]
 if path.exists():
  with np.load(path) as f:S=tuple(f[f'arr_{i}'] for i in range(4));rows=f['trace'].tolist();rng.bit_generator.state=json.loads(str(f['rng']))
 if len(rows)>=N:return
 caches=[Cache(z) for z in records]
 def full(S,k):return lengths(caches[k].path,S[0],np.exp(S[1][:,k]))
 E=np.array([M.trial(full(S,k),True) for k,M in enumerate(caches)])
 p=density(S,c,m);assert p>-1e80
 for n in range(len(rows),N):
  mode=rng.choice(7,p=[.12,.04,.16,.44,.1,.04,.1])
  T,Y,u,w=[y.copy() for y in S];proposal=T,Y,u,w;J=0;k=rng.integers(5);changed=None
  if n%20==0:
   mode=7;k=(n//20)%5
   y=tensor(Y[edges,k]);a,b,lr,ell=fixed[k].flow(y,tensor(rng.normal(size=490)),S,.3,3)
   ok=np.log(rng.random())<lr
   if ok:
    Y[edges,k]=a.numpy()
    S=proposal;p=density(S,c,m)
    E[k]=caches[k].trial(full(S,k),True)
    assert abs(ell-E[k])<1e-5
   proposal=None
  elif mode<=2:
   g=[247,367] if mode==0 else [246] if mode==1 else np.array(list(groups.values())[rng.integers(124)])-1
   proposal=move(S,g,rng.normal(0,[.028,.005,.018][mode]))
  elif mode==3:
   h=rng.choice(edges);Y[h,k]+=rng.normal(0,.27)
  elif mode==4:
   u[k]+=rng.normal(0,.047);w[k]+=rng.normal(0,.058)
  elif mode==5:
   z=rng.normal(0,.0015);proposal=scale(S,c,z);J=124*z
  else:gibbs(proposal,c,k,rng)
  if proposal is not None:
   q=density(proposal,c,m);inc=0
   if mode==3:
    M=caches[k];b=M.x.copy();ix=M.path[h];b[ix]=full(proposal,k)[ix]
    if b[ix]!=M.x[ix]:
     changed=M.trial(b);inc=changed-E[k]
   ok=mode==6 or np.log(rng.random())<q-p+inc+J
   if ok:
    S,p=proposal,q
    if changed is not None:caches[k].accept();E[k]=changed
  elif mode!=7:ok=False
  rows.append([n,mode,int(ok),S[0][246],S[0][247],p,E.sum(),*S[2],*S[3],*S[1][247],*S[1][367]])
  if (n+1)%200==0 or n+1==N:
   err=max(abs(M.M.score(full(S,k))-M.ref-E[k]) for k,M in enumerate(caches))
   assert err<1e-5,err
   tmp=path.with_suffix('.new.npz');np.savez_compressed(tmp,*S,trace=rows,rng=json.dumps(rng.bit_generator.state));tmp.replace(path)
   print(c,j,m,n+1,err,flush=True)
 del caches;gc.collect()
if __name__=='__main__':
 records=list(blocks())
 c,j,m,N=map(int,sys.argv[1:]);sample(c,j,m,N)
