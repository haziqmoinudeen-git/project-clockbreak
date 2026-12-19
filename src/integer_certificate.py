import numpy as np,math,sys
from statistics import NormalDist
from pathlib import Path
S=2**32
def up(x):return math.ceil(float(abs(x))*S)
def certify(array_all):
 U=0;V=0;special=[]
 for l,array in enumerate(array_all,1):
  u,d=array[:2];h=array[2:]
  w=[max(up(x),math.ceil(2.69056584180*S)-math.floor(x*S))+2 for x in u]
  k={2:376,3:11}.get(l)
  if k!=None:
   assert d[k]==0 and h[k,k]<0
   a=math.floor(-h[k,k]*.5);m=sum(up(h[max(k,j),min(k,j)])*w[j] for j in range(489) if j!=k)
   special.append((a,(m+S*S-1)//(S*S)))
  for i in range(489):
   for j in range(i+1):
    term=up(h[i,j])*w[i]*w[j]*(1 if i==j else 2)
    V+=term
    if i!=k and j!=k and (j!=i or h[i,i]>0):U+=term
   lin=2*up(d[i])*w[i]*S;V+=lin
   if i!=k:U+=lin
 U=(U+2*S**3-1)//(2*S**3);V=(V+2*S**3-1)//(2*S**3)
 assert U<8962500 and V<10**14
 print('integer ceilings',U,V,special)
 for i,(a,m) in enumerate(special):
  b,n=special[1-i];v=[7.5,7.7][i]
  x=2.6905658417935303-2*math.asin(math.sqrt(.95-.95*math.exp(-v/.95)))
  # lower displacement rounded down, allowing 1e-10 error
  k=math.floor((x-1e-10)*10**10)
  assert 2*a*k>m*10**10
  high=U+(n*n+4*b-1)//(4*b)+(m*k*10**10-a*k*k)//10**20+1
  print('Q ceiling before scoring error',v,high)
  assert high+30000<-2000000
def toy():
 # Exact ages 4 and 4.3 equiprobable, prior rate 1 or 10 equiprobable
 for times in [(1,1),(1,.5),(.5,1)]:
  l=np.array([[0 if r*t>=8 else -100 for r in (1,10)] for t in times])
  p=np.exp(l);p/=p.sum()
  print('toy',times,'high rate',p[:,1].sum(),'shift Myr',300*(p[1].sum()-.5))
  assert abs(p[1].sum()-(.5 if times[0]==times[1] else float(times[1]==1)))<1e-12
 rng=np.random.default_rng(19731)
 for _ in range(100):
  H=rng.normal(size=(4,4));H[-1,-1]=-10;g=rng.normal(size=4)
  x=rng.uniform(-1,1,(256,4));a=abs(x[:,-1])
  q=x@g+np.einsum('ij,jk,ik->i',x,np.tril(H,-1)+np.diag(H.diagonal()/2),x)
  U=sum(abs(g[:-1]))+abs(np.tril(H[:-1,:-1],-1)).sum()+np.maximum(H.diagonal()[:-1],0).sum()/2
  assert np.all(q<=U+(abs(g[-1])+sum(abs(H[-1,:-1])))*a-5*a*a)

if __name__=="__main__":
 from model import blocks,coef
 toy()
 array_all=[]
 for _,_,_,b,g,h,*_ in blocks():
  u,d,A=coef(b,g,h)
  array_all.append(np.vstack((u,d,A)))
 certify(array_all)
