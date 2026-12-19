from cache import Cache
from profiles import *
K=ROOT/"build/direct";K.mkdir(parents=True,exist_ok=True)
def density(S,c,m):
 assert m==1
 return sum(prior(*S,c))
def scale(S,c,z):
 T,Y,m,w=[x.copy() for x in S];T*=np.exp(z);Y[edges]-=z;m-=z
 if c==3:w-=z
 return T,Y,m,w
def move(S,g,step):
 T,Y,m,w=[x.copy() for x in S]
 old=T[dad]-T;T[g]+=step;new=T[dad]-T
 if min(new[edges])<=0:return None
 Y[edges]+=np.log(old[edges]/new[edges])[:,None]
 return T,Y,m,w
def init(c,j):
 _,_,T,r,mu,v=list(states(c,j))[-1]
 r[246]=1
 return T,np.log(r),np.log(mu),np.log(v)
