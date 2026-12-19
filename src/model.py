from pathlib import Path
import numpy as np, re,os,io,gzip,math
from Bio import Phylo
from scipy.special import gammainc,gammaincinv,logsumexp
ROOT=Path(__file__).resolve().parents[1]
INPUTS=Path(os.environ.get('CLOCKBREAK_INPUTS',ROOT/'inputs'))
def input_text(name):
 return gzip.open(INPUTS/(name+'.gz'),'rt').read()
letters=np.array(list('ARNDCQEGHILKMFPSTWYV'))
s=np.zeros((20,20));s[np.tril_indices(20,-1)]=np.fromstring(' '.join(input_text('lg').splitlines()[:19]),sep=' ')
def parse(x):return Phylo.read(io.StringIO(x),'newick')
sp=parse(re.sub(r"\[.*?\]|#\d+|'[^']+'",'',input_text('tree').splitlines()[1]))
nodes=sp.get_terminals()+sp.get_nonterminals()
dad=np.array([next((i for i,t in enumerate(nodes) if n in t.clades),-1) for n in nodes])
def tips(t):return frozenset(x.name for x in t.get_terminals())
alltips=tips(sp.root)
def split(t,obs=alltips):
 a=tips(t)&obs
 return min((a,obs-a),key=lambda x:(len(x),sorted(x)))
def blocks(F=False):
 src=input_text('concat_bv' if F else 'five')
 aln=input_text('concat_alignment' if F else 'alignment')
 lines=iter(filter(str.strip,src.splitlines()))
 rows=iter(filter(str.strip,aln.splitlines()))
 for l in ([0] if F else range(1,6)):
  assert int(next(lines))==246
  tree=parse(next(lines));edges=list(tree.find_clades())[1:]
  b,g=[np.fromstring(next(lines),sep=' ') for _ in range(2)]
  assert next(lines).strip()=='Hessian'
  h=np.array([np.fromstring(next(lines),sep=' ') for _ in b])
  assert np.array_equal(h,h.T) and len(b)==489 and np.max(abs(b-[x.branch_length for x in edges]))<2e-6
  _,n=map(int,next(rows).split());seq=dict(next(rows).split() for _ in nodes[:246])
  assert set(seq)==alltips and all(len(v)==n for v in seq.values())
  obs=frozenset(k for k,v in seq.items() if set(v)!={'-'})
  fit=input_text('fit%d'%l)
  pars=np.fromstring(fit.split('lnL(ntime:')[1].splitlines()[2],sep=' ')
  assert len(pars)==490 and np.max(abs(pars[:-1]-b))<2e-6
  alpha=pars[-1]
  mapping={split(c):i for i,c in enumerate(edges)}
  path=np.array([mapping[split(c)] if i!=246 else -1 for i,c in enumerate(nodes)])
  assert len(mapping)==489 and len(set(path))==490
  yield l,tree,edges,b,g,h,seq,obs,alpha,path
def coef(b,g,h):
 c=.95;u=np.array([2*math.asin(math.sqrt(c-c*math.exp(-v/c))) for v in b])
 a,r=np.array([(math.sin(x/2),math.cos(x/2)) for x in u]).T
 den=1-a*a/c;j=a*r/den;k=(r*r-a*a)/2/den+j*j/c
 H=h*np.outer(j,j);np.fill_diagonal(H,h.diagonal()*j*j+g*k)
 return u,g*j,H
def transform(b):return 2*np.arcsin(np.sqrt(.95-.95*np.exp(-b/.95)))
def quadratic(b,c):
 u,g,h=c;z=transform(b)-u;return z@(g+.5*h@z)
class Protein:
 def __init__(self,t,edges,seq,alpha):
  counts=''.join(seq.values());assert not set(counts)-set(letters)-{'-','X'}
  p=np.array([counts.count(x) for x in letters],float);p/=p.sum()
  q=(s+s.T)*p;q-=np.diag(q.sum(1));q/=-p@q.diagonal()
  lam,V=np.linalg.eigh(np.sqrt(p[:,None]/p)*q)
  rates=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
  self.e=lam*rates[:,None];self.p=p;self.V=V;self.fac=np.sqrt(p/p[:,None])
  self.leaves={k:(np.array(list(v))[:,None]==letters).astype(float) for k,v in seq.items()}
  for x in self.leaves.values():x[x.sum(1)==0]=1
  self.root=t.root;self.idx={x:i for i,x in enumerate(edges)}
 def score(self,b):
  mats=((self.V*np.exp(b[:,None,None,None]*self.e[:,None,:]))@self.V.T)*self.fac
  def walk(node):
   if node.is_terminal():return self.leaves[node.name],0
   y=1;sc=0
   for child in node:
    x,d=walk(child);y=y*(x@mats[self.idx[child]].transpose(0,2,1));sc=sc+d
   z=y.max(2);return y/z[:,:,None],sc+np.log(z)
  y,d=walk(self.root);del walk,mats
  return (logsumexp(np.log(y@self.p)+d,axis=0)-np.log(4)).sum()
def states(clock,chain):
 n=5
 p=ROOT/'evidence/likelihood'/f'regenerated_{clock}_{chain}.f64'
 for row in np.fromfile(p,dtype='<f8').reshape(-1,984+492*n):
  x=np.insert(row[2:-2*n],246*(2+n)+2,np.zeros(n)).reshape(491,-1)
  assert np.all(x[:,0]==dad)
  t=x[:,1];r=x[:,2:]
  assert np.all(np.delete(t[dad]-t,246)>0)
  yield int(row[0]),row[1],t,r,*row[-2*n:].reshape(2,n)
def lengths(path,t,r):return np.bincount(path+1,weights=(t[dad]-t)*r)[1:]
