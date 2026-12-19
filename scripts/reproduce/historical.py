"""Recompute all 64 paired historical traces, convergence-aware ceiling sweep and ILN joint diagnostic."""
import argparse,gzip,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from Bio import Phylo
import io,re
ROOT=Path(__file__).resolve().parents[2]
def read_tree(path):
    text=gzip.open(path,'rt').read().splitlines()[1]
    tree=Phylo.read(io.StringIO(re.sub(r"\[(#\d+).*?\]|'[^']+'",r"\1",text)),'newick')
    labels={};mirrors={}
    for i,n in enumerate(tree.get_nonterminals(),247):
        if n.name:
            first=labels.setdefault(n.name,i)
            if first!=i:mirrors[i]=first
    assert len(mirrors)==121 and mirrors[368]==248
    return mirrors
def parse(root,row,mirrors):
    p=root/f'{row.model}_{row.chain}_mcmc.txt.gz'
    raw=gzip.open(p,'rb').read()
    assert hashlib.sha256(raw).hexdigest()==row.compact_sha256,p.name
    lines=raw.splitlines();h=lines[0].decode().split()
    if len(lines[-1].split())!=len(h):lines.pop()
    x=np.loadtxt(lines[1:]);assert len(x)==row.n
    assert (np.diff(x[:,0])>0).all()
    assert h[:3]==['Gen','t_n247','t_n248']
    for i,j in mirrors.items():
        if f't_n{i}' in h:assert np.array_equal(x[:,h.index(f't_n{i}')],x[:,h.index(f't_n{j}')])
    r,t=x[:,1],x[:,2]
    assert (r>=t).all() and r.max()<=4.52 and t.min()>=3.347
    return x,r,t
def slope(grid,y):
    z=grid-grid.mean();return (y@z)/(z@z)
def main():
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,default=ROOT/'inputs');p.add_argument('--output',type=Path,default=ROOT/'build/historical');p.add_argument('--tree',type=Path,help='Validated gzipped source tree; optional when auditing previously extracted inputs')
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    inv=pd.read_table(ROOT/'data/historical_trace_inventory.tsv');assert len(inv)==64
    tree=args.tree or args.inputs/'tree.gz'
    if tree.exists():mirrors=read_tree(tree)
    else:
        mapping=pd.read_table(ROOT/'data/node_mapping.tsv');mirrors=dict(zip(mapping.mirror,mapping.driver))
    expected=pd.read_table(ROOT/'evidence/boundary-dependence/paired_ceiling_comparison.tsv').set_index('model')
    grid=np.arange(4000,4521)/1000;rows=[];key=[];diagnostic=[]
    for model,g in inv.groupby('model',sort=False):
        chains=[];hist=[]
        for row in g.itertuples():
            x,r,t=parse(args.inputs,row,mirrors);chains.append(np.c_[r,t])
            if model=='5_ILN':
                # Conditional independence and rounding-safe maximisation of each normal survival factor.
                u=x[:,[176,9]]+5.1e-8;mu=x[:,247:249]+5.1e-8
                v=x[:,252:254];z=np.log(np.array([7.5,7.7])/(u*mu))
                opt=np.clip(2*z,v-5.1e-8,v+5.1e-8)
                diagnostic.append((len(x),x[:,-1].min(),np.prod(norm.sf((z+.5*opt)/np.sqrt(opt)),axis=1).max()))
            j=r.argsort();rr=r[j];tt=t[j];k=rr.searchsorted(grid,'right')
            hist.append(np.stack([k,np.r_[0,tt.cumsum()][k]]))
        a=np.vstack(chains);r,t=a.T;s=np.stack(hist);n,M=s.sum(0);ref=t.mean()
        rng=np.random.default_rng(742871)
        w=rng.multinomial(16,[1/16]*16,2000);N=w@s[:,0]
        bs=np.divide(w@s[:,1],N,out=np.full(N.shape,np.nan),where=N>0)
        for i,b in enumerate(grid):
            z=t[r<=b]
            if len(z)==0:continue
            se=np.nanstd(bs[:,i],ddof=1);ess=min(len(z),(z.std()/max(se,1e-15))**2)
            supported=ess>=1000 and s[:,0,i].min()>=10 and s[:,0,i].max()/n[i]<.2
            d=dict(model=model,B=b,n=len(z),ess=ess,supported=supported)
            if supported:d.update(mean=z.mean(),lo=np.quantile(z,.025),median=np.median(z),hi=np.quantile(z,.975),mcse=se,pH=(z>4).mean())
            rows.append(d)
        z=t[r<=4.47];assert t.max()<4.47 and abs(ref-expected.loc[model,'oldMean'])<1e-10 and abs(z.mean()-expected.loc[model,'newMean'])<1e-10
        b=grid>=4.45;sv=slope(grid[b],M[b]/n[b])
        key.append(dict(model=model,N=len(t),original=ref,modified=z.mean(),shift_Myr=1000*(ref-z.mean()),retained=len(z),slope=sv))
    assert sum(x['N'] for x in key)==713762
    d=np.array(diagnostic);assert d[:,0].sum()==56889 and d[:,1].min()>-780 and d[:,2].max()<6.3e-6
    pd.DataFrame(key).to_csv(args.output/'paired_results.tsv',sep='\t',index=False)
    pd.DataFrame(rows).to_csv(args.output/'sweep.tsv',sep='\t',index=False)
    print(pd.DataFrame(key).to_string(index=False));print('Rounded ILN conditional pair maximum',d[:,2].max())
if __name__=='__main__':main()
