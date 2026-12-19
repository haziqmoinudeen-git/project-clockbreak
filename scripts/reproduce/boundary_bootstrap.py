"""Recompute chain bootstrap slopes and paired intervals from validated historical traces."""
import argparse
from pathlib import Path
import sys
import numpy as np,pandas as pd
from historical import ROOT,parse,read_tree,slope
def moments(a,grid):
    i=a[:,0].argsort();r,t=a[i].T;k=r.searchsorted(grid,'right')
    return np.stack([k,np.r_[0,t.cumsum()][k]])
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,default=ROOT/'inputs');args=ap.parse_args()
    grid=np.arange(4450,4521)/1000
    prior=np.load(ROOT/'evidence/temporal-prior/simulated_prior_ages.npz')['ages']
    rng=np.random.default_rng(11947)
    a=np.stack([moments(x,grid) for x in prior])
    weights=rng.multinomial(4,[.25]*4,4000)
    prior_draws=slope(grid,(weights@a[:,1])/(weights@a[:,0]))
    s0=slope(grid,a[:,1].sum(0)/a[:,0].sum(0))
    inv=pd.read_table(ROOT/'data/historical_trace_inventory.tsv')
    mirrors=read_tree(args.inputs/'tree.gz') if (args.inputs/'tree.gz').exists() else dict(pd.read_table(ROOT/'data/node_mapping.tsv').values)
    rows=[]
    for model,g in inv.groupby('model',sort=False):
        a=[]
        for row in g.itertuples():
            _,r,t=parse(args.inputs,row,mirrors);a.append(np.c_[r,t])
        s=np.stack([moments(x,grid) for x in a])
        weights=rng.multinomial(16,[1/16]*16,4000)
        b=(weights@s[:,1])/(weights@s[:,0]);sl=slope(grid,b);mean=slope(grid,s[:,1].sum(0)/s[:,0].sum(0))
        z=(b[:,-1]-b[:,20])*1000
        full=np.vstack(a);q=np.quantile(full[:,1],[.025,.5,.975]);r=np.quantile(full[full[:,0]<=4.47,1],[.025,.5,.975])
        rows.append(dict(model=model,slope=mean,lo=np.quantile(sl,.025),hi=np.quantile(sl,.975),attenuation=mean/s0,
            attenuationLo=np.quantile(sl/prior_draws,.025),attenuationHi=np.quantile(sl/prior_draws,.975),
            shiftLo=np.quantile(z,.025),shiftHi=np.quantile(z,.975),lowerMove=1000*(q[0]-r[0]),medianMove=1000*(q[1]-r[1]),upperMove=1000*(q[2]-r[2])))
    out=ROOT/'build/historical';out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(out/'bootstrap.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':main()
