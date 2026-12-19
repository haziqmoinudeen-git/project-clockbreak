"""Reproduce fixed-support temporal marginal and rate-hyperprior importance ratios."""
from pathlib import Path
import argparse,gzip
import numpy as np,pandas as pd
from scipy.special import softmax
from scipy.stats import gamma
from historical import ROOT,parse
E=ROOT/'evidence'
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,default=ROOT/'inputs');args=ap.parse_args()
    inv=pd.read_table(ROOT/'data/historical_trace_inventory.tsv')
    mirrors=dict(pd.read_table(ROOT/'data/node_mapping.tsv').values)
    coef=np.loadtxt(E/'temporal-prior/volume_legendre_coefficients.txt')
    shape,rate=np.loadtxt(E/'rate-prior/transfer_gamma.txt')
    rows=[]
    for model,g in inv.groupby('model',sort=False):
        arrays=[]
        for row in g.itertuples():
            x,r,t=parse(args.inputs,row,mirrors);mu=x[:,246:251].mean(1) if model.startswith('5') else x[:,4]
            arrays.append(np.c_[t,mu])
        t,mu=np.vstack(arrays).T
        V=np.polynomial.legendre.legval(2*(t-3.347)/1.173-1,np.r_[0.,coef])+80*np.log(t/4.52)+np.log(4.52-t)
        for rate_name,a,b in [('original',2,2.5),('transfer',shape,rate)]:
            lr=gamma.logpdf(mu,a,scale=1/b)-gamma.logpdf(mu,2,scale=.4)
            for time,lt in [('original',0),('uniform',-V),('smooth',-V+np.log((t-3.347)*(4.52-t)))]:
                w=softmax(lr+lt);ess=1/(w@w);cuts=np.cumsum([len(x) for x in arrays])[:-1]
                mass=[v.sum() for v in np.split(w,cuts)]
                ok=ess>=1000 and max(mass)<.2 and w.max()<.01
                order=np.argsort(t);q=np.interp([.025,.5,.975],w[order].cumsum(),t[order])
                rows.append(dict(config=model,time=time,rate=rate_name,ESS=ess,screen=ok,mean=w@t,lo=q[0],median=q[1],hi=q[2],pH=w@(t>4)))
    z=pd.DataFrame(rows);ref=pd.read_table(E/'model-sensitivity/temporal_and_rate_reweighting.tsv')
    both=z.merge(ref,on=['config','time','rate'],suffixes=('_new','_reference'))
    assert np.max(abs(both.mean_new-both.mean_reference))<1e-10
    out=ROOT/'build/historical';out.mkdir(parents=True,exist_ok=True)
    z.to_csv(out/'alternative_priors.tsv',sep='\t',index=False)
    print(z.to_string(index=False))
if __name__=='__main__':main()
