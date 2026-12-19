"""Laptop-scale mathematical and numerical checks on public evidence."""
from pathlib import Path
import hashlib,sys,re
import numpy as np,pandas as pd,networkx as nx
from scipy.stats import gamma
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[2]
E=ROOT/'evidence'
def tab(name):return pd.read_table(E/name)
def check_integrity():
    for line in (ROOT/'data/checksums.sha256').read_text().splitlines():
        h,file=line.split('  ',1)
        assert hashlib.sha256((ROOT/file).read_bytes()).hexdigest()==h,file
def check_invariance():
    rng=np.random.default_rng(9021)
    pi=rng.dirichlet(np.ones(20));s=rng.random((20,20));s=(s+s.T)/2
    Q=s*pi;Q-=np.diag(Q.sum(1));Q/=-pi@Q.diagonal()
    other=expm(Q*.7)[:,3];ref=pi@other
    for b in [0,1e-12,.44,2,8,50,100]:
        P=expm(Q*b);assert np.max(abs(P.sum(1)-1))<1e-12 and P.min()>-1e-12
        assert abs(pi@(other*(P@np.ones(20)))-ref)<1e-13
    print('Missing-leaf exact pruning invariance passed on independently generated reversible 20-state model')
def check_volume():
    G=nx.DiGraph();cal=set()
    for row in (E/'temporal-prior/calibration_graph.txt').read_text().splitlines():
        f=row.split();i=int(f[0]);G.add_node(i);G.add_edges_from((int(p),i) for p in f[6:])
        if float(f[2])>0:cal.add(i)
    assert len(G)==124 and G.size()==135 and nx.is_directed_acyclic_graph(G)
    m=len(G)-1-len(set.union(*(nx.descendants(G,i)|{i} for i in cal-{248})))
    assert m==77 and len(set.union(*(nx.descendants(G,i)|{i} for i in cal)))==123
    assert abs(gamma.ppf(.5,79,scale=2)-157.333835)<.01
    p=np.load(E/'temporal-prior/simulated_prior_ages.npz')['ages']
    assert p.shape==(4,40000,2) and (p[:,:,0]>p[:,:,1]).all()
    t=p[:,:,1]
    assert abs(t.mean()-4.426135960017752)<1e-10 and np.mean(t>4)==.99988125
    assert np.allclose(np.quantile(t,[.025,.5,.975]),[4.262608158235631,4.440598013324166,4.508542257795189],atol=1e-10)
    print('Temporal dimension count, pure-power Gamma median and simulated prior summary passed')
def check_boundary():
    d=tab('boundary-dependence/chain_moments.tsv')
    p=tab('boundary-dependence/paired_ceiling_comparison.tsv').set_index('model')
    assert d.query('B==4.52')['count'].sum()==713762
    for model,g in d.groupby('model'):
        # Ratio of cumulative empirical first moment to retained empirical probability.
        means={}
        for b,v in g.groupby('B'):
            assert len(v)==16
            means[b]=v.total_age.sum()/v['count'].sum()
        assert g.luca_max.max()<4.47
        assert np.allclose([means[4.52],means[4.47]],[p.loc[model,'oldMean'],p.loc[model,'newMean']],atol=1e-10,rtol=0)
        assert abs((means[4.52]-means[4.47])*1000-p.loc[model,'shiftMyr'])<1e-7
    # Explicit synthetic weighted example: normalising 1/B cancels under the nested hard constraint.
    T=np.array([2.9,3.9,3.9]);R=np.array([3.2,4.2,4.6]);L=np.array([1.,3.,4.])
    b=4.5;B0=5.;p0=L/B0;p0/=p0.sum();v=L*(R<=b)/b;v/=v.sum();w=p0*(R<=b);w/=w.sum()
    assert np.allclose(v,w) and R[-1]>b and T.max()<b
    print('All four archival moment reconstructions and nested-boundary identity passed')
def check_likelihood_results():
    c=tab('likelihood/missing_tip_perturbations.tsv')
    assert c.exact.abs().max()<1e-6 and c.Q.min()<-9e12
    v=pd.read_csv(E/'likelihood/codeml_validation.txt',sep=r'\s+');assert len(v)==45 and v['diff'].abs().max()<.000061
    x=tab('likelihood/root_integrated_contrasts.tsv').query('clock==3 and order==32')
    assert len(x)==24 and (x['error_4_4.3']<0).all()
    assert abs(x['error_4_4.3'].mean()+35.227689)<.001
    assert x['E_4_4.3'].mean()<0
    recheck=tab('likelihood/portable_root_integrated_endpoints.tsv').query('N==32').pivot(index=['chain','gen'],columns='T',values=['A','E'])
    assert len(recheck)==24 and abs(((recheck.A[4]-recheck.E[4])-(recheck.A[4.3]-recheck.E[4.3])).mean()-x['error_4_4.3'].mean())<1e-8
    code=tab('likelihood/codeml_portable_recheck.tsv')
    assert len(code)==45 and code.difference.abs().max()<.000061
    sc=tab('model-sensitivity/companion_scenarios.tsv').query("fit=='C60'").iloc[0]
    rates=tab('model-sensitivity/companion_rate_comparisons.tsv').query("fit=='C60' and benchmark=='RNA'").iloc[0]
    assert abs(sc.rho-1.1545957593)<1e-10 and abs(rates.fold_post-37.3023245312)<1e-9 and abs(rates.fold_matched_max_q975-52.4265444351)<1e-9
    # Integer arithmetic on the published certificate aggregates, with full-coefficient recomputation in Level 3.
    U=8962476;V=90364472217488
    vals=[(4809364965217,919373608),(7672632728965,1116326717)]
    assert U<8962500 and V<1e14
    import math
    for i,(a,m) in enumerate(vals):
        b,n=vals[1-i];cut=[7.5,7.7][i]
        x=2.6905658417935303-2*math.asin(math.sqrt(.95-.95*math.exp(-cut/.95)))
        k=math.floor((x-1e-10)*10**10)
        high=U+(n*n+4*b-1)//(4*b)+(m*k*10**10-a*k*k)//10**20+1
        assert high==[-2156322,-2781276][i] and high+30000<-2e6
    q=tab('rate-prior/rate_derivation.tsv').iloc[0]
    assert abs(q.height/q.root_age-q.unrounded_rate)<1e-13 and q.gamma_shape/q.gamma_rate==.8
    print('Recorded validation, controlled perturbations, integer aggregate inequalities, rate prior and conditional contrasts passed')
def main():
    check_integrity();check_invariance();check_volume();check_boundary();check_likelihood_results()
    print('All immediate mathematical and numerical checks passed')
if __name__=='__main__':main()
