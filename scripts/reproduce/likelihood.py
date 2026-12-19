"""Verify the deposited quadratic, exact pruning, regenerated states, and optional CODEML."""
import argparse,io,os,re,subprocess,sys,tempfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from model import *
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--codeml',type=Path);ap.add_argument('--output',type=Path,default=ROOT/'build/likelihood')
    ap.add_argument('--check-regenerated',action='store_true');args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    rows=[];score_rows=[];checks=[]
    rng=np.random.default_rng(19731)
    for F in (False,True):
        for l,t,e,b,g,h,seq,obs,alpha,path in blocks(F):
            M=Protein(t,e,seq,alpha);co=coef(b,g,h);base=M.score(b)
            cases={'centre':b,'random':np.maximum(1e-4,b*rng.uniform(.85,1.1,len(b))).clip(max=49)}
            k=next(i for i,x in enumerate(e) if x.name in obs);cases['observed']=b.copy();cases['observed'][k]=.73
            if l:
                k=np.argmax(b) if l in (2,3) else next(i for i,x in enumerate(e) if x.name in alltips-obs)
                assert e[k].name not in obs
                for v in ([1e-6,.44,2.,8.,15.,50.] if l in (2,3) else [.44]):
                    x=b.copy();x[k]=v;cases[f'blank{v}']=x
                    ell=M.score(x)-base;Q=quadratic(x,co)
                    assert abs(ell)<1e-7
                    rows.append(dict(locus=l,tip=e[k].name,length=v,b0=b[k],exact_delta=ell,approx_delta=Q))
            if args.codeml:
                lens=np.load(ROOT/"evidence/likelihood/codeml_regenerated_lengths.npy")
                k=10 if l==0 else (l-1)*2
                cases.update({("F" if F else "A")+str(c):lens[k+i] for i,c in enumerate([2,3])})
                with tempfile.TemporaryDirectory() as tmp:
                    w=Path(tmp);(w/'lg').write_text(input_text('lg'))
                    ctl=f"""seqfile = aln
treefile = tree
outfile = out
noisy = 3
seqtype = 2
model = 3
aaRatefile = lg
fix_alpha = 1
alpha = {alpha}
ncatG = 4
Small_Diff = 0.1e-6
getSE = 0
method = 1
fix_blength = 2
cleandata = 0
"""
                    (w/'ctl').write_text(ctl)
                    (w/'aln').write_text('246 %d\n'%len(next(iter(seq.values())))+''.join(k+'  '+v+'\n' for k,v in seq.items()))
                    for case,x in cases.items():
                        for j,edge in enumerate(e):edge.branch_length=x[j]
                        f=io.StringIO();Phylo.write(t,f,'newick',format_branch_length='%.16f')
                        (w/'tree').write_text('246 1\n'+f.getvalue())
                        subprocess.run([str(args.codeml.resolve()),'ctl'],cwd=w,input=b'\n',capture_output=True,timeout=90,check=True)
                        m=re.search(r'lnL\(ntime:.*?\):\s*([-0-9.]+)',(w/'out').read_text())
                        assert m
                        direct=M.score(x);code=float(m[1]);checks.append(dict(locus=l,case=case,alpha=alpha,pruning=direct,codeml=code,difference=direct-code))
                        assert abs(direct-code)<1e-4
            if not F and args.check_regenerated:
                for c in [2,3]:
                    for j in range(4):
                        for gen,q,T,rate,mu,v in states(c,j):
                            x=lengths(path,T,rate[:,l-1])
                            score_rows.append(dict(clock=c,chain=j,gen=gen,locus=l,Q=quadratic(x,co),E=M.score(x)-base,recordedQ=q))
    pd.DataFrame(rows).to_csv(args.output/'missing_tip.tsv',sep='\t',index=False)
    if checks:pd.DataFrame(checks).to_csv(args.output/'codeml.tsv',sep='\t',index=False)
    if score_rows:
        d=pd.DataFrame(score_rows);d.to_csv(args.output/'regenerated_scores.tsv',sep='\t',index=False)
        g=d.groupby(['clock','chain','gen']).agg(Q=('Q','sum'),E=('E','sum'),recorded=('recordedQ','first'))
        assert np.max(abs(g.Q-g.recorded))<.001
        print((g.E-g.Q).groupby('clock').agg(['min','max']))
    print('Missing terminal tests passed',len(rows),'CODEML comparisons',len(checks),'max difference',max([abs(x['difference']) for x in checks],default=0))
if __name__=='__main__':main()
