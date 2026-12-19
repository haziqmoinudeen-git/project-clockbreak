"""Render scientific figures from curated numerical evidence."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
ROOT=Path(__file__).resolve().parents[2]
E=ROOT/'evidence'
def tab(s):return pd.read_table(E/s)
def setup():
    p.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'figure.figsize':(8.2,4.8),'figure.facecolor':'#f8f5ec','axes.facecolor':'#f8f5ec','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#313b40','text.color':'#253036','axes.labelcolor':'#253036','xtick.color':'#253036','ytick.color':'#253036','axes.grid':True,'grid.alpha':.15,'axes.axisbelow':True,'axes.titleweight':'bold','axes.titlepad':10,'savefig.facecolor':'#f8f5ec','svg.fonttype':'none'})
colors=['#927640','#142c38','#9d493c','#637d87','#bc8869']
models=['prior','5_ILN','5_GBM','2_ILN','2_GBM']
names=['Effective prior','Partitioned ILN','Partitioned GBM','Concatenated ILN','Concatenated GBM']
def finish(fig,name,out):
    fig.tight_layout(pad=1.5)
    for ext in ['png','svg']:fig.savefig(out/(name+'.'+ext),dpi=180,bbox_inches='tight')
    p.close(fig)
def draw(out):
    setup();out.mkdir(parents=True,exist_ok=True)
    s=tab('boundary-dependence/ceiling_sweep.tsv').query('supported')
    fig,ax=p.subplots()
    for i,m in enumerate(models):
        g=s[s.model==m];ax.plot(g.B,g['mean'],color=colors[i],lw=2,label=names[i])
        if i:ax.fill_between(g.B,g['mean']-1.96*g.mcse,g['mean']+1.96*g.mcse,color=colors[i],alpha=.15)
    ax.set(xlabel='Maximum duplication-root age (Ga)',ylabel='Mean LUCA age (Ga)',title='The inferred chronology follows the imposed ceiling')
    ax.legend(frameon=False,ncol=2,fontsize=9);finish(fig,'ceiling-response',out)
    z=tab('boundary-dependence/paired_ceiling_comparison.tsv')
    fig,ax=p.subplots(figsize=(8.2,4.2));yy=np.arange(4)[::-1]
    for i,r in z.iterrows():
        for tag,dy,c,label in [('old',.13,'#637d87','4.52 Ga ceiling'),('new',-.13,'#9d493c','4.47 Ga ceiling')]:
            x=r[tag+'Mean'];ax.errorbar(x,yy[i]+dy,xerr=[[x-r[tag+'Lo']],[r[tag+'Hi']-x]],fmt='o',color=c,lw=2,capsize=3,label=label if i==0 else None)
    ax.set_yticks(yy,names[1:]);ax.set(xlabel='LUCA age (Ga)',title='A 50 Myr change moves the posterior by 40–43 Myr')
    ax.axvline(4,ls=':',color='#927640');ax.legend(frameon=False,loc='lower left',bbox_to_anchor=(0,-.29),ncol=2);fig.subplots_adjust(bottom=.23)
    finish(fig,'paired-boundary-displacement',out)
    z=tab('boundary-dependence/age_histograms.tsv').query('B==4.52')
    fig,ax=p.subplots()
    for i,m in enumerate(models):
        g=z[z.model==m];x=(g.left+g.right)/2;y=g['count']/g['count'].sum()/.005
        ax.plot(x,y,color=colors[i],lw=2,label=names[i])
    ax.axvline(4,ls=':',color='#9d493c');ax.set(xlim=(3.8,4.53),xlabel='LUCA age (Ga)',ylabel='Probability density per Ga',title='The calibrated effective prior concentrates 99.99% above 4 Ga')
    ax.legend(frameon=False,fontsize=9,ncol=2);finish(fig,'effective-prior',out)
    z=tab('temporal-prior/broad_and_unbounded_priors.tsv')
    fig,ax=p.subplots(figsize=(8.2,4.5));z=z[z.node==248].copy();z=z[z.root!='Gamma(2,rate=.5)'];z['B']=z.root.astype(float)
    for flag,label,color in [(True,'Direct LUCA upper calibration retained',colors[1]),(False,'Direct LUCA upper calibration withdrawn',colors[2])]:
        g=z[z.cap==flag];ax.plot(g.B,g['mean'],marker='o',color=color,label=label)
    ax.set(xlabel='Root ceiling (Ga; diagnostic scenarios)',ylabel='Effective LUCA prior mean (Ga)',title='Temporal geometry interacts with the calibration window')
    ax.legend(frameon=False);finish(fig,'temporal-geometry',out)
    z=tab('likelihood/missing_tip_length_sweep.tsv')
    fig,axes=p.subplots(1,2,figsize=(9,4.2))
    for ax,tip,title in zip(axes,['Melainabacteria_bacterium_2','Korarchaeum_cryptofilum_1'],['Elongation factors','LeuRS/ValRS']):
        g=z[z.tip==tip].sort_values('length')
        if len(g):
            ax.plot(g.length,g.approx_delta/1e12,'o-',color=colors[2],label='Historical quadratic')
            ax.plot(g.length,g.exact_delta/1e12,'s--',color=colors[1],label='Direct likelihood')
        ax.set_xscale('symlog',linthresh=.1);ax.set(title=title,xlabel='Unobserved terminal length (subs/site)')
    axes[0].set_ylabel('Relative log likelihood (10¹² nats)');axes[0].legend(frameon=False,fontsize=8)
    fig.suptitle('An unobserved sequence acquires artificial likelihood information',weight='bold');finish(fig,'unobserved-branch',out)
    z=tab('likelihood/root_integrated_contrasts.tsv').query('clock==3 and order==32')
    fig,ax=p.subplots();x=z['Q_4_4.3'].values;y=z['E_4_4.3'].values
    lim=[min(x.min(),y.min())-3,2];ax.plot(lim,lim,'--',color='#927640',label='Equal contrasts');ax.scatter(x,y,color=colors[2],edgecolor='#f8f5ec',s=52)
    ax.set(xlabel='Approximate relative log likelihood (nats)',ylabel='Direct relative log likelihood (nats)',title='4.0 versus 4.3 Ga on 24 regenerated GBM backgrounds',xlim=lim,ylim=lim)
    ax.legend(frameon=False);finish(fig,'conditional-distortion',out)
    z=tab('model-sensitivity/paired_lineage_feasibility.tsv').query('H==4.52 and delay==0')
    fig,ax=p.subplots();ax.plot(z['T'],z['median'],lw=2,color=colors[2]);ax.fill_between(z['T'],z.lo,z.hi,color=colors[2],alpha=.15);ax.set_yscale('log')
    ax.set(xlabel='Assumed LUCA age (Ga)',ylabel='Acceleration relative to benchmark',title='Conditional EF feasibility at 4.52 Ga onset and zero delay')
    finish(fig,'companion-feasibility',out)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--output',type=Path,default=ROOT/'figures');draw(a.parse_args().output)
