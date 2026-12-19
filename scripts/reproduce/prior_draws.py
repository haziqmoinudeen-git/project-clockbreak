"""Compile the independent Gibbs engine and sample the calibrated temporal graph."""
import argparse,subprocess
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser();p.add_argument('--draws',type=int,default=40000);a=p.parse_args()
out=ROOT/'build/prior';out.mkdir(parents=True,exist_ok=True)
subprocess.run(['g++','-O3',str(ROOT/'src/prior_gibbs.cpp'),'-o',str(out/'prior')],check=True)
xs=[]
for j in range(4):
    cmd=[str(out/'prior'),str(8451+j),str(a.draws),'4.52','0','0','10']
    with (ROOT/'evidence/temporal-prior/calibration_graph.txt').open('rb') as graph:
        x=np.frombuffer(subprocess.check_output(cmd,stdin=graph),dtype='<f8').reshape(-1,124)[:,:2]
    xs.append(x)
x=np.array(xs);np.savez_compressed(out/'ages.npz',ages=x)
t=x[:,:,1];print('Prior mean',t.mean(),'median',np.median(t),'quantiles',np.quantile(t,[.025,.975]),'P > 4',np.mean(t>4))
