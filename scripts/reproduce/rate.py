from pathlib import Path
import gzip,io,os
from Bio import Phylo
ROOT=Path(__file__).resolve().parents[2]
inputs=Path(os.environ.get('CLOCKBREAK_INPUTS',ROOT/'inputs'))
tree=Phylo.read(io.StringIO(gzip.open(inputs/'rate_tree.gz','rt').read()),'newick')
height=max(tree.distance(tip) for tip in tree.get_terminals())
rate=height/4.52
assert abs(height-3.6654530849)<1e-10
print(f'Height: {height:.10f} subs/site; age 4.52 Ga; inferred rate {rate:.9f} subs/site/Ga; rounded Gamma mean {2/2.5}')
