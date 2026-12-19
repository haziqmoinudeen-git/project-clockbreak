"""Check local documentation targets without network access."""
import re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
for p in [ROOT/'README.md',ROOT/'THIRD_PARTY_NOTICES.md',*ROOT.glob('docs/*.md'),ROOT/'data/README.md']:
    text=p.read_text()
    # Ignore fenced commands and external URLs.
    for target in re.findall(r'\]\(([^)]+)\)',text):
        if target.startswith(('https://','http://','mailto:')):continue
        name,_,anchor=target.partition('#')
        q=(p.parent/name) if name else p
        assert q.exists(),(p.name,target)
        if anchor and q.is_file() and q.suffix=='.md':
            headings=[re.sub(r'[^\w\- ]','',x.lower()).replace(' ','-') for x in re.findall(r'^#+ (.+)$',q.read_text(),re.M)]
            assert anchor in headings,(q,anchor)
print('All local documentation links and heading anchors resolve')

import csv
for file,cols in [('evidence/claim-evidence-matrix.tsv',['evidence_file','methods_file']),('figures/manifest.tsv',['script','evidence'])]:
 for row in csv.DictReader((ROOT/file).open(),delimiter='\t'):
  for key in cols:assert (ROOT/row[key]).is_file(),(file,row[key])
print('Claim and figure manifests resolve')
