import csv
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

run=Path(sys.argv[1]); path=run/'method_ref'
import os
from geometry import chrom, Mask, subtract, union
from reference_io import fasta_index

lens = {c: entry[0] for c, entry in fasta_index(Path(os.environ["MRD_FASTA"])).items()}
assert set(lens)==set(range(1,23))
gap=defaultdict(list); landmarks=defaultdict(list)
for line in (path/'delfi_gaps_typed.bed').read_text().splitlines():
    name,left,right,kind=line.split(); c=chrom(name)
    if not c:
        continue
    a,b=int(left),int(right)
    gap[c].append((a,b))
    if kind in ('centromere','telomere'):
        landmarks[c].append((a,b))
masked={c:Mask(union(gap[c])) for c in lens}
arms={}
for c,length in lens.items():
    bounds=subtract([(0,length)],union(landmarks[c]))
    assert len(bounds)==2,(c,bounds)
    arms[c]=[(a,b,f'{c}{letter}') for (a,b),letter in zip(bounds,'pq') if not (c in (13,14,15,21,22) and letter=='p')]
rows=[]
with (path/'delfi_ab.tsv').open() as f:
    next(f)
    for line in f:
        name, left, right, *_ = line.split(); c=chrom(name)
        if not c:
            continue
        # makeGRangesFromDataFrame defaults to 1-based closed for this source table.
        a,b=int(left)-1,int(right)
        if masked[c].overlap(np.array([a]),np.array([b]))[0]:
            continue
        matching=[label for l,r,label in arms[c] if a<r and b>l]
        if matching:
            assert len(matching)==1
            rows.append((c,max(0,a),min(lens[c],b),matching[0]))
rows=[r for i,r in enumerate(rows,1) if i not in (8780,13665)]
byarm=defaultdict(list)
for r in rows:byarm[r[3]].append(r)
assert len(byarm)==39
mapping={}
for arm, rr in byarm.items():
    rr.sort(key=lambda row:row[1],reverse=arm.endswith('q'))
    for i,r in enumerate(rr):
        mapping[r]=i//50+1 if i//50<len(rr)//50 else 0
full=len({(r[3],j) for r,j in mapping.items() if j})
print('AB 100kb windows:',len(rows),'complete 50-bin groups:',full)
assert full==504,full
with (path/'delfi_genome_windows.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['chrom','start0','end0','arm','telomere_group'])
    w.writerows((*r,mapping[r]) for r in sorted(rows))
