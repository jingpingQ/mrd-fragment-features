import csv
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

root,run=map(Path,sys.argv[1:3]); sample,panel=sys.argv[3:5]
from functools import partial
import os
from geometry import Mask, read_bed, subtract, union
from reference_io import Reference

reference = Reference(Path(os.environ["MRD_FASTA"]))
lens, reference_bases = reference.lengths, reference.bases
read_bed = partial(read_bed, lengths=lens)
refs=root/'references'; version={'v2':'v2.1.0','v3':'v3.0.0'}[panel]
bait=read_bed(refs/f'MRDULTRA_{version}.panel.raw.bed')
filters=read_bed(refs/'filters.hg19.bed'); gaps=read_bed(refs/'gaps.hg19.bed')
raw=np.memmap(run/'coords'/sample/'fragments.bin',mode='r',dtype='<u4').reshape(-1,2)
regions=('panel','offtarget'); boundaries=('MRD','DELFI_2019')
code=raw[:,1]>>8
breaks=np.r_[0,np.flatnonzero(code[1:]!=code[:-1])+1,len(code)]
parts={int(code[i]):slice(i,j) for i,j in zip(breaks[:-1],breaks[1:]) if i<j}
assert len(raw)==sum(v.stop-v.start for v in parts.values())
rows=defaultdict(list)
with (run/'method_ref/delfi_genome_windows.tsv').open() as table:
    for row in csv.DictReader(table,delimiter='\t'):
        rows[int(row['chrom'])].append(row)
output=[]
for c,length in sorted(lens.items()):
    rr=rows[c]; left=np.asarray([int(r['start0']) for r in rr]); right=np.asarray([int(r['end0']) for r in rr])
    assert np.all(left[1:]>=right[:-1])
    target=union(bait[c]); blocked=union(filters[c]+gaps[c]); padded=union((max(0,l-150),min(length,r+150)) for l,r in target)
    panel_mask=Mask(target); bad_mask=Mask(blocked); pad_mask=Mask(padded)
    accessible=(Mask(subtract(target,blocked)),Mask(subtract([(0,length)],union(blocked+padded))))
    span=parts.get(c,slice(0,0)); rec=raw[span]
    starts=rec[:,0].astype(np.int32); lengths=(rec[:,1]&255).astype(np.int32)
    order=np.argsort(starts,kind='stable'); starts=starts[order]; lengths=lengths[order]; ends=starts+lengths
    assert np.all(ends<=length)
    good=~bad_mask.overlap(starts,ends)
    masks=(good & panel_mask.overlap(starts,ends),good & ~pad_mask.overlap(starts,ends))
    counts=np.zeros((2,2,2,len(rr)),dtype=np.int64); gc_sum=np.zeros((2,len(rr)),dtype=np.float64)
    for origin in range(0,length,4_000_000):
        begin, end=np.searchsorted(starts,[origin,origin+4_000_000]); st, en, ln=starts[begin:end],ends[begin:end],lengths[begin:end]
        if not len(st):
            continue
        stop=int(en.max()); bases=reference_bases(c,np.arange(origin,stop,dtype=np.int64))
        gc=np.r_[0,np.cumsum((bases==1)|(bases==2),dtype=np.int32)]
        non_acgt=np.r_[0,np.cumsum(bases>=4,dtype=np.int32)]
        good_sequence=non_acgt[en-origin]==non_acgt[st-origin]
        frac=(gc[en-origin]-gc[st-origin])/ln
        first=np.searchsorted(right,st,side='right'); last=np.searchsorted(left,en,side='left')-1
        hit=first<=last
        assert np.all((last-first)[hit]<=1)
        for region,region_mask in enumerate(masks):
            keep=region_mask[begin:end] & good_sequence & hit
            for indices,take in ((first,keep),(last,keep & (first<last))):
                bins=indices[take]; observed=ln[take]; n=len(rr)
                gc_sum[region]+=np.bincount(bins,weights=frac[take],minlength=n)
                for j,maxshort in enumerate((149,150)):
                    short=observed<=maxshort
                    counts[region,j,0]+=np.bincount(bins[short],minlength=n)
                    counts[region,j,1]+=np.bincount(bins[~short],minlength=n)
    assert np.array_equal(counts[:,0].sum(axis=1),counts[:,1].sum(axis=1))
    for rid,region in enumerate(regions):
        for j,bound in enumerate(boundaries):
            for i,r in enumerate(rr):
                short,long=counts[rid,j,:,i]; n=short+long
                cb=int(accessible[rid].coverage(left[i],right[i]))
                output.append((region,bound,c,left[i],right[i],cb,short,long,gc_sum[rid,i]/n if n else '',r['arm'],int(r['telomere_group'])))
folder=run/'results'/sample/'canonical_delfi'; folder.mkdir(exist_ok=True)
out=folder/'delfi_inputs.tsv'
with out.with_suffix('.part').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['region','boundaries','chrom','start0','end0','callable_bases','short','long','mean_fragment_gc','arm','telomere_group']);w.writerows(output)
out.with_suffix('.part').replace(out)
