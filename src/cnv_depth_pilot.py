import csv
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

root, run = map(Path, sys.argv[1:3]); sample, panel = sys.argv[3:5]
from functools import partial
import os
from geometry import Mask, read_bed, subtract, union
from reference_io import fasta_index

candidate_depth = '--candidate-panel-depth' in sys.argv[5:]
refs = root/'references'
version = {'v2':'v2.1.0', 'v3':'v3.0.0'}[panel]
lengths = {c: entry[0] for c, entry in fasta_index(Path(os.environ["MRD_FASTA"])).items()}
read_bed = partial(read_bed, lengths=lengths)
bait = read_bed(refs/f'MRDULTRA_{version}.panel.raw.bed')
filters = read_bed(refs/'filters.hg19.bed'); gaps = read_bed(refs/'gaps.hg19.bed')

def add_depth(intervals, left, right, depth, delta, weight=1):
    if not len(intervals) or not len(left):
        return
    starts, ends = intervals.T
    first = np.searchsorted(ends,left,side='right')
    last = np.searchsorted(starts,right,side='left')-1
    hits = first<=last
    f, l, a, b = first[hits], last[hits], left[hits], right[hits]
    np.add.at(depth, f, weight * (np.minimum(ends[f],b)-np.maximum(starts[f],a)))
    multiple = f<l
    f, l, b = f[multiple], l[multiple], b[multiple]
    np.add.at(depth,l,weight * (np.minimum(ends[l],b)-starts[l]))
    np.add.at(delta,f+1,weight)
    np.add.at(delta,l,-weight)


def mate_overlaps(starts, block_counts, left, right, selected):
    """Return the fragment owners and the intersections of the two mates' blocks."""
    owners = np.flatnonzero(selected & np.all(block_counts == 1, axis=1))
    first = starts[owners]
    overlap_left = np.maximum(left[first], left[first + 1])
    overlap_right = np.minimum(right[first], right[first + 1])
    keep = overlap_left < overlap_right
    other_owners, other_left, other_right = [], [], []
    for owner in np.flatnonzero(selected & np.any(block_counts != 1, axis=1)):
        a = starts[owner]
        b = a + block_counts[owner, 0]
        mid, stop = b, b + block_counts[owner, 1]
        while a < mid and b < stop:
            lo, hi = max(left[a], left[b]), min(right[a], right[b])
            if lo < hi:
                other_owners.append(owner)
                other_left.append(lo)
                other_right.append(hi)
            if right[a] <= right[b]:
                a += 1
            else:
                b += 1
    return tuple(np.concatenate((simple, np.asarray(other, dtype=simple.dtype))) for simple, other in
                 ((owners[keep], other_owners), (overlap_left[keep], other_left), (overlap_right[keep], other_right)))

test_depth=np.zeros(3,dtype=np.int64);test_delta=np.zeros(4,dtype=np.int64)
add_depth(np.array([(0,10),(20,30),(40,50)]),np.array([5,10,19,45]),np.array([42,20,22,60]),test_depth,test_delta)
assert (test_depth+10*np.cumsum(test_delta)[:-1]).tolist()==[5,12,7]
coords=run/'coords'/sample
raw=np.memmap(coords/'fragments.bin',mode='r',dtype='<u4').reshape(-1,2)
mate=np.memmap(coords/'mates.bin',mode='r',dtype=np.uint8).reshape(-1,4)
blocks=np.memmap(coords/'blocks.bin',mode='r',dtype=np.uint8).reshape(-1,2)
assert len(raw)==len(mate)
codes=raw[:,1]>>8
edges=np.r_[0,np.flatnonzero(codes[1:]!=codes[:-1])+1,len(codes)]
parts={int(codes[i]):(i,j) for i,j in zip(edges[:-1],edges[1:]) if i<j}
assert len(raw)==sum(j-i for i,j in parts.values())
results={}; candidate_panel={}; cursor=0
for c,length in lengths.items():
    targets=union(bait[c]); blocked=union(filters[c]+gaps[c]); padded=union((max(0,l-150),min(length,r+150)) for l,r in targets)
    target_mask=Mask(targets); block_mask=Mask(blocked); padded_mask=Mask(padded)
    outmask=Mask(subtract([(0,length)],union(blocked+padded)))
    panel_intervals=np.asarray(subtract(targets,blocked),dtype=np.int64).reshape(-1,2)
    grid=np.arange(0,length,1_000_000,dtype=np.int64)
    out_intervals=np.stack([grid,np.minimum(length,grid+1_000_000)],axis=1)
    out_callable=np.array([outmask.coverage(int(l),int(r)) for l,r in out_intervals],dtype=np.int64)
    results[c]=(panel_intervals,out_intervals,out_callable,np.zeros((2,len(panel_intervals)),dtype=np.int64),np.zeros((2,len(out_intervals)),dtype=np.int64))
    if candidate_depth:
        candidate_panel[c] = np.zeros((2, len(panel_intervals)), dtype=np.int64)
# Read CIGAR sidecar in BAM contig order, which can differ from reference display order.
for c,(begin,stop) in parts.items():
    p,w,cb,pd,wd=results[c];length=lengths[c]
    targets=union(bait[c]); blocked=union(filters[c]+gaps[c]); padded=union((max(0,l-150),min(length,r+150)) for l,r in targets)
    target_mask=Mask(targets); block_mask=Mask(blocked); padded_mask=Mask(padded)
    pdelta=np.zeros((2,len(p)+1),dtype=np.int64); wdelta=np.zeros((2,len(w)+1),dtype=np.int64)
    if candidate_depth:
        overlap_delta = np.zeros_like(pdelta)
    for i in range(begin,stop,200000):
        end_i=min(stop,i+200000)
        st=raw[i:end_i,0].astype(np.int32); ln=(raw[i:end_i,1]&255).astype(np.int32); end=st+ln
        rc=mate[i:end_i,2:].sum(axis=1,dtype=np.int32)
        next_cursor=cursor+int(rc.sum(dtype=np.int64))
        read=blocks[cursor:next_cursor]; cursor=next_cursor
        left=np.repeat(st,rc)+read[:,0]; right=np.repeat(st,rc)+read[:,1]
        assert np.all((left<right)&(right<=length))
        quality=~block_mask.overlap(st,end)
        on_target = target_mask.overlap(st,end)
        for region,mask in enumerate((on_target,~padded_mask.overlap(st,end))):
            bins,depth,delta=(p,pd,pdelta) if region==0 else (w,wd,wdelta)
            for band,group in enumerate((ln<150,ln>=150)):
                take=np.repeat(quality & mask & group,rc)
                add_depth(bins,left[take],right[take],depth[band],delta[band])
        if candidate_depth:
            owners, overlap_left, overlap_right = mate_overlaps(
                np.r_[0, np.cumsum(rc[:-1])], mate[i:end_i, 2:], left, right, quality & on_target)
            for band, take in enumerate((ln[owners] < 150, ln[owners] >= 150)):
                add_depth(p, overlap_left[take], overlap_right[take], candidate_panel[c][band], overlap_delta[band], -1)
    pd+=(p[:,1]-p[:,0])*np.cumsum(pdelta,axis=1)[:,:-1]
    wd+=(w[:,1]-w[:,0])*np.cumsum(wdelta,axis=1)[:,:-1]
    assert np.all(wd[:,cb==0]==0)
    if candidate_depth:
        candidate_panel[c] += pd + (p[:, 1] - p[:, 0]) * np.cumsum(overlap_delta, axis=1)[:, :-1]
        assert np.all((candidate_panel[c] >= 0) & (candidate_panel[c] <= pd))
assert cursor==len(blocks)
path=run/'results'/sample/'cnv_aligned_bases_pilot.tsv'
with path.with_suffix('.part').open('w') as fh:
    writer=csv.writer(fh,delimiter='\t')
    writer.writerow(['region','chrom','start0','end0','callable_bases','aligned_bases_100_149','aligned_bases_150_220'])
    for c,(p,w,cb,pd,wd) in sorted(results.items()):
        for r,bins,callable_bp,depth in [('panel',p,p[:,1]-p[:,0],pd),('offtarget',w,cb,wd)]:
            writer.writerows((r,c,l,h,bp,s,t) for (l,h),bp,(s,t) in zip(bins,callable_bp,depth.T))
path.with_suffix('.part').replace(path)
if candidate_depth:
    destination = path.parent / 'candidates'
    destination.mkdir(exist_ok=True)
    with (destination / 'panel_depth.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(('chrom', 'start0', 'end0', 'callable_bases', 'aligned_bases_100_149', 'aligned_bases_150_220'))
        for c, depth in sorted(candidate_panel.items()):
            writer.writerows((c, a, b, b-a, short, long)
                             for (a, b), (short, long) in zip(results[c][0], depth.T))
