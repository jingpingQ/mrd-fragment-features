import argparse
import importlib.util
from collections import defaultdict
from pathlib import Path

import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument('root', type=Path)
parser.add_argument('run', type=Path)
parser.add_argument('original', type=Path)
parser.add_argument('sample')
parser.add_argument('panel', choices=('v2','v3'))
args = parser.parse_args()
from functools import partial
from geometry import Mask, read_bed, union

spec = importlib.util.spec_from_file_location('mgw644', args.original)
mgw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mgw)
extractor = mgw.Extractor(mgw.PRODUCTION_REFERENCE)
lens = {i: len(ref) for i,ref in enumerate(extractor.refs,1)}
read_bed = partial(read_bed, lengths=lens)
refs = args.root / 'references'
version = {'v2': 'v2.1.0', 'v3': 'v3.0.0'}[args.panel]
bait = read_bed(refs / f'MRDULTRA_{version}.panel.raw.bed')
gaps = read_bed(refs / 'gaps.hg19.bed')
filters = read_bed(refs / 'filters.hg19.bed')
raw = np.memmap(args.run / 'coords' / args.sample / 'fragments.bin', mode='r', dtype='<u4').reshape(-1,2)
chrom = raw[:,1] >> 8
edges = np.r_[0, np.flatnonzero(chrom[1:] != chrom[:-1]) + 1, len(raw)]
counts = np.zeros((2, 2, 2, 64, 17), dtype=np.int64)
selected = np.zeros((2, 2, 3), dtype=np.int64)
for begin, stop in zip(edges[:-1], edges[1:]):
    chrom_no = int(chrom[begin]); ref = extractor.refs[chrom_no - 1]
    target = union(bait[chrom_no]); blocked = Mask(union(filters[chrom_no] + gaps[chrom_no]))
    panel = Mask(target)
    padded = Mask(union((max(0,x-150), min(len(ref),y+150)) for x,y in target))
    for first in range(begin, stop, 250000):
        chunk = raw[first:min(stop,first+250000)]
        start = chunk[:,0].astype(np.int32); length = (chunk[:,1] & 255).astype(np.int32); end = start + length
        def domain(left,right,region):
            relation = panel.overlap(left,right) if region == 0 else ~padded.overlap(left,right)
            return relation & ~blocked.overlap(left,right) & (left >= 0) & (right <= len(ref))
        for region in range(2):
            eligible = domain(start,end,region)
            for band, lengths in enumerate((length < 150,length >= 150)):
                selected[region,band,0] += np.count_nonzero(eligible & lengths)
            for offset in (-20,-10,10,20):
                eligible &= domain(start+offset,end+offset,region)
            s, e, ln = start[eligible], end[eligible], length[eligible]
            for band, lengths in enumerate((ln < 150,ln >= 150)):
                selected[region,band,1] += np.count_nonzero(lengths)
            if not len(s):
                continue
            # Require a valid full-fragment reference GC as in the frozen Parquet extractor.
            for first_base in np.unique(s // 4_000_000):
                take = (s // 4_000_000) == first_base
                a, b = s[take], e[take]
                lo, hi = int(a.min()), int(b.max())
                invalid = np.r_[0, np.cumsum((ref[lo:hi] & 7) > 3, dtype=np.int32)]
                keep = invalid[b-lo] == invalid[a-lo]
                a, b = a[keep], b[keep]
                for band, lengths in enumerate(((b-a) < 150,(b-a) >= 150)):
                    selected[region,band,2] += np.count_nonzero(lengths)
                if len(a):
                    extractor.count(ref.ctypes.data, len(ref), a.ctypes.data, b.ctypes.data, len(a), extractor.lookup.ctypes.data, counts[region].ctypes.data)

records = counts[...,0].sum(axis=3)
assert np.array_equal(records[:, :, 1], 4 * records[:, :, 0])
assert np.all(records[:, :, 0] <= 2 * selected[:, :, 2])
with np.errstate(invalid='ignore',divide='ignore'):
    values = np.array([mgw.features(x) for x in counts])
names = np.asarray(mgw.column_names())
assert values.shape == (2,644) and names.shape == (644,)
dst = args.run / 'results' / args.sample
out = dst / 'elpis_single_644_pilot.npz'
with out.with_suffix('.part').open('wb') as fh:
    np.savez_compressed(fh, regions=['panel','offtarget'], bands=['100-149','150-220'], names=names, values=values, fragment_support=selected, endpoint_background_support=records)
out.with_suffix('.part').replace(out)
print(args.sample, 'fragment_support', selected.tolist(), 'endpoint_background_support', records.tolist(), 'finite', np.isfinite(values).sum(axis=1).tolist(), flush=True)
