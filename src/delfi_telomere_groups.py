import csv
import math
from collections import defaultdict
from pathlib import Path
import sys

folder=Path(sys.argv[1])
bygroup=defaultdict(list)
with (folder/'delfi_100kb_gc_pilot.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if int(row['telomere_group']):
            bygroup[tuple(row[k] for k in ('region','boundaries','chrom','arm','telomere_group'))].append(row)
assert len(bygroup)==504*4
metrics=('short','long','total','ratio')
fields=['region','boundaries','chrom','arm','telomere_group','start0','end0','callable_windows','callable_bases','raw_short','raw_long']
for metric in metrics:fields.extend((metric+'_finite_windows',metric+'_gc_corrected'))
with (folder/'delfi_50x100kb_pilot.part').open('w') as f:
    out=csv.writer(f,delimiter='\t');out.writerow(fields)
    for key,rows in bygroup.items():
        assert len(rows)==50
        keep=[r for r in rows if int(r['callable_bases'])>0]; num=len(keep)
        values=[*key,min(int(r['start0']) for r in rows),max(int(r['end0']) for r in rows),num,sum(int(r['callable_bases']) for r in keep),sum(int(r['short']) for r in keep),sum(int(r['long']) for r in keep)]
        for metric in metrics:
            good=[float(r[metric+'_gc_corrected']) for r in keep if r[metric+'_gc_corrected']!='NA' and math.isfinite(float(r[metric+'_gc_corrected']))]
            result=(sum(good)/num if metric=='ratio' else sum(good)) if num and len(good)==num else 'NA'
            values.extend((len(good),result))
        out.writerow(values)
(folder/'delfi_50x100kb_pilot.part').replace(folder/'delfi_50x100kb_pilot.tsv')
