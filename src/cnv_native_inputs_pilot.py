import csv
import math
from pathlib import Path
import re
import sys

run=Path(sys.argv[1]); root=Path(sys.argv[2]); build=run/'cnv_pilot'
build.mkdir(exist_ok=True)
def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
normal_root=run/'train_normal_pilot'
normal=rows(normal_root/'pilot.tsv'); pilot=rows(run/'pilot.tsv')
assert len(normal)==6 and all(x['Split']=='建模' and x['Cohort']=='健康人' for x in normal)
assert not ({x['SampleID'] for x in normal}&{x['SampleID'] for x in pilot})
plan=[]
reference=[]; contig=None; index=0
for line in (run/'method_ref/gc_hg19_1000kb.wig').read_text().splitlines():
    if line.startswith('fixedStep'):
        a=dict(token.split('=',1) for token in line.split()[1:]); index=0
        contig=a['chrom'].removeprefix('chr')
        assert (int(a['start']),int(a['step']),int(a['span']))==(1,1000000,1000000)
    elif contig is not None and line.strip() and not line.startswith(('#','track','browser')):
        if line.strip().lower() not in ('na','nan'):float(line)
        if contig.isdigit() and 1<=int(contig)<=22:reference.append((int(contig),index*1000000))
        index+=1
assert len(reference)==2897 and len(set(reference))==len(reference)
for label,folder,roster in [('normal',normal_root,normal),('pilot',run,pilot)]:
    for row in roster:
        alias=row['PilotID']; data=folder/'results'/alias
        cnv=rows(data/'cnv_readstart_1mb.tsv'); depth=rows(data/'cnv_aligned_bases_pilot.tsv')
        starts={(int(r['chrom']),int(r['start0'])):r for r in cnv if r['region']=='offtarget'}
        assert set(reference)<=starts.keys()
        for name in ('100_149','150_220'):
            dest=build/alias/name;dest.mkdir(exist_ok=True,parents=True)
            wig=dest/'offtarget.wig'; cnn=dest/'panel.targetcoverage.cnn'; anti=dest/'empty.antitargetcoverage.cnn'
            with wig.open('w') as f:
                for c,a in reference:
                    if a==0:f.write(f'fixedStep chrom={c} start=1 step=1000000 span=1000000\n')
                    value=starts[c,a]
                    observed=int(value['readstarts_'+name]); assert int(value['callable_bases'])>0 or observed==0
                    f.write(f'{observed}\n')
            head=['chromosome','start','end','gene','log2','depth']
            with cnn.open('w') as f:
                out=csv.writer(f,delimiter='\t');out.writerow(head)
                for r in depth:
                    if r['region']=='panel':
                        c,a,b=map(int,(r['chrom'],r['start0'],r['end0'])); n=int(r['aligned_bases_'+name]); width=int(r['callable_bases'])
                        assert width==b-a and width>0
                        value=n/width
                        out.writerow((c,a,b,f'bait_{c}_{a}_{b}',math.log2(value) if value>0 else -20,value))
            with anti.open('w') as f:csv.writer(f,delimiter='\t').writerow(head)
            plan.append((label,alias,row['Tech'],name,str(wig),str(cnn),str(anti)))
with (build/'inputs.tsv').open('w') as f:
    out=csv.writer(f,delimiter='\t');out.writerow(('role','alias','tech','length','wig','cnn','anti'));out.writerows(plan)
