import csv, math
from pathlib import Path
import sys
root=Path(sys.argv[1])
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
plan=read(root/'cnv_pilot/inputs.tsv'); summary=[]
for row in plan:
    if row['role']!='pilot':continue
    sample,band,tech=(row[x] for x in ('alias','length','tech'))
    count=sum(r['role']=='normal' and r['length']==band and r['tech']==tech for r in plan)
    folder=Path(row['wig']).parent
    gt=folder/'cnvkit_panel_log2_pilot.cnr'; otc=folder/'ichor_log2_pilot.tsv'
    n=[]
    for path,value in ((gt,'log2'),(otc,'corrected_log2')):
        if count:
            values=read(path)
            n.append(sum(math.isfinite(float(r[value])) for r in values if r[value] not in ('','NA')))
            assert n[-1]>0
        else:
            assert not path.exists();n.append(0)
    summary.append((sample,band,tech,count,*n))
assert len(summary)==14 and sum(row[3]>0 for row in summary)==12
with (root/'results/cnv_pon_qc.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(('sample','length','tech','matched_training_normals','panel_finite','offtarget_finite'));w.writerows(summary)
print('CNV normalized length cells',sum(row[3]>0 for row in summary),'missing matched reference',sum(row[3]==0 for row in summary))
