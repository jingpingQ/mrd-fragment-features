import csv
from pathlib import Path
import re
import subprocess
import sys

root=Path(sys.argv[1]); binary=Path(sys.argv[2]); fasta=root/'method_ref/hs37d5.fa'
plan=root/'cnv_pilot/inputs.tsv'
with plan.open() as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
for tech,band in sorted({(r['tech'],r['length']) for r in rows}):
    normals=[r for r in rows if r['tech']==tech and r['length']==band and r['role']=='normal']
    pending=[r for r in rows if r['tech']==tech and r['length']==band and r['role']=='pilot']
    if not pending:
        continue
    if len(normals)<2:
        print(tech,band,'missing matched training normals',flush=True);continue
    ref=plan.parent/(re.sub(r'[^A-Za-z0-9]+','_',tech)+'_'+band+'_cnvkit_reference.cnn')
    subprocess.run([str(binary),'reference',*(r['cnn'] for r in normals),'-f',str(fasta),'-o',str(ref)],check=True)
    for row in pending:
        out=Path(row['cnn']).with_name('cnvkit_panel_log2_pilot.cnr')
        subprocess.run([str(binary),'fix',row['cnn'],row['anti'],str(ref),'-o',str(out)],check=True)
        with out.open() as f:
            v=list(csv.DictReader(f,delimiter='\t'))
        assert len(v)>100 and any(r['log2'] not in ('','nan','NA') for r in v)
