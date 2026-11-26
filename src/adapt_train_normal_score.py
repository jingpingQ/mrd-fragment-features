import sys
from pathlib import Path
base=Path(sys.argv[1])
source=(base/'code/elpis_pair_pilot.py').read_text()
start=source.index('cache={}')
end=source.index('summ=[];',start)
source=source[:start]+'''cache={}
reference_dir=D/'train_normal_pilot'
with (reference_dir/'pilot.tsv').open() as f:
    ref_roster=list(csv.DictReader(f,delimiter='\\t'))
assert len(ref_roster)==6 and all(r['Split']=='建模' and r['Cohort']=='健康人' for r in ref_roster)
assert not ({r['SampleID'] for r in ref_roster}&{r['SampleID'] for r in roster})
for row in ref_roster:
    i=row['PilotID']
    with np.load(reference_dir/'paired'/f'both_{i}.npz',allow_pickle=False) as a:
        assert all(a[k].shape==(2,2,121,256,215) for k in keys)
        cache[i]={k:a[k].sum(1,dtype=np.uint64) for k in keys}
''' + source[end:]
source=source.replace("controls=[r['PilotID'] for r in roster", "controls=[r['PilotID'] for r in ref_roster")
assert 'controls=[r[\'PilotID\'] for r in ref_roster' in source
for name in ('paired_four_cells','paired_channel_values'):
    source=source.replace(name+'.tsv',name+'_train_normal.tsv')
compile(source,'elpis_pair_train_normal_pilot.py','exec')
(base/'code/elpis_pair_train_normal_pilot.py').write_text(source)
