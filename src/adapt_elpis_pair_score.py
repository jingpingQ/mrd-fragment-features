import sys
from pathlib import Path
source=Path(sys.argv[1]).read_text()
source=source.replace("D/'samples.tsv'", "D/'pilot.tsv'")
a=source.index("with (D/'results/pilot_four_cells.tsv')")
b=source.index('keys=',a)
source=source[:a]+'''assert len(roster)==7 and {r['PilotID'] for r in roster}=={f'Q{i:02d}' for i in range(1,8)}
for r in roster:
    assert (D/'results'/r['PilotID']/'intermediates.ok').is_file()
'''+source[b:]
source=source.replace("row['Cohort']=='healthy'", "row['Cohort']=='健康人' and row['Split']=='建模'")
source=source.replace("r['Cohort']=='healthy'", "r['Cohort']=='健康人' and r['Split']=='建模'")
assert "row['Cohort']=='健康人' and row['Split']=='建模'" in source
assert "r['Cohort']=='健康人' and r['Split']=='建模'" in source
lines=source.splitlines(keepends=True)
def remove_block(lines,start,end):
    a=next(i for i,s in enumerate(lines) if start in s)
    b=next(i for i,s in enumerate(lines[a+1:],a+1) if end in s)
    return lines[:a]+lines[b:]
lines=remove_block(lines,"if i=='P01':",'for kind,V')
lines=remove_block(lines,"if kind=='hist':",'fraction=np.full')
source=''.join(lines)
source=source.replace('==96 and len(details)==3456','==56 and len(details)==2016').replace('assert len(f)==12','assert len(f)==len(roster)').replace('VALID 96 cells and 3456 channel rows','VALID 56 cells and 2016 channel rows')
assert 'samples.tsv' not in source and 'P01' not in source and 'previous' not in source
compile(source,sys.argv[2],'exec')
Path(sys.argv[2]).write_text(source)
