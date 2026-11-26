import numpy as np, sys
from pathlib import Path
run=Path(sys.argv[1]); alias=sys.argv[2]; p=run/'coords'/(alias+'.part')
cs={k:int(v) for k,v in (p.split('\t') for p in (run/'logs'/f'{alias}.coords.tsv').read_text().splitlines())}; n=cs['fragments']
assert n>0 and (p/'fragments.bin').stat().st_size==8*n and (p/'mates.bin').stat().st_size==4*n
m=np.memmap(p/'mates.bin',mode='r',dtype='u1').reshape(-1,4); a=np.memmap(p/'fragments.bin',mode='r',dtype='<u4').reshape(-1,2)
assert (p/'blocks.bin').stat().st_size==2*int(m[:,2:].sum(dtype=np.int64))
counts=[0,0]; offset=0
b=np.memmap(p/'blocks.bin',mode='r',dtype='u1').reshape(-1,2)
for at in range(0,n,200000):
 s=slice(at,min(at+200000,n)); length=a[s,1]&255; chr=a[s,1]>>8; assert np.all((length>=100)&(length<=220)&(chr>=1)&(chr<=22))
 assert np.all(m[s,:2]<length[:,None]) and np.all(m[s,2:]>0)
 nb=m[s,2:].sum(1,dtype=np.int32); limit=offset+np.sum(nb,dtype=np.int64); blocks=b[offset:limit]; repeated=np.repeat(length,nb)
 assert np.all(blocks[:,0]<blocks[:,1]) and np.all(blocks[:,1]<=repeated)
 offset=limit; counts[0]+=int((length<150).sum());counts[1]+=int((length>=150).sum())
assert counts==[cs['short'],cs['long']] and offset==len(b)
print(alias,n,'paired coordinates verified')
