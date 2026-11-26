import base64,hashlib,zlib,math
from pathlib import Path
import sys
D=Path(sys.argv[1]); sid=sys.argv[2]; panel=sys.argv[3]
import os
from functools import partial
import numpy as np
from geometry import Mask, read_bed, subtract, union
from reference_io import Reference

root = Path(sys.argv[4])
reference = Reference(Path(os.environ["MRD_FASTA"]))
lens, reference_bases = reference.lengths, reference.bases
read_bed = partial(read_bed, lengths=lens)
refs = root/'references'
label = {'v2':'v2.1.0','v3':'v3.0.0'}[panel]
bait = read_bed(refs/f'MRDULTRA_{label}.panel.raw.bed')
gaps = read_bed(refs/'gaps.hg19.bed')
filters = read_bed(refs/'filters.hg19.bed')
lut_bytes=zlib.decompress(base64.b64decode((root/'paired/mgw.b64').read_bytes()))
assert hashlib.sha256(lut_bytes).hexdigest()=='21cc72a086e395f0b8f619276c5452f82924672d8421210dd553dc4d4612a7e2'
lut=np.frombuffer(lut_bytes,dtype='<u2').astype(np.int32)
assert len(lut)==1024
for a in range(1024):
    r=0
    for i in range(5):r=(r<<2)|(3-((a>>(2*i))&3))
    assert lut[a]==lut[r]

def seqcode(c,p,rev):
    bs=np.stack([reference_bases(c,p+i) for i in range(8)],axis=1)
    if rev: bs=bs[:,::-1];bs=np.where(bs<4,3-bs,4)
    valid=(bs<4).all(1)
    return bs,valid

def typed_end(c,cut,rev,mask):
    pos0=cut-3 if rev else cut-5
    eligible=(pos0>=0)&(pos0+8<=lens[c])&mask.contains(pos0,pos0+8)
    ii=np.flatnonzero(eligible); pos=pos0[ii]
    bs,valid=seqcode(c,pos,rev)
    ii=ii[valid];bs=bs[valid].astype(np.int32); pos=pos[valid]
    bg=np.ones(len(ii),dtype=bool)
    for step in (-20,-10,10,20):
        x=pos-step if rev else pos+step
        k=(x>=0)&(x+8<=lens[c])&mask.contains(x,x+8)
        keep=np.flatnonzero(bg&k); bg.fill(False); bg[keep]=seqcode(c,x[keep],rev)[1]
    has_bg=np.zeros(len(cut),dtype=bool);has_bg[ii]=bg
    motif=np.full(len(cut),-1,dtype=np.int8);motif[ii]=4*bs[:,4]+bs[:,5]
    mgw=np.zeros((len(cut),4),dtype=np.int16)
    for i in range(4):mgw[ii,i]=lut[bs[:,i:i+5]@np.array([256,64,16,4,1],dtype=np.int32)]
    return motif,mgw,has_bg

raw=np.memmap(D/'coords'/sid/'fragments.bin',mode='r',dtype='<u4').reshape(-1,2)
code=raw[:,1]>>8
edges=np.r_[0,np.flatnonzero(code[1:]!=code[:-1])+1,len(raw)]
H=215
hist=np.zeros((2,2,121,256,H),dtype=np.uint32)
hist_endpoint=np.zeros_like(hist)
boundary=np.zeros(2,dtype=np.int64)
rng=np.random.default_rng(38423+int(sid[1:]))
for ai,bi in zip(edges[:-1],edges[1:]):
    c=int(code[ai]);ln=lens[c];f=raw[ai:bi];a=f[:,0].astype(np.int64);length=(f[:,1]&255).astype(np.int64); b=a+length
    targets=union(bait[c]);blocked=union(gaps[c]+filters[c]); expanded=union((max(0,x-150),min(ln,y+150)) for x,y in targets)
    ok=~Mask(blocked).overlap(a,b);assert np.all((length>=100)&(length<=220))
    region_masks=[(ok&Mask(targets).overlap(a,b),Mask(subtract(targets,blocked))),
                  (ok&~Mask(expanded).overlap(a,b),Mask(subtract([(0,ln)],union(blocked+expanded))))]
    for j,(keep,accessible) in enumerate(region_masks):
        boundary[j]+=np.count_nonzero(keep&(length==150))
        sel=np.flatnonzero(keep)
        for lo in range(0,len(sel),200000):
            subset=sel[lo:lo+200000];ll,lshape,lbg=typed_end(c,a[subset],False,accessible);rr,rshape,rbg=typed_end(c,b[subset],True,accessible)
            both=(ll>=0)&(rr>=0); n=int(both.sum())
            if not n:continue
            diff=lshape[both].astype(np.int32)-rshape[both]; squared=(diff*diff).sum(1)
            rms=np.floor(np.sqrt(squared)*0.32).astype(np.int64); assert np.all(rms<H)
            lr=ll[both].astype(np.int64)*16+rr[both]
            half=rng.integers(0,2,size=n,dtype=np.int64)
            cell=(((half*121+length[subset][both]-100)*256+lr)*H+rms)
            key,nk=np.unique(cell,return_counts=True)
            hist_endpoint[j].reshape(-1)[key]+=nk.astype(np.uint32)
            col=(lbg&rbg)[both]
            key,nk=np.unique(cell[col],return_counts=True)
            hist[j].reshape(-1)[key]+=nk.astype(np.uint32)
with (D/'paired'/f'both_{sid}.npz.part').open('wb') as f:np.savez_compressed(f,hist=hist,hist_endpoint=hist_endpoint,boundary=boundary)
(D/'paired'/f'both_{sid}.npz.part').rename(D/'paired'/f'both_{sid}.npz')
print(sid,hist.sum(axis=(1,2,3,4)).tolist(),boundary.tolist(),flush=True)
