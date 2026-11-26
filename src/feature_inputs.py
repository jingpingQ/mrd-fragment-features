import sys,os,csv,json
from pathlib import Path
root,run=map(Path,sys.argv[1:3]); sid,panel=sys.argv[3:5]
from collections import defaultdict
from functools import partial
import numpy as np
from geometry import Mask, read_bed, subtract, union
from reference_io import Reference

reference = Reference(Path(os.environ["MRD_FASTA"]))
fai, lens, seq, nt = reference.index, reference.lengths, reference.sequence, reference.nucleotides
read_bed = partial(read_bed, lengths=lens)
files=root/'references'; label={'v2':'v2.1.0','v3':'v3.0.0'}[panel]
bait=read_bed(files/f'MRDULTRA_{label}.panel.raw.bed');gaps=read_bed(files/'gaps.hg19.bed');filters=read_bed(files/'filters.hg19.bed')
a=np.memmap(run/'coords'/sid/'fragments.bin',mode='r',dtype='<u4').reshape(-1,2)
rawmates=np.memmap(run/'coords'/sid/'mates.bin',mode='r',dtype='u1').reshape(-1,4)
assert len(a)==len(rawmates)
codes=a[:,1]>>8; edges=np.r_[0,np.flatnonzero(codes[1:]!=codes[:-1])+1,len(a)]
parts={int(codes[x]):slice(x,y) for x,y in zip(edges[:-1],edges[1:]) if x<y};assert len(a)==sum(s.stop-s.start for s in parts.values())
summary=np.zeros((2,2,3),dtype=np.int64); excluded=np.zeros(2,dtype=np.int64)
inputs=[];cnv=[]; R=('panel','offtarget'); domains=('MRD','DELFI_2019')
for c, ln in sorted(lens.items()):
    here=parts.get(c,slice(0,0)); start=a[here,0].astype(np.int64); ll=(a[here,1]&255).astype(np.int64); end=start+ll
    mates=rawmates[here,:2].astype(np.int64)+start[:,None]
    assert np.all((ll>=100)&(ll<=220)&(end<=ln))
    targets=union(bait[c]);blocked=union(filters[c]+gaps[c]); pad=union((max(0,x-150),min(ln,y+150)) for x,y in targets)
    qc=~Mask(blocked).overlap(start,end); on=Mask(targets).overlap(start,end); off=~Mask(pad).overlap(start,end)
    excluded+=np.array([np.sum(~qc),np.sum(qc&~on&~off)],dtype=np.int64)
    stable_order=np.argsort(start,kind='stable'); start=start[stable_order];end=end[stable_order];ll=ll[stable_order];mates=mates[stable_order];qc=qc[stable_order];on=on[stable_order];off=off[stable_order]
    for r,(selected,accessible) in enumerate([(qc&on,Mask(subtract(targets,blocked))),(qc&off,Mask(subtract([(0,ln)],union(blocked+pad))))]):
        coords=start[selected]; stops=end[selected]; lens0=ll[selected]; m=mates[selected]; n100=(ln+99999)//100000; n1=(ln+999999)//1000000
        W=np.zeros((2,2,n100,3),dtype=np.float64); C=np.zeros((2,n1),dtype=np.int64)
        for k,criterion in enumerate((lens0<150,lens0>=150)):
            rstart=m[criterion].reshape(-1)
            rstart=rstart[accessible.contains(rstart,rstart+1)]
            C[k]=np.bincount(rstart//1000000,minlength=n1)
            summary[r,k,0]+=int(criterion.sum());summary[r,k,1]+=len(rstart)
        for origin in range(0,ln,4_000_000):
            ix=np.searchsorted(coords,[origin,origin+4_000_000]); s=coords[ix[0]:ix[1]]; e=stops[ix[0]:ix[1]]; l=lens0[ix[0]:ix[1]]
            if not len(s):continue
            chunkend=min(ln,origin+4000220); L,ac,width,bytes_per=fai[c]
            seq_start=ac+(origin//width)*bytes_per+origin%width; seq_end=ac+((chunkend-1)//width)*bytes_per+(chunkend-1)%width+1
            chunk=seq[seq_start:seq_end].tobytes().replace(b'\r',b'').replace(b'\n',b''); assert len(chunk)==chunkend-origin
            nucleotides=nt[np.frombuffer(chunk,dtype=np.uint8)]; gp=np.r_[0,np.cumsum((nucleotides==1)|(nucleotides==2),dtype=np.int32)]; nprefix=np.r_[0,np.cumsum(nucleotides==4,dtype=np.int32)]
            clean=(nprefix[e-origin]-nprefix[s-origin])==0
            summary[r,0,2]+=np.sum(clean&(l<150));summary[r,1,2]+=np.sum(clean&(l>=150));s,e,l=s[clean],e[clean],l[clean]
            gs=(gp[e-origin]-gp[s-origin])/l
            a0=s//100000; b0=(e-1)//100000
            # Each overlapping bin receives the fragment once, as in DELFI's original overlap count.
            for x,bins in enumerate((a0,b0)):
                take=(a0!=b0) if x else np.ones(len(l),dtype=bool)
                blo=bins*100000;bhi=np.minimum(blo+100000,ln)
                use=take & (accessible.coverage(np.maximum(s,blo),np.minimum(e,bhi))>0)
                for j,cut in enumerate((150,151)):
                    for h,ok in enumerate((l<cut,l>=cut)):
                        be=use&ok; iii=bins[be]; W[j,h,:,0]+=np.bincount(iii,minlength=n100);W[j,h,:,1]+=np.bincount(iii,gs[be],minlength=n100)
                for j in range(2):
                    k=use; W[j,0,:,2]+=np.bincount(bins[k],minlength=n100);W[j,1,:,2]+=np.bincount(bins[k],gs[k],minlength=n100)
        for n in range(n100):
            l1=n*100000;r1=min(ln,l1+100000); call=int(accessible.coverage(l1,r1))
            for j,method in enumerate(domains):
                small,long=W[j,:,n,0]; gs=W[j,1,n,2]; den=int(W[j,0,n,2]);assert den==small+long
                inputs.append((R[r],method,c,l1,r1,call,int(small),int(long),gs/den if den else ''))
        for n in range(n1):
            l1=n*1000000;r1=min(ln,l1+1000000); cb=int(accessible.coverage(l1,r1)); cnv.append((R[r],c,l1,r1,cb,*[int(z) for z in C[:,n]]))
assert int(summary[:,:,0].sum()+excluded.sum())==len(a)
for n,field,rows in [('delfi_inputs.tsv',['region','boundaries','chrom','start0','end0','callable_bases','short','long','mean_fragment_gc'],inputs),('cnv_readstart_1mb.tsv',['region','chrom','start0','end0','callable_bases','readstarts_100_149','readstarts_150_220'],cnv)]:
    with (run/'results'/sid/n).open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(field);w.writerows(rows)
(run/'results'/sid/'counts.json').write_text(json.dumps({'paired_fragments':len(a),'region_length_fragment_readstart_gc_counts':summary.tolist(),'excluded':excluded.tolist()})+'\n')
