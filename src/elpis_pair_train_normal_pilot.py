import csv, json, sys, statistics
from pathlib import Path
from collections import defaultdict
import numpy as np
D=Path(sys.argv[1]); run=D/'paired'
with (D/'pilot.tsv').open() as f: roster=list(csv.DictReader(f,delimiter='\t'))
assert len(roster)==7 and {r['PilotID'] for r in roster}=={f'Q{i:02d}' for i in range(1,8)}
for r in roster:
    assert (D/'results'/r['PilotID']/'intermediates.ok').is_file()
keys=('hist','hist_endpoint');BANDS=((100,149),(150,220));regions=('panel','offtarget')
channels=np.empty((8,8),dtype=int); labels=[]
for i in range(8):
    for j in range(i,8): channels[i,j]=channels[j,i]=len(labels); labels.append((i,j))
q=np.arange(256); l=q//16; r=q%16
mapping=channels[((l//4)%2)*4+l%4,((r//4)%2)*4+r%4]
cache={}
reference_dir=D/'train_normal_pilot'
with (reference_dir/'pilot.tsv').open() as f:
    ref_roster=list(csv.DictReader(f,delimiter='\t'))
assert len(ref_roster)==6 and all(r['Split']=='建模' and r['Cohort']=='健康人' for r in ref_roster)
assert not ({r['SampleID'] for r in ref_roster}&{r['SampleID'] for r in roster})
for row in ref_roster:
    i=row['PilotID']
    with np.load(reference_dir/'paired'/f'both_{i}.npz',allow_pickle=False) as a:
        assert all(a[k].shape==(2,2,121,256,215) for k in keys)
        cache[i]={k:a[k].sum(1,dtype=np.uint64) for k in keys}
summ=[]; details=[]
for row in roster:
    i=row['PilotID']; controls=[r['PilotID'] for r in ref_roster if r['Cohort']=='健康人' and r['Split']=='建模' and r['Panel']==row['Panel'] and r['Tech']==row['Tech'] and r['PilotID']!=i]
    with np.load(run/f'both_{i}.npz') as data:
      strict=data['hist']; ep=data['hist_endpoint']; assert np.all(strict.sum(axis=(1,4))<=ep.sum(axis=(1,4)))
      for kind,V in zip(keys,(strict,ep)):
        ref=None
        if controls:
            ref=cache[controls[0]][kind].copy()
            for k in controls[1:]:ref+=cache[k][kind]
        for regidx,reg in enumerate(regions):
          for lower,upper in BANDS:
            sel=slice(lower-100,upper-99); hh=V[regidx,:,sel,:,:]; N=upper-lower+1
            counts=hh.sum(-1,dtype=np.int64); flat=counts.sum(0)
            n_len_channel=np.array([flat[:,mapping==k].sum(1) for k in range(36)])
            enough=(n_len_channel>=100).sum(1)>=int(np.ceil(N*.9)); scores=np.full(36,np.nan)
            lens=np.arange(lower,upper+1); k0=lens-lens.mean(); w=2*np.pi*lens/10.4
            X=np.stack((np.ones(N),k0,k0*k0,np.sin(w),np.cos(w)),axis=1)
            for k in np.flatnonzero(enough):
                n=n_len_channel[k]; valid=n>=100; y=np.log((n+.5)/(n+.5).sum()); co=np.linalg.lstsq(X[valid],y[valid],rcond=None)[0];scores[k]=np.hypot(co[-2],co[-1])
            fraction=np.full((2,36),np.nan); p90=np.full(36,np.nan); support=0
            if ref is not None:
                refrows=ref[regidx,sel].reshape(N*256,-1); nref=refrows.sum(-1)
                valid=np.flatnonzero(nref>=1000); support=len(valid)
                potential=np.tile(mapping,N); validch=potential[valid]; cal=refrows[valid]
                q90=.9*nref[valid]; cum=cal.cumsum(1); thresholds=(cum>=q90[:,None]).argmax(1); per=np.arange(len(valid)); bin_frac=(cum[per,thresholds]-q90)/cal[per,thresholds]
                h=np.arange(hh.shape[-1])[None,:]; weights=(h>thresholds[:,None])+(h==thresholds[:,None])*bin_frac[:,None]
                cv=counts.reshape(2,-1); cut=hh.reshape(2,N*256,-1); totals=np.stack([np.bincount(potential,weights=cv[half],minlength=36) for half in range(2)])
                covered=np.stack([np.bincount(validch,weights=cv[half,valid],minlength=36) for half in range(2)])
                excess=np.stack([np.bincount(validch,weights=np.sum(cut[half,valid]*weights,axis=1),minlength=36) for half in range(2)])
                with np.errstate(divide='ignore',invalid='ignore'):
                    fraction=covered/totals; pp=excess/covered
                keep=np.all(fraction>=.9,axis=0);p90[keep]=pp[:,keep].mean(0)
            summary=dict(PilotID=i,Panel=row['Panel'],Tech=row['Tech'],Cohort=row['Cohort'],Region=reg,Length=f'{lower}-{upper}',Mask=kind,Pairs=int(counts.sum()),Observed_channels=int((n_len_channel.sum(1)>0).sum()),Ref_samples=len(controls),Ref_strata_ge1000=support if controls else '',P90_channels=int(np.isfinite(p90).sum()) if controls else '',Harmonic_channels=int(enough.sum()),Length150_fragments=int(data['boundary'][regidx]))
            summ.append(summary)
            for ch,(a,b) in enumerate(labels):
                details.append({**summary,'Channel':f'{a}:{b}','Channel_pairs':int(n_len_channel[ch].sum()),'Half1_P90_coverage':fraction[0,ch],'Half2_P90_coverage':fraction[1,ch],'P90':p90[ch],'Amplitude_10.4bp':scores[ch]})
for name,rows in [('paired_four_cells_train_normal.tsv',summ),('paired_channel_values_train_normal.tsv',details)]:
    with (run/(name+'.part')).open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
    (run/(name+'.part')).rename(run/name)
assert len(summ)==56 and len(details)==2016
for kind in keys:
    print(kind)
    for z in regions:
        for lo,hi in BANDS:
            f=[r for r in summ if r['Mask']==kind and r['Region']==z and r['Length']==f'{lo}-{hi}'];assert len(f)==len(roster)
            vals=[r['P90_channels'] for r in f if r['P90_channels']!='']; harmonic=[r['Harmonic_channels'] for r in f]
            print(z,f'{lo}-{hi}',f"pairs={statistics.median(r['Pairs'] for r in f):g}", 'P90',f'{statistics.median(vals):g}[{min(vals)}-{max(vals)}]({len(vals)})', 'H',f'{statistics.median(harmonic):g}[{min(harmonic)}-{max(harmonic)}]', 'nonzero',sum(x>0 for x in vals),sum(x>0 for x in harmonic))
for z in regions:
    f=[r['Length150_fragments'] for r in summ if r['Mask']=='hist' and r['Region']==z and r['Length']=='150-220']
    print('L150',z,len(f),sum(f),statistics.median(f))
print('VALID 56 cells and 2016 channel rows')
