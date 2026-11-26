from collections import defaultdict

import numpy as np

def chrom(s):
    s=s.removeprefix('chr')
    return int(s) if s.isdecimal() and 1<=int(s)<=22 else 0

def read_bed(path, lengths):
    out=defaultdict(list)
    with path.open() as f:
        for line in f:
            fields=line.split()
            if len(fields)<3 or fields[0].startswith(('#','track','browser')):continue
            c=chrom(fields[0]); a,b=map(int,fields[1:3])
            if c:
                if not 0<=a<b<=lengths[c]: raise ValueError((path.name,c,a,b))
                out[c].append((a,b))
    return out

def union(intervals):
    out=[]
    for a,b in sorted(intervals):
        if a>=b: continue
        if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:out.append((a,b))
    return out

def subtract(source,excluded):
    j=0; result=[]
    for a,b in source:
        while j<len(excluded) and excluded[j][1]<=a:j+=1
        k=j
        while k<len(excluded) and excluded[k][0]<b:
            s,e=excluded[k]
            if s>a:result.append((a,s))
            a=max(a,e)
            if a>=b:break
            k+=1
        if a<b:result.append((a,b))
    return result

class Mask:
    def __init__(self, intervals):
        self.a,self.b=np.asarray(intervals or [(0,0)],dtype=np.int64).T
        self.sum=np.r_[0,np.cumsum(self.b-self.a)]
    def overlap(self,a,b):
        j=np.searchsorted(self.a,b,side='left')-1
        return (j>=0)&(self.b[np.maximum(j,0)]>a)
    def contains(self,a,b):
        j=np.searchsorted(self.a,a,side='right')-1
        return (j>=0)&(self.b[np.maximum(j,0)]>=b)&(b>a)
    def integral(self,x):
        j=np.searchsorted(self.b,x,side='right')
        k=np.minimum(j,len(self.a)-1)
        return self.sum[j]+np.where(j<len(self.a),np.maximum(0,x-self.a[k]),0)
    def coverage(self,a,b):return self.integral(b)-self.integral(a)
