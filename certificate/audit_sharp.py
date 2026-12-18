"""Independent directed audit of the sharp inequality and of the uniform gap off the contact set."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from sys import set_int_max_str_digits
import hashlib,json,math,os,sys
import numpy as np
set_int_max_str_digits(100000)
D=2**49
N=893924

def vector(row,size):
    v=np.zeros(size,dtype='<i8')
    for i,a in row['u'].items():
        j=int(i);assert str(j)==i and 0<=j<size
        v[j]=int(a)
    return v

def atom(row,size,group,kind):
    # Embed one vector on the active orbit, apply every root order explicitly.
    assert kind is None and group.ndim==2 and group.shape[1]==size and group.shape[0]<=720
    vec=vector(row,size);assert int(max(abs(vec)))**2 < 2**62//len(group)
    ids=np.flatnonzero(np.any(vec[group]!=0,axis=0));g=vec[group[:,ids]]
    return ids,g.T@g

def rows(d,g):
    for row in d['four']:
        k=row['root'];assert k in (0,1);per,l,r=g.maps[k]
        ids,K=atom(row,288,per,row.get('kind'));mp=np.zeros(288,'i8');mp[ids]=1+np.arange(len(ids))
        value=np.pad(K,((1,0),(1,0)))[mp[l],mp[r]]
        yield 'four',np.arange(len(l))+k*2241,value,F(row['coeff'])/5040
    for row in d['six']:
        k=row['root'];assert 0<=k<16
        ids,K=atom(row,1024,g.gs[k],row.get('kind'));keys=((k<<20)+(ids[:,None]<<10)+ids[None,:]).ravel()
        yield 'six',keys,K.ravel(),F(row['coeff'])/28
    sig=[(a,b,t) for a in range(2) for b in range(2) for t in range(4) if (a+b+t)%2==0]
    sw=[sig.index((b,a,t)) for a,b,t in sig];pairs=[]
    for i in range(8):
        for j in range(8):
            key=min((i,j),(j,i),(sw[i],sw[j]),(sw[j],sw[i]))
            if key not in pairs:pairs.append(key)
    assert len(pairs)==24
    for row in d['two']:
        u=list(map(int,row['u']));assert len(u)==8
        yield 'two',np.arange(24),np.array([u[i]*u[j]+u[sw[i]]*u[sw[j]] for i,j in pairs],dtype='i8'),F(row['coeff'])/560
    yield 'zero',np.arange(1),np.ones(1,'i8'),F(d['zero'])/35

def run(directory,g):
    d=json.loads((directory/'proof.json').read_text());face=json.loads((directory/'faces.json').read_text());expected=sorted(set(face['construction'])|set(face['one_flip']))
    assert len(face['construction'])==22 and len(face['one_flip'])==50 and len(expected)==72
    assert F(d['cap'])==0;gap=F(d['noncontact_gap']);assert gap>=F(1,100000)
    cnt=np.asarray(g.g8['count'],dtype='i8')
    assert len(cnt)==N and max(cnt)<=70 and min(cnt)>=0
    face_mask=np.zeros(N,dtype=bool);face_mask[expected]=True
    A={'four':np.zeros(4342,'i8'),'six':np.zeros(16<<20,'i8'),'two':np.zeros(24,'i8')}
    records=[];maxima=dict.fromkeys(A,0);big=0;sgn=0
    for label,key,value,w in rows(d,g):
        assert w>=0
        records.append(w)
        if label=='zero': zw=w;continue
        qw=math.floor(w*D);ar=np.abs(value);mx=int(max(ar,default=0));maxima[label]+=(qw+1)*mx;assert maxima[label]<2**61
        # The unknown coefficient remainder is in [0,1). Pick an upper endpoint on both signs.
        A[label][key]+=qw*value+np.maximum(0,value)
    Z={int(v):math.ceil(zw*D*int(v)) for v in np.unique(g.ZRAW)}
    assert 210*maxima['four']+28*maxima['six']+280*maxima['two']+max(map(abs,Z.values()))<2**63
    upper=np.empty(N,'i8')
    for start in range(0,N,4096):
        sl=slice(start,min(start+4096,N));upper[sl]=A['four'][g.pairs[sl]].sum(1)+A['six'][g.flags[sl]].sum(1)+g.d2.A[sl]@A['two']+np.array([Z[int(i)] for i in g.ZRAW[sl]],dtype='i8')
    del A
    def target(e,out):return F(int(e),70)-F(5,16)-(gap if out else 0)
    grid=np.asarray([[math.floor(D*target(e,out)) for e in range(71)] for out in [False,True]],dtype='i8')
    base=grid[0,cnt]; strict=grid[(~face_mask).astype('i8'),cnt]
    ix=np.flatnonzero(upper>=strict);print('Independent coarse screen',len(ix),'unrestricted',(upper>=base).sum(),flush=True)
    den=math.lcm(1120,gap.denominator,*[w.denominator for w in records]);exact=np.zeros(len(ix),dtype=object)
    obs=np.asarray(g.flags[ix]);p=np.asarray(g.pairs[ix])
    for (label,keys,value,w) in rows(d,g):
        factor=int(w*den);assert w*den==factor
        if label=='four':
            a=np.zeros(4342,'i8');a[keys]=value;raw=a[p].sum(1)
        elif label=='six':
            hit=np.searchsorted(keys,obs);j=np.minimum(hit,len(keys)-1)
            raw=np.where(keys[j]==obs,value[j],0).sum(1) if len(keys) else np.zeros(len(ix),'i8')
        elif label=='two':raw=g.d2.A[ix]@value
        else:raw=g.ZRAW[ix]
        exact+=raw.astype(object)*factor
    def limit(e,ext):
        f=target(e,ext)*den;assert f.denominator==1;return int(f)
    plain=np.array([limit(cnt[t],False) for t in ix],dtype=object)-exact
    refined=np.array([limit(cnt[t],not face_mask[t]) for t in ix],dtype=object)-exact
    assert min(plain)==0 and min(refined)>=0 and sorted(ix[plain==0])==expected
    result=dict(status='PASS_INDEPENDENT_ARITHMETIC',hosts=N,scale=D,target='5/16',outside_gap=str(gap),outside_gap_decimal=float(gap),coarse_candidates=len(ix),coarse_unrestricted=int((upper>=base).sum()),tight=expected,gap_tight_outside=int(np.sum((refined==0)&~face_mask[ix])),sharp_face_disjoint=True,proof_sha256=hashlib.sha256((directory/'proof.json').read_bytes()).hexdigest())
    (directory/'audit_receipt.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS INDEPENDENT 5/16',len(expected),'gap outside',float(gap),'exact comparisons',len(ix),flush=True)

if __name__=='__main__':
    src=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    sys.path.insert(0,str(src));import verify,bookprice
    bookprice.verify=lambda directory:run(directory,bookprice)
    verify.run()
