import os
from fractions import Fraction as F
from pathlib import Path
import numpy as np,sys,math,json
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
def small6(k,u):
    r=u[gs[k]];i=np.flatnonzero(np.any(r,axis=0));a=r[:,i].astype('i8');m0=a.T@a;enc=np.zeros(1024,'i4');enc[i]=np.arange(1,len(i)+1);return k,enc,i,m0

def vals6(fs,e):
    k,en,i,m=e;mask=fs>>20==k;a=en[(fs>>10)&1023];b=en[fs&1023];dm=np.pad(m,((1,0),(1,0)));return (dm[a,b]*mask).sum(1)

def verify(out):
    d=json.loads((out/'proof.json').read_text());r4=[];r6=[];s4=np.zeros(4342,'i8');s6=np.zeros(16*1024**2,'i8');den=2**55;absolute=[0,0];cnt=g8['count'].astype('i8');nb=np.rint(cards*28).astype('i8');cap=F(d['cap']);
    def add(acc,index,mat,q):
        a=(q.numerator*den)//q.denominator;mag=max(abs(int(mat.min())),abs(int(mat.max())));b=0 if len(acc)==4342 else 1;absolute[b]+=(a+1)*mag;assert absolute[b]<2**62 and a>=0;acc[index]+=a*mat+np.maximum(mat,0)
    def dense(r,n):
        u=np.zeros(n,'i8');u[list(map(int,r['u']))]=list(r['u'].values());return u
    for row in d['four']:
        k=row['root'];w=F(row['coeff']);assert w>=0 and row.get('kind') is None and k in (0,1);ac,l,r=maps[k]
        u=dense(row,288);m=(u[ac[:,l]]*u[ac[:,r]]).sum(0)
        j=2241*k;v=np.zeros(4342,'i8');v[j:j+len(m)]=m;r4.append((v,w));add(s4,slice(j,j+len(m)),m,w/5040)
    for row in d['six']:
        k=row['root'];assert 0<=k<16 and row.get('kind') is None;u=dense(row,1024);w=F(row['coeff']);assert w>=0;rec=small6(k,u);i,m=rec[2:];j=((k%16)<<20)+(i[:,None]<<10)+i[None,:];r6.append((k,u,w));add(s6,j,m,w/28)
    z=F(d.get('zero','0'));assert z>=0;R2=[(d2.atom(np.array(a['u'],'i8')),F(a['coeff'])) for a in d.get('two',[])];assert all(v>=0 and len(r)==24 for r,v in R2);sc2=np.zeros(24,'i8');
    for i in range(24):sc2[i]=math.ceil(den*sum(F(int(r[i]))*w/560 for r,w in R2))
    ZUP={int(v):math.ceil(den*z*int(v)/35) for v in np.unique(ZRAW)};zu=np.array([ZUP[int(j)] for j in ZRAW],dtype='i8');assert int(abs(sc2).max())*280+int(abs(zu).max())<2**60
    m4=s4;m6=s6;assert 210*int(np.max(np.abs(m4)))+28*int(np.max(np.abs(m6)))<2**61
    bound=np.empty(len(ec),'i8');
    for t in range(0,len(ec),4096):
        p=pairs[t:t+4096];f=flags[t:t+4096];bound[t:t+len(p)]=m4[p].sum(1)+m6[f].sum(1)+d2.A[t:t+len(p)]@sc2+zu[t:t+len(p)]
    threshold=np.array([[math.floor((F(int(e),70)-F(5,16)+cap)*den) for b in range(29)] for e in range(71)],dtype='i8');ix=np.flatnonzero(bound>=threshold[cnt,nb]);print('coarse',len(ix),flush=True);allm=[v[pairs[ix]].sum(1) for v,w in r4]+[vals6(flags[ix],small6(k,u)) for k,u,w in r6]+[d2.A[ix]@v for v,w in R2]+[ZRAW[ix]];ws=[w/5040 for v,w in r4]+[w/28 for k,u,w in r6]+[w/560 for r,w in R2]+[z/35];dd=math.lcm(*(a.denominator for a in ws),1120,28*cap.denominator);nums=np.array([int(a*dd) for a in ws],dtype=object);cost=nums@np.array(allm,dtype=object);tq=np.array([int((F(int(e),70)-F(5,16)+cap)*dd) for e,b in zip(cnt[ix],nb[ix])],dtype=object);assert min(tq-cost)>=0,min(tq-cost);tight=ix[tq==cost];rec=dict(status='PASS_UNIFORM_DEFECT_ALL_EIGHT_HOSTS',hosts=len(ec),cap=d['cap'],cap_decimal=float(cap),four=len(r4),six=len(r6),two=len(R2),zero=int(z!=0),critical_rows=len(ix),tight=len(tight),tight_bookfree=int(np.sum(nb[tight]==0)),tight_ids=tight.tolist());rec['coefficient_lower']=str(F(5,16)-cap);rec['coefficient_floor18']=math.floor((F(5,16)-cap)*10**18)
    assert rec==json.loads((out/'receipt.json').read_text());print('PASS',float(cap),len(tight),flush=True)
