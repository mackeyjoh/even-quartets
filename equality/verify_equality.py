from itertools import combinations,permutations
from pathlib import Path
from fractions import Fraction
from math import factorial
import argparse,json,numpy as np
ROOT=Path(__file__).resolve().parent

def rank_mod(mat,prime):
    a=np.array(mat,dtype='i8')%prime;rank=0
    for j in range(a.shape[1]):
        nz=np.flatnonzero(a[rank:,j]);
        if not len(nz):continue
        k=rank+int(nz[0]);a[[rank,k]]=a[[k,rank]];a[rank]=a[rank]*pow(int(a[rank,j]),-1,prime)%prime;a[rank+1:]=(a[rank+1:]-a[rank+1:,j,None]*a[rank])%prime;rank+=1
        if rank==len(a):break
    return rank

def label_maps():
    qs=list(combinations(range(8),4));maskidx=np.zeros(256,dtype='u1')
    for i,t in enumerate(qs):maskidx[sum(1<<v for v in t)]=i
    perms=np.array(list(permutations(range(8))),dtype='u1');single=1<<perms.astype('u2')
    def tab(sets):return maskidx[np.stack([single[:,s].sum(axis=1) for s in sets],axis=1)],2**np.arange(len(sets))
    def six(a,b):return tab([q for q in combinations([0,1,2,3,a,b],4) if 0 in q])
    root=tab([q for q in combinations(range(6),4) if 0 in q]);extend=lambda k:tab([(0,a,b,k) for a,b in combinations(range(1,6),2)])
    return (six(4,5),six(6,7),root,extend(6),extend(7)),tab(qs)[0]

def balanced_probability(bits,orbit):
    qs=list(combinations(range(8),4));d={q:int(b) for q,b in zip(qs,bits)};ans=Fraction()
    for subset in range(256):
        a=[i for i in range(8) if subset>>i&1];b=[i for i in range(8) if i not in a];side=set(a)
        if any(d[q]!=(len(side.intersection(q))%2) for q in qs if len(side.intersection(q))!=2):continue
        def rect(a0,a1,b0,b1):return d[tuple(sorted((a0,a1,b0,b1)))] if a0!=a1 and b0!=b1 else 0
        z={(i,j):rect(a[0],i,b[0],j) for i in a for j in b};bad=False
        for i,j in combinations(a,2):
            for k,l in combinations(b,2):
                if rect(i,j,k,l)!=(z[i,k]^z[j,k]^z[i,l]^z[j,l]):bad=True
        if bad:continue
        free=max(0,len(a)-1)*max(0,len(b)-1);ans+=Fraction(1,256*2**free)
    stabilizer=int(np.all(bits[orbit]==bits,axis=1).sum());assert stabilizer and 40320%stabilizer==0
    return ans*(40320//stabilizer)

def rank_and_det(a,p):
    z=a.copy()%p;d=1
    for c in range(len(z)):
        rows=np.flatnonzero(z[c:,c])
        if not len(rows):return c,0
        pivot=c+int(rows[0])
        if pivot!=c:z[[c,pivot]]=z[[pivot,c]];d=-d
        x=int(z[c,c]);d=(d*x)%p
        z[c]=z[c]*pow(x,-1,p)%p
        z[c+1:]=(z[c+1:]-z[c+1:,c,None]*z[c])%p
    return len(z),d%p

def verify(book,recipe):
    import sys,hashlib
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
    mag=json.loads(recipe.read_text());doc=json.loads((book/'proof.json').read_text());rec=json.loads((book/'receipt.json').read_text())
    assert Fraction(doc['cap'])==0 and rec['hosts']==893924 and mag['indices']==rec['tight_ids']
    ids=rec['tight_ids'];assert len(set(ids))==len(ids)==72
    rows=mag['rows'];assert len(rows)==72 and rows[:2]==['sum','density']
    look=np.fromfile(book/'lookup.u16','<u2');assert look.shape==(1024,) and look.max()==287
    words=np.fromfile(book/'hosts.u64','<u8').reshape(-1,2);assert len(words)==893924
    ordinary=[[r for r in doc['four'] if r['root']==k and not r.get('kind') and Fraction(r['coeff'])>0] for k in (0,1)]
    selected={(k,i) for k,i,j in rows[2:]};assert len(selected)==4
    vec={}
    for k,i in selected:
        d=ordinary[k][i]['u'];u=np.zeros(288,'i8');ix=list(map(int,d));assert len(set(ix))==len(ix) and all(0<=s<288 for s in ix)
        u[ix]=list(d.values());assert int(np.max(np.abs(u)))*40320<2**60;vec[k,i]=u
    mp,orbit=label_maps();X=np.empty((72,72),'i8');law=[]
    for h,label in enumerate(ids):
        w=int(words[label,0])|(int(words[label,1])<<64);bits=np.array([(w>>i)&1 for i in range(70)],'i4')
        left=bits[mp[0][0]]@mp[0][1];right=bits[mp[1][0]]@mp[1][1];assert np.array_equal(left%2,right%2)
        lk=look[left].astype('i4');rk=look[right].astype('i4');X[0,h]=1;X[1,h]=16*(70-w.bit_count())-350
        plus={}
        for k,i in selected:
            ok=(left%2)==k;tot=np.zeros(288,'i8');np.add.at(tot,rk[ok],vec[k,i][lk[ok]]);plus[k,i]=tot
        for j,(k,i,c) in enumerate(rows[2:],2):X[j,h]=plus[k,i][c]
        law.append(balanced_probability(bits,orbit))
    b=np.array([int(x*65536) for x in law],dtype='i8');assert all(Fraction(int(v),65536)==r for v,r in zip(b,law))
    assert list(b)==mag['balanced_masses'] and b.sum()==65536 and np.count_nonzero(b)==22
    assert int(np.max(np.abs(X)))*65536<2**61 and (X@b).tolist()==[65536]+[0]*71
    rank,det=rank_and_det(X,1000003);assert rank==72 and det
    out=dict(status='PASS_SHARP_EQUALITY_UNIQUE_EIGHT_LAW',tight_hosts=72,positive_independent_squares=4,mixed_moments=70,rank=rank,prime=1000003,determinant_mod_prime=det,balanced_support=22,balanced_denominator=65536,proof_sha256=hashlib.sha256((book/'proof.json').read_bytes()).hexdigest())
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('certificate',type=Path);a=ap.parse_args();verify(a.certificate,ROOT/'law.json')
