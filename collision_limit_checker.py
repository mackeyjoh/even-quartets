"""Price the first finite-population correction in the sharp equality law.

Usage: python collision_limit_checker.py /path/to/extracted/proof-package
"""
import json
import sys
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
import numpy as np

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(100000)

def coefficient(package):
    c = package/'certificate'

    proof = json.loads((c/'proof.json').read_text())
    law = json.loads((package/'equality/law.json').read_text())
    words = np.fromfile(c/'hosts.u64', dtype='<u8').reshape(-1, 2)
    lookup = np.fromfile(c/'lookup.u16', dtype='<u2')
    order = np.asarray(list(permutations(range(8))), dtype='i2')
    quarter_index = np.full(256,-1, dtype='i2')
    quarter = list(combinations(range(8),4))
    for i,q in enumerate(quarter):
        quarter_index[sum(1<<v for v in q)] = i

    def selectors(choices):
        return np.stack([quarter_index[(1<<order[:,q]).sum(axis=1)]
                         for q in choices], axis=1)

    def fourword(v):
        return [(v[0],*t) for t in combinations(v[1:],3)]

    def twoflags(v):
        return [tuple(s for s in v if s!=j) for j in v]
    
    zero = selectors([(0,1,2,3), (0,4,5,6)])
    two = [selectors(twoflags(v)) for v in [(0,1,2,3,4),(0,1,2,5,6)]]
    four = [selectors(fourword(v)) for v in [(0,1,2,3,4,5),(0,1,2,3,4,6)]]
    six = [selectors(fourword(tuple(range(6)))),
           selectors([(0,i,j,6) for i,j in combinations(range(1,6),2)])]
    twotype = np.full((2,2,4),-1, dtype='i2')
    for i,(a,b,h) in enumerate((a,b,h) for a in range(2) for b in range(2) for h in range(4) if not ((a+b+h)%2)):
        twotype[a,b,h] = i
    # One canonical labelled word per unlabelled six-root type. The canonical
    # word is the least of its 6! labellings in the ten anchored quartet bits.
    v = list(combinations(range(6),4))
    bits = {}
    for qi in v:
        if qi[0]==0:bits[qi]=(np.arange(1024)>>v.index(qi))&1
        else:bits[qi]=sum(bits[(0,*t)] for t in combinations(qi,3))%2
    key = np.arange(1024)
    for p in permutations(range(6)):
        new = sum((1<<i)*bits[tuple(sorted(p[j] for j in qi))] for i,qi in enumerate(v[:10]))
        key = np.minimum(key,new)
    reps = np.unique(key)
    assert len(reps)==16
    root = np.full(1024,-1,dtype='i2')
    root[reps] = np.arange(16)
    Z = 0
    T = np.zeros((8,8),dtype='i8')
    F = np.zeros((2,288,288),dtype='i8')
    S = np.zeros((16,1024),dtype='i8')
    ten = 1<<np.arange(10)
    total=law['den']*factorial(8)
    assert sum(law['balanced_masses']) == law['den']
    for h,m in zip(law['indices'],law['balanced_masses']):
        if not m:continue
        a,b = map(int,words[h])
        w=a+(b<<64)
        qb=np.array([(w>>i)&1 for i in range(70)],dtype='i2')
        y=11-16*qb[zero]
        Z+=m*int((y[:,0]*y[:,1]).sum())
        j2=[]
        for sel in two:
            z = qb[sel];j2.append(twotype[z[:,0],z[:,1],z[:,2:].sum(axis=1)])
        assert min(j2[0].min(),j2[1].min())>=0
        T+=m*np.bincount(8*j2[0]+j2[1],minlength=64).reshape(8,8)
        x,y = [qb[sel]@ten for sel in four]
        assert np.array_equal(x&1,y&1)
        tag=(x&1)*288**2+lookup[x].astype('i4')*288+lookup[y]
        F+=m*np.bincount(tag,minlength=2*288**2).reshape(2,288,288)
        rt=root[qb[six[0]]@ten]
        ok=rt>=0
        sig=qb[six[1]]@ten
        S+=m*np.bincount(rt[ok].astype('i4')*1024+sig[ok],minlength=16*1024).reshape(16,1024)
    assert T.sum()==F.sum()==total
    assert (T==T.T).all() and (F==F.transpose(0,2,1)).all()

    def amplitude(r,n):
        a=np.zeros(n,dtype='i8')
        for k,v in r['u'].items():
            a[int(k)]=int(v)
        return a
    def pair_eval(M,A):
        assert int(abs(A).max())*int(M.sum())<2**62
        return int((M*A).sum())
    sector=[16*Q(proof['zero'])*Q(Z,total), Q(0), Q(0),Q(0)]
    for r in proof['two']:
        u=np.array(r['u'],dtype='i8')
        sector[1]+=9*Q(r['coeff'])*Q(pair_eval(T,np.outer(u,u)),total)
    for r in proof['four']:
        assert 'kind' not in r
        u=amplitude(r,288);K=np.outer(u,u)
        sector[2]+=4*Q(r['coeff'])*Q(pair_eval(F[r['root']],K),total)
    for r in proof['six']:
        assert 'kind' not in r
        u=amplitude(r,1024)
        v=u*u
        sector[3]+=720*Q(r['coeff'])*Q(pair_eval(S[r['root']],v),total)
    assert sector[0] == 0
    ceilings = [0, 93899834668, 441501893807, 217024510375]
    for x, upper in zip(sector, ceilings):
        assert upper - 1 < x * 10**12 <= upper
    assert 0 <= sum(sector) <= Q(752427, 10**6)
    return sector
if __name__=='__main__':
    a=coefficient(Path(sys.argv[1]));z=sum(a)
    print('single shared outside vertex, 0/2/4/6-root terms:',[float(s) for s in a])
    print('first correction:',float(z),'millionth ceiling:',-(-z.numerator*10**6//z.denominator))
