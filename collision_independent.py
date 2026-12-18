"""Independent enumeration of the seven-point correction in the balanced model."""
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
from struct import unpack

sys.set_int_max_str_digits(100000)
N = tuple(range(7))
QUADS = tuple(combinations(N,4))
SIX = tuple(range(6))
SIXQUADS = tuple(combinations(SIX,4))

def canonical_roots():
    reps = []
    seen = set()
    for w in range(1024):
        if w in seen:
            continue
        reps.append(w)
        bits = {}
        for i,q in enumerate(SIXQUADS):
            if q[0]==0:
                bits[q] = (w>>i)&1
            else:
                bits[q] = sum(bits[(0,)+t] for t in combinations(q,3)) % 2
        for p in permutations(SIX):
            seen.add(sum(bits[tuple(sorted(p[j] for j in q))]<<i
                         for i,q in enumerate(SIXQUADS[:10])))
    assert len(reps)==16 and len(seen)==1024
    return {w:i for i,w in enumerate(reps)}

def seven_samples():
    for split in range(128):
        a = [v for v in N if (split>>v)&1]
        b = [v for v in N if not (split>>v)&1]
        entries = [(i,j) for i in a[1:] for j in b[1:]]
        for mask in range(1<<len(entries)):
            cross = set(e for i,e in enumerate(entries) if (mask>>i)&1)
            qbits = {}
            for q in QUADS:
                aa = [v for v in q if v in a]
                bb = [v for v in q if v in b]
                qbits[q] = (len(aa) in (1,3) or (len(aa)==2 and
                           sum((i,j) in cross for i in aa for j in bb)%2))
            # The common denominator over all splits and reduced cross matrices is 2^13.
            yield qbits, 1<<(6-len(entries))

def flag4(bits, root, x, y):
    vertices = tuple(root)+(x,y)
    return sum(int(bits[(vertices[0],)+q])<<i
               for i,q in enumerate(combinations(vertices[1:],3)))

def coefficient(base):
    d = json.loads((base/'certificate/proof.json').read_text())
    lookup = unpack('<1024H',(base/'certificate/lookup.u16').read_bytes())
    root6 = canonical_roots()
    two_index = {s:i for i,s in enumerate(
        (a,b,c) for a in range(2) for b in range(2) for c in range(4)
        if (a+b+c)%2==0)}
    h0=0; h2=Counter(); h4=Counter(); h6=Counter(); total=0
    for bits,mass in seven_samples():
        total += mass
        h0 += mass*(11-16*bits[(0,1,2,3)])*(11-16*bits[(0,4,5,6)])
        indices=[]
        for s in [(0,1,2,3,4),(0,1,2,5,6)]:
            flags=[int(bits[s[:i]+s[i+1:]]) for i in range(5)]
            indices.append(two_index[(flags[0],flags[1],sum(flags[2:]))])
        h2[tuple(indices)] += mass
        l = flag4(bits,(0,1,2,3),4,5); r = flag4(bits,(0,1,2,3),4,6)
        h4[(l&1,lookup[l],lookup[r])] += mass
        key=sum(int(bits[q])<<i for i,q in enumerate(SIXQUADS[:10]))
        if key in root6:
            flag=sum(int(bits[(0,i,j,6)])<<s for s,(i,j) in enumerate(combinations(range(1,6),2)))
            h6[root6[key],flag] += mass
    assert total==8192 and sum(h2.values())==sum(h4.values())==8192
    sectors=[16*Fraction(d['zero'])*h0,0,0,0]
    for row in d['two']:
        u=row['u']
        sectors[1] += 9*Fraction(row['coeff'])*sum(w*u[i]*u[j] for (i,j),w in h2.items())
    for r in [4,6]:
        for row in d[{4:'four',6:'six'}[r]]:
            u={int(k):int(v) for k,v in row['u'].items()}; k=row['root']
            assert not row.get('kind')
            def val(i,j):return u.get(i,0)*u.get(j,0)
            if r==4:
                val_sum=sum(w*val(i,j) for (k0,i,j),w in h4.items() if k==k0)
                sectors[2] += 4*Fraction(row['coeff'])*val_sum
            else:
                val_sum=sum(w*val(i,i) for (k0,i),w in h6.items() if k0==k)
                sectors[3] += 720*Fraction(row['coeff'])*val_sum
    return [v/total for v in sectors]

if __name__=='__main__':
    vals=coefficient(Path(sys.argv[1]))
    total=sum(vals)
    print([float(v) for v in vals],float(total),-(-total.numerator*10**6//total.denominator))
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps([str(v) for v in vals]))
