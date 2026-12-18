"""Identify all indicated equality host words by independently building actual triple colours."""
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import combinations
from fractions import Fraction as F
import json,math,subprocess
import numpy as np

def audit(src):
    Q=list(combinations(range(8),4));T=list(combinations(range(8),3));tr={s:i for i,s in enumerate(T)};sub=[[tr[t] for t in combinations(q,3)] for q in Q]
    flips={t:sum(1<<i for i,q in enumerate(Q) if set(t)<=set(q)) for t in T}
    w0=set();w1=set();mass=0;density=0
    for a in range(9):
        b=8-a;dim=max(0,a-1)*max(0,b-1);unit=F(math.comb(8,a),256*2**dim)
        for z in range(2**dim):
            def cross(x,y):return (z>>((x-1)*(b-1)+y-a-1))&1 if x>0 and y>a else 0
            def colour(t):
                aa=[i for i in t if i<a];bb=[i for i in t if i>=a]
                if len(aa)==2:return 1^cross(aa[0],bb[0])^cross(aa[1],bb[0])
                return int(len(aa)==1)
            bits=[colour(t) for t in T];word=sum((sum(bits[j] for j in s)%2)<<i for i,s in enumerate(sub));w0.add(word)
            mass+=unit;density+=unit*F(70-word.bit_count(),70)
            for t in T:
                if all(i<a for i in t) or all(i>=a for i in t):w1.add(word^flips[t])
    assert mass==1 and density==F(5,16)
    face=json.loads((src/'faces.json').read_text());both=face['construction']+face['one_flip']
    native=np.fromfile(src/'hosts.u64','<u8').reshape(-1,2)[both]
    vals=list(w0)+list(w1);packed=np.asarray([(w%(1<<64),w>>64) for w in vals],dtype='<u8')
    with TemporaryDirectory() as tmp:
        p=Path(tmp);np.concatenate([native,packed]).tofile(p/'in');subprocess.run(['c++','-O3','-std=c++17',str(src/'canonical.cpp'),'-o',p/'canonical'],check=True);subprocess.run([p/'canonical',p/'in',p/'out'],check=True)
        keys=np.fromfile(p/'out','<u8')%(1<<35)
    a=len(face['construction']);n=len(both);s=n+len(w0);assert set(keys[:a])==set(keys[n:s]);assert set(keys[a:n])==set(keys[s:]);assert len(set(keys[:n]))==72
    print('PASS 22 balanced-construction types, 50 single-pure-triple-flip types; exact density',density,flush=True)
if __name__=='__main__':audit(Path(__file__).resolve().parent)
