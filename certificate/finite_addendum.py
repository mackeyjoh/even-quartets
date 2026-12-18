from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,permutations
import math,json,argparse
import numpy as np

def seven_max(q6,gg):
    # Each seven-word yields seven unlabelled one-vertex flags, one for each vertex singled out.
    ws=np.arange(2**20,dtype='i4');terms=list(combinations(range(7),4));basis=terms[:20];pow2=2**np.arange(10,dtype='i4');rule={q:sum(1<<basis.index((0,)+t) for t in combinations(q,3)) if q[0] else 1<<basis.index(q) for q in terms};rep=np.stack([np.min(gg[f'g{k}'],axis=0) for k in range(16)]);to=gg['canonical'];rt=gg['root'];weights=[];odd=np.array([i.bit_count()%2 for i in range(2**20)],dtype='u1');enc=np.empty((len(ws),7),dtype='i4')
    for v in range(7):
        r=[i for i in range(7) if i!=v];ts=[(r[0],*q) for q in combinations(r[1:],3)];ext=[tuple(sorted((r[0],*q,v))) for q in combinations(r[1:],2)];sg=sum(odd[ws&rule[q]].astype('i4') * power for q,power in zip(ts,pow2));ex=sum(odd[ws&rule[q]].astype('i4')*power for q,power in zip(ext,pow2));rk=rt[sg].astype('i4');enc[:,v]=rk*1024+rep[rk,to[sg,ex]]
    a=np.unique(np.sort(enc,axis=1),axis=0);assert len(a)==423;return max(sum(q6[j//1024][j%1024] for j in row)/7 for row in a)

def check(census,proof,perms):
    src=json.loads((proof/'proof.json').read_text());q4=[[F(0)]*288 for i in range(2)];q6=[];gg=np.load(perms)
    for i,r in enumerate(src['four']):
        a=F(r['coeff']);k=r['root'];assert r.get('kind') is None
        for j,t in r['u'].items():q4[k][int(j)]+=a*t*t
    for k in range(16):
        G=gg[f'g{k}'];rows=[r for r in src['six'] if r['root']==k];weights=[F(r['coeff']) for r in rows];den=math.lcm(*(w.denominator for w in weights));num=np.zeros(1024,dtype=object)
        for r,w in zip(rows,weights):
            assert r.get('kind') is None;v=np.zeros(1024,dtype='i8');v[list(map(int,r['u']))]=list(r['u'].values());h=(v[G]**2).sum(0)
            num+=h.astype(object)*int(w*den)
        q6.append([F(x,den) for x in num])
    lookup=np.fromfile(census/'lookup.u16','<u2');qs=list(combinations(range(6),4));basis=qs[:10];W=np.arange(1024);bits={q:(W>>j)&1 for j,q in enumerate(basis)}
    for q in qs[10:]:bits[q]=sum(bits[(0,)+t] for t in combinations(q,3))%2
    full=np.stack([sum(bits[tuple(sorted(g[i] for i in q))]<<j for j,q in enumerate(basis)) for g in permutations(range(6))]);rep=np.min(full,axis=0);reps=np.unique(rep);m4=np.array(q4,dtype=object)[W%2,lookup];s4=[]
    for j in reps:s4.append(sum(m4[full[:,j]])/720)
    M4=max(s4)
    if 'canonical' in gg:
        M6=seven_max(q6,gg)
    else:M6=max(map(max,q6))
    res=dict(two_M4=str(2*M4),M6=str(M6),two_M4_decimal=float(2*M4),M6_decimal=float(M6),combined=float(2*M4+M6),four_ceil_6=math.ceil(2*M4*10**6)/10**6,six_ceil_6=math.ceil(M6*10**6)/10**6)
    return res

def finish(out,perms):
 finite=check(out,out,perms);cert=json.loads((out/'proof.json').read_text());sigs=[(a,b,t) for a in (0,1) for b in (0,1) for t in range(4) if (a+b+t)%2==0];diag=[F(0)]*8
 for r in cert['two']:
    c=F(r['coeff']);diag=[v+c*t*t for v,t in zip(diag,r['u'])]
 m=F(0)
 for h in [0,2,4]:
    bits=[0]*(5-h)+[1]*h;n=sum(diag[sigs.index((bits[i],bits[j],h-bits[i]-bits[j]))] for i,j in permutations(range(5),2))/20;m=max(m,n)
 z=121*F(cert['zero']);finite.update(three_M2=str(3*m),four_M0=str(4*z),two_root_ceil_6=math.ceil(3*m*10**6)/10**6,zero_root_ceil_6=math.ceil(4*z*10**6)/10**6);
 assert finite==json.loads((out/'finite.json').read_text());print('PASS finite corrections', finite['two_root_ceil_6'], finite['four_ceil_6'],finite['six_ceil_6'],finite['zero_root_ceil_6'])

