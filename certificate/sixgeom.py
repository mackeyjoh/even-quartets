"""Encode every six-root and both single-vertex flags on an eight-host, with labelled root automorphisms."""
from pathlib import Path
from itertools import combinations,permutations
import ctypes,numpy as np
O=Path(__file__).resolve().parent;C=O.parent

def generate(census=None,output=None):
    census=C/'nine_vertex' if census is None else Path(census);output=O if output is None else Path(output)
    split=lambda n:list(combinations(range(n),4));orders=list(permutations(range(6)));qs=split(7);roots=[s for s in split(6) if 0 in s];ex=[(0,a,b,6) for a,b in combinations(range(1,6),2)];basis=roots+ex;words=np.arange(1024);pow2=2**np.arange(10);gs=[];hits={};which=np.full(1024,-1,dtype='i2');canon=np.empty((1024,1024),dtype='u2');sign=np.empty(1024,dtype='u2');m=np.array([[sum(1<<basis.index((0,)+t) for t in combinations(q,3)) if 0 not in q else 1<<basis.index(q) for q in [tuple(sorted(p[i] for i in s)) for s in basis]] for u in orders for p in [u+(6,)]],dtype='i4');par=np.array([k.bit_count()%2 for k in range(1024)]);ix=0
    for sig in range(1024):
        if which[sig]>=0:continue
        mm=m[:,:10];sr=par[(mm&sig)]@pow2;auto=[]
        for p,M in enumerate(m[:,10:]):
            dest=sr[p];bits=par[(M&sig)]^(par[(words[:,None]&(M>>10))]);vf=bits@pow2
            if which[dest]<0:
                which[dest]=ix;canon[dest,vf]=words;sign[dest]=sig
            if dest==sig:auto.append(vf)
        gs.append(np.array(auto,dtype='u2'));hits[ix]=sig;ix+=1
    assert len(hits)==16;assert all(np.all(np.sort(g,axis=1)==words) for g in gs);a0=np.arange(1024);np.savez_compressed(output/'perms.npz',keys=list(hits.values()),root=which,canonical=canon,**{f'g{k}':g for k,g in enumerate(gs)})
    w=np.arange(1024);qd={s:i for i,s in enumerate(combinations(range(8),4))};M=[];sw=[]
    for a,b in combinations(range(8),2):
        r=[i for i in range(8) if i not in [a,b]];ls=[r+( [a]),r+([b])];qp=[[qd[tuple(sorted(r[i] for i in t))] for t in roots]]+[[qd[tuple(sorted(x[i] for i in t))] for t in ex] for x in ls];mm=[];swp=[]
        for q in qp:
            b0=sum(1<<n for n in q);mm.extend([b0%(2**64),b0>>64]);s0=sorted(q);swp.append(sum(((w>>s0.index(t))%2)<<j for j,t in enumerate(q)))
        M.append(mm);sw.append(swp)
    lb=ctypes.CDLL(str(output/'geom.so'));fx=lb.six;fx.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*6;data=np.fromfile(census/'hosts.u64','<u8').reshape(-1,2);z=np.memmap(output/'flags.u32',mode='w+',dtype='u4',shape=(len(data),28));args=[data,np.array(M,'u8'),np.array(sw,'u2'),which,canon,z];fx(len(data),*(a.ctypes.data for a in args));z.flush();print('shapes',len(z),[len(g) for g in gs],flush=True)
if __name__=='__main__':generate()
