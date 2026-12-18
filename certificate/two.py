from itertools import combinations,permutations
from pathlib import Path
import ctypes,numpy as np,subprocess
P=Path(__file__).resolve().parent;C=P.parent

def tables():
    vertices=range(8);qs=list(combinations(vertices,4));fs=list(combinations(vertices,5));qidx={s:i for i,s in enumerate(qs)};s5={s:i for i,s in enumerate(fs)};mask=[];tab=[]
    sigs=[(a,b,t) for a in (0,1) for b in (0,1) for t in range(4) if (a+b+t)%2==0];maps=np.array([sigs.index((b,a,t)) for a,b,t in sigs],'u1');L=np.zeros((8,8),'u1');orbs={};reps=[]
    for i in range(8):
        for j in range(8):
            kk=min((i,j),(j,i),(int(maps[i]),int(maps[j])),(int(maps[j]),int(maps[i])));
            if kk not in orbs:orbs[kk]=len(orbs);reps.append(kk)
            L[i,j]=orbs[kk]
    for s in fs:
        qq=[qidx[tuple(x for x in s if x!=v)] for v in s];m=sum(1<<v for v in qq);mask.extend([m%(2**64),m>>64]);order=sorted(qq);sub=[]
        for w in range(32):
            bits=[(w>>order.index(i))%2 for i in qq];raw=[]
            for a,b in combinations(range(5),2):
                z=(bits[a],bits[b],sum(v for i,v in enumerate(bits) if i not in (a,b)));raw.append(sigs.index(z) if z in sigs else 255)
            sub.append(raw)
        tab.append(sub)
    ref=[]
    for a,b in combinations(vertices,2):
        rest=[u for u in vertices if u not in (a,b)]
        for tr in combinations(rest,3):
            if rest[0] not in tr:continue
            tt=sorted([u for u in rest if u not in tr]);s0=tuple(sorted((a,b,*tr)));s1=tuple(sorted((a,b,*tt)));z0=list(combinations(s0,2)).index((a,b));z1=list(combinations(s1,2)).index((a,b));ref.append([s5[s0]*10+z0,s5[s1]*10+z1])
    return mask,tab,ref,L,sigs,maps,reps

def gen(hostfile,work):
    m,t,p,orb,sigs,sw,reps=tables();ww=np.fromfile(hostfile,'<u8').reshape(-1,2);so=ctypes.CDLL(str(work/'two.so')).go;so.argtypes=[ctypes.c_int,ctypes.c_int]+[ctypes.c_void_p]*6;n=len(ww);a=np.lib.format.open_memmap(work/'two.npy',shape=(n,len(reps)),mode='w+',dtype='u2');args=[ww,np.array(m,'u8'),np.array(t,'u1'),np.array(p,'u2'),orb,a];so(n,len(reps),*(v.ctypes.data for v in args));assert np.all(a.sum(1)==280);print('records',len(reps),a.shape,flush=True);np.savez(work/'two_info.npz',sigs=sigs,swap=sw,reps=reps,orb=orb)

def zscores(hostfile):
    from itertools import combinations
    ww=np.fromfile(hostfile,'<u8').reshape(-1,2);qs=list(combinations(range(8),4));s=np.zeros(len(ww),'i4')
    for i,q in enumerate(qs):
        if 0 not in q:continue
        j=qs.index(tuple(v for v in range(8) if v not in q));l=((ww[:,i//64]>>(i%64))%2).astype('i4');r=((ww[:,j//64]>>(j%64))%2).astype('i4');s+=(11-16*l)*(11-16*r)
    return s
