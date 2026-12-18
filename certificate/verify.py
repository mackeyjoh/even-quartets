"""Replay the obstruction theorem with Python, NumPy and a C++17 compiler."""
from itertools import combinations,permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,math,json
import numpy as np
import bookprice
from sixgeom import generate
R=Path(__file__).resolve().parent
def geometry(td):
    p=tuple(combinations(range(6),4));basis=tuple(t for t in p if 0 in t)
    words=np.arange(1024);bits=np.array([((words>>basis.index(q))&1) if 0 in q else sum((words>>basis.index((0,)+t))&1 for t in combinations(q,3))%2 for q in p]);assert (bits.sum(1)>=0).all()
    def reorder(s):
        return sum(bits[p.index(tuple(sorted(s[i] for i in q)))]<<j for j,q in enumerate(basis))
    canonical=np.min(np.stack([reorder(s) for s in permutations(range(6))]),axis=0)
    cls=np.zeros(1024,dtype='<u2');desc=json.loads((R/'types.json').read_text())
    reps=[v['word'] for v in desc.values()];assert len(set(canonical))==len(set(canonical[reps]))==16
    for i,v in desc.items():
        w=v['word'];es=[sorted(set(range(6))-set(q)) for j,q in enumerate(p) if bits[j,w]];assert sorted(es)==sorted(v['edges'])
        cls[canonical==canonical[w]]=int(i)
    cls.tofile(td/'class.u16');lookup=np.fromfile(R/'lookup.u16','<u2');sw=reorder([0,1,2,3,5,4])
    assert len(lookup)==1024 and np.array_equal(lookup[sw],lookup)
    orb=[];maps=[];offset=0
    for k in range(2):
        mask=words%2==k;ix=np.unique(lookup[mask],return_index=True)[1];assert len(ix)==288
        reps=words[mask][ix];assert len(set(np.minimum(reps,sw[reps])))==288
        aa=np.array([lookup[reorder([*s,4,5])[reps]] for s in permutations(range(4))],dtype='int32');assert np.array_equal(aa[:,lookup[mask]],np.array([lookup[reorder([*s,4,5])[mask]] for s in permutations(range(4))]))
        keys=np.min([np.minimum(a[:,None]*288+a[None,:],a[:,None]+288*a[None,:]) for a in aa],axis=0)
        us,inv=np.unique(keys,return_inverse=True);maps.append((aa,us//288,us%288));orb.append(inv.ravel()+offset);offset+=len(us)
    assert list(map(lambda m:len(m[1]),maps))==[2241,2101];np.concatenate(orb).astype('<u2').tofile(td/'orb.u16')
    return maps
def run():
    with TemporaryDirectory() as temp:
        td=Path(temp);maps=geometry(td)
        for exe in ['canonical','cards']:
            subprocess.run(['c++','-std=c++17','-O3',str(R/f'{exe}.cpp'),'-o',str(td/exe)],check=True)
        subprocess.run([td/'canonical',R/'hosts.u64',td/'classes.u64'],check=True)
        cp=np.fromfile(td/'classes.u64','<u8');key=cp%2**35;mu=cp>>35
        assert len(set(key))==len(key)==893924 and min(mu)>0 and np.all(40320%mu==0) and int(np.sum(40320//mu))==2**35
        subprocess.run([td/'cards',R/'hosts.u64',R/'lookup.u16',td/'orb.u16',td/'class.u16',td/'pairs.u16',td/'stats.u8'],check=True)
        c=np.fromfile(td/'stats.u8','u1').reshape(-1,17);assert np.all(c[:,:16].sum(1)==28)
        pairs=np.memmap(td/'pairs.u16',mode='r',dtype='<u2',shape=(len(c),210))
        subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared',str(R/'geom.cc'),'-o',str(td/'geom.so')],check=True)
        generate(R,td);flags=np.memmap(td/'flags.u32',mode='r',dtype='<u4',shape=(len(c),28));perms=np.load(td/'perms.npz')
        bookprice.g8={'count':c[:,16].astype(int)};bookprice.cards=c[:,10]/28;bookprice.pairs=pairs;bookprice.flags=flags;bookprice.gs=[perms['g'+str(k)] for k in range(16)];bookprice.ec=bookprice.g8['count']/70;bookprice.maps=maps
        import two
        from types import SimpleNamespace
        subprocess.run(['c++','-O3','-std=c++17','-march=native','-fPIC','-shared',R/'two.cc','-o',td/'two.so'],check=True);two.gen(R/'hosts.u64',td);info=np.load(td/'two_info.npz');i,j=info['reps'].T;swap=info['swap'];bookprice.d2=SimpleNamespace(A=np.load(td/'two.npy',mmap_mode='r'),atom=lambda u:u[i]*u[j]+u[swap[i]]*u[swap[j]]);bookprice.ZRAW=two.zscores(R/'hosts.u64')
        bookprice.verify(R)
        from finite_addendum import finish
        finish(R,td/'perms.npz')
if __name__=='__main__':run()
