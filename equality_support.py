"""Check a single rooted flag test that separates all 50 extra equality hosts."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from struct import unpack

V = frozenset(range(8))
Q = {frozenset(q): i for i, q in enumerate(combinations(range(8), 4))}
SIX = [frozenset(s) for s in combinations(range(8), 6)]
ROOTS = list(Q)
RULES = {
    (0, 0, 0, 2, 2, 2): {(0, 0, 2, 2)},
    (0, 2, 2, 2, 4, 4): {(0, 2, 2, 4)},
    (2, 2, 2, 4, 4, 4): {(2, 2, 2, 4), (2, 2, 4, 4)},
}


def admits_two_parts(word):
    """Test the rectangle model from the quartet bits by fixing a row and a column."""
    bits = {q: (word >> i) & 1 for q,i in Q.items()}
    for mask in range(128):  # up to interchanging the two parts
        A = {i for i in V if (mask >> i) & 1}
        B = V - A
        if any(bits[q] != len(q&A) % 2 for q in Q if len(q&A) != 2):
            continue
        if len(A)<2 or len(B)<2:
            return True
        i0, j0 = min(A),min(B)
        z = {(i,j):0 if i==i0 or j==j0 else bits[frozenset((i0,i,j0,j))]
             for i in A for j in B}
        if all(bits[q] == sum(z[i,j] for i in q&A for j in q&B)%2
               for q in Q if len(q&A)==2):
            return True
    return False


def inspect_hosts(certificate):
    tight = json.loads((certificate / "receipt.json").read_text())["tight_ids"]
    assert len(set(tight)) == len(tight) == 72
    supported = set()
    categories = Counter()
    splits_seen = 0
    minimum_witnesses = None
    with (certificate/"hosts.u64").open("rb") as raw:
        for h in tight:
            raw.seek(16*h)
            low,high = unpack("<QQ",raw.read(16)); word=low+(high<<64)
            if admits_two_parts(word):
                supported.add(h)
            kinds = []
            flags = {R:set() for R in ROOTS}
            for S in SIX:
                deg={v:0 for v in S}
                for a,b in combinations(sorted(S),2):
                    if (word>>Q[S-{a,b}])&1:
                        deg[a]+=1;deg[b]+=1
                kind=tuple(sorted(deg.values()))
                if kind not in RULES:continue
                kinds.append(kind)
                for rs in combinations(sorted(S),4):
                    if tuple(sorted(deg[i] for i in rs)) in RULES[kind]:
                        R=frozenset(rs)
                        flags[R].add(S-R)
            categories[tuple(sorted(set(kinds)))]+=1
            witnesses=sum(map(len,flags.values()))
            assert (witnesses==0)==(h in supported)
            if witnesses:
                minimum_witnesses=witnesses if minimum_witnesses is None else min(minimum_witnesses,witnesses)
            for R,words in flags.items():
                a,*others=sorted(V-R)
                for b in others:
                    P=frozenset((a,b))
                    assert not(P in words and (V-R-P) in words)
                    splits_seen+=1
    assert len(supported)==22 and minimum_witnesses==6
    assert splits_seen==72*210
    print(f"{len(supported)} hosts admit no selected flag; 50 admit at least {minimum_witnesses} of 420.")
    print(f"All {splits_seen} root-and-split tests have zero paired score.")
    for key,n in sorted(categories.items()):
        print(" ".join("".join(map(str,k)) for k in key) or "none",n)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("certificate",type=Path)
    a=p.parse_args()
    inspect_hosts(a.certificate)
