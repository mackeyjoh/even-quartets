"""Plain sum-of-squares flag bound for the minimum even-quartet density on six and seven vertices.

    python3 sos_small_orders.py [SOLVER]

Floating-point semidefinite programs solved with cvxpy (default solver CLARABEL). This reproduces the two
values quoted for comparison in the introduction of the paper, 0.250000 on six vertices and 0.308401 on seven.
It is not part of the exact verification and verify_all.py does not run it.
"""
import sys, time
from itertools import combinations, permutations
import numpy as np
import cvxpy as cp

def run(m, solver):
    t0 = time.time()
    Q = list(combinations(range(m), 4)); qi = {q: i for i, q in enumerate(Q)}
    base = [q for q in Q if q[0] == 0]; nb = len(base); bi = {q: i for i, q in enumerate(base)}
    # full pattern from the free bits (quartets through vertex 0)
    def full(word):
        b = [0] * len(Q)
        for q, i in qi.items():
            if q[0] == 0: b[i] = (word >> bi[q]) & 1
            else:
                b[i] = sum((word >> bi[(0,) + t]) & 1 for t in combinations(q, 3)) % 2
        return b
    # isomorphism classes by orbit enumeration
    perms = np.array(list(permutations(range(m))), dtype=np.int64)
    maskidx = np.zeros(1 << m, dtype=np.int64)
    for q, i in qi.items(): maskidx[sum(1 << v for v in q)] = i
    P = np.stack([maskidx[(1 << perms[:, list(q)]).sum(axis=1)] for q in base], axis=1)      # |S_m| x nb
    pw = (1 << np.arange(nb, dtype=np.int64))
    seen = np.zeros(1 << nb, dtype=bool); reps = []
    for w in range(1 << nb):
        if seen[w]: continue
        fb = np.array(full(w), dtype=np.int64)
        seen[fb[P] @ pw] = True
        reps.append(fb)
    ntypes = len(reps)
    # blocks: key = (r, labelled root pattern); flags get indices on first sight
    blocks = {}                       # key -> dict flag -> index
    entries = []                      # (type, blockkey, i, j, weight)
    for h, fb in enumerate(reps):
        bit = lambda vs: int(fb[qi[tuple(sorted(vs))]])
        for r in range(m % 2, m - 1, 2):
            k = (m - r) // 2
            if r + k < 4: continue
            roots = list(permutations(range(m), r))
            for root in roots:
                rest = [v for v in range(m) if v not in root]
                rootpat = tuple(bit(c) for c in combinations(root, 4))
                splits = [U for U in combinations(rest, k) if rest[0] in U]
                wgt = 1.0 / (len(roots) * len(splits))
                def flag(U):
                    best = None
                    for order in permutations(U):
                        seq = root + order
                        f = tuple(bit(c) for c in combinations(seq, 4) if any(v in order for v in c))
                        if best is None or f < best: best = f
                    return best
                for U in splits:
                    Wc = tuple(v for v in rest if v not in U)
                    key = (r, rootpat); d = blocks.setdefault(key, {})
                    i = d.setdefault(flag(U), len(d)); j = d.setdefault(flag(Wc), len(d))
                    entries.append((h, key, i, j, wgt))
    sizes = {key: len(d) for key, d in blocks.items()}
    A = {key: np.zeros((ntypes, n * n)) for key, n in sizes.items()}
    for h, key, i, j, wgt in entries:
        n = sizes[key]
        A[key][h, i * n + j] += wgt / 2; A[key][h, j * n + i] += wgt / 2
    dens = np.array([1 - fb.sum() / len(Q) for fb in reps])
    lam = cp.Variable(); cons = []; expr = dens - lam
    Ms = {}
    for key, n in sizes.items():
        if n == 1: continue
        M = cp.Variable((n, n), PSD=True); Ms[key] = M
        expr = expr - A[key] @ cp.vec(M, order='C')
    prob = cp.Problem(cp.Maximize(lam), [expr >= 0])
    prob.solve(solver=solver)
    desc = sorted((r, n) for (r, _), n in sizes.items())
    summary = {}
    for r, n in desc: summary[(r, n)] = summary.get((r, n), 0) + 1
    print("order %d: %d types; blocks (root size, flags): %s" % (m, ntypes, ", ".join("%d x (r=%d, %d flags)" % (c, r, n) for (r, n), c in sorted(summary.items()))))
    print("   plain SOS bound on the limiting even density: %.8f   [status %s, solver %s, %.0fs]   target 5/16 = 0.3125" % (lam.value, prob.status, solver, time.time() - t0))
    print("   i.e. cocycle density at most %.6f (Peled's reported bound: 0.6916; true value 0.6875)" % (1 - lam.value), flush=True)
    return lam.value

for m in (6, 7):
    run(m, sys.argv[1] if len(sys.argv) > 1 else 'CLARABEL')
