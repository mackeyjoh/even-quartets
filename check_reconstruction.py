"""Recover 70 rational weights from the contact equations, without an SDP solver.

Run python3 check_reconstruction.py from the extracted supplement or give its
directory as the sole argument. The only dependency beyond Python is NumPy.
All host IDs are zero-based. The census and flag lookup are checked separately
in certificate/verify.py. Here the root and split counts are built directly.
"""
from fractions import Fraction
from itertools import combinations, permutations
import json
from math import lcm
from pathlib import Path
import sys

import numpy as np


DIVISOR = {0: 35, 2: 560, 4: 5040, 6: 28}
POWERS = 1 << np.arange(10)
TWO_FLAGS = [(a, b, c) for a in range(2) for b in range(2)
             for c in range(4) if (a + b + c) % 2 == 0]


def root_orders(r):
    """Order the root, then put the least outside vertex in the first half."""
    for root in permutations(range(8), r):
        rest = tuple(v for v in range(8) if v not in root)
        for left in combinations(rest, (8 - r) // 2):
            if rest[0] in left:
                yield root + left + tuple(v for v in rest if v not in left)


def selectors(orders, quartets):
    """Return quartet positions for the requested patterns in all vertex orders."""
    n = orders.shape[1]
    index = np.full(1 << n, -1)
    for i, q in enumerate(combinations(range(n), 4)):
        index[sum(1 << v for v in q)] = i
    return np.column_stack([index[(1 << orders[:, q]).sum(axis=1)] for q in quartets])


def through_first(vertices):
    return [(vertices[0],) + s for s in combinations(vertices[1:], 3)]


def six_types():
    """Use only the least labelled representative of each six-root orbit."""
    base = through_first(tuple(range(6)))
    images = selectors(np.array(list(permutations(range(6)))), base)
    seen = set()
    representatives = []
    for w in range(1024):
        if w in seen:
            continue
        representatives.append(w)
        q = {s: (w >> i) & 1 for i, s in enumerate(base)}
        for s in combinations(range(1, 6), 4):
            q[s] = sum(q[(0,) + t] for t in combinations(s, 3)) % 2
        bits = np.array([q[s] for s in combinations(range(6), 4)])
        seen.update((bits[images] @ POWERS).tolist())
    assert len(representatives) == 16 and len(seen) == 1024
    label = np.full(1024, -1)
    label[representatives] = np.arange(16)
    return label


def flag_reader(r, lookup):
    """Precompute quartet positions. Read a root type and two flags per split."""
    orders = np.array(list(root_orders(r)))
    assert len(orders) == DIVISOR[r] * (720 if r == 6 else 1)
    k = (8 - r) // 2
    sides = [tuple(range(r)) + tuple(range(a, a + k)) for a in (r, r + k)]
    if r == 0:
        left, right = selectors(orders, sides).T
        return lambda bits: (np.zeros(len(orders), dtype=int), bits[left], bits[right])
    if r == 2:
        table = np.full((2, 2, 4), -1)
        for i, key in enumerate(TWO_FLAGS):
            table[key] = i
        omissions = [selectors(orders, [s[:i] + s[i + 1:] for i in range(5)])
                     for s in sides]

        def read_two(bits):
            flags = []
            for pos in omissions:
                a = bits[pos]
                flags.append(table[a[:, 0], a[:, 1], a[:, 2:].sum(axis=1)])
                assert np.all(flags[-1] >= 0)
            return np.zeros(len(orders), dtype=int), *flags
        return read_two
    if r == 4:
        left, right = (selectors(orders, through_first(s)) for s in sides)

        def read_four(bits):
            u, v = bits[left] @ POWERS, bits[right] @ POWERS
            assert np.all((u & 1) == (v & 1))
            return u & 1, lookup[u], lookup[v]
        return read_four

    label = six_types()
    root = selectors(orders, through_first(tuple(range(6))))
    left, right = (selectors(orders, [(0, i, j, v) for i, j in combinations(range(1, 6), 2)])
                   for v in (6, 7))
    return lambda bits: (label[bits[root] @ POWERS], bits[left] @ POWERS,
                         bits[right] @ POWERS)


def contact_matrix(bits, proof, lookup):
    """A[H,j] is the rooted product multiplied by the divisor of its column."""
    rows = {0: [{'coeff': proof['zero'], 'u': [11, -5]}],
            2: proof['two'], 4: proof['four'], 6: proof['six']}
    A = np.zeros((72, 643), dtype=np.int64)
    roots, weights = [], []
    for r, entries in rows.items():
        size = {0: 2, 2: 8, 4: 288, 6: 1024}[r]
        read = flag_reader(r, lookup)
        blocks = {}
        for row in entries:
            assert 'kind' not in row
            u = [0] * size
            if r < 4:
                u = row['u']
            else:
                for i, value in row['u'].items():
                    u[int(i)] = value
            terms = 720 * 28 if r == 6 else DIVISOR[r]
            assert len(u) == size and terms * max(map(abs, u))**2 < 2**63
            block = row.get('root', 0)
            blocks.setdefault(block, []).append((len(weights), u))
            weights.append(Fraction(row['coeff']))
            roots.append(r)
        groups = [(b, [i for i, _ in items], np.array([u for _, u in items], dtype=np.int64))
                  for b, items in blocks.items()]
        for i, word in enumerate(bits):
            label, left, right = read(word)
            for b, cols, vectors in groups:
                select = label == b
                if np.any(select):
                    A[i, cols] = (vectors[:, left[select]] * vectors[:, right[select]]).sum(axis=1)
    assert len(weights) == 643 and min(weights) > 0
    return A.tolist(), roots, weights


def solve(matrix, rhs):
    """Fraction-free elimination on a square integer matrix, then back substitution."""
    n = len(matrix)
    a = [row + [y] for row, y in zip(matrix, rhs, strict=True)]
    previous, sign = 1, 1
    for k in range(n - 1):
        t = next(i for i in range(k, n) if a[i][k])
        if t != k:
            a[t], a[k] = a[k], a[t]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n + 1):
                numerator = pivot * a[i][j] - a[i][k] * a[k][j]
                a[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot
    determinant = sign * a[-1][n - 1]
    assert determinant != 0
    x = [Fraction(0)] * n
    for i in reversed(range(n)):
        x[i] = (Fraction(a[i][n]) - sum(a[i][j] * x[j] for j in range(i + 1, n))) / a[i][i]
    return determinant, x


def verify(root):
    folder = Path(root) / 'certificate'
    proof = json.loads((folder / 'proof.json').read_text())
    faces = json.loads((folder / 'faces.json').read_text())
    ids = sorted(faces['construction'] + faces['one_flip'])
    assert len(set(ids)) == len(ids) == 72 and ids[-2:] == [893712, 893713]
    hosts = np.fromfile(folder / 'hosts.u64', 'u1').reshape(-1, 16)[ids]
    bits = np.unpackbits(hosts, axis=1, bitorder='little')[:, :70]
    lookup = np.fromfile(folder / 'lookup.u16', '<u2')
    A, roots, weights = contact_matrix(bits, proof, lookup)

    # Determine unknowns by the decimal grid alone. Only the other 573
    # weights enter the right-hand side of the linear system.
    known = [j for j, w in enumerate(weights) if 10**20 % w.denominator == 0]
    unknown = [j for j in range(len(weights)) if j not in known]
    assert [roots[j] for j in unknown] == [0] + [2]*3 + [4]*30 + [6]*36
    scaled = {j: weights[j] / DIVISOR[roots[j]] for j in known}
    target = [Fraction(70 - int(word.sum()), 70) - Fraction(5, 16) for word in bits]
    rhs = [y - sum(row[j] * scaled[j] for j in known)
           for row, y in zip(A, target, strict=True)]
    B = [[row[j] for j in unknown] for row in A]
    scale = lcm(*(y.denominator for y in rhs[:70]))
    det, x = solve(B[:70], [int(y * scale) for y in rhs[:70]])
    assert det % 1000003 == 535890
    assert all(sum(c * t for c, t in zip(row, x, strict=True)) == y * scale
               for row, y in zip(B, rhs, strict=True))
    assert all(t * DIVISOR[roots[j]] / scale == weights[j]
               for j, t in zip(unknown, x, strict=True))
    print('PASS 70 weights recovered from 573 fixed weights, 72 contact equations, '
          'determinant 535890 modulo 1000003.', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled.')
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
