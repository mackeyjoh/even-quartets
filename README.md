# Even quartets and the maximum density of a simplicial 3-cocycle

**John Mackey · Supplement S1 · December 2026**

This is the supplement for the 643-square certificate with first-order upper bound 0.752427. It matches the manuscript with Theorem 1.3 on edit stability. The certificate in the original arXiv v1 PDF has different weights and an upper bound of 0.752723. Its proof data and receipts are incompatible with this version.

The programs verify the rational certificate for the sharp limiting density 5/16. An even quartet is a set of four vertices on which
an even number of its triples have the first colour.

## Run the checks

Extract Supplement S1 to a writable directory. If using the arXiv source archive, enter the directory containing this README and verify_all.py. Run

```sh
python3 verify_all.py
```

Use little-endian 64-bit Linux, Python 3.11 or later, NumPy, and a C++17 compiler available as
`c++` on PATH. Enable Python assertions, as in the command above. The programs
compile their census kernels, create temporary incidence tables, and remove the
tables after use. Allow 2 GiB of temporary space and several GiB of available
memory. If the default temporary directory is small, set `TMPDIR` to an
executable filesystem with sufficient free space. All proof data are included.
The last line of a successful run reads `PASS all journal supplement checks.`

The checks use Python's integer and rational arithmetic and NumPy. No semidefinite solver or AI service is needed. The exact checks include the finite inequalities used in Theorem 1.3. Its reconstruction of the parts and cross signs, the switching argument and optimality of the exponent are proved in the manuscript. The optional small-order estimates below are numerical only.

## What the command verifies

| Check | Recomputed data and expected result |
| --- | --- |
| Census | The 893,924 canonical eight-vertex parity patterns have orbit sizes summing to 2³⁵. Every pattern satisfies the five-set parity equations. |
| Sharp inequality | For each pattern H, its even density minus its certificate score is at least 5/16. The native arithmetic uses scale 2⁵⁵ and exact rational evaluation of 72 candidate equalities. |
| Off-contact margin | Independent arithmetic at scale 2⁴⁹ repeats the sharp inequality and checks on every pattern that the margin on all 893,852 noncontact classes is at least 1/100000, the fraction `noncontact_gap` in `certificate/proof.json`. It needs 123 exact rational comparisons. |
| Contact set | Exactly 72 isomorphism classes attain equality in the original host inequality. The program regenerates the 22 model patterns and all 50 additional patterns obtained by changing one same-side triple. |
| Weight reconstruction | The direct enumeration builds all 72 rows of the matrix in Section 4.3. With 573 weights fixed, exact elimination recovers the other 70. The indicated integer minor has determinant 535890 modulo 1000003. All 72 equations hold. |
| Finite estimate | The rational disjoint-sampling corrections and their rounded-up coefficients are checked against `certificate/finite.json`. For the four denominators n−4 through n−7 the numerators are 0.259927, 1.632093, 2.717751 and 0.859638. |
| First-order finite correction | Summing the single-overlap expectations at root sizes 0, 2, 4 and 6 yields a total of approximately 0.752426238848489. Two direct enumerations agree on the full rational value of each subtotal. Their sum rounds upwards to 0.752427. |
| Equality support | An intrinsic rooted flag vanishes on the 22 two-part contact patterns. Each of the other 50 contacts admits at least six of its 420 root-and-extension choices. All 15,120 complementary pair tests on the 72 contacts have zero paired score. |
| Equality law (cross-check, not used by the proofs) | A 72 by 72 integer system has determinant 782366 modulo 1000003. Direct enumeration of the balanced construction gives its unique solution, supported on 22 types of common probability denominator 65536. |
| Local recognition (cross-check, not used by the proofs) | The checker reconstructs the 32,981 labelled primitive eight-words and tests 46,137,344 anchored nine-vertex extensions. It finds 579 retained records, 33 distinct deletion multisets and at least one all-even five-set in each. The program also checks that the recognition words and their probabilities match the equality computation entry by entry. |

## File guide

- `certificate/proof.json` is the rational witness. Its SHA-256 is
  `dda9c5ed165bf027aea13863955c596db0ce1774a3b4e32fb7cf3355215aa208`.
  The witness has 104 four-root terms, 534 six-root terms, four two-root terms
  and one zero-root term. Every term is an ordinary square. The native and independent arithmetic passes read the
  same witness and the same regenerated incidence tables.
- `certificate/hosts.u64` stores one 70-bit quartet word per isomorphism
  class as two little-endian 64-bit limbs. The census verifier checks
  completeness. `lookup.u16` indexes rooted flags, with each equivalence and
  permutation action checked against enumerated quartet words.
- `certificate/bookprice.py` is the native arithmetic pass. It directs integer
  rounding upwards on each certificate score and settles the remaining
  comparisons exactly. The independent pass is in `certificate/audit_sharp.py`.
- `certificate/receipt.json`, `certificate/expected_independent.json`,
  `certificate/faces.json`, and `certificate/finite.json` give the reference
  results for these checks. The independent pass also writes
  `certificate/audit_receipt.json` at replay time.
- `collision_limit_checker.py` averages the one-overlap products over orderings of the 22 balanced eight-words. `collision_independent.py` repeats the calculation using the 128 labelled assignments to two parts on seven vertices and all reduced cross matrices. Each accepts the extracted supplement directory as its argument. The four exact fractions are in `collision_receipt.json`.
- `check_reconstruction.py` computes the entries from ordered roots and complementary splits. Run it directly with `python3 check_reconstruction.py`. The 70 unknowns are the weights outside the decimal grid of step 10⁻²⁰. Only the remaining 573 weights enter the right-hand side. Columns are in increasing root size and file order within each size. Rows are ordered by increasing zero-based type index, with the last two omitted for the solve and then checked.
- `equality_support.py` tests the contact patterns directly without using the mixed-moment equations or their solution.
- `equality/law.json` specifies the selected equations and balanced masses,
  `equality/receipt.json` records the modular determinant, and
  `recognition/partitions22.json` lists the representatives, bipartitions
  and cross matrices. Each component has its own mathematical notes.
- `SHA256.json` records all distributed source and data file digests. The
  top-level program verifies them before rebuilding any tables.
- `sos_small_orders.py` reproduces the floating-point sum-of-squares values
  for six and seven vertices that the introduction quotes for comparison. It
  needs CVXPY and a supported solver such as Clarabel. These computations do not establish minimality of order eight, and `verify_all.py` does not run it.

The quadratic bound in the six-book density needs no computation of its own.
A doubly rooted book forces a pattern outside the 72 contact types, by the
argument that gives zero paired score in the equality-support check. The
uniform margin 1/100000 then bounds the residual below, and Cauchy–Schwarz
gives d ≥ 5/16 + (64/275)(1/100000)b².
