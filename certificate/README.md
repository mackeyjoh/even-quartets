# The minimum density of even quartets is 5/16

In a two-colouring of the triples of an n-vertex set, call a quartet even if an even number of its four triples have the first colour. The minimum possible proportion of even quartets converges to **5/16** as n grows.

The file `proof.json` contains the rational certificate. Run `OPENBLAS_NUM_THREADS=1 python verify_all_sharp.py` after extraction. It requires Python 3.11 or later, NumPy, a C++17 compiler, a little-endian system and temporary workspace. The combined check regenerates all geometric incidence tables, runs two separate arithmetic implementations, verifies the finite-order correction and identifies the 72 contact types from explicit colourings.

## Lower bound

Assign to each quartet its oddness bit. On each five-set the sum of those bits is zero modulo two, since each constituent triple occurs twice. Conversely choose a base vertex 0, set each triple containing 0 to colour zero, and give every other triple ijk the prescribed oddness bit of 0ijk. The five-set equations then reproduce every quartet bit. Thus on eight vertices there are exactly 35 freely chosen bits. The census checks that its 893,924 labelled representatives up to isomorphism satisfy all five-set equations, have distinct canonical forms, and have orbit sizes summing to 2^35. The stabilizer counts are obtained by explicit vertex permutations within groups of equivalent signatures.

Write e(H) for the number of even quartets of a host H on eight vertices. The two arithmetic checks both establish

\[
 e(H)/70 - Q(H) \geq 5/16
\]

for every host. Here Q is a sum of terms with positive rational weights. Every term is an ordinary square and has nonnegative expectation in the limit. Condition on the labelled root and sample two independent extensions. The mean product is the square of the conditional mean. Conditioning the two extensions to be disjoint changes the value by a quantity tending to zero. The zero-root term uses values 11 and −5 on even and odd quartets and has limiting mean proportional to \((16d-5)^2\).

The witness has 104 four-root terms, 534 six-root terms, four two-root terms and one zero-root term. On eight vertices the four-root terms average over 70 roots, 24 root orders and three complementary pair splits, giving denominator 5040. For six-root terms the score sums over automorphisms of the root representative and averages over the 28 complementary pairs. This is a positive multiple of the square for the corresponding labelled root. For the two-root terms the two orders, 28 roots and ten complementary triple splits give denominator 560. The zero-root term averages over 35 unordered complementary quartets.

Each arithmetic implementation aggregates directed upper integer bounds on Q and tests every host. Each then recomputes all overlapping cases using exact rational arithmetic. The second implementation rebuilds every product afresh at scale 2^49, and also tests a uniform gap off the contact set. No numerical optimization output enters either proof.

## Upper bound and contact set

Independently assign each vertex to A or B with equal probability. Give each cross pair ab an independent fair bit Z(a,b). Colour pure triples zero, triples aa'b by \(1+Z(a,b)+Z(a',b)\) modulo two, and triples abb' by one. Pure quartets are even and 3+1 quartets are odd. A 2+2 quartet is even with probability one half, since its parity is the sum of its four independent cross bits. A random quartet is therefore even with probability \(2/16+(6/16)/2=5/16\). For each n there is a realization with density at most this expectation.

Exactly 72 eight-hosts attain equality in the pointwise certificate. Their identifiers in `faces.json` split into the 22 hosts of the balanced construction and the 50 hosts obtained by changing the colour of one same-side triple in a construction host. The checker generates all these parity words from actual triple colours, quotients them by relabelling, and verifies both lists. It enumerates the distinct cross-bit rectangles by setting the first row and column to zero. Toggling any row or column preserves every rectangle parity, and the remaining bits are independent fair bits.

Let S be this set of 72 host types. The independent check proves the stronger pointwise lower bound
\[
 e(H)/70-Q(H)\geq 5/16+g\,\mathbf1_{H\notin S}.
\]
The rational \(g\) is `noncontact_gap` in `proof.json`, equal to 1/100000. Taking expectations gives
\[
 d-5/16\geq \Pr(H\notin S)/100000.
\]
Here H is a uniform eight-set from a convergent sequence. This constrains the support of an equality law. The pointwise contact list alone does not classify all global equality laws.

## Finite orders

For every n at least eight the same certificate gives
\[
 d_n\geq 5/16
 -\frac{0.259927}{n-4}
 -\frac{1.632093}{n-5}
 -\frac{2.717751}{n-6}
 -\frac{0.859638}{n-7}.
\]
The four numerators bound the cost of disjoint sampling for the local terms. The verifier reconstructs the finite incidence and diagonal estimates, including every seven-vertex pattern for the six-root correction. The integer and fractional output is in `finite.json`.
