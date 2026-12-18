# Equality in the even-quartet bound

A triple colouring induces a bit on each quartet by summing its four triple colours modulo two. The sharp certificate gives limiting even-quartet density at least 5/16 and has 72 tight eight-vertex isomorphism classes. This optional cross-check identifies the distribution on eight vertices. Its 72 unknowns are probabilities. The separate reconstruction in Section 4.3 concerns weights of flag products.

Run the sharp certificate’s verifier first. Then run the following command with Python 3 and NumPy, replacing the argument with the directory containing its hosts.u64, lookup.u16, proof.json and receipt.json.

```sh
python verify_equality.py /path/to/sharp-certificate
```

## The 72 equations for the probabilities

Let p be the distribution on the 72 tight classes. Equality forces this support because the average of the certificate’s nonnegative slack is zero. It also forces the average of every positive ordinary square to vanish. Conditional on an ordered four-vertex root, the limiting square is the square of the conditional mean of its two-vertex extension score. A zero average implies that conditional mean vanishes almost surely. Multiplying it by the conditional probability of any single extension flag and averaging gives zero. On large finite structures one obtains the same equations by independently sampling the two extensions given the root. Sampling disjoint pairs changes expectations by a vanishing amount.

The checker takes 70 such mixed equations from four positive ordinary squares, together with normalization and the even density. For each tight class it enumerates all 40,320 vertex orderings. The first four positions specify the ordered root, the next two supply one extension and the last two supply the other. The mixed coefficients are signed integer sums of the certificate’s flag scores. This gives a 72×72 integer matrix of determinant 782366 modulo 1000003, so the rational solution is unique. The row selectors are in law.json.

## Direct balanced law

The checker reconstructs each candidate probability. For each of the 256 labelled bipartitions it verifies that pure quartets are even and all 3+1 quartets are odd. A cross-sign rectangle must give the parity of each 2+2 quartet. After fixing one row and one column, the rectangle parities determine the remaining cross entries uniquely. Their probability is 2 to the power −((a−1)(b−1)) when the two sampled sides have positive sizes a,b; this factor is one when either side is empty. Each labelled split has probability 1/256. Finally the checker multiplies the probability of a specific labelled word by its orbit size. This calculation gives total mass one on 22 classes with common denominator 65536. It verifies all 72 equations exactly.

## From eight vertices to all orders

Apply the separate eight-pattern recognition theorem to a countably sampled limiting law. Almost surely every eight-subset has one of the 22 supported patterns, so the sampled parity law admits the two-part rectangle representation. In a finite restriction with side masses a and 1−a, write s=a(1−a). Its even density agrees up to the sampling error with 1−4s+5s²+3s²t, where t is the signed rectangle average of its cross matrix. This average is nonnegative under independent sampling. The polynomial decreases strictly for s between 0 and 1/4. Equality at 5/16 therefore forces balanced side masses and vanishing signed rectangle average as the restriction grows. Cauchy–Schwarz bounds the signed cut norm by the fourth root of the rectangle average. Integrating over the endpoints of any one cross edge then shows that every nonconstant finite product of distinct cross signs has vanishing mean. Consequently the finite quartet distributions agree at every order with independent balanced side assignments and independent fair cross signs, as parities. Pair switches preserve those parities.
