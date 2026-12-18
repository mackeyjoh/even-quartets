# Eight-vertex recognition of the two-part parity model

Let q be a symmetric 0/1 function on quartets of a finite set V, with even XOR over the five quartets of every five-subset. For |V| ≥ 8, the following conditions are equivalent.

1. Every eight-subset is isomorphic to one of the 22 primitive patterns in partitions22.json.
2. The vertices split as A ∪ B, possibly with an empty part, and there is a binary matrix Z on A × B such that pure quartets are even, quartets with three vertices on one side and one on the other are odd, and q(i,j,x,y) is the XOR of the four indicated Z-entries for i,j ∈ A and x,y ∈ B.

For |V|=8 the finite list gives exactly this model. The checker generates every split size k and all 2^((k−1)(7−k)) reduced cross matrices for 1≤k≤7, with the one trivial matrix at k=0,8. Comparison against the labelled orbits gives precisely the 22 listed words. Direct side masks and cross matrices for all 22 are included here. The forward restriction of a two-part model to each eight-subset again has the displayed form.

For |V|≥9, choose any nine vertices. The enumeration here shows that every permissible nine-set contains an all-even five-set P. Every bipartition representation of a set containing P makes P monochromatic, since any mixed five-set has a three-to-one quartet. In each template on P plus up to three further vertices, call P's side A. A further vertex belongs to A precisely when its quartet with any three vertices of P is even. This defines the sides consistently, independently of the chosen local template.

A quartet meeting P belongs to a template on P and its at most three outside vertices. For a quartet disjoint from P and containing x∈A, choose four vertices of P together with the quartet. Those four anchors and x form an all-even five-set, forcing a common side in this eight-template. The three-anchor test identifies each other vertex's side. The pure and three-to-one parity rules follow for such quartets. For four outside vertices all in B, add one vertex of P and use the five-set parity identity. The other four quartets are all odd, so the B-quartet is even.

It remains to join the local rules on 2+2 quartets. For distinct i,j,k∈A and x,y∈B, the five-set identity gives q(ijxy) XOR q(jkxy) XOR q(kixy)=0 because the two 3+1 quartets on these vertices are odd. The same identity holds with the two sides reversed. If both sides are nonempty choose a₀∈A and b₀∈B. Set Z(a₀,b)=Z(a,b₀)=0 and Z(a,b)=q(a₀,a,b₀,b) off that row and column. The two identities give the rectangle formula for every pair on each side. If either side is empty the pure rule already suffices.

## Reproduction

Run Python 3 with a C++17 compiler on PATH.

    python check_local9.py

The checker builds the 32,981 distinct labelled eight-words by applying all eight-vertex permutations to the 22 primitive words. It exhausts all 2^21 possible one-vertex extensions at each fixed eight-pattern, using the five-set identity to reconstruct all 126 quartets. A nine-pattern is retained only if each of its deletion cards belongs to the allowed list. Across all 46,137,344 assignments there are 579 retained marked records with 33 distinct deletion multisets. The minimum number of all-even five-subsets is one. The recognition argument uses only that minimum.
