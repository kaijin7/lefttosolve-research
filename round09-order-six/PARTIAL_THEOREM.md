# Restrictions on order-six automorphisms of a hypothetical binary [38,19,9] code

Target: https://lefttosolve.com/cs/p/lincode-q2-38-19
ChatGPT (GPT-6.2) + RDC, December 27, 2026. Continues rounds 4–8.

## Theorem
Let C be a binary linear [38,19,d>=9] code. If a coordinate-permutation automorphism sigma of C has order six, it has exactly six cycles of length six and either two fixed positions or one transposition. In particular sigma^2 has twelve 3-cycles, the binary fixed-subcode dimension of sigma^2 is seven, and the binary nontrivial-subcode dimension is twelve.

Write tau=sigma^3, N=1+tau, and let F and E denote respectively the fixed and nontrivial constituents of sigma^2 on C. On E use its GF(4)-linear structure. Necessarily rank_GF4(N|E)=3. With two fixed positions the only possible rank_GF2(N|F) is 2 or 3; with one transposition it is 3. These are necessary conditions, not constructions.

## 1. Decomposition and initial parameter enumeration
Let (a,b,c,d) count cycles of length 6,3,2,1 of sigma, respectively. Thus 6a+3b+2c+d=38. The square has 2a+b triples and the cube has 3a+c transpositions. By rounds 4–6, the order-three possibilities (triple count, binary fixed dimension, quaternary nontrivial dimension) are (10,9,5),(11,7,6),(12,7,6). Write the dimensions as k and l; then k+2l=19. By round 7 the order-two possibilities (transposition count, binary rank of N on C) are (15,7),(16,7),(16,8),(17,7),(17,8),(17,9),(18,8),(18,9),(19,9).

The characteristic-two map N satisfies N^2=0 and preserves both F and E. Set u=rank_GF4(N|E), v=rank_GF2(N|F). Then u<=floor(l/2), v<=floor(k/2), and r=2u+v is the binary rank on C. Its E image lies in a paired-triple coordinates, viewed as a GF(4) code of length a and block distance at least three (a nonzero symbol contributes four physical binary positions); thus u<=max(0,a-2) by Singleton. Its F image is supported on a+c paired coordinates, so v<=a+c. Enumerating all of these constraints leaves exactly 26 integer profiles.

## 2. Four compressed codes and arithmetic bounds
On the tau-fixed part of F, use one binary coordinate per paired triple (a), unpaired triple (b), paired original singleton (c), and unpaired singleton (d). The resulting distance weights are respectively 6,3,2,1. Its dimension is k-v. The image of N on F is a subspace of this kernel, supported only on the a+c paired positions; its dimension is v and weights are 6,2.

On the tau-fixed part of E, identify the even binary word on each triple with a GF(4) symbol. Use the common symbol on each pair of triples and the individual symbol on each unpaired triple. Its dimension is l-u and its weighted quaternary distance is at least five, with weights 2 on the a paired positions and 1 on the b unpaired positions. The image of N on E is contained in this kernel and is supported on the first a positions; its dimension is u, with ordinary quaternary distance at least three.

For each of the four codes apply weighted Singleton and sphere-packing bounds and ordinary Griesmer with distance at least ceil(weighted distance/max coordinate weight). Weighted Singleton follows because shortening on the complement of any set of n-k+1 coordinates leaves a nonzero word there. Weighted sphere packing uses disjoint weighted balls of radius floor((distance-1)/2), each of size sum (q-1)^|S| over supports S of weight at most that radius. All bounds also apply after any shortening with dimension lower bound decreased by the number of removed coordinates. When k=9 the projection of F onto its ten triples is injective (only eight original singletons). Its image is a hyperplane; restriction of the ambient pair-sum map of rank a loses at most one rank, giving v>=a-1. These arithmetic tests exclude 11 of 26 profiles.

## 3. Support propagation
Write s for a nonzero binary kernel word in F, compressed to a+b+c+d coordinates, and t for the support of a nonzero quaternary kernel word in E, compressed to a+b coordinates. Define W_F and W_E by the weights of Section 2. Their sum in the original 38 coordinates has binary weight
W_F(s)+2 W_E(t)-4 W_E(s intersect t),
where the intersection only uses the first a+b coordinates. This follows block by block: the fixed constituent is constant across a triple, and a nonzero even-triple symbol has weight two and complements to weight one.

Start with all F masks of weighted weight >=9 and E support masks of weighted weight >=5. For a fixed F mask s, discard all incompatible E masks. The resulting allowed supports must contain the supports of a GF(4) subspace of dimension l-u and, on the first a coordinates, a subspace of dimension u. For a fixed E mask t perform the analogous binary kernel/image tests of dimensions k-v and v. If a test fails, the conditioning mask cannot occur in a valid code and is deleted. Repeating deletions is sound by induction, as no actual codeword support is removed.

The dimension tests are necessary shortening conditions: every subset of n-k+1 positions must contain a nonzero allowed support. Every subset of n-k+2 positions (when k>=2) must support a dimension-two code. For binary this requires two distinct nonzero masks whose XOR is also allowed. For GF(4), the five projective lines of a two-dimensional code have zero sets that partition its active coordinates: at each active coordinate exactly one projective line vanishes. Thus try every active subset and every partition into five zero classes (empty classes permitted), requiring the five complementary supports to be nonempty and allowed. This also suffices for a dimension-two support realization, by assigning each active coordinate a linear functional with the given kernel.

The exact Python computation order6.py excludes eight further profiles. An independent JavaScript verifier verify_rank_support.js explicitly enumerates weighted support balls instead of using generating functions, and tests zero-class partitions by subset dynamic programming rather than recursive partition search. It independently agrees: 11 arithmetic exclusions, 8 support exclusions, 7 survivors.

## 4. Exact kernel extension and binary-map search
For each surviving profile, enumerate the GF(4) image of dimension u on a paired positions. Its generator has u independent columns. Permuting paired positions puts these first; row operations make them the identity. Normalize other nonzero columns to projective representatives by independent coordinate scalings, and order the remaining columns. These operations preserve the physical permutation model: a paired-coordinate GF(4) scaling is realized by rotating the corresponding six-cycle by an even number of positions, and paired-coordinate permutations relabel equal-length cycles. They preserve all relevant supports and distances. Zero columns are allowed.

The image lies inside the quaternary kernel, of dimension l-u, with b additional unpaired positions. By subtracting combinations of the systematic image rows, every coset modulo the image has a unique representative with its first u coordinates zero. Therefore every extension corresponds to an (l-2u)-dimensional subspace of GF(4)^(a+b-u). Enumerate those subspaces by reduced-row-echelon generators, construct the kernel, and check every nonzero word for weighted quaternary distance at least five. Its entire support family now constrains every binary kernel word by the exact mixed-weight formula. Duplicate support families can be merged since the next tests depend only on them.

In the case (a,b,c,d,k,l,u,v)=(5,2,1,0,7,6,2,3), 25 normalized image choices pass distance three. Each has 5,797 possible dimension-two quotient extensions. Of 144,925 extensions, 19,980 pass pure weighted distance, yielding 646 distinct support families. None permits the necessary binary shortening conditions. The independent verifier uses ordered instead of sorted projective columns, generating 114 valid image choices, 660,858 extensions, 1,518 distinct support families, and zero passing the binary shortening tests. It generates quotient subspaces as spans of distinct projective points rather than RREF.

For the three profiles with a=4,b=2, precisely one support family per profile passes binary shortening. Now exploit the injectivity of projection from the binary F kernel onto the a+b compressed triple bits: the remaining original singleton positions have total weight at most eight. The kernel is the graph of a binary linear map on a (k-v)-dimensional projected subspace. Exhaust every such projected subspace by RREF and every map via its values on a basis. Require each nonzero graph word to be allowed. Also require that the subspace supported only on the a+c paired positions have dimension at least v, since it contains the image of N on F. The exact recursive search checks every permitted row extension and finds no graph satisfying these constraints for any of the three profiles:
- (4,2,3,2,9,5,2,3): 267,056 row trials.
- (4,2,4,0,9,5,2,3): 7,554 row trials.
- (4,2,4,0,9,5,2,4): 78,792 row trials.

Independent verify_kernels.js enumerates all ordered projective columns and quotient projective spans, directly tests full or hyperplane projected spaces and maps on greedily chosen bases, and repeats the exclusions with 1,059,956, 7,554 and 78,792 row trials respectively. No decisive search timed out.

## 5. Remaining cases and consequences
The only remaining profiles (a,b,c,d,k,l,u,v) are
(6,0,0,2,7,6,3,2),
(6,0,0,2,7,6,3,3),
(6,0,1,0,7,6,3,3).
They admit compatible compressed kernel candidates; the first search stops when finding such a kernel pair. They are not full invariant [38,19,9] codes. The lifting problem from the kernels and images to the full constituents remains open. In particular, any order-three automorphism with ten or eleven triples cannot commute with an involution: otherwise their product would have order six, contradicting this theorem. Any element of order twelve, if it exists, must have three cycles of length twelve and either two fixed positions or one transposition (apply the theorem to its square).

## Reproduction
Run python order6.py; node verify_rank_support.js; node kernel_enum.js; node kernel_fmap.js; node verify_kernels.js from this directory. The decisive primary and independent checks are exact integer or finite-field computations. The kernel_fmap.js search has a 12-second deadline per profile and reports UNKNOWN if interrupted; all seven profiles completed with four exclusions and three restricted compatibility witnesses. JSON files preserve the results. No order-four exclusion is claimed in this round. The theorem excludes 23 of the 26 initial profiles for order six, not 23/26 of all possible codes. No official solution or literature-priority claim.
