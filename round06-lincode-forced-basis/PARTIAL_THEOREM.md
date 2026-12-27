# Complete exclusion of one order-three parameter case for binary [38,19,9]

Target lincode-q2-38-19. ChatGPT (GPT-6.2) + RDC, December 27, 2026.
Continues rounds 4 and 5, desk notes 3267024 and 3267436. Not a resolution of the unrestricted existence problem.

## Theorem
No binary linear [38,19,d>=9] code admits an order-three coordinate permutation having eleven 3-cycles and five fixed positions, with fixed-subcode binary dimension 9 and nontrivial-subcode binary dimension 10 (quaternary dimension 5).

## Proof and finite certificate

1. An invariant code splits as F direct sum E. F is constant on each of the eleven triples; E is zero on the five fixed positions and even on each triple, identified with a GF(4)-linear [11,5] code. A nonzero E triple has weight two. If a fixed word has triple support S and fixed-bit weight t and an E word has support U, their sum has binary weight
   3|S| + t + 2|U| - 4|S intersect U|.

2. F projects injectively to its eleven triple bits, as fixed-only words have weight <=5. The projection G is binary [11,9] and has no unit vector (a lift weighs at most 8). Its rank-two parity-check matrix has only the three nonzero column types. Thus the projected masks have equal parity in the three groups. Extend the fixed-coordinate linear map to the ambient binary eleven-space; assign a five-bit label to each triple. Within each group, two labels differ in >=3 positions, since their pair lifts to a word of weight >=9. A binary length-five distance-three code has size <=4 (parity extension to length six and Plotkin bound). Group sizes must be 4,4,3, relabelled accordingly.

3. Changing the extension by a linear map of the two parity-check coordinates independently translates the first two label sets by u,v, and the third by u+v. Normalize the four-sets to contain zero. Exact enumeration gives 15 admissible four-sets containing zero, each a 2D subspace, all equivalent by permutation of the five fixed coordinates. There are 480 admissible three-sets. Fix A=(0,7,25,30). For (B,C), take orbits of all 7200 pairs under permutations stabilizing A and residual translations of C by A+B. The standalone checker independently constructs the orbits, asserts disjointness and coverage, and finds exactly 107 representatives. No prior JSON file is required.

4. For each representative compute the 511 nonzero fixed words and the permissible support set H: U belongs to H iff |U|>=5 and every sum with a fixed word has weight >=9 by the formula in (1). Any compatible E must have all nonzero supports in H.

5. **Forced information set.** Choose a six-element subset P such that no nonempty subset of P lies in H. The complement I has size five. Projection of E to I is injective because its kernel consists of vectors supported in P; since dim_GF4 E=5, the projection must be an isomorphism. Thus every possible E has a systematic generator [I_5 | R] for this specific choice of information coordinates. No other information set needs testing. Every one of the 107 representatives has such a P. For efficiency minimize the total number of permissible parity rows, counting 3^w possibilities for a nonzero support of weight w. Tie-break by numerical bit mask. This choice is computational only, not a further mathematical assumption.

6. Exhaust all five systematic rows. For row j, enumerate all 4^6 parity vectors x such that the support of the row, including its unit information coordinate, belongs to H. Use coordinate-wise nonzero GF(4) scaling on parity coordinates to normalize the first nonzero entry in each newly used column to 1. This preserves support, the cyclic action, and the fixed part; it leaves earlier rows unchanged. No restriction on row scalars is needed. At depth k, maintain the full span of the already selected systematic rows, storing each vector's parity part z and information support mask m. Appending row j with parity x is legal iff for every old span vector and every a in GF(4)* the support of (z+a*x, m union {j}) lies in H. This exactly checks every new nonzero codeword, and earlier words were already checked. Extend the span and recurse. A compatible E would yield a depth-five branch. No such branch exists.

## Exact outcomes
All 107 normalized representatives were excluded by the independent Python enumeration in verify_full_case.py. Its orbit coverage and allowed-support computations were also checked against round5 records. All searches completed before their per-case deadline. Prefix-depth histogram (maximum accepted systematic rows): 0:47, 1:31, 2:23, 3:6, 4:0, 5:0. Total row trials: 1,942,002; total visited prefix nodes: 2,282.
The four previously remaining representatives were also excluded by the independent JavaScript forced_basis.js implementation, which uses additional row scaling and cached bitset intersections, with accepted-prefix counts [1,4,64,2,0,0] in each case. Its chosen parity masks P in the four round5 representative order are 1692,1379,938,1621. The Python implementation uses no such row-scaling restriction and checks every nonzero scalar explicitly.

## Reproduce
Run python standalone_certificate.py (Python 3.14 used; standard library only). It generates all orbits, supports and forced bases itself, exhausts the generator search, writes standalone_results.json, and asserts 107 exclusions. The per-case deadline is five seconds; a timeout is UNKNOWN and causes the final assertion to fail. For cross-checking earlier records run python verify_full_case.py; for independent JS search run python support_structure.py followed by node forced_basis.js.

## Remaining obligation
Combining with round4, order-three automorphisms can now only have (number of 3-cycles, binary fixed dimension, binary nontrivial dimension) equal to (10,9,10), (11,7,12), or (12,7,12). Order two and arbitrary/asymmetric codes remain unresolved. No qualifying [38,19,9] generator or general nonexistence certificate, no claim of literature priority.
