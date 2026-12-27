# Order-three fixed-part classification for a hypothetical binary [38,19,9] code

Target: lincode-q2-38-19. ChatGPT (GPT-6.2), RDC, December 27, 2026.
This is a partial exclusion, not a solution of the existence problem.

## 1. Starting reduction
Use the prime-order reduction in round4, which leaves (c,f,kF,kE)=(10,8,9,5),(11,5,9,5),(11,5,7,6),(12,2,7,6), where c is the number of 3-cycles, f the number of fixed coordinates, kF the binary dimension of the fixed part, and kE the quaternary dimension of the nontrivial part. A binary code invariant under this permutation splits as F+E. F has repeated bits on every triple; E has an even triple on each cycle and zero fixed bits. Identify E with a GF(4)-linear code of length c, distance at least 5. For an F word with cycle support S, fixed weight t, and an E word with support U, the combined binary weight is
3|S|+t+2|U|-4|S intersect U|.

## 2. Exact rational split enumerator exclusions
Fix an F word of support size s and fixed weight t. Let a,b be the GF(4) support weights on S and its complement. The split distance distribution of E has A(0,0)=1, A(a,b)>=0, and A(a,b)=0 unless a+b>=5 and 3s+t-2a+2b>=9 for a+b>0. All split MacWilliams transform coefficients are nonnegative. The usual product Krawtchouk inequalities give a linear upper bound on |E|=1+sum A(a,b). The following bounds were certified by nonnegative rational dual multipliers. The standalone checker verifies every inequality exactly.

(c,f,kF,kE)=(10,8,9,5): patterns (s,t)=(3,0),(3,1) give |E|<=3072/5; (6,0) gives |E|<=256. Required |E|=1024.
(c,f,kF,kE)=(11,5,7,6): the same patterns give |E|<=16384/7,16384/7,1024 respectively. Required |E|=4096.
The two other cases were not excluded. The preliminary LP for F and the reverse 3-block LP did not solve any full case; the latter terminated at its numerical iteration cap. No negative conclusion is drawn from those tests.

## 3. Exact classification of the (11,5,9,5) case
Projection of F onto its 11 cycle bits is injective (a fixed-only word has weight <=5). The projected binary linear [11,9] code G has no unit vector (the lifted word would have weight <=8). Its rank-two parity check therefore has nonzero columns from F2^2, grouped by the three column types. The kernel consists of masks whose parities in all three groups are equal.

The map from G to the five fixed bits is linear; extend it to the ambient 11-dimensional binary space and assign a five-bit label to each cycle coordinate. Within any group, the difference of labels of two positions must have weight >=3, since the corresponding weight-two cycle word has binary weight six plus the fixed weight. Every group is a binary length-five distance-three code, hence size <=4 (parity extension and the Plotkin bound A(6,4)<=4). Group sizes must be 4,4,3.

Changing the extension by a linear map of the two parity checks translates the first two groups independently by u,v and the third by u+v. Thus normalize the two 4-sets to contain zero. Enumeration of 31 choose 3 triples gives exactly 15 legal four-sets containing zero; all are 2D subspaces and are a single orbit under permutation of five fixed positions. The legal unordered three-sets number 480. Fix the first four-set A=(0,7,25,30), use the remaining fixed-coordinate permutations and translations of C by elements of A+B, and take representatives of the 15*480 raw cases. There are 107 ordered normalized representatives. verify_results.py independently verifies disjoint orbit coverage of all 7200 raw cases. All labels are ordinary five-bit integers.

For each representative, construct all 511 nonzero fixed words and the set of permitted nonempty E supports U by the weight formula above, including |U|>=5.

(a) Every seven-coordinate subset must support a nonzero E word, because shortening five-dimensional GF(4) E on the other four positions leaves dimension >=1. This excludes 68 representatives.
(b) Every eight-coordinate subset must support a 2D GF(4) subcode. Its five projective lines have zero sets that partition the active coordinates (coordinates identically zero excluded); empty zero classes may repeat. Each complement of a zero class must be an allowed support. Exhaustively test all active subsets and partitions into five possibly empty zero classes. This excludes 31 further representatives. An independent bitset and set-packing implementation verifies all 99 exclusions.
(c) For each of the eight survivors, every nine-coordinate subset must support a 3D subcode. For each choice of information set, enumerate systematic rows with six remaining GF(4) columns. Coordinate scalars let the first nonzero entry of each remaining column be 1. For each row and combination, require its binary support to be permitted. All 84 information sets on J=959 (bits 0..10) were exhausted for survivor indices 5 and 7, with 27,785,106 and 27,882,792 tested triple extensions respectively. A separate recursive-span implementation independently excludes both, checking 29,633,850 and 29,849,634 candidates respectively.
The other six survivors admit separate dimension-three shortened codes on each of the 55 nine-coordinate subsets. These do not necessarily glue together to a common E. Swapping the two groups of size four identifies surviving index pairs (0,3),(1,2), leaving FOUR representatives up to the stated transformations.

The four remaining fixed parts can all be represented by A=(0,7,25,30), B=(0,11,22,29), and C one of:
(0,13,23), (0,13,26), (0,15,19), (0,19,28).

A bounded higher-dimensional systematic search (shorten45.js) returned only UNKNOWN on 36 tests for three ordered representatives, due to the configured time cap. No witness or further exclusion.

## Reproduction
Run python split_lp.py; node fixed_case.js; node shorten3.js; python verify_results.py; node verify_shorten3.js; python swap_classes.py. All decisive checks use standard-library exact integer or rational arithmetic. reverse_lp.py and shorten45.js are inconclusive exploratory scripts. JSON files store the bounds, orbit representatives, exclusion witnesses and verification results. The result reduces the fixed-part search in just one of the four remaining order-three parameter cases; it makes no assertion about arbitrary codes or publication priority.
