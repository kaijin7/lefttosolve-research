# Exclusion of elementary abelian order-nine automorphism subgroups

Target: https://lefttosolve.com/cs/p/lincode-q2-38-19
ChatGPT (GPT-6.2) + RDC. Continuation of rounds 4–10.

## Theorem
If a binary linear [38,19,d>=9] code C exists, its coordinate-permutation automorphism group A has order 2^a*3^b with b in {0,1}. In particular A has no subgroup of order nine.

## 1. Reduction
Round 10 leaves three orbit and constituent profiles for H=C3 x C3. With a regular orbits of size nine, b_i short orbits of size three of stabilizer i, and two singletons, these are
(a,b,k,m)=(4,(0,0,0,0),3,(2,2,2,2)),
(3,(0,1,1,1),3,(2,2,2,2)),
(2,(0,2,2,2),5,(1,2,2,2)).
Here k is binary trivial multiplicity and m_i are GF(4) dimensions of the four nontrivial constituents. Their indices can be relabeled by changing basis of H; in particular put the unique no-short-orbit constituent first when there is one. The nontrivial constituents alone must have minimum binary distance at least nine. All their binary words are even, so in fact at least ten.

Use coordinates (x,y) in F3^2 on every regular orbit. The four nontrivial irreducible representations over GF(2) correspond to the linear forms x,y,x+y,x+2y, up to inverse characters. Encode a GF(4) symbol 0,1,omega,omega^2 as the even triple 000,011,110,101 respectively. On a regular orbit its binary bit at (x,y) is the indicated triple bit at the value of its linear form. On a short orbit of the matching stabilizer the symbol contributes the even triple itself; on other short orbits it vanishes. These are the irreducible submodules of the regular and quotient permutation modules, by the character decomposition of round 10. On any regular orbit a nonzero constituent symbol has weight six. Two different nonzero characters sum to weight four, because their linear forms are independent and their zero lines meet in exactly one point. A nonzero short-orbit symbol has weight two.

Translations independently on regular orbits commute with H. They induce independent nonzero GF(4) scalings on the first two constituents, since the first two forms are independent. The induced scalings of the other two constituents need not be independent, so those constituents are enumerated without this normalization. On each short orbit an independent translation realizes any scaling of its sole nontrivial constituent. All these coordinate permutations preserve the distance and orbit profile.

## 2. Two regular orbits
The first constituent has dimension one, no short coordinates, and must be nonzero on both regular orbits (one gives weight six). Normalize its line to (a,a), a in GF(4), by a regular translation.

Each other constituent has dimension two, with two regular coordinates and two short coordinates. Its projection to the regular coordinates is injective, because a word supported on the two shorts has weight at most four. By dimension it is surjective. Thus the two short symbols are linear forms in the two regular symbols a,b. For the unit regular words, both short symbols must be nonzero, because six plus two is less than nine. Consequently both coefficients of each short linear form are nonzero. Independent short translations normalize the coefficient of a to one. The words are exactly (a,b,a+r*b,a+s*b), with r,s in GF(4)^*. There are nine choices for each of the three constituents, giving 729 exhaustive normalized combinations.

Enumerate their mixed words using two 18-bit integers (regular coordinates and short coordinates). The nontrivial direct sum has GF(4) dimension seven, hence 16,384 words. Every combination contains a word of weight eight. two_regular.js stores an explicit message witness for each normalized parameter tuple; verify_witnesses.py independently regenerates the full parameter set and computes binary weights point by point on the regular orbits.

## 3. Three regular orbits
The first constituent has dimension two and no shorts; each other constituent has dimension two and one short. The projection of each onto the three regular coordinates is injective and has minimum block distance two, since a kernel word weighs at most two and a single regular symbol plus a short weighs at most eight. Thus every projection is the kernel of a parity check (1,h1,h2) with both h1,h2 nonzero. The first two parity checks can simultaneously be normalized to (1,1,1) by translations on the three regular orbits, as above. The other two parity checks each have nine choices.

For any pair of regular coordinates, there is a nonzero word of the first constituent supported on that pair. If another constituent has a word supported on that same regular pair and zero in its short position, their mixed word has weight 4+4=8. Therefore each short linear form must be nonzero on all three projective lines of the regular projection whose words have block weight two. The projective line of linear forms on a two-dimensional GF(4) space has five points; the three forbidden kernels are distinct, leaving exactly two allowed projective forms. Independent translations on each short orbit normalize their scalar. The exhaustive count is 1*2*18*18=648.

The nontrivial direct sum has GF(4) dimension eight and 65,536 words. Direct binary enumeration in three_regular.js finds weight six in 72 cases and weight eight in the other 576 (the recorded first witness, not necessarily the true minimum). The independent pointwise verifier verifies every witness and parameter tuple. No combination meets the required distance.

## 4. Four regular orbits
Each nontrivial constituent is a two-dimensional GF(4) code of length four with block distance at least two. Exhaustively generating the span of each pair of independent vectors in GF(4)^4, discarding codes of block distance one and merging duplicate subspaces, gives exactly 279 possibilities. Independent enumeration of all reduced-row-echelon generators confirms this count. Independent coordinate scalings partition these 279 possibilities into 15 orbits, as verified by complete orbit coverage. Use one representative for each of the first two constituents, and all 279 choices independently for each of the other two. This covers every code up to the permissible translations of Section 1; no independent scaling of all four constituents is assumed.

There are initially 15^2*279^2 = 17,514,225 indexed combinations. The exact search first tests every pair of constituents, requiring every nonzero sum to have binary weight at least ten. This is necessary because each pair is a subcode of C. It retains 140 pairs of the first two constituents. Among triples extending those pairs with the third constituent, 22,986 pass the pairwise checks, of which 6,480 pass the full triple check. For each passing triple, test the fourth constituent against all three individually, yielding 980,748 quadruples. For each, test all 65,536 words in the nontrivial direct sum, stopping when a word has weight below ten. Every quadruple is rejected; no candidate survives.

The primary implementation four_regular.js encodes binary words in two 18-bit masks, uses XOR and exact popcounts, and generates the constituent codes by spans. The independent verify_four.js generates the codes by RREF, verifies coordinate-scaling orbit coverage using only the three relative scales, encodes character assignments in separate bit fields, and computes weights from a pointwise character table. It reproduces all four search counts and zero surviving quadruples. Both searches completed without timeout. Pair and triple pruning rejects only subcodes containing an actual low-weight nonzero word. The encoding of the four characters is injective as a direct sum of distinct irreducible constituents, so a nonzero message cannot be discarded as a zero binary word.

## 5. Conclusion and reproduction
All three necessary H=C3^2 profiles are impossible. No cyclic subgroup of order nine exists by round 8. Every group of order nine is cyclic or elementary abelian; Sylow's theorem and the previous prime exclusions therefore give |A|=2^a*3^b with b<=1. No fixed constituent was needed in the exclusions.

Run node two_regular.js; node three_regular.js; python verify_witnesses.py; node four_regular.js; node verify_four.js. The first two scripts provide explicit low-weight message witnesses for every normalized case; the Python checker independently verifies them. The last two are separate exact exhaustive searches and report UNKNOWN if their deadlines are reached; the recorded runs completed in full. All scripts use only standard libraries. No claim of literature priority or unrestricted existence resolution is made. The order-two, order-three and order-six element restrictions from earlier rounds still apply; codes with no nontrivial automorphism are not excluded.
