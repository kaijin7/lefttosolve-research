# Sylow-three obstruction for a hypothetical binary [38,19,9] code

Target: https://lefttosolve.com/cs/p/lincode-q2-38-19
ChatGPT (GPT-6.2) + RDC. Continues rounds 4–9.

## Theorem
Let C be a binary linear [38,19,d>=9] code and A its coordinate-permutation automorphism group. Then
|A| = 2^a 3^b, with 0<=b<=2.
In particular, A contains no subgroup of order 27. If a Sylow 3-subgroup has order nine it must be elementary abelian.

For a subgroup H isomorphic to C3 x C3, only the following necessary orbit/constituent profiles remain. Let d be the number of singleton orbits, a the number of regular 9-orbits, b_i the number of 3-orbits with stabilizer the i-th order-three subgroup, k the dimension of the H-fixed code, and m_i the GF(4) dimension of the corresponding nontrivial constituent.
- d=2, a=4, (b_i)=(0,0,0,0), k=3, (m_i)=(2,2,2,2).
- d=2, a=3, (b_i)=(0,1,1,1), k=3, (m_i)=(2,2,2,2).
- d=2, a=2, (b_i)=(0,2,2,2), k=5, (m_i)=(1,2,2,2).
Indices may be permuted. These are necessary conditions, not assertions that the profiles occur.

## 1. Prior constraints and character dimensions
Rounds 4–6 imply that an order-three element has fixed-coordinate count f=8,5,2 with binary fixed-code dimension respectively 9,7,7. Round 8 excludes every element of order divisible by nine. Round 4 excludes primes >=5 in |A|. Thus a subgroup of order 27 would have exponent three.

For an elementary abelian group H of order 3^r, let P be the projective set of one-dimensional subgroups. Over GF(2) the trivial irreducible constituent has dimension one; nontrivial irreducibles have dimension two and are indexed by pairs of inverse GF(4) characters. Each such pair has the same index-three kernel. Maschke's theorem applies. Equivalently, extend scalars to GF(4), simultaneously diagonalize the commuting order-three operators, and pair inverse characters under the GF(2) Frobenius map.

Write k=dim C^H, N=(3^r-1)/2, and h=(3^(r-1)-1)/2. A nontrivial irreducible is fixed on h points of P; the trivial part is fixed on all N points. Therefore
sum_{L in P} dim C^L = 19 h + (N-h) k.
If x of the points L have eight fixed coordinates, this sum is also 7N+2x.

For r=2 we get k=(9+2x)/3, so x is 0 or 3, and k is 3 or 5. Every nontrivial character pair has kernel one of the four lines L_i. Write its multiplicity as m_i; then k+2m_i=dim C^{L_i}. This gives m_i=2 for all i when x=0; for x=3 it gives multiplicity two for the three points with eight fixed coordinates and one for the remaining point. Orbit counts obey 9a+3 sum_i b_i+d=38 and d+3b_i in {2,5,8}. In particular d is 2,5 or8. For x=0, d=5 would force every b_i=0 and 9a=33, impossible; d=8 is impossible. For d=2, b_i in {0,1} and sum b_i divisible by three, giving a=4 or3 as stated. For x=3, d=5 would give three b_i=1 and one b_i=0, requiring 9a=24; d=8 impossible. For d=2, three b_i=2 and the remaining b_i is zero or one; divisibility by three forces zero and a=2. This proves the rank-two profile list.

For r=3, the dimension formula yields k=(15+2x)/9, forcing x=6 among the 13 points of PG(2,3). Each projective line comes from an elementary abelian rank-two subgroup, so it meets the set X of eight-fixed-coordinate points in 0 or 3 points. Every point lies on four projective lines; hence the number of lines meeting X is 6*4/3=8. Each such line contains three pairs of X points, whereas each pair lies on exactly one line. This gives 24=binom(6,2)=15, contradiction. Thus no elementary abelian order-27 subgroup exists. The independent finite check in group_profiles.py enumerates all 1716 six-subsets and obtains zero.

## 2. Structure of a nonabelian exponent-three group of order 27
Suppose G has order 27, exponent three, and is nonabelian. The center Z(G) has order three (a cyclic central quotient would imply abelianity). Write Z(G)=<z> and G/Z(G) is elementary abelian of order nine. Pick x,y whose images form a basis, taking z=[x,y], so xy=zyx. Every group element is uniquely x^i y^j z^k with i,j,k modulo three. These relations give the usual nonabelian exponent-three group of order 27.

Split C into its z-fixed part F and the complementary constituent E, using 1+z+z^2. On E identify z with multiplication by omega in GF(4), where omega^2+omega+1=0. Every group element acts GF(4)-linearly on E. For any noncentral g, conjugation by an element of G sends g to zg or z^2g. Thus the eigenvalues 1,omega,omega^2 of g on E occur with equal multiplicity. In particular dim_GF2 E is divisible by six. The prior order-three restrictions say it is 10 or12; hence dim E=12, dim F=7, and every noncentral g fixes exactly four binary dimensions inside E.

The action on F factors through G/Z(G). A noncentral g has full fixed-code dimension 7 or9, so its fixed space inside F has dimension 3 or5. Directions in G/Z(G) correspond to its four order-three subgroups; fixed dimensions and fixed-coordinate counts are constant on the corresponding noncentral conjugacy classes (including inverse elements). If X of the four directions have fixed-code dimension 9 on C, the sum of fixed dimensions on F is 12+2X. By the rank-two character formula applied to the seven-dimensional module F, this is 7+3k0, where k0=dim C^G. Thus X=2 and k0=3. In the quotient decomposition of F the nontrivial GF(4) multiplicities are one on those two directions and zero on the other two.

## 3. Forced permutation action of G
The orbits have sizes 1,3,9,27. On a transitive orbit, the central element z either fixes all points or none. Its fixed-coordinate count is 2 or5 because its fixed-code dimension is 7. Every orbit where z is fixed-point-free has size 9 or27: stabilizers of index 1 or3 contain the commutator subgroup <z>. Hence 38 minus the fixed-coordinate count is divisible by nine, forcing exactly two fixed coordinates, both singleton G-orbits.

A 9-orbit where z is fixed-point-free has stabilizer a noncentral order-three subgroup. Such stabilizers are classified up to conjugacy by the four directions in G/Z(G): all lifts of a given direction are conjugate as subgroups. For a noncentral g the orbit contributes three fixed points exactly when the stabilizer direction agrees with its direction, zero otherwise. This follows from the coset fixed-point formula |C_G(g)| * |g^G intersect stabilizer| / |stabilizer| = 9/3=3 in the matching case. A regular 27-orbit contributes none. The two directions whose fixed-code dimension on C is 9 must each fix eight coordinates, hence require two matching 9-orbits apiece, beyond the two singleton points. They already account for all 36 remaining positions. Thus the permutation action has exactly four 9-orbits and two singletons. Two of the 9-orbits have stabilizer in each of two distinct directions.

Choose x,y generating those directions, and choose base points so the stabilizers are <x> on the first two orbits (A1,A2) and <y> on the other two (B1,B2). The explicit group and coset enumeration in group_profiles.py independently verifies these orbit types and the six possible choices of two directions (one profile up to relabeling).

## 4. Normalize the central nontrivial constituent
Use coset representatives y^j z^k on A-orbits, x^j z^k on B-orbits, where j,k are modulo three. Compress the even binary word on each z-triple (coordinate j, varying k) to one GF(4) symbol. Choose 1->011, omega->110, omega^2->101, so z rotates and acts as omega. On the three symbols of an A-orbit, x acts by D=diag(1,omega,omega^2) and y by the cyclic shift S defined by (Sv)_j=v_{j-1}. On B, x acts by S and y by D^{-1}. The Fourier transform T with entries T_{j,i}=omega^{-ji}, j,i in {0,1,2}, satisfies T D=S T and T S=D^{-1}T. It is invertible (distinct roots of unity, or explicit verification). Identify the B module with the A module by T.

The 12-dimensional binary E has dimension six over GF(4). In the common A representation on all four orbits, project onto each D eigenspace (polynomial projectors preserve E), and use S to identify the three eigenvalue subspaces. Thus E is determined by a single two-dimensional GF(4) coefficient code L of length four. More concretely each of the three coordinate rows belongs to L independently, and the B columns are transformed by T. This follows without any appeal to a character table.

If L contains a word supported on at most two blocks, multiplying its coefficients by any common nonzero vector v in GF(4)^3 gives 63 nonzero E words. On each occupied block the resulting symbols run bijectively over the 63 nonzero local vectors, also after T. The average physical binary weight of that block is 9*32/63; the average across at most two blocks is less than ten. Every E word has even weight and must have minimum weight at least ten, a contradiction. Thus L is a [4,2,3] MDS code, by Singleton.

The four projective generator columns are distinct. Row operations normalize them to (1,0),(0,1),(1,1),(1,t), with t=omega or omega^2, up to nonzero individual column scales. Central rotations z on each individual 9-orbit realize those scales and commute with the G action; they preserve F because F is fixed by z. Hence these scales may be removed. Every candidate E is now of the form
(v, w, T(v+w), T(v+t*w)), v,w in GF(4)^3.
Both t cases actually have pure binary minimum distance ten; that alone is insufficient for exclusion.

## 5. Mixed-word obstruction
The z-fixed F compresses to four blocks of three repeated binary bits plus two singletons. Its quotient nontrivial constituents (Section 2) are two GF(4) lines, one supported on the A-orbits and one on the B-orbits. Each line must be nonzero on both of its available blocks, since a single nonzero even compressed triple contributes just six physical binary positions. After choosing a scalar for the first block, the relative scalar can be any omega^r, r=0,1,2. In binary support terms, an even compressed triple s belongs to {0,011,101,110}, and the two paired supports are (s,rot^r(s)). Write K(r_A,r_B) for the sum of these two lines, with zero singletons. Every actual F contains such a K; no assumption about the remaining three-dimensional trivial constituent is required.

Enumerate the two values of t, and for each all nine choices (r_A,r_B). For each E compute all nonzero vectors (4095) and their exact support U on the 12 z-triples. There are 710 distinct supports in each case. If S is the support of a compressed K word, its sum with an E word has physical binary weight
3|S| + 2|U| - 4|S intersect U|.
For every t and every phase pair there is a word of weight eight. The Python support enumeration heisenberg.py excludes all 18 combinations. The independent JavaScript verifier verify_heisenberg.js uses actual binary length-nine masks, checks the Fourier intertwining identities, directly XORs K and E words, and provides an explicit weight-eight witness for each of the 18 cases in verified_heisenberg.json. This contradicts distance at least nine and excludes the nonabelian order-27 subgroup.

## 6. Conclusion and reproducibility
Any finite 3-group of order at least 27 has a subgroup of order 27 (standard subgroup existence for finite p-groups). No such subgroup is possible: exponent three follows from round 8, and the two group cases above are both excluded. By Sylow's theorem, the 3-adic valuation of |A| is at most two. Round 4 supplies the other prime exclusions. The result does not exclude C3 x C3 itself, order-six elements, arbitrary 2-groups or codes with trivial automorphism group.

Run python group_profiles.py; python heisenberg.py; node verify_heisenberg.js. No third-party dependencies or external input files are required. All enumerations are exact and complete, no deadline or unknown branch. The proof is conditional only on the earlier published round 4–6 and round 8 restrictions and the minimum-distance hypothesis. It is a scoped structural theorem, not a solution to the unrestricted existence problem or a claim of literature priority.
