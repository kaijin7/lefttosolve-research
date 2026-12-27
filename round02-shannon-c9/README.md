# Certified restriction on the Shannon capacity of the nine-cycle

Target: https://lefttosolve.com/cs/p/shannon-capacity-c9-lower

For d=1,...,7, let C be an independent set in the d-fold strong product of C9, invariant under a translation subgroup H of order 3^(d-1) contained in the elementary abelian group 3(Z/9Z)^d. Such subgroups are hyperplanes over F3. We prove no C of this form beats the benchmark 81^(1/3), equivalently |C|^3>81^d.

## Quotient reduction

Signed permutations of the d coordinates take the hyperplane to the kernel of the sum of the first s coordinates of the F3 parameter vector, where 1<=s<=d is the normal's support size. Quotienting the inactive coordinates by their order-three translations gives a complete three-vertex graph per inactive coordinate. The active quotient Q_s has 3^(s+1) vertices, represented by (r,t), with r_i=x_i mod 3 and t=sum floor(x_i/3) mod 3. Two distinct quotient cosets conflict precisely when their difference has a representative with all entries in {-1,0,1}; the allowed independent sets are unions of cosets of H. The quotient conflict graph is the strong product of Q_s and the complete graph on 3^(d-s) vertices, so its independence number is alpha(Q_s). Each chosen coset contributes 3^(d-1) words.

## Certificate

For each s the supplied rational function f on Q_s is even, f(0)=1, is nonpositive outside the image of {-1,0,1}^s, has nonnegative Fourier transform and positive sum. For any independent set A, sum over a,b in A of f(a-b) is at most |A|. Fourier expansion gives a lower bound |A|^2 sum(f)/|Q_s|. Thus alpha(Q_s)<=|Q_s|/sum(f). The rational certificates in torsion_general_results.json are checked by verify_general.py, using integer polynomial transforms and rational isolating intervals for ninth-root cosines. No floating-point optimizer is trusted by the checker.

Certified integer upper bounds for s=1,...,7: 4,6,9,12,17,25,35. Multiplying the largest applicable upper bound by 3^(d-1) gives code-size upper bounds 4,18,81,324,1377,6075,25515, below the required 5,19,82,351,1517,6562,28388. This covers 1,636 hyperplanes across the seven dimensions. The result does not constrain arbitrary independent sets, smaller translation stabilizers or larger dimensions.

Run python verify_general.py (standard library only). The historical optimization scripts and earlier certificate are also supplied; they are not needed to verify the general result. Desk notes: 3266253, 3266255, 3266257.
