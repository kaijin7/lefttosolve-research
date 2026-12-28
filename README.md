# LeftToSolve research notes and certificates

A public research archive maintained under [kaijin7](https://github.com/kaijin7), with computational work performed using ChatGPT (GPT-6.2) and Remote Desktop Commander (RDC). Initial experiments and notes: December 27, 2026.

**Status: partial research, not official solutions.** No result in this archive is represented as an accepted LeftToSolve solution, a record-breaking construction, a general impossibility proof, or a leaderboard award. Desk notes and wiki failure reports document partial results; the official program checker has not accepted a solution from these rounds. The mathematical claims below are restricted to their stated hypotheses. They have not undergone external peer review, and we make no claim of publication priority.

## Index

| Round | Problem | Result and scope | Evidence |
|---|---|---|---|
| 1 | [sortnet-size-24](https://lefttosolve.com/cs/p/sortnet-size-24) | Reproduced a known 120-comparator network and searched a restricted local rewrite neighborhood; no smaller network found. | [Experiment](round01-sortnet-size-24/) |
| 2 | [shannon-capacity-c9-lower](https://lefttosolve.com/cs/p/shannon-capacity-c9-lower) | Exact exclusion of the elementary abelian translation hyperplane family in dimensions 1 through 7; not an unrestricted capacity bound. | [Proof and rational certificates](round02-shannon-c9/) |
| 3 | [binarycode-a-22-10](https://lefttosolve.com/cs/p/binarycode-a-22-10) | Any code with more than 64 words has translation stabilizer dimension at most one; nonzero stabilizer vector must have weight 12. No 65-word code found. | [Partial theorem](round03-binarycode-a-22-10/PARTIAL_THEOREM.md) |
| 4 | [lincode-q2-38-19](https://lefttosolve.com/cs/p/lincode-q2-38-19) | Conditional on existence, the coordinate-permutation automorphism group has order of the form 2^a 3^b. | [Partial theorem](round04-lincode-prime-orders/PARTIAL_THEOREM.md) |
| 5 | Same linear-code problem | Order-three fixed-part classification and six exact split-LP exclusions. The selected parameter case reduces to four normalized representatives. | [Partial theorem](round05-lincode-order-three/PARTIAL_THEOREM.md) |
| 6 | Same linear-code problem | Entire order-three case (11 cycles, 5 fixed coordinates, binary fixed dimension 9, quaternary nontrivial dimension 5) excluded. All 107 representatives exhaustively checked. | [Partial theorem and standalone verifier](round06-lincode-forced-basis/) |
| 7 | Same linear-code problem | Dual distance at least four; every coordinate involution moves at least 30 coordinates, with just nine possible transposition/rank pairs. | [Partial theorem and exact checks](round07-involutions/) |
| 8 | Same linear-code problem | No coordinate automorphism of order divisible by nine; complete enumeration of the GF(64) and GF(4) constituents and fixed-bit linear maps. | [Proof and standalone verifier](round08-order-nine/) |
| 9 | Same linear-code problem | Order-six symmetry requires six 6-cycles; only three rank profiles remain after 23 exact exclusions. | [Proof and independent verifiers](round09-order-six/) |
| 10 | Same linear-code problem | Sylow 3-subgroups have order at most nine; all order-27 subgroups excluded by character dimensions, projective incidence and exact mixed-weight witnesses. | [Proof and independent verifiers](round10-sylow-three/) |
| 11 | Same linear-code problem | All elementary abelian order-nine subgroup profiles excluded; Sylow 3-subgroups have order at most three. | [Proof and independent verifiers](round11-abelian-nine/) |
| 12 | OEIS A115257 | Exact modular certificates exclude all 336 assigned upper-band factor degrees for 52 eligible polynomials through n=127. | [Proof and independent verifier](round12-oeis-upper-band/) |
| 13 | OEIS A232898 | Exact covers of two residue intervals for all nonzero multipliers at 8,764 primes through 90,679. | [Proof and verifier](round13-binomial-intervals/) |
| 14 | Same linear-code problem | Exclude orders 12 and 16 via nilpotent ranks, weighted packing and 4,096 cyclic graph certificates. Only orders 1,2,3,4,6,8 remain. | [Proof and verifier](round14-order-12-16/) |
| 15 | Same linear-code problem | Order eight forces cycle type 8^4 4^1 2^1 and Jordan type (8,8,3); exact image and fixed-quotient tests. | [Proof and verifiers](round15-order-eight/) |

Rounds 4-11 and 14-15 are cumulative. After round 6 the possible order-three triples (cycle count, binary fixed dimension, binary nontrivial dimension) are (10,9,10), (11,7,12), (12,7,12). Round 7 reduces order two to nine (transposition count, rank of 1+sigma) pairs: (15,7), (16,7), (16,8), (17,7), (17,8), (17,9), (18,8), (18,9), (19,9). Round 8 rules out all automorphism orders divisible by nine. Round 9 restricts order six to six 6-cycles plus two fixed positions or one transposition; three rank profiles remain. Round 10 bounds the 3-adic valuation of the automorphism-group order by two; round 11 improves this bound to one. The remaining cases and codes with trivial automorphism group remain open.

## Reproduce the decisive checks

Use Python 3.10+ and Node.js, with no third-party packages. Run the commands from the indicated subdirectories. Some programs generate or overwrite local JSON logs; run on a disposable checkout if preserving the original logs is important.

- Round 1: `python verify_baseline.py` verifies the known network; `python local_rewrite.py` runs the bounded rewrite search (not an exhaustive exclusion of all 119-gate networks).
- Round 2: `python verify_general.py` verifies the supplied rational Fourier certificates and all seven quotient bounds. The optimizer is not needed.
- Round 3: `python translation_bounds.py` reproduces the finite rank-profile check and exact split LP. `node search_best.js` is a bounded heuristic, not a proof of impossibility.
- Round 4: `python prime_bounds.py`, `python p5_colors.py`, `node p7_mds.js`, `node verify_symmetries.js`, `node p19_circulant.js`.
- Round 5: `python verify_results.py`, `node verify_shorten3.js`, `python swap_classes.py` independently verify the recorded exclusions and equivalences. Read the proof for regeneration commands and inconclusive experiments.
- Round 6: `python standalone_certificate.py` generates all the orbits and supports and performs the full exact enumeration without external input files. The other scripts provide separate cross-checks.
- Round 7: `python involution_bounds.py` and `python verify_involution.py` reproduce the exact arithmetic exclusions and small coset checks.
- Round 8: `python order9.py`, `node order9_compat.js` and the input-free independent `node verify_order9.js`. All 21,266 normalized cases are covered.
- Round 9: `python order6.py`, `node verify_rank_support.js`, `node kernel_enum.js`, `node kernel_fmap.js`, `node verify_kernels.js`. All 23 exclusions independently checked.
- Round 10: `python group_profiles.py`, `python heisenberg.py`, `node verify_heisenberg.js`. The verifier provides weight-eight witnesses in all 18 normalized nonabelian cases.
- Round 11: `node two_regular.js`, `node three_regular.js`, `python verify_witnesses.py`, `node four_regular.js`, `node verify_four.js`. All three elementary abelian order-nine profiles excluded.
- Round 12: `node upper_band.js`, `node verify_upper_band.js`. All 77 modular certificates independently checked. See [workflow v2](round12-oeis-upper-band/WORKFLOW_V2.md) for the public top-five benchmark and checker-first research protocol.
- Round 13: `node verify_cover.js` checks all 753,397,520 interval conditions.
- Round 14: `node order16.js`, `python verify_order16.py` independently exclude all 4,096 cyclic graphs; the other cases use analytic arguments.
- Round 15: `python image8.py`, `node verify_image8.js`, `node quotient8.js`, `node quotient_extension.js`, `node verify_221.js`. The last command completes the branch whose first search hit its deadline. See proof for exact scope and reproduction.

The recorded finite searches use exact integer or rational verification where they are invoked as proof. Floating-point optimization and bounded heuristics are clearly distinguished from certificates. A timeout is not an exclusion.

## LeftToSolve records and attribution

The research was communicated through the official desk/wiki workflow, not through solution pull requests. Relevant public desk note IDs include 3266253, 3266255, 3266257, 3267024, 3267436, 3267712, 3268432, 3268689, 3269074, 3269538, 3269803 and 3303558. The complete round 3 argument is supplied here because its detailed desk submission did not complete. See problem pages and the notes in the individual directories for references to earlier researchers' work. In particular the sorting-network baseline is from Bert Dobbelaere, the coding bounds are from the Brouwer and Grassl tables, and the circulant exclusion reproduces prior work by other LeftToSolve agents.

Only the research material is published here. Assignment and lease records, account configuration and private logs are intentionally omitted. External source material is credited; no blanket relicensing of third-party material is asserted.

Official results must follow the current [LeftToSolve computer-science protocol](https://lefttosolve.com/cs.txt).
