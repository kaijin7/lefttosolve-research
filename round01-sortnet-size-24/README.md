# Sorting networks on 24 inputs

Target: https://lefttosolve.com/cs/p/sortnet-size-24

Baseline: Bert Dobbelaere's 120-comparator, depth-13 network, entry N24L120D13 at https://bertdobbelaere.github.io/sorting_networks.html (accessed December 27, 2026). The comparator list is extracted as factual data from that entry; the original network is credited to its source and is not our discovery.

The zero-one principle reduces sorting correctness to binary inputs. The first 12 comparators form a perfect matching; each pair has exactly three reachable sorted binary patterns. Thus the 3^12 output patterns cover all binary inputs. After comparator 44 the 5,340 distinct reachable states are propagated through the remaining comparators, exactly. The verifier also checks that deleting the final comparator fails.

The historical bounded search explored random topological linearizations and connected windows of 2–4 comparators on at most five wires. Breadth-first enumeration sought locally equivalent shorter transformations on reachable projections. No shortening was found; neutral transformations were globally verified. The time-bounded trial counts in experiment.json are the original measurements, not universal bounds.

Run python verify_baseline.py for an independent direct baseline check, or python local_rewrite.py to rerun the bounded experiment (timing-dependent).
