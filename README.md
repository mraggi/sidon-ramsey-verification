# Verification code for "Bounds for Sidon-Ramsey and van der Waerden numbers"

Edgardo Roldán, Miguel Raggi and Tania Garibay.

This repository contains what a referee needs to check the explicit examples and finite computations of the paper, and, in `search/`, the programs of the exact search of Section 5.5, so that its runs (including the negative results) can be repeated. The checks use Python's standard library (3.9 or later); the upper-bound checks also need a C++17 compiler with OpenMP. All arithmetic in the checks is exact (integers or rationals), and no solver, SAT or floating-point computation is involved.

The verifications have not been formalized in a proof assistant. Section, table and figure numbers refer to the version of the paper of 2026-11-28.

## Additional result for eight colours

SR(8) = 83 was obtained independently by two people after our paper appeared: **Maksim Rakhmanov**, who communicated it to us on 11 December 2026, and **Scott Stevens** ([@scottstevens](https://github.com/scottstevens)), who contributed the supplement in `sr8/` in [pull request #1](https://github.com/mraggi/sidon-ramsey-verification/pull/1) on 14 December 2026. Both partitions of `[82]` in `sr8/partitions.json` come from Stevens's search; partition B coincides, up to reflection and the order of the classes, with the partition of `[82]` in Rakhmanov's note. The proof and programs in `sr8/` are Stevens's.

The separate [SR(8) supplement](sr8/README.md) includes these two partitions of `[82]`, a weighted exact cover search and a [computer-assisted proof](sr8/proof.pdf) of SR(8) = 83. Run `python3 verify_sr8.py` for the witnesses or `python3 verify_sr8.py --upper` for the full verification. The original Table 1 data and verification commands below are preserved.

## What is checked, and how to run it

| Command | What it checks | Time |
|---|---|---|
| `python3 verify.py --lower-only` | Each partition in `lower_partitions.json` (the Sidon-Ramsey lower bounds SR(8) to SR(20) of Table 1): it partitions `[1, n]` into at most `k` parts, each part has all pair sums distinct and all positive differences distinct, and its SHA-256 matches the stored one. | seconds |
| `python3 verify_windows.py` | The periodic-window bounds in `windows.json` (Singer and Ruzsa constructions): the classes are Sidon modulo `v` and partition `Z_v`, and the colouring of `[v+m]` they induce has Sidon classes. Prints SR(k) >= v+m+1 for every row. | under a second |
| `python3 check_windows_max.py` | For every row of `windows.json`, that `m` is the longest window over all affine images `x -> u*x + t`, and that it is at least the length `m_0` guaranteed by the averaging bound, Proposition 3.8 (the columns of the table of windows that `verify_windows.py` does not check). | about 40 seconds |
| `python3 vdw/verify.py` | The van der Waerden colourings in `vdw/certificates.json` have no monochromatic 3-term progression; the two covers of `Z_19` and `Z_37`; their products with Heule's colourings of `[170]` and `[75]` are the stored colourings of `[3230]` and `[2775]`; the facts about `Z_19` and `Z_27` used in the paper; and `r_3(Z_q)` for `q <= 20`. Ends with `ALL OK`. | under a second |
| `python3 verify.py --threads N` | Everything in the first row, plus the upper bound SR(9) <= 109: regenerates the complete lists of 13- and 14-element Sidon subsets of `[109]` and the four lists of 12-element subsets needed in the proof (C++ program `enumerate_sums.cpp`), and checks the integer weights in `certificates.json` against every set of the family, the disjoint pairs and the reflection identities. Intermediate files go in `verification/` (not tracked). | about two minutes on a 24-core machine |
| `python3 check_tiling108.py` | The fractional tiling of `[108]` by 108 twelve-element Sidon sets with rational weights (`tiling108.json`), which shows why the weight method stops at 109 (Section 4.6). | under a second |
| `python3 verify_upper.py --threads N` | The upper bounds SR(10) <= 132, SR(11) <= 158 and SR(12) <= 185 (Theorem 1.1; Sections 4.2 and 4.5). Lists the Golomb rulers the proof needs with the C++ program `rulers.cpp`, which first proves the optimal lengths g_3, ..., g_12 it uses to prune and gets g_13, ..., g_16 as the shortest rulers of its lists. Checks that no four of the 15-element Sidon subsets of `[158]` and no five of the 16-element ones of `[185]` are pairwise disjoint. Checks the 142 signed-weight certificates in `certificates_sr10.json` against every 13-element Sidon set inside each complement (C++ program `sets_inside.cpp`). With `--g17` it also shows that no 17-mark ruler has length at most 184 (otherwise g_17 = 199 is taken from the literature); with `--exhaustive` it also searches the 142 complements exhaustively (`exact_cover.cpp`), after a positive control on the partition of `[102]`. | about 10 minutes on a 24-core Intel Core i9-14900KF; 11 with `--g17`, about 30 with `--exhaustive` |
| `python3 verify_examples.py` | The small examples, figures and numbers stated in passing in the paper: the worked examples of Sections 1-6 (rulers, the Singer partition of `Z_7`, the Ruzsa partition of `Z_20`, the window read past one period, the weights on `[8]` and the exact value 12/7 of their linear program, the 156 five-element Sidon subsets of `[15]` and their double cover, the extension-and-repair example, Kim's product with q = 3), exhaustive checks of SR(2) = 8, SR(3) = 15 and g_2, ..., g_6, the ruler-bound arithmetic of Table 1, formula (7) for the change in the number of conflicts, and the counting remarks of Section 6.1. Ends with `ALL OK`. | under a second |
| `g++ -O2 -std=c++17 vdw/r3_cyclic.cpp -o r3 && ./r3 lo hi` | Exhaustive computation of `r_3(Z_q)` for `lo <= q <= hi` (the values for `21 <= q <= 44` are stored in `vdw/r3_cyclic.json`). | seconds |

## Files

- `verify.py`, `enumerate_sums.cpp`: the upper bound SR(9) <= 109 and the lower-bound partitions.
- `certificates.json`: integer weights (with their common denominator) and the six 13-element sets (`large_sets`) used in the upper-bound proof.
- `lower_partitions.json`: the verified partitions reported in Table 1 of the original paper.
- `windows.json`, `verify_windows.py`, `check_windows_max.py`: periodic-window bounds for more colours, and the maximality of each window.
- `tiling108.json`, `check_tiling108.py`: the fractional tiling of `[108]`.
- `verify_examples.py`: the small examples and figures of the paper.
- `verify_upper.py`, `rulers.cpp`, `sets_inside.cpp`, `exact_cover.cpp`, `certificates_sr10.json`: the upper bounds for ten, eleven and twelve colours.
- `search/`: the exact search for `[81]` and `[102]`, with build commands, positive controls and the commands of the runs (see `search/README.md`).
- `vdw/`: van der Waerden colourings (`certificates.json`), the covers of `Z_19` and `Z_37`, Heule's certificates (`heule_W_5_3_170.cert`, `heule_W_4_3_37.cert`) and the `r_3(Z_q)` computation.

## Notes

- The partitions are witnesses: they can be checked regardless of whether the randomized searches that found them can be replayed. The fields `checkpoint` and `parent` in `lower_partitions.json` give the names of the files they came from in the authors' search runs (directories removed); they are provenance only and the verifier does not read them.
- Heule's colourings come from his repository, cited in the paper.

## Reference machine

The two-minute figure for `verify.py` is for a 24-core Intel Core Ultra 9 285K; the figures for `verify_upper.py` are for a 24-core Intel Core i9-14900KF.

## Acknowledgments

This work was supported by UNAM-PAPIIT project IN114726.

## License

MIT (see `LICENSE`), covering the code and the data files. The colourings of Heule (`vdw/heule_*.cert`) are his, from the repository cited in the paper.
