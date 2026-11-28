"""Check the small examples, figures and other small facts stated in the paper.

    python3 verify_examples.py        # from the repository root; Python standard library only

The other programs of this repository check the theorems. This one checks the small facts the
paper uses to explain them: the worked examples, the figures, and a few numbers stated in passing.
All arithmetic is exact (integers and fractions). Each check prints one line; the program ends with
ALL OK, or exits with status 1 after listing the checks that failed.

Section numbers refer to the version of the paper of 2026-11-28.
"""

from __future__ import annotations

import itertools
import json
import random
import sys
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAILED: list[str] = []


def check(name: str, cond: bool) -> None:
    print(("ok    " if cond else "FAIL  ") + name)
    if not cond:
        FAILED.append(name)


# ---------------------------------------------------------------------------------------------
# Basic notions


def pair_sums(A, mod=None):
    """The sums a+b with a <= b, as a list (reduced modulo `mod` if given)."""
    A = sorted(A)
    out = [a + b for i, a in enumerate(A) for b in A[i:]]
    return [s % mod for s in out] if mod else out


def is_sidon(A, mod=None) -> bool:
    s = pair_sums(A, mod)
    return len(s) == len(set(s))


def differences_distinct(A) -> bool:
    A = sorted(A)
    d = [b - a for i, a in enumerate(A) for b in A[i + 1:]]
    return len(d) == len(set(d))


def conflicts(A) -> int:
    """Number of equalities a+b = a'+b' between two different pairs of A (pairs with a <= b)."""
    return sum(c * (c - 1) // 2 for c in Counter(pair_sums(A)).values())


def is_partition(classes, ground) -> bool:
    flat = [x for c in classes for x in c]
    return len(flat) == len(set(flat)) and set(flat) == set(ground)


def sidon_subsets(ground, size):
    return [S for S in itertools.combinations(sorted(ground), size) if is_sidon(S)]


def has_sidon_partition(n: int, k: int) -> bool:
    """Exhaustive search: can [n] be split into k Sidon sets? (Points in increasing order; a new
    class is opened only in the first empty slot, which removes the symmetry between classes.)"""
    sums = [set() for _ in range(k)]
    members = [[] for _ in range(k)]

    def place(x: int) -> bool:
        if x > n:
            return True
        opened = False
        for j in range(k):
            if not members[j]:
                if opened:
                    break
                opened = True
            new = [x + a for a in members[j]] + [2 * x]
            if any(s in sums[j] for s in new) or len(set(new)) < len(new):
                continue
            members[j].append(x)
            sums[j].update(new)
            if place(x + 1):
                return True
            members[j].pop()
            sums[j].difference_update(new)
        return False

    return place(1)


def shortest_ruler(r: int) -> int:
    """g_r, the shortest length of a Golomb ruler with r marks, by exhaustive search."""
    length = r - 1
    while True:
        for inner in itertools.combinations(range(1, length), r - 2):
            if differences_distinct((0,) + inner + (length,)):
                return length
        length += 1


def progression_free_mod(A, q: int) -> bool:
    S = set(a % q for a in A)
    return not any(x in S and (x + d) % q in S and (x + 2 * d) % q in S
                   for x in range(q) for d in range(1, q))


def valid_vdw(col) -> bool:
    """No monochromatic x, x+d, x+2d (d >= 1) in the coloring col[0..n-1]."""
    n = len(col)
    return not any(col[x] == col[x + d] == col[x + 2 * d]
                   for x in range(n) for d in range(1, (n - 1 - x) // 2 + 1))


# ---------------------------------------------------------------------------------------------


def section1() -> None:
    print("\n# Section 1: introduction")
    A = [1, 2, 5, 7]
    check("{1,2,5,7} is a Sidon set with sums 2,3,4,6,7,8,9,10,12,14",
          is_sidon(A) and sorted(pair_sums(A)) == [2, 3, 4, 6, 7, 8, 9, 10, 12, 14])
    check("the differences of {1,2,5,7} are 1,...,6, each once (Figure 1)",
          sorted(b - a for a, b in itertools.combinations(A, 2)) == [1, 2, 3, 4, 5, 6])
    check("{1,2,3} is not a Sidon set: 1+3 = 2+2", not is_sidon([1, 2, 3]))
    check("Sidon (distinct sums) <=> distinct differences, for all subsets of [12]",
          all(is_sidon(S) == differences_distinct(S)
              for r in range(13) for S in itertools.combinations(range(1, 13), r)))
    check("SR(1) = 3: [2] is a Sidon set and [3] is not",
          is_sidon([1, 2]) and not is_sidon([1, 2, 3]))
    dark, white = [1, 2, 5, 7], [3, 4, 6]
    check("{1,2,5,7} u {3,4,6} is a Sidon 2-partition of [7] (Figure 2)",
          is_partition([dark, white], range(1, 8)) and is_sidon(dark) and is_sidon(white))
    check("8 fits in neither class: 1+8 = 2+7 and 4+8 = 6+6 (Figure 2)",
          1 + 8 == 2 + 7 and 4 + 8 == 6 + 6
          and not is_sidon(dark + [8]) and not is_sidon(white + [8]))
    check("SR(2) = 8: [7] has a Sidon 2-partition and [8] has none (exhaustive)",
          has_sidon_partition(7, 2) and not has_sidon_partition(8, 2))
    check("SR(3) = 15: [14] has a Sidon 3-partition and [15] has none (exhaustive)",
          has_sidon_partition(14, 3) and not has_sidon_partition(15, 3))

    # Notes of Section 1: the upper bounds of Table 1 for k >= 10 from the ruler bound
    # g_{M+1} > kM  =>  SR(k) <= kM + 1, with the smallest such M. Optimal ruler lengths from
    # the literature (Dimitromanolakis, Table 2.1, and the OGR-24/25/27 projects).
    g = {13: 106, 14: 127, 15: 151, 16: 177, 17: 199, 18: 216, 19: 246, 20: 283, 21: 333,
         22: 356, 23: 372, 24: 425, 25: 480, 26: 492, 27: 553}
    table1 = {10: 141, 11: 166, 12: 193, 13: 235, 14: 267, 15: 301, 16: 321, 17: 392,
              18: 415, 19: 457, 20: 521}
    stated_M = {12: 16, 13: 18, 14: 19, 15: 20, 16: 20, 17: 23, 18: 23, 19: 24, 20: 26}
    ok = True
    for k, bound in table1.items():
        M = min(M for M in range(12, 27) if g[M + 1] > k * M)
        ok &= (k * M + 1 == bound) and stated_M.get(k, M) == M
    check("ruler bound: the smallest M with g_{M+1} > kM gives the upper bounds of Table 1 "
          "for k >= 13 and the previous ones 141, 166, 193 for k = 10, 11, 12", ok)


def section2() -> None:
    print("\n# Section 2: basic tools")
    gs = [shortest_ruler(r) for r in range(2, 7)]
    check("g_2, ..., g_6 = 1, 3, 6, 11, 17", gs == [1, 3, 6, 11, 17])
    check("{1,2,5} is a Sidon set, but modulo 6: 2+2 = 5+5",
          is_sidon([1, 2, 5]) and (2 + 2) % 6 == (5 + 5) % 6 and not is_sidon([1, 2, 5], 6))
    check("Figure 3: sizes 13,12,...,12 add up to 109, and 9*13 - 109 = 8",
          13 + 8 * 12 == 109 and 9 * 13 - 109 == 8)
    check("Example 2.1: no 5-element Sidon subset of [8]; slack 2*4 - 8 = 0",
          not sidon_subsets(range(1, 9), 5) and 2 * 4 - 8 == 0)


def section3() -> None:
    print("\n# Section 3: cyclic partitions")
    # Perfect difference sets
    def perfect(D, v):
        diffs = [(a - b) % v for a in D for b in D if a != b]
        return sorted(diffs) == list(range(1, v))

    D = [1, 2, 4]
    check("{1,2,4} is a perfect difference set modulo 7 (differences 1,...,6 once each)",
          perfect(D, 7))
    check("Example 3.3: D-1, D-2, D-4 = {0,1,3}, {0,2,6}, {0,4,5}",
          [sorted((a - d) % 7 for a in D) for d in D] == [[0, 1, 3], [0, 2, 6], [0, 4, 5]])
    P7 = [[0, 1, 3], [2, 6], [4, 5]]
    check("{0,1,3} u {2,6} u {4,5} partitions Z_7 into sets that are Sidon modulo 7",
          is_partition(P7, range(7)) and all(is_sidon(c, 7) for c in P7))
    P7i = [[1, 3, 7], [2, 6], [4, 5]]
    check("{1,3,7} u {2,6} u {4,5} is a Sidon 3-partition of [7]",
          is_partition(P7i, range(1, 8)) and all(is_sidon(c) for c in P7i))
    check("{0,1,3,9} is a perfect difference set modulo 13", perfect([0, 1, 3, 9], 13))

    # Ruzsa, p = 5, g = 2 (Figure 4 and Example 3.5)
    p, g = 5, 2
    check("the powers of 2 modulo 5 are 1, 2, 4, 3", [pow(g, j, p) for j in range(p - 1)] == [1, 2, 4, 3])
    crt = {(n % 4, n % 5): n for n in range(20)}
    rows = {0: [0, 16, 12, 8, 4], 1: [5, 1, 17, 13, 9], 2: [10, 6, 2, 18, 14], 3: [15, 11, 7, 3, 19]}
    check("Figure 4: the number in cell (j, y) is the n in Z_20 with n = j mod 4, n = y mod 5",
          all(crt[(j, y)] == rows[j][y] for j in range(4) for y in range(5)))
    R = sorted(crt[(j, pow(g, j, p))] for j in range(p - 1))
    R1 = sorted(crt[(j, (pow(g, j, p) + 1) % p)] for j in range(p - 1))
    check("Figure 4: R = {3,14,16,17} and R+(0,1) = {10,12,13,19}",
          R == [3, 14, 16, 17] and R1 == [10, 12, 13, 19])
    check("Example 3.5: the sums of R modulo 20 are 6,17,19,0,8,10,11,12,13,14, all different",
          pair_sums(R, 20) == [6, 17, 19, 0, 8, 10, 11, 12, 13, 14] and is_sidon(R, 20))
    shifts = [crt[(0, i)] for i in range(5)]
    trans = [sorted((r + t) % 20 for r in R) for t in shifts]
    check("Example 3.5: translating by (0,i) adds 0, 16, 12, 8, 4", shifts == [0, 16, 12, 8, 4])
    check("Example 3.5: the translates are {3,14,16,17}, {0,1,7,18}, {2,4,5,11}, {6,8,9,15}, "
          "{10,12,13,19}, and partition Z_20",
          sorted(trans) == sorted([[3, 14, 16, 17], [0, 1, 7, 18], [2, 4, 5, 11], [6, 8, 9, 15],
                                   [10, 12, 13, 19]]) and is_partition(trans, range(20)))
    read = [sorted(x if x else 20 for x in c) for c in trans]
    check("Example 3.5: reading 0 as 20 gives a Sidon 5-partition of [20]",
          is_partition(read, range(1, 21)) and all(is_sidon(c) for c in read))

    def primitive_root(p):
        return next(g for g in range(2, p) if len({pow(g, j, p) for j in range(p - 1)}) == p - 1)

    ok = True
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        g = primitive_root(p)
        Rp = [(j, pow(g, j, p)) for j in range(p - 1)]
        sums = [((a[0] + b[0]) % (p - 1), (a[1] + b[1]) % p) for i, a in enumerate(Rp) for b in Rp[i:]]
        cells = [((j, (y + i) % p)) for i in range(p) for j, y in Rp]
        ok &= len(sums) == len(set(sums)) and len(set(cells)) == p * (p - 1)
    check("Lemma 3.4 (Ruzsa) for p <= 31: R is Sidon and its p translates partition the grid", ok)

    # Reading past one period (Example 3.6, Figure 5)
    def read_window(partition, v, s, N):
        cls = {x: j for j, c in enumerate(partition) for x in c}
        out = [[] for _ in partition]
        for x in range(1, N + 1):
            out[cls[(x + s - 1) % v]].append(x)
        return out

    W = read_window(P7, 7, 2, 10)
    check("Example 3.6: reading from s=2 for 10 steps gives {2,6,7,9} u {1,5,8} u {3,4,10}",
          sorted(map(sorted, W)) == sorted([[2, 6, 7, 9], [1, 5, 8], [3, 4, 10]]))
    check("Example 3.6: the window residues 2,3,4 lie in different classes, and the result is "
          "a Sidon 3-partition of [10]",
          len({next(j for j, c in enumerate(P7) if r in c) for r in (2, 3, 4)}) == 3
          and all(is_sidon(c) for c in W))
    W0 = read_window(P7, 7, 0, 10)
    check("Example 3.6: reading from s=0 gives the class {1,2,4,8,9}, which has 2-1 = 9-8",
          [1, 2, 4, 8, 9] in W0 and not is_sidon([1, 2, 4, 8, 9]))

    # Lemma 3.7 on every reading of some small cyclic partitions, in both directions
    def singer_partition(D, v):
        trans = [sorted((a - d) % v for a in D) for d in D]
        return [trans[0]] + [[x for x in t if x != 0] for t in trans[1:]]

    ok = True
    for D, v in [([1, 2, 4], 7), ([0, 1, 3, 9], 13), ([0, 1, 4, 14, 16], 21)]:
        P = singer_partition(D, v)
        assert is_partition(P, range(v)) and all(is_sidon(c, v) for c in P)
        cls = {x: j for j, c in enumerate(P) for x in c}
        for s in range(v):
            for m in range(1, len(P) + 2):
                window = [(s + i) % v for i in range(m)]
                distinct = len({cls[r] for r in window}) == m
                sidon = all(is_sidon(c) for c in read_window(P, v, s, v + m))
                ok &= (not distinct) or sidon
    check("Lemma 3.7 on all windows of the Singer partitions of Z_7, Z_13, Z_21: if the window "
          "residues lie in different classes, the reading of [v+m] is a Sidon partition", ok)

    def phi(n):
        return sum(1 for u in range(1, n + 1) if gcd(u, n) == 1)

    check("v*phi(v) = 39312, 93942, 96012 for v = 273, 307, 381 (q = 16, 17, 19)",
          [v * phi(v) for v in (273, 307, 381)] == [39312, 93942, 96012])


def section4() -> None:
    print("\n# Section 4: upper bounds")
    # Proposition 4.1
    no1 = sidon_subsets(range(2, 9), 4)
    check("Proposition 4.1: the 4-element Sidon subsets of {2,...,8} are {2,3,6,8} and {2,4,7,8}",
          no1 == [(2, 3, 6, 8), (2, 4, 7, 8)])
    rulers = [(0, a, b, 6) for a, b in itertools.combinations(range(1, 6), 2)
              if differences_distinct((0, a, b, 6))]
    check("Proposition 4.1: of the ten rulers {0,a,b,6}, only {0,1,4,6} and {0,2,5,6} are Golomb",
          rulers == [(0, 1, 4, 6), (0, 2, 5, 6)])
    check("Proposition 4.1: the complements {1,4,5,7} and {1,3,5,6} are not Sidon "
          "(1+7 = 4+4, 1+5 = 3+3)",
          not is_sidon([1, 4, 5, 7]) and not is_sidon([1, 3, 5, 6]) and 1 + 7 == 8 and 1 + 5 == 6)

    # Example 4.3: weights on [8]
    fam8 = sidon_subsets(range(1, 9), 4)
    listed = {(1, 2, 4, 8): 8, (1, 2, 5, 7): 7, (1, 2, 6, 8): 9, (1, 3, 4, 8): 7, (1, 3, 6, 7): 7,
              (1, 3, 7, 8): 9, (1, 5, 6, 8): 7, (1, 5, 7, 8): 8, (2, 3, 6, 8): 7, (2, 4, 7, 8): 7}
    w = dict(zip(range(1, 9), [3, 2, 1, 0, 0, 1, 2, 3]))
    check("Example 4.3: [8] has exactly the ten 4-element Sidon subsets listed, with the listed "
          "weights, all at least 7, and total weight 12",
          sorted(fam8) == sorted(listed) and all(sum(w[x] for x in S) == listed[S] for S in fam8)
          and min(listed.values()) == 7 and sum(w.values()) == 12)
    primal = {x: Fraction(w[x], 7) for x in w}
    packing = {(1, 2, 5, 7): Fraction(2, 7), (1, 3, 4, 8): Fraction(1, 7), (1, 3, 6, 7): Fraction(3, 7),
               (1, 5, 6, 8): Fraction(1, 7), (2, 3, 6, 8): Fraction(3, 7), (2, 4, 7, 8): Fraction(2, 7)}
    check("Section 4.3: the weights divided by 7 cover every member at least once, total 12/7",
          all(sum(primal[x] for x in S) >= 1 for S in fam8) and sum(primal.values()) == Fraction(12, 7))
    check("Section 4.3: the stated fractional packing covers each point at most once, total 12/7 "
          "(so tau* = 12/7 by weak duality)",
          set(packing) <= set(fam8)
          and all(sum(y for S, y in packing.items() if x in S) <= 1 for x in range(1, 9))
          and sum(packing.values()) == Fraction(12, 7))
    ws = dict(zip(range(1, 9), [5, 1, -3, -7, -7, -3, 1, 5]))
    check("Example 4.4: the weights 5,1,-3,-7,-7,-3,1,5 are 4w-7, give every 4-element Sidon "
          "subset of [8] weight >= 0, and total -8",
          all(ws[x] == 4 * w[x] - 7 for x in w) and all(sum(ws[x] for x in S) >= 0 for S in fam8)
          and sum(ws.values()) == -8)

    # Example 4.5 and Figure 6: [15]
    fam15 = sidon_subsets(range(1, 16), 5)
    check("Example 4.5: [15] has 156 five-element Sidon subsets and no six-element one",
          len(fam15) == 156 and not sidon_subsets(range(1, 16), 6))
    masks = [sum(1 << x for x in S) for S in fam15]
    three = any(a & b == 0 and a & c == 0 and b & c == 0
                for a, b, c in itertools.combinations(masks, 3))
    check("Example 4.5: no three of them are pairwise disjoint", not three)
    six = [[1, 5, 10, 11, 13], [3, 5, 6, 11, 15], [1, 8, 9, 12, 14], [2, 4, 7, 8, 15],
           [2, 4, 9, 10, 13], [3, 6, 7, 12, 14]]
    count = Counter(x for S in six for x in S)
    check("Figure 6: the six sets are Sidon, cover each point of [15] exactly twice, and "
          "S1/S2, S3/S4, S5/S6 are mirror images under x -> 16-x",
          all(is_sidon(S) for S in six) and all(count[x] == 2 for x in range(1, 16))
          and len(count) == 15
          and all(sorted(16 - x for x in six[i]) == sorted(six[i + 1]) for i in (0, 2, 4)))

    # Section 4.7: the z-certificate implies the condition of Lemma 4.2(b)
    rng = random.Random(1)
    ok = True
    for _ in range(2000):
        vals = [rng.randint(-20, 20) for _ in range(rng.randint(1, 12))]
        f = rng.randint(0, len(vals))
        smallest = sum(sorted(vals)[:f])
        bounds = [f * z - sum(max(0, z - x) for x in vals) for z in range(-25, 26)]
        best_z = sorted(vals)[f - 1] if f else None
        ok &= max(bounds) <= smallest
        if f:
            ok &= f * best_z - sum(max(0, best_z - x) for x in vals) == smallest
    check("Section 4.7: f*z - sum max(0, z - w(x)) never exceeds the sum of the f smallest "
          "weights, with equality for z the f-th smallest (random tests)", ok)


def section5() -> None:
    print("\n# Section 5: computer search")
    dark, white = [1, 2, 5, 7], [3, 4, 6, 8]
    check("Section 5.1: {1,2,5,7} u {3,4,6,8} has exactly one conflict, 4+8 = 6+6",
          conflicts(dark) + conflicts(white) == 1 and 4 + 8 == 6 + 6)

    # Formula (7) for the change in the number of conflicts, against recounting
    rng = random.Random(2)
    ok = True
    for _ in range(3000):
        N, k = rng.randint(2, 30), rng.randint(2, 5)
        col = [rng.randrange(k) for _ in range(N + 1)]
        cls = [[x for x in range(1, N + 1) if col[x] == j] for j in range(k)]
        x = rng.randint(1, N)
        i = col[x]
        j = rng.choice([c for c in range(k) if c != i])
        nu = [Counter(pair_sums(c)) for c in cls]
        delta = (-sum(nu[i][x + a] - 1 for a in cls[i]) + nu[j][2 * x]
                 + sum(nu[j][x + b] for b in cls[j]))
        before = sum(conflicts(c) for c in cls)
        after_cls = [list(c) for c in cls]
        after_cls[i].remove(x)
        after_cls[j].append(x)
        ok &= sum(conflicts(c) for c in after_cls) - before == delta
    check("Section 5.1: formula (7) for Delta C agrees with recounting (random tests)", ok)

    # Figure 8: extension and repair
    P = [[1, 2, 5, 7], [3, 8, 9, 12], [4, 6, 10, 11]]
    check("Figure 8: {1,2,5,7} u {3,8,9,12} u {4,6,10,11} is a Sidon 3-partition of [12]",
          is_partition(P, range(1, 13)) and all(is_sidon(c) for c in P))
    added = [conflicts(c + [13]) for c in P]
    check("Figure 8: adding 13 creates 1, 2 and 1 conflicts in the three classes "
          "(1+13 = 7+7; 3+13 = 8+8 and 8+13 = 9+12; 4+13 = 6+11)",
          added == [1, 2, 1] and 1 + 13 == 7 + 7 and 3 + 13 == 8 + 8 and 8 + 13 == 9 + 12
          and 4 + 13 == 6 + 11)
    Q = [[2, 5, 7, 13], [1, 3, 8, 9, 12], [4, 6, 10, 11]]
    check("Figure 8: after moving 1 to the gray class, {2,5,7,13} u {1,3,8,9,12} u {4,6,10,11} "
          "is a Sidon 3-partition of [13]",
          is_partition(Q, range(1, 14)) and all(is_sidon(c) for c in Q))


def section6() -> None:
    print("\n# Section 6: van der Waerden numbers")
    sets = {1: [1, 2], 2: [0, 2], 3: [0, 1]}
    check("Example 6.1: {1,2}, {0,2}, {0,1} contain no progression modulo 3",
          all(progression_free_mod(A, 3) for A in sets.values()))
    palettes = {u: [c for c in (1, 2, 3) if u in sets[c]] for u in range(3)}
    check("Example 6.1: the palettes are (2,3), (1,3), (1,2) for u = 0, 1, 2",
          palettes == {0: [2, 3], 1: [1, 3], 2: [1, 2]})
    short = [1, 1, 2, 2, 1, 1, 2, 2]
    long = [palettes[u][short[t] - 1] for t in range(8) for u in range(3)]
    check("Example 6.1: 1,1,2,2,1,1,2,2 is a valid 2-coloring of {0,...,7}, and the product is a "
          "valid 3-coloring of {0,...,23} (Figure 9)", valid_vdw(short) and valid_vdw(long))
    check("W(2,3) = 9: no valid 2-coloring of 9 points (exhaustive)",
          not any(valid_vdw(c) for c in itertools.product((1, 2), repeat=9)))

    # Proposition 6.3 and the counting remarks after it
    pub = {1: 2, 2: 8, 3: 26, 4: 75, 5: 170, 6: 225, 7: 343, 8: 515, 9: 763, 10: 892,
           11: 1187, 12: 2329}  # W(s,3) - 1 >= pub[s]: exact values for s <= 4, Table 8 above
    check("Proposition 6.3: 2329+2, 2329+8, 3*892, 3*1187, 2676+2 = 2331, 2337, 2676, 3561, 2678",
          [2329 + 2, 2329 + 8, 3 * 892, 3 * 1187, 2676 + 2] == [2331, 2337, 2676, 3561, 2678]
          and [2 * r // 3 for r in (15, 16, 17)] == [10, 10, 11])
    r3 = {int(q): v for q, v in json.loads((HERE / "vdw" / "r3_cyclic.json").read_text()).items()}

    def best(r):
        return max((q * pub[s], s, q) for q in range(2, 45) for s in range(1, 13)
                   if s * q <= r * r3[q])

    check("Section 6.1: for 13 and 14 colors the counting allows at most 1700 and 2289 with "
          "q <= 44, below 2329", best(13)[0] == 1700 and best(14)[0] == 2289)
    check("Section 6.1: for 15, 16, 17 colors the counting allows 37*75 = 2775, 19*170 = 3230, "
          "27*170 = 4590, from (s,q) = (4,37), (5,19), (5,27)",
          best(15) == (2775, 4, 37) and best(16) == (3230, 5, 19) and best(17) == (4590, 5, 27))
    check("Section 6.2: the covers are tight: 15*10 = 150 vs 4*37 = 148, 17*8 = 136 vs 5*27 = 135",
          15 * r3[37] == 150 and 4 * 37 == 148 and 17 * r3[27] == 136 and 5 * 27 == 135)


def main() -> int:
    section1()
    section2()
    section3()
    section4()
    section5()
    section6()
    if FAILED:
        print(f"\n{len(FAILED)} check(s) FAILED")
        return 1
    print("\nALL OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
