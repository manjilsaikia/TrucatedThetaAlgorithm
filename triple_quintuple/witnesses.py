#!/usr/bin/env python3
"""
Lower bounds for the number of parts in Theorems 1.11 and 1.12 (Proposition 8.5 and Remark 8.2),
and the global minimality of the sets B_{R,S} (Section 8).  Exact integer arithmetic only.

1. V_{17,1,0}: no set of at most four distinct positive integers congruent to +-1 mod 17 gives a quotient
   with nonnegative coefficients.  The proof is a branching argument: if the parts are listed in increasing
   order and the quotient by a prefix B has a negative coefficient at q^n, then the next part is at most
   n - e, where e is the lowest exponent of the numerator (larger parts do not change that coefficient).
   The program prints the table of the paper and checks that {1,16,18,33,35} (B_{17,1} and b'_{17,1})
   gives nonnegative coefficients for V_{17,1,0} up to a large degree.
2. The same search for J_{14,1,1} (parts congruent to +-1 mod 14), through degree 226.
3. Theorem 1.12: for k = 1 and the numerators J_{5,1,1} and J_{5,2,1}, every set of at most three admissible
   parts (congruent to +-1, respectively +-2, mod 5) gives a negative coefficient up to degree 25.
4. For every row of Table 4, B_{R,S} has the smallest sum among all sets of four pairwise coprime admissible
   integers, and it is the lexicographically first one among the sets with that sum.  Any competing set has
   sum at most sum(B_{R,S}), so only parts up to that sum need to be considered.

Usage:   python3 witnesses.py        (a few seconds)
"""
import csv, os, sys
from itertools import combinations
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
failures = 0


def report(ok, text):
    global failures
    failures += 0 if ok else 1
    print(("  ok    " if ok else "  FAIL  ") + text, flush=True)


def exps(R, S):
    a = lambda m: R * m * (3 * m - 1) // 2 - (3 * m - 1) * S
    b = lambda m: R * m * (3 * m - 1) // 2 + 3 * m * S
    c = lambda m: R * m * (3 * m + 1) // 2 - 3 * m * S
    d = lambda m: R * m * (3 * m + 1) // 2 + (3 * m + 1) * S
    x = lambda m: R * m * (m + 1) // 2 - m * S
    y = lambda m: R * m * (m + 1) // 2 + (m + 1) * S
    return a, b, c, d, x, y


def numerator(fam, R, S, k, N):
    a, b, c, d, x, y = exps(R, S)
    s = [0] * (N + 1)
    def add(e, v):
        if 0 <= e <= N:
            s[e] += v
    m = k if fam != "V" else k + 1
    while min(a(m), x(m), c(m)) <= N:
        if fam == "J":
            add(x(m), (-1) ** (m - k)); add(y(m), -(-1) ** (m - k))
        elif fam == "V":
            add(a(m), 1); add(b(m), -1); add(c(m), -1); add(d(m), 1)
        else:
            add(c(m), 1); add(d(m), -1); add(a(m + 1), -1); add(b(m + 1), 1)
        m += 1
    return s


def divide(s, parts):
    s = list(s)
    for b in parts:
        for j in range(b, len(s)):
            s[j] += s[j - b]
    return s


def first_negative(s):
    return next(((n, v) for n, v in enumerate(s) if v < 0), None)


def branch(num, admissible, maxsize, rows=None, prefix=()):
    """Return the sets of at most maxsize parts (increasing order) whose quotient is nonnegative up to len(num)-1."""
    e = next(n for n, v in enumerate(num) if v)
    q = divide(num, prefix)
    neg = first_negative(q)
    if neg is None:
        return [prefix]
    n, v = neg
    nxt = [p for p in range((prefix[-1] + 1) if prefix else 1, n - e + 1) if admissible(p)]
    if rows is not None:
        rows.append((prefix, n, v, n - e, nxt if len(prefix) < maxsize else []))
    if len(prefix) == maxsize:
        return []
    out = []
    for p in nxt:
        out += branch(num, admissible, maxsize, rows, prefix + (p,))
    return out


# ------------------------------------------------------------------ 1, 2
for fam, R, S, k, N, extra in (("V", 17, 1, 0, 191, (1, 16, 18, 33, 35)), ("J", 14, 1, 1, 226, (1, 13, 15, 27, 29))):
    print(f"{'12'[fam == 'J']}. {fam}_{{{R},{S},{k}}}: sets of at most four parts congruent to +-{S} mod {R}")
    num = numerator(fam, R, S, k, N)
    adm = lambda p, R=R, S=S: p % R in (S, R - S)
    rows = []
    good = branch(num, adm, 4, rows)
    for prefix, n, v, bound, nxt in rows:
        print(f"     prefix {{{', '.join(map(str, prefix))}}}: coefficient {v} at q^{n}; next part <= {bound}: {nxt if nxt else '-'}")
    report(not good, f"no set of at most four admissible parts gives nonnegative coefficients up to q^{N} "
                     f"({len(rows)} prefixes examined)")
    big = numerator(fam, R, S, k, 20000)
    report(first_negative(divide(big, extra)) is None, f"the five parts {sorted(extra)} give nonnegative coefficients up to q^20000")

# ------------------------------------------------------------------ 3
print("3. Theorem 1.12 with k = 1: sets of at most three admissible parts")
for S, B in ((1, (1, 4, 9, 11)), (2, (2, 3, 7, 13))):
    num = numerator("J", 5, S, 1, 25)
    e = next(n for n, v in enumerate(num) if v)
    pool = [p for p in range(1, 25 - e + 1) if p % 5 in (S, 5 - S)]
    subsets = [c for size in range(4) for c in combinations(pool, size)]
    bad = [c for c in subsets if first_negative(divide(num, c)) is None]
    report(not bad and len(pool) == 9, f"J_{{5,{S},1}}: pool {pool} (parts <= {25 - e}); all {len(subsets)} subsets of size <= 3 "
                                       f"have a negative coefficient up to q^25")
    report(first_negative(divide(numerator("J", 5, S, 1, 20000), B)) is None, f"the four parts {sorted(B)} give nonnegative coefficients up to q^20000")

# ------------------------------------------------------------------ 4
print("4. Global minimality of the sets B_{R,S} of Table 4")
rows_ok, nrows = True, 0
with open(os.path.join(HERE, "manifest.csv")) as fh:
    for row in csv.DictReader(fh):
        R, S, B = int(row["R"]), int(row["S"]), tuple(sorted(map(int, row["B"].split())))
        total = sum(B)
        pool = [p for p in range(1, total + 1) if p % R in (S, R - S)]
        best = None
        for c in combinations(pool, 4):
            if sum(c) > total:
                continue
            if all(gcd(u, v) == 1 for u, v in combinations(c, 2)):
                key = (sum(c), c)
                if best is None or key < best:
                    best = key
        nrows += 1
        if best[1] != B:
            rows_ok = False
            print(f"     ({R},{S}): stored {B}, minimum {best}")
report(rows_ok and nrows == 138, f"for all {nrows} pairs, B_(R,S) is the first set in the order by sum and then lexicographically")

print("all checks passed" if failures == 0 else f"{failures} CHECKS FAILED")
sys.exit(1 if failures else 0)
