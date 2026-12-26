#!/usr/bin/env python3
"""
Complete independent check of the certificates for Theorems 1.7(a) and 1.8.

This program does not import certificate.py and uses none of its formulas: no antidifference G, no
Laurent-series inversion and no polynomial arithmetic in r and s.  It recomputes every polynomial that
step (4) of Algorithm 3.5 has to check, and checks all of its coefficients, as follows.

1. Q_B is computed from Bernoulli numbers, Q_B(n) = (1/prod b) sum_i n^i/i! [t^(d-i)] prod_b (b t/(1-e^(-bt))),
   and eps_b from the explicit inverse (1 - x^c)^(-1) = -(1/b) sum_{i<b} i x^(ci) modulo 1+x+...+x^(b-1)
   (gcd(c,b) = 1).  The decomposition p_B(n) = Q_B(n) + sum_b eps_b(n) is then *verified* for
   0 <= n < sum(B), which proves it for all n >= 0 (Lemma 8.4).  The error bounds are the sums of the
   minima and maxima of the eps_b.
2. For integers r and s the lower bound of Proposition 3.4 is formed termwise, by summing
   w_j (Q(n-x_j) - Q(n-y_j)) over the finitely many j, as a polynomial in v, and its Bernstein coefficients
   beta_i(r, s) are computed.  These are exact integers after scaling by a fixed positive constant.
3. Degree bounds.  At fixed s the number of terms is fixed and each term is a polynomial in r of degree
   at most k+d, so beta_i(r, s) has degree at most k+d in r; its total degree in (r, s) is at most
   k+2d+1 (Section 7).  Hence beta_i(r0+rho, s_X+2t) is determined by its values on the grid
   0 <= rho <= k+d, 0 <= t <= k+2d+1, and beta_i(r_{X,s}+rho, s) by its values at 0 <= rho <= k+d.  The
   coefficients in rho and t are obtained by exact interpolation (FLINT is used only for this linear
   algebra).  Since tau = 2t, the coefficients in rho and tau have the same signs, and their number is
   the same.  As a safeguard, each interpolating polynomial is also compared with a directly computed
   value outside the grid.
4. All coefficients must be nonnegative (and, for Remark 4.1, the constant terms positive).  The shifts
   s_X and thresholds r_{X,s} are read from results/certificate_summary.json; the program checks that they
   cover all (r, s), and it counts the polynomials and monomials, which must agree with Table 1.

Usage:   python3 check_complete.py [--kmax 40]      (about twenty minutes for k <= 40; a few seconds for k <= 10)
"""
import argparse, json, os, sys, time
from fractions import Fraction as Fr
from math import comb, factorial, gcd, lcm, prod
from flint import fmpq_mat, fmpz_poly

HERE = os.path.dirname(os.path.abspath(__file__))
T = lambda m: m * (m + 1) // 2


def part_set(k):
    out, p = [], 3
    while len(out) < k + 1:
        if all(p % q for q in out):
            out.append(p)
        p += 2
    return sorted([1, 4] + out)


def bernoulli_plus(N):
    """B_0..B_N with B_1 = +1/2, so that t/(1-e^(-t)) = sum B_j t^j/j!."""
    B = [Fr(1)]
    for m in range(1, N + 1):
        B.append(-sum(comb(m + 1, j) * B[j] for j in range(m)) / Fr(m + 1))
    if N >= 1:
        B[1] = Fr(1, 2)
    return B


def polynomial_part(B):
    d = len(B) - 1
    bern = bernoulli_plus(d)
    ser = [Fr(1)] + [Fr(0)] * d                       # prod_b (b t/(1-e^(-bt))) up to t^d
    for b in B:
        f = [bern[j] * b ** j / factorial(j) for j in range(d + 1)]
        ser = [sum(ser[i] * f[m - i] for i in range(m + 1)) for m in range(d + 1)]
    P = prod(B)
    return [ser[d - i] / (factorial(i) * P) for i in range(d + 1)]   # constant term first


def periodic_part(B, b):
    """eps_b(0..b-1) via explicit inverses modulo 1+x+...+x^(b-1)."""
    acc = fmpz_poly([1])
    scale = 1
    for c in B:
        if c == b:
            continue
        inv = [0] * b
        for i in range(b):
            inv[(c * i) % b] -= i                     # b * (1 - x^c)^(-1)
        acc = acc * fmpz_poly(inv)
        coeffs = [int(acc[i]) for i in range(acc.degree() + 1)]
        red = [0] * b
        for i, v in enumerate(coeffs):
            red[i % b] += v
        acc = fmpz_poly(red)
        scale *= b
    g = [Fr(int(acc[i]) if i <= acc.degree() else 0, scale) for i in range(b)]
    g = [gi - g[b - 1] for gi in g]                   # reduce modulo 1+...+x^(b-1): gamma_{b-1} = 0
    mean = sum(g) / b
    return [gi - mean for gi in g]


def decomposition(B):
    Q = polynomial_part(B)
    eps = {b: periodic_part(B, b) for b in B if b > 1}
    N = sum(B)
    p = [1] + [0] * N
    for b in B:
        for i in range(b, N + 1):
            p[i] += p[i - b]
    for n in range(N):                                # Lemma 8.4
        q = Fr(0)
        for c in reversed(Q):
            q = q * n + c
        assert p[n] == q + sum(e[n % b] for b, e in eps.items()), "Q_B + eps_B != p_B"
    return Q, sum(min(e) for e in eps.values()), sum(max(e) for e in eps.values())


class Bounds:
    """Bernstein coefficients of the lower bounds of Proposition 3.4, scaled to integers, at integer (r, s)."""

    def __init__(self, k, B, odd):
        self.k, self.B, self.odd, self.d = k, B, odd, len(B) - 1
        Q, self.emin, self.emax = decomposition(B)
        self.E = self.emax - self.emin
        self.D = lcm(*[c.denominator for c in Q], self.emin.denominator, self.emax.denominator)
        self.q = [int(c * self.D) for c in Q]
        self.C = lcm(*[comb(self.d, t) for t in range(self.d + 1)])
        d = self.d
        self.mult = [[comb(i, t) * (self.C // comb(d, t)) for t in range(i + 1)] for i in range(d + 1)]
        self.bin = [[comb(i, t) for t in range(d + 1)] for i in range(d + 1)]

    def shift_coeffs(self, powers_sum):
        """coefficients of v^t of sum_m S_m * (scaled) Q-shift: sum_{i>=t} q_i binom(i,t) S_{i-t}."""
        d, q, bn = self.d, self.q, self.bin
        return [sum(q[i] * bn[i][t] * powers_sum[i - t] for i in range(t, d + 1)) for t in range(d + 1)]

    def betas(self, case, r, s):
        k, d, D = self.k, self.d, self.D
        x, y, w = (lambda j: T(k + 2 * j)), (lambda j: T(k + 2 * j + 1)), (lambda j: comb(k + j, k))
        M = r + s if case in ("I", "III") else r + 1 + s
        base, M0 = (x(M), M) if case in ("I", "II") else (y(M), M + 1)
        L = y(M) - x(M) - 1 if case in ("I", "II") else x(M + 1) - y(M) - 1
        S = [0] * (d + 1)
        wsum = 0
        for j in range(r, M0):
            c = w(j) if (j - r) % 2 == 0 else -w(j)
            wsum += w(j)
            a, b = base - x(j), base - y(j)
            pa = pb = 1
            for m in range(d + 1):
                S[m] += c * (pa - pb)
                pa *= a
                pb *= b
        coef = self.shift_coeffs(S)
        coef[0] -= self.E * D * wsum
        if case == "I":
            coef = [c + w(M) * qi for c, qi in zip(coef, self.q)]
            coef[0] += w(M) * self.emin * D
        elif case == "II":
            coef = [c - w(M) * qi for c, qi in zip(coef, self.q)]
            coef[0] -= w(M) * self.emax * D
        if self.odd:                                  # extra term w_{r-1}(Q(n - y_{r-1}) + eps_min)
            g = base - y(r - 1)
            pw = [g ** m for m in range(d + 1)]
            extra = self.shift_coeffs(pw)
            coef = [c + w(r - 1) * e for c, e in zip(coef, extra)]
            coef[0] += w(r - 1) * self.emin * D
        assert all(Fr(c).denominator == 1 for c in coef)
        coef = [int(c) for c in coef]
        Lp = [L ** t for t in range(d + 1)]
        return [sum(self.mult[i][t] * coef[t] * Lp[t] for t in range(i + 1)) for i in range(d + 1)]


_inv_cache = {}


def vandermonde_inverse(N):
    if N not in _inv_cache:
        _inv_cache[N] = fmpq_mat(N, N, [i ** j for i in range(N) for j in range(N)]).inv()
    return _inv_cache[N]


def check(k, B, odd, summary):
    t0 = time.time()
    bd = Bounds(k, B, odd)
    d = bd.d
    Nr, Nt = k + d + 1, k + 2 * d + 2
    Vr, Vt = vandermonde_inverse(Nr), vandermonde_inverse(Nt)
    npolys, nmono, strict = 0, 0, True
    for case, info in summary["cases"].items():
        s0 = info["s0"]
        smin = 0 if case in ("II", "IV") or (case == "III" and 1 not in B) else 2
        # (i): two-variable polynomial beta_i(1+rho, s0+2t)
        grid = [[bd.betas(case, 1 + a, s0 + 2 * b) for b in range(Nt)] for a in range(Nr)]
        for i in range(d + 1):
            vals = fmpq_mat(Nr, Nt, [grid[a][b][i] for a in range(Nr) for b in range(Nt)])
            co = Vr * vals * Vt.transpose()
            entries = [co[a, b] for a in range(Nr) for b in range(Nt)]
            assert all(c >= 0 for c in entries), f"k={k} case {case}: negative coefficient in beta_{i}"
            strict &= co[0, 0] > 0
            nmono += sum(1 for c in entries if c != 0)
            # safeguard: one value outside the grid
            val = sum(co[a, b] * Nr ** a * Nt ** b for a in range(Nr) for b in range(Nt))
            assert val == bd.betas(case, 1 + Nr, s0 + 2 * Nt)[i], "degree bound violated"
            npolys += 1
        # (ii): fixed s below s0
        covered = set()
        for s_str, r1 in info["r_from"].items():
            s = int(s_str)
            covered.add(s)
            col = [bd.betas(case, r1 + a, s) for a in range(Nr + 1)]
            for i in range(d + 1):
                co = Vr * fmpq_mat(Nr, 1, [col[a][i] for a in range(Nr)])
                entries = [co[a, 0] for a in range(Nr)]
                assert all(c >= 0 for c in entries), f"k={k} case {case}, s={s}: negative coefficient"
                strict &= co[0, 0] > 0
                nmono += sum(1 for c in entries if c != 0)
                assert sum(co[a, 0] * Nr ** a for a in range(Nr)) == col[Nr][i], "degree bound violated"
                npolys += 1
            for r in range(1, r1):
                assert [r, s] in info["direct"]
        assert covered == set(range(smin, s0, 2)), f"k={k} case {case}: values of s not covered"
    return npolys, nmono, strict, time.time() - t0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--kmin", type=int, default=1)
    a = ap.parse_args()
    with open(os.path.join(HERE, "results", "certificate_summary.json")) as fh:
        summ = json.load(fh)
    table = {}
    with open(os.path.join(HERE, "results", "certificates_k1_to_k40.txt")) as fh:
        for line in fh.read().splitlines()[1:]:
            f = line.split()
            table[int(f[0])] = (int(f[4]), int(f[5]))
    ok, tp, tm = True, 0, 0
    try:
        if a.kmin <= 2 <= a.kmax:
            odd = {"cases": {c: {"s0": 2, "r_from": ({"0": 1} if c in ("II", "IV") else {}), "direct": []}
                             for c in ("I", "II", "III", "IV")}}
            n, m, st, sec = check(2, [1, 3, 5], True, odd)
            print(f"Theorem 1.8 (k=2, parts [1,3,5], odd truncations): {n} polynomials, {m} monomials, all coefficients >= 0, "
                  f"constant terms positive: {st}  ({sec:.1f} s)", flush=True)
        for k in range(a.kmin, a.kmax + 1):
            B = part_set(k)
            assert summ[str(k)]["parts"] == B and summ[str(k)]["certified"]
            n, m, st, sec = check(k, B, False, summ[str(k)])
            agree = table.get(k) == (n, m)
            ok &= agree and st
            tp, tm = tp + n, tm + m
            print(f"k={k:2d}: {n:4d} polynomials, {m:8d} monomials, all coefficients >= 0, constant terms positive: {st}, "
                  f"counts agree with Table 1: {agree}  ({sec:.1f} s)", flush=True)
        print(f"total for k={a.kmin}..{a.kmax}: {tp} polynomials, {tm} monomials")
    except AssertionError as err:
        print("CHECK FAILED:", err)
        sys.exit(1)
    print("all checks passed" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
