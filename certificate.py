#!/usr/bin/env python3
"""
Positivity certificates for truncated theta-type series.

For k >= 1 and r >= 1 let

    U_{k,r}(q) = sum_{j>=r} (-1)^(j-r) * binom(k+j,k) * (q^{x_j} - q^{y_j}),
    x_j = T_{k+2j},   y_j = T_{k+2j+1},   T_m = m(m+1)/2,

and let B_k consist of the first k+3 elements of 1,3,4,5,7,11,13,17,19,...
(1, 4 and the first k+1 odd primes).  The script certifies that

    U_{k,r}(q) / prod_{b in B_k} (1-q^b)   has nonnegative coefficients
    for EVERY r >= 1,

for each k in a given range.  The column "strict" refers to Remark 4.1: if it is
True, the coefficient of q^n is even positive for every n >= x_r.  All arithmetic is exact (python-flint rationals).
The notation follows Sections 3 and 4 of the paper.

Usage:   python3 certificate.py [--kmax 14] [--json 4]
"""
import argparse, json, os, time
from math import comb, gcd, lcm
from flint import fmpq, fmpq_poly, fmpq_mpoly_ctx, Ordering

# Polynomial ring Q[r,s,v].  r = first index of the tail, s = even integer that
# locates n (M = r+s or M = r+1+s), v = position of n inside its interval.
ctx = fmpq_mpoly_ctx.get(("r", "s", "v"), Ordering.lex)
R, S, V = ctx.gens()
ONE, ZERO = ctx.constant(1), ctx.constant(0)


# ---------------------------------------------------------------- part sets
def odd_primes(m):
    out, p = [], 3
    while len(out) < m:
        if all(p % q for q in out):
            out.append(p)
        p += 2
    return out


def part_set(k):
    return sorted([1, 4] + odd_primes(k + 1))


# ------------------------------------------- Lemma 3.1: quasi-polynomials
def polynomial_part(B):
    """Coefficients (constant term first) of Q_B(n) = [t^{-1}] e^{nt}/prod(1-e^{-bt})."""
    d, fact = len(B), [1]
    for i in range(1, d + 3):
        fact.append(fact[-1] * i)
    c = [fmpq(1)] + [fmpq(0)] * (d - 1)
    for b in B:                                  # multiply by t/(1-e^{-bt})
        a = [fmpq((-1) ** i * b ** (i + 1), fact[i + 1]) for i in range(d)]
        inv = [1 / a[0]]
        for i in range(1, d):
            inv.append(-sum((a[j] * inv[i - j] for j in range(1, i + 1)), fmpq(0)) / a[0])
        c = [sum((c[j] * inv[i - j] for j in range(i + 1)), fmpq(0)) for i in range(d)]
    return [c[d - 1 - j] / fact[j] for j in range(d)]


def periodic_parts(B):
    """eps_b(n), 0 <= n < b, for each b in B, b > 1 (B pairwise coprime)."""
    assert all(gcd(a, b) == 1 for i, a in enumerate(B) for b in B[:i])
    out = {}
    for b in B:
        if b == 1:
            continue
        phi, prod = fmpq_poly([1] * b), fmpq_poly([1])
        for a in B:
            if a != b:
                prod = prod * (fmpq_poly([1]) - fmpq_poly([0] * (a % b) + [1])) % phi
        g, inv, _ = prod.xgcd(phi)
        assert g == 1
        inv = inv % phi
        assert inv * prod % phi == 1
        c = [inv[i] for i in range(b)]
        mean = sum(c, fmpq(0)) / b
        out[b] = [x - mean for x in c]
    return out


def error_bounds(B):
    """min and max over n of eps_B(n) = sum_b eps_b(n)."""
    e = periodic_parts(B).values()
    return (sum((min(x) for x in e), fmpq(0)), sum((max(x) for x in e), fmpq(0)))


# ------------------------------------------------------ polynomial helpers
def horner(coeffs, x):
    val = ZERO
    for c in reversed(coeffs):
        val = val * x + c
    return val


def tri(x):
    return x * (x + 1) / 2


def binom_poly(x, k):
    """binom(x+k, k) as a polynomial in x."""
    val = ONE
    for i in range(1, k + 1):
        val = val * (x + i) / i
    return val


def partial_weight(x, k):
    """sum_{0<=j<x} binom(k+j,k) = binom(k+x, k+1)."""
    val = ONE
    for i in range(k + 1):
        val = val * (x + i) / (i + 1)
    return val


def antidifference(f):
    """Lemma 3.2: the polynomial G with G(j)+G(j+1) = f(j); here j is the variable r."""
    G, D, c = ZERO, f, fmpq(1, 2)
    while D != 0:
        G, D, c = G + D * c, D.compose(R + 1, S, V) - D, -c / 2
    assert G + G.compose(R + 1, S, V) == f
    return G


def bernstein(p, L, d):
    """Lemma 3.3: Bernstein coefficients beta_0..beta_d of p(v) on [0,L]."""
    c = [dict() for _ in range(d + 1)]
    for (a, b, e), val in p.to_dict().items():
        c[e][(a, b, 0)] = val                   # IndexError if deg_v p > d
    c = [ctx.from_dict(x) for x in c]
    pw = [ONE]
    for _ in range(d):
        pw.append(pw[-1] * L)
    return [sum((fmpq(comb(i, j), comb(d, j)) * c[j] * pw[j] for j in range(i + 1)), ZERO)
            for i in range(d + 1)]


def nonnegative(p):
    return all(c >= 0 for c in p.coeffs())


# ------------------------------------------ Proposition 3.4: the four cases
class Certificate:
    def __init__(self, k, B, odd=False):
        """odd=True adds the extra term w_{r-1} q^{y_{r-1}} (truncation at N=2r-1)."""
        self.k, self.B, self.odd, self.d = k, B, odd, len(B) - 1
        self.Q = polynomial_part(B)
        self.emin, self.emax = error_bounds(B)
        self.E = self.emax - self.emin
        x, y = tri(k + 2 * R), tri(k + 2 * R + 1)
        f = binom_poly(R, k) * (horner(self.Q, V - x) - horner(self.Q, V - y))
        self.G = antidifference(f)              # G(j;n) with j=r, n=v

    def Lam(self, M0, n, sign):
        """Lambda(r,M0;n); sign = (-1)^(M0-r)."""
        k = self.k
        val = (self.G.compose(R, S, n) - sign * self.G.compose(M0, S, n)
               - self.E * (partial_weight(M0, k) - partial_weight(R, k)))
        if self.odd:
            val += binom_poly(R - 1, k) * (horner(self.Q, n - tri(k + 2 * R - 1)) + self.emin)
        return val

    def cases(self):
        """name -> (p(v), L) with c(n) >= p(v) for 0 <= v <= L."""
        k = self.k
        x, y = (lambda j: tri(k + 2 * j)), (lambda j: tri(k + 2 * j + 1))
        M, Mo = R + S, R + 1 + S
        return {
            "I":   (self.Lam(M, x(M) + V, 1) + binom_poly(M, k) * (horner(self.Q, V) + self.emin), k + 2 * M),
            "II":  (self.Lam(Mo, x(Mo) + V, -1) - binom_poly(Mo, k) * (horner(self.Q, V) + self.emax), k + 2 * Mo),
            "III": (self.Lam(M + 1, y(M) + V, -1), k + 2 * M + 1),
            "IV":  (self.Lam(Mo + 1, y(Mo) + V, 1), k + 2 * Mo + 1),
        }

    def run(self):
        """Return (certified?, number of betas, number of monomials, betas)."""
        good, count, monomials, betas = True, 0, 0, {}
        for name, (p, L) in self.cases().items():
            betas[name] = bernstein(p, L, self.d)
            for b in betas[name]:
                shifted = b.compose(R + 1, S + 2, V)          # r = 1+rho, s = 2+tau
                good &= nonnegative(shifted)
                if name in ("II", "IV"):                      # row s = 0
                    good &= nonnegative(b.compose(R + 1, ZERO, V))
                count, monomials = count + 1, monomials + len(shifted.coeffs())
        return good, count, monomials, betas

    def strict(self, betas):
        """Remark 4.1: do all polynomials checked in step (4) have a positive constant term?"""
        subs = [(b, S + 2) for bs in betas.values() for b in bs]
        subs += [(b, ZERO) for name in ("II", "IV") for b in betas[name]]
        return all(b.compose(R + 1, s, V).to_dict().get((0, 0, 0), 0) > 0 for b, s in subs)


def to_json(cert, betas):
    out = {"k": cert.k, "parts": cert.B, "odd_truncation": cert.odd,
           "Q_B (constant term first)": [str(c) for c in cert.Q],
           "eps_min": str(cert.emin), "eps_max": str(cert.emax),
           "format": "beta_i(1+rho, 2+tau) = (1/den) * sum coeff * rho^a * tau^b, listed as [a,b,coeff]",
           "cases": {}}
    for name, bs in betas.items():
        rows = []
        for b in bs:
            d = b.compose(R + 1, S + 2, V).to_dict()
            den = lcm(*[int(c.q) for c in d.values()])
            rows.append({"den": str(den), "terms": [[int(a), int(e), str(int(c * den))] for (a, e, _), c in d.items()]})
        out["cases"][name] = rows
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmax", type=int, default=14)
    ap.add_argument("--json", type=int, default=4, help="write explicit certificates for k <= this value")
    a = ap.parse_args()
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "certificates")
    os.makedirs(here, exist_ok=True)
    print(f"{'k':>3} {'max part':>8} {'E_k':>9} {'betas':>6} {'monomials':>10} {'certified':>10} {'strict':>7} {'seconds':>8}")
    for k in range(1, a.kmax + 1):
        t = time.time()
        c = Certificate(k, part_set(k))
        good, nb, nm, betas = c.run()
        E = int(c.E.p) / int(c.E.q)
        print(f"{k:>3} {max(c.B):>8} {E:>9.4f} {nb:>6} {nm:>10} {str(good):>10} {str(good and c.strict(betas)):>7} {time.time()-t:>8.2f}", flush=True)
        if k <= a.json:
            with open(os.path.join(here, f"certificate_k{k}.json"), "w") as fh:
                json.dump(to_json(c, betas), fh)
