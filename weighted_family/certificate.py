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

for each k in a given range (Theorem 1.7(a): 1 <= k <= 40).  It runs Algorithm 3.5 with r_0 = 1.
In step (4) each case X in {I,II,III,IV} gets the least even shift s_X >= 2 for which the two-variable
polynomials beta_i(1+rho, s_X+tau) have nonnegative coefficients; the finitely many smaller values of s are
checked as polynomials in r alone, from the least threshold r_{X,s} on, and the coefficients with smaller r
are computed directly.  For k <= 14 the basic form (s_X = 2, r_{X,s} = 1) suffices.

The column "s_X" lists s_I,s_II,s_III,s_IV; "polys" is the number of polynomials checked in step (4);
"direct" is the number of coefficients computed in step (4)(iii).  The column "strict" refers to
Remark 4.1: if it is True, the coefficient of q^n is even positive for every n >= x_r.  All arithmetic is
exact (python-flint rationals).  The notation follows Sections 3 and 4 of the paper.

Output: the table on stdout, results/certificate_summary.json (shifts, thresholds and direct checks for
every k), and explicit certificates results/certificates/certificate_k*.json for the values of k in --json.

Usage:   python3 certificate.py [--kmin 1] [--kmax 40] [--json 1,2,3,4,15]
"""
import argparse, json, os, sys, time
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


# ------------------------------------- step (4): effective choice of s_X and r_{X,s}
def _leading_positive(groups):
    """groups: dict key -> {exponent: coefficient}; every nonzero group must have a positive top coefficient."""
    return all(g[max(g)] > 0 for g in groups.values() if g)


def shift_exists(betas):
    """Some even s_X works in step (4)(i) iff, for every a, the coefficient of rho^a in beta_i(1+rho, s),
    a polynomial in s, is zero or has a positive leading coefficient (as in Proposition 7.4)."""
    for b in betas:
        groups = {}
        for (a, e, _), c in b.compose(R + 1, S, V).to_dict().items():
            if c != 0:
                groups.setdefault(int(a), {})[int(e)] = c
        if not _leading_positive(groups):
            return False
    return True


def threshold_exists(betas, s):
    """Some r_{X,s} works in step (4)(ii) iff every nonzero beta_i(r, s) has a positive leading coefficient in r."""
    for b in betas:
        g = {int(a): c for (a, e, _), c in b.compose(R, ctx.constant(s), V).to_dict().items() if c != 0}
        if g and g[max(g)] <= 0:
            return False
    return True


def _least(ok, start, step, cap):
    """Least value start + step*i with ok(value) True, for a monotone predicate; doubling, then bisection."""
    if not ok(start):
        lo, i = 0, 1
        while not ok(start + step * i):
            lo, i = i, 2 * i
            if start + step * i > cap:
                return None
        hi = i
        while hi - lo > 1:
            mid = (lo + hi) // 2
            lo, hi = (lo, mid) if ok(start + step * mid) else (mid, hi)
        return start + step * hi
    return start


def least_shift(betas, cap=10 ** 6):
    """The least even s_X >= 2 such that all beta_i(1+rho, s_X+tau) have nonnegative coefficients."""
    if not shift_exists(betas):
        return None, None
    ok = lambda s: all(nonnegative(b.compose(R + 1, S + s, V)) for b in betas)
    s0 = _least(ok, 2, 2, cap)
    return (s0, [b.compose(R + 1, S + s0, V) for b in betas]) if s0 is not None else (None, None)


def least_threshold(betas, s, cap=10 ** 6):
    """The least r >= 1 such that all beta_i(r+rho, s) have nonnegative coefficients."""
    if not threshold_exists(betas, s):
        return None, None
    ok = lambda r: all(nonnegative(b.compose(R + r, ctx.constant(s), V)) for b in betas)
    r1 = _least(ok, 1, 1, cap)
    return (r1, [b.compose(R + r1, ctx.constant(s), V) for b in betas]) if r1 is not None else (None, None)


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

    def interval(self, name, r, s):
        """The integers n covered by case `name` of Proposition 3.4 for the given r and s."""
        k = self.k
        M = r + s if name in ("I", "III") else r + 1 + s
        x, y, x1 = (k + 2 * M) * (k + 2 * M + 1) // 2, (k + 2 * M + 1) * (k + 2 * M + 2) // 2, (k + 2 * M + 2) * (k + 2 * M + 3) // 2
        return (x, y) if name in ("I", "II") else (y, x1)

    def coefficients(self, r, N):
        """c_r(n) for 0 <= n <= N, computed from the power series (for the direct checks)."""
        k, T = self.k, (lambda m: m * (m + 1) // 2)
        a, j = [0] * (N + 1), r
        while T(k + 2 * j) <= N:
            w = (-1) ** (j - r) * comb(k + j, k)
            a[T(k + 2 * j)] += w
            if T(k + 2 * j + 1) <= N:
                a[T(k + 2 * j + 1)] -= w
            j += 1
        if self.odd and T(k + 2 * r - 1) <= N:
            a[T(k + 2 * r - 1)] += comb(k + r - 1, k)
        for b in self.B:
            for i in range(b, N + 1):
                a[i] += a[i - b]
        return a

    def run(self):
        """Step (4) of Algorithm 3.5, with the shifts s_X and thresholds r_{X,s} chosen as small as possible.

        Whether a shift or threshold exists at all is decided first, by the leading coefficients (as in
        Proposition 7.4); the least one is then found by doubling and bisection, since the conditions are
        monotone.

        For each case X: the least even s_X >= 2 such that all coefficients of beta_i(1+rho, s_X+tau) are
        nonnegative (step (4)(i)); for each even s with s_min <= s < s_X the least r_{X,s} >= 1 such that all
        coefficients of beta_i(r_{X,s}+rho, s) are nonnegative (step (4)(ii)); and the direct verification of
        c_r(n) >= 0 for 1 <= r < r_{X,s} and n in the corresponding interval (step (4)(iii)).
        With s_X = 2 and r_{X,s} = 1 throughout this is the basic form of the algorithm.
        """
        res = {"good": True, "strict": True, "count": 0, "monomials": 0, "direct": 0, "cases": {}}
        for name, (p, L) in self.cases().items():
            betas = bernstein(p, L, self.d)
            smin = 0 if name in ("II", "IV") or (name == "III" and 1 not in self.B) else 2
            s0, rows = least_shift(betas)
            if s0 is None:
                res["good"] = False
                res["cases"][name] = None
                continue
            fixed, direct = {}, []
            for s in range(smin, s0, 2):
                r1, frows = least_threshold(betas, s)
                if r1 is None:
                    res["good"] = False
                    continue
                fixed[s] = (r1, frows)
                direct += [(r, s) for r in range(1, r1)]
            for r, s in direct:                                   # step (4)(iii)
                lo, hi = self.interval(name, r, s)
                c = self.coefficients(r, hi - 1)[lo:hi]
                res["good"] &= min(c) >= 0
                res["strict"] &= min(c) > 0
                res["direct"] += len(c)
            allrows = rows + [x for _, fr in fixed.values() for x in fr]
            res["strict"] &= all(x.to_dict().get((0, 0, 0), 0) > 0 for x in allrows)
            res["count"] += len(allrows)
            res["monomials"] += sum(len(x.coeffs()) for x in allrows)
            res["cases"][name] = {"betas": betas, "s0": s0, "rows": rows, "fixed": fixed, "direct": direct}
        res["strict"] &= res["good"]
        return res


def _rows(polys, two_vars):
    out = []
    for b in polys:
        d = b.to_dict()
        den = lcm(*[int(c.q) for c in d.values()]) if d else 1
        out.append({"den": str(den),
                    "terms": [([int(a), int(e)] if two_vars else [int(a)]) + [str(int(c * den))] for (a, e, _), c in d.items()]})
    return out


def to_json(cert, res):
    out = {"k": cert.k, "parts": cert.B, "odd_truncation": cert.odd,
           "Q_B (constant term first)": [str(c) for c in cert.Q],
           "eps_min": str(cert.emin), "eps_max": str(cert.emax),
           "format": "For each case: 'rows' gives beta_i(1+rho, s0+tau) = (1/den) * sum c * rho^a * tau^b as [a,b,c]; "
                     "'fixed_s'[s] gives beta_i(r_from+rho, s) = (1/den) * sum c * rho^a as [a,c]; "
                     "'direct' lists the pairs (r,s) whose coefficients were computed directly.",
           "cases": {}}
    for name, c in res["cases"].items():
        out["cases"][name] = {"s0": c["s0"], "rows": _rows(c["rows"], True),
                              "fixed_s": {str(s): {"r_from": r1, "rows": _rows(fr, False)} for s, (r1, fr) in c["fixed"].items()},
                              "direct": [list(t) for t in c["direct"]]}
    return out


def summary(cert, res):
    return {"k": cert.k, "parts": cert.B, "E": str(cert.E), "certified": bool(res["good"]), "strict": bool(res["strict"]),
            "cases": {name: (None if c is None else {"s0": c["s0"], "r_from": {str(s): r1 for s, (r1, _) in c["fixed"].items()},
                                                     "direct": [list(t) for t in c["direct"]]})
                      for name, c in res["cases"].items()}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmin", type=int, default=1)
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--json", type=str, default="1,2,3,4,15", help="comma-separated values of k for which explicit certificates are written")
    a = ap.parse_args()
    js = {int(x) for x in a.json.split(",") if x}
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    here = os.path.join(base, "certificates")
    os.makedirs(here, exist_ok=True)
    summ_path = os.path.join(base, "certificate_summary.json")
    summ = {}
    if os.path.exists(summ_path):
        with open(summ_path) as fh:
            summ = json.load(fh)
    print(f"{'k':>3} {'max part':>8} {'E_k':>9} {'s_X':>8} {'polys':>6} {'monomials':>10} {'direct':>6} {'certified':>10} {'strict':>7} {'seconds':>8}")
    ok = True
    for k in range(a.kmin, a.kmax + 1):
        t = time.time()
        c = Certificate(k, part_set(k))
        res = c.run()
        E = int(c.E.p) / int(c.E.q)
        sx = ",".join(str(res["cases"][n]["s0"]) if res["cases"][n] else "-" for n in ("I", "II", "III", "IV"))
        print(f"{k:>3} {max(c.B):>8} {E:>9.4f} {sx:>8} {res['count']:>6} {res['monomials']:>10} {res['direct']:>6} "
              f"{str(res['good']):>10} {str(res['strict']):>7} {time.time()-t:>8.2f}", flush=True)
        ok &= res["good"]
        summ[str(k)] = summary(c, res)
        if k in js and res["good"]:
            with open(os.path.join(here, f"certificate_k{k}.json"), "w") as fh:
                json.dump(to_json(c, res), fh)
    with open(summ_path, "w") as fh:
        json.dump(dict(sorted(summ.items(), key=lambda kv: int(kv[0]))), fh, indent=1)
    sys.exit(0 if ok else 1)
