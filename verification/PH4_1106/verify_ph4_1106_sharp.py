#!/usr/bin/env python3
"""PH4_1106. Python 3.9+, standard library only. Run without -O.

Exact probabilities and outward rational intervals for logs and square roots.
Finite checks complement the analytic proof in PH4_1106_sharp.md.
No network access or files from the repository are needed.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from random import Random

if not __debug__:
    raise SystemExit("Run without -O so that the verification assertions are active.")

SCALE = 10**70
TERMS = 75


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


class Box:
    """Closed interval. Round outward after each arithmetic operation."""

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        self.lo = Q(floor(Q(lo) * SCALE), SCALE)
        self.hi = Q(ceil(Q(hi) * SCALE), SCALE)
        assert self.lo <= self.hi

    def __add__(self, other):
        y = box(other)
        return Box(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        y = box(other)
        vals = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Box(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = box(other)
        assert y.lo > 0
        return self * Box(1/y.hi, 1/y.lo)

    def __rtruediv__(self, other):
        return box(other) / self

    def agrees(self, y):
        d = self - y
        assert d.lo <= 0 <= d.hi and d.hi - d.lo < Q(1, 10**32)

    def show(self, places=18):
        def fmt(z):
            a, b = divmod(abs(z), 10**places)
            return ("-" if z < 0 else "") + f"{a}.{b:0{places}d}"
        lo, hi = floor(self.lo * 10**places), ceil(self.hi * 10**places)
        assert hi - lo <= 2
        return f"[{fmt(lo)}, {fmt(hi)}]"


def box(x):
    return x if isinstance(x, Box) else Box(x)


def sqrt(x):
    y = box(x)
    assert y.lo >= 0
    a = isqrt(floor(y.lo * SCALE**2))
    b = isqrt(floor(y.hi * SCALE**2)) + 1
    return Box(Q(a, SCALE), Q(b, SCALE))


def small_log(x):
    """1 <= x <= 2. Positive atanh series with explicit tail bound.

    The integer p bounds SCALE*z**(2*j+1) from below with error < 9/8,
    because each floor costs < 1 and z**2 <= 1/9. Each summand in
    scaled units is therefore underestimated by < 3 (before doubling).
    """
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    a, b = z.numerator**2, z.denominator**2
    p = floor(SCALE*z)
    total = 0
    for j in range(TERMS):
        total += p // (2*j+1)
        p = (p*a) // b
    tail = Q(9, 4*(2*TERMS+1)*3**(2*TERMS+1))
    return Box(Q(2*total, SCALE), Q(2*(total+3*TERMS), SCALE) + tail)


LN2 = small_log(Q(2))


@lru_cache(maxsize=8192)
def log_point(x):
    assert isinstance(x, Q) and x > 0
    if x == 1:
        return Box(0)
    r = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / (Q(2)**r)
    if y < 1:
        y *= 2
        r -= 1
    return small_log(y) + r*LN2


def ln(x):
    if isinstance(x, Box):
        return Box(log_point(x.lo).lo, log_point(x.hi).hi)
    return log_point(Q(x))


def lg(x):
    return ln(x)/LN2


def entropy(row):
    return sum((-p*lg(p) for p in row if p), Box(0))


def h(p):
    return entropy((p, 1-p))


def increasing_root(func, lo, hi, steps=110):
    lo, hi = Q(lo), Q(hi)
    assert func(lo).hi < 0 and func(hi).lo > 0
    for _ in range(steps):
        mid = (lo+hi)/2
        v = func(mid)
        if v.hi < 0:
            lo = mid
        else:
            assert v.lo > 0
            hi = mid
    return Box(lo, hi)


def constants():
    u = increasing_root(lambda x: ln(1+x) - 2*x/(1+x), 1, 5)
    c = 1/sqrt(u)
    kappa = ln(1+u)/sqrt(u)
    C = kappa/LN2
    assert Q(3, 4) < kappa.lo < kappa.hi < Q(81, 100)
    assert ln(1+u).lo > 1
    print("u* =", u.show(), "  c* =", c.show())
    print("kappa (nats) =", kappa.show(), " C (bits) =", C.show())

    # Delta in section 9: b >= exp(-2) on the deterministic branch.
    common = {}
    for k in range(1, 5):
        def eq(e):
            return -(1+e)*ln(1-e) - e*ln(Q(k)/e)
        e = Box(Q(1, 2)) if k == 4 else increasing_root(eq, Q(1, 10), Q(9, 10))
        val = eq(e)
        assert val.lo <= 0 <= val.hi
        assert ln(e/(k*(1-e))).lo > -2
        nats = -2*ln(1-e)/sqrt(e)
        common[k] = nats/sqrt(k+1)
        slope = e*(1+Q(1, k)) + ln(1-e)
        assert slope.lo > 0 if k <= 3 else slope.hi < 0
        if k == 1:
            assert nats.lo > Q(112, 100)
        print(f"deterministic k={k}  eps={e.show()}  R/sqrt(eps)={(nats/LN2).show()}"
              f"  R/sqrt(M eps)={(common[k]/LN2).show()}")
    assert common[4].hi < Q(88, 100) < common[3].lo
    assert (common[3]*sqrt(Q(3, 2))).hi < (common[1]*sqrt(2)).lo

    # e (Euler's number) > 65/24, from the exponential series.
    assert Q(65, 24)*Q(81, 100) > 2 + Q(18, 100)
    assert Q(81, 100) + Q(3, 8) - Q(81, 100)*Q(9, 73) < Q(109, 100)
    L = Q(88, 100)
    for t in (Q(0), Q(3, 8)):
        a = Q(81, 100) - Q(18, 100)*t
        v = Q(81, 100) + t/4
        assert a*(a+t) >= v*v
        assert (a+t)**2 + L*L*(t*t-1) - 2*L*t*v < 0
    return C


def bayes(weights, rows):
    """Posterior rescore and posterior KL, independently of closed forms."""
    assert sum(weights) == 1 and min(weights) >= 0
    assert len(weights) == len(rows)
    assert all(len(r) == len(rows[0]) and sum(r) == 1 and min(r) >= 0 for r in rows)
    R, I, J = Box(0), Box(0), Box(0)
    qs = []
    for col in zip(*rows):
        q = sum(w*p for w, p in zip(weights, col))
        qs.append(q)
        if not q:
            continue
        post = [w*p/q for w, p in zip(weights, col)]
        assert sum(post) == 1
        m = sum(r*p for r, p in zip(post, col))
        moment2 = sum(w*p*p for w, p in zip(weights, col))
        assert m*q == moment2 and q <= m <= 1
        rdl = lg(m/q)
        kl = sum((r*lg(r/w) for r, w in zip(post, weights) if r), Box(0))
        gap = lg(m) - sum((r*lg(p) for r, p in zip(post, col) if r), Box(0))
        assert gap.hi >= 0 and kl.hi >= 0
        R += q*rdl
        I += q*kl
        J += q*gap
    I.agrees(entropy(qs) - sum(w*entropy(row) for w, row in zip(weights, rows)))
    (R-I).agrees(J)
    return R, I, J


def example(k, eps, p, C):
    assert 0 < eps < 1 and 0 <= k*p <= 1
    weights = [1-eps] + [eps/k]*k
    rows = [[1-k*p]+[p]*k]
    rows += [[Q(i == j) for i in range(k+1)] for j in range(1, k+1)]
    R, I, J = bayes(weights, rows)
    q = (1-eps)*p + eps/k
    R.agrees(k*q*lg(((1-eps)*p*p+eps/k)/(q*q)) - (1-k*q)*lg(1-eps))
    I.agrees(h(k*q) - (1-eps)*h(k*p) + eps*lg(k))
    assert (h(eps)+eps*lg(k)-I).hi >= 0
    assert (C*sqrt(k*eps)-J).lo >= 0
    return R, I, J


def specified(C):
    print("\nSpecified binary example (outward endpoints)")
    for n in (4, 8, 16, 32, 64):
        t = Q(1, 2**n)
        eps = t*t
        q = t+t*t-t**3
        R, I, J = example(1, eps, t, C)
        R.agrees(q*lg((2-eps)/(1+t-eps)**2)-(1-q)*lg(1-eps))
        print(f"n={n:2d}  R/t={(R/t).show()}  BIG/t={(I/t).show()}  J/t={(J/t).show()}")
        if n == 16:
            assert Q("0.999993244608976443") < (R/t).lo < (R/t).hi < Q("0.999993244608976444")
            assert (h(eps)-I).lo > 0

    print("\nNear-optimal symmetric examples: c is a rational approximation")
    c = Q("0.50497621222783877364406161920432")
    for k in (1, 2, 4, 16, 32):
        t = Q(1, 2**40)
        R, I, J = example(k, k*t*t, c*t, C)
        norm = k*t
        print(f"M={k+1:2d}  R/sqrt(k eps)={(R/norm).show()}  J/sqrt(k eps)={(J/norm).show()}")
        assert (C-J/norm).hi < Q(1, 10**9)
        assert (R/norm-C).lo > 0   # R and J have different global constants.


def fixed_design(C):
    print("\nFixed experiment: posterior tail and first Q_n (k=1, c=1)")
    # Block l performs Q_n,L_n for n=1+v_2(l); each block uses two actions.
    schedule = [(ell & -ell).bit_length() for ell in range(1, 2**12+1)]
    for n in range(1, 13):
        assert 1+schedule.index(n) == 2**(n-1)
        assert schedule.count(n) == 2**(12-n)
    errors = [Q(1, 16)]
    for _ in range(6):
        errors.append(errors[-1]**2)
    weights = [e/(1+e) for e in errors[:-1]]
    tail_mass = 1-errors[-1]  # exact mass of the unexpanded zero tail
    for e, w in reversed(list(zip(errors, weights))):
        tail_mass *= 1-w
        assert tail_mass == 1-e
        assert e-w == e*w
    for n, (e, w) in enumerate(zip(errors, weights), 1):
        if n > 4:
            break
        # Q_n sees w, while the full true-atom error is e.  A rational p
        # approximates sqrt(w) within 10^-70, so all probabilities are exact.
        p = sqrt(w).lo
        R, I, J = example(1, w, p, C)
        # Independently enclose the exact irrational local law with t=sqrt(w).
        t0 = sqrt(w)
        q0 = (1-w)*t0+w
        R0 = q0*lg((2-w)/((1+t0-w)*(1+t0-w))) - (1-q0)*lg(1-w)
        I0 = h(q0)-(1-w)*h(t0)
        R.agrees(R0)
        I.agrees(I0)
        (R0-I0).agrees(J)
        print(f"n={n}  w/e={(Box(w/e)).show()}  R/sqrt(e)={(R0/sqrt(e)).show()}"
              f"  J/sqrt(e)={((R0-I0)/sqrt(e)).show()}")
        q = (1-w)*p + w
        assert w/q <= 2*sqrt(w).lo
        # Bayes update of L_n reveals the coordinate exactly.
        assert (1-w)*(1-p) == 1-q and (w/q)*q == w


def extra_checks(C):
    rng = Random(1106)

    def random_row(size):
        values = [rng.randrange(8) for _ in range(size)]
        values[rng.randrange(size)] += 1
        return [Q(x, sum(values)) for x in values]

    count = 0
    for M in (1, 2, 3, 5, 8):
        for _ in range(12):
            weights = random_row(5)
            eps = 1-weights[0]
            rows = [random_row(M) for _ in weights]
            R, I, J = bayes(weights, rows)
            assert (C*sqrt((M-1)*eps)-J).hi >= 0
            assert (sqrt(2*M*eps)/LN2-R).hi >= 0
            count += 1
    for M in (2, 5, 17):
        eps = Q(1, 8)
        rows = [[Q(1, M)]*M]+[[Q(i == j) for i in range(M)] for j in range(M)]
        R, I, J = bayes([1-eps]+[eps/M]*M, rows)
        R.agrees(lg(1+(M-1)*eps))
        I.agrees(eps*lg(M))
    print(f"\nAdditional posterior checks: {count} rational models and 3 uniform models.")
    print("PASS")


if __name__ == "__main__":
    constant = constants()
    specified(constant)
    fixed_design(constant)
    extra_checks(constant)
