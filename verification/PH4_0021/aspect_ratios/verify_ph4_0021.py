#!/usr/bin/env python3
"""PH4_0021, counterexample A. Python 3.10+, standard library only.

Run without flags for exact certificates and sample enclosures.
Example: python verify_ph4_0021.py --P 64 --N 64640/1917 --w 1 --digits 12
Use --csv table.csv to save the intervals. Optional flags --finite (NumPy),
--resultants (SymPy) and --plot name.png (Matplotlib, NumPy and Japanese font)
provide additional checks and a figure. The analytic limit argument is
given in the proof. This program checks the identities and inequalities
and brackets the two limiting roots. No PaperHoles routine is imported.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

ZERO = Q(0)
ONE = Q(1)
DELTA = Q(1, 2)
# (probability, S). The scale is shared by all coordinates of a sample.
MIX = ((Q(2, 3), Q(1, 2)), (Q(1, 3), Q(2)))
SIGMA = (-1, 0, 1, 1)  # constant through cubic
MARGIN = Q(7, 16)


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def coefficients(values):
    """Monomial coefficients of the interpolant at 0,...,len(values)-1."""
    ans = [ZERO] * len(values)
    basis = [ONE]
    row = list(values)
    for k in range(len(values)):
        for j, c in enumerate(basis):
            ans[j] += row[0] * c
        row = [b - a for a, b in zip(row, row[1:])]
        # binom(X,k+1) = binom(X,k)*(X-k)/(k+1)
        basis = [(a - k*b)/(k+1) for a, b in zip([ZERO]+basis, basis+[ZERO])]
    return tuple(ans)


def kernel(hi, hj, scale):
    """Compute Cov(sigma(X),sigma(Y)) as a polynomial in T_ij by Wick.
    Var X=hi, Var Y=hj, Cov(X,Y)=scale*T_ij. Formal evaluations at
    0,1,2,3 recover the degree <=3 polynomial even outside the PSD cone.
    """
    def value(z):
        @lru_cache(None)
        def moment(i, j):
            if i == j == 0:
                return ONE
            if i == 0:
                return (j-1)*hj*moment(0, j-2) if j > 1 else ZERO
            a = (i-1)*hi*moment(i-2, j) if i > 1 else ZERO
            b = j*scale*z*moment(i-1, j-1) if j else ZERO
            return a + b
        return sum(a*b*(moment(i, j)-moment(i, 0)*moment(0, j))
                   for i, a in enumerate(SIGMA) for j, b in enumerate(SIGMA))
    return coefficients([value(z) for z in range(4)])


def make_model(mix):
    """Derive (isotropic shift, T coefficient, (mass, a_i, v_i) rows)."""
    c = beta = ZERO
    rows = []
    for mass, S in mix:
        g = S/2
        h = g + DELTA
        full = kernel(h, h, h)
        # Two noises independently redrawn on the same clean column.
        mean = kernel(h, h, g)
        a, v = mean[1], sum(mean[2:])
        c += mass*(sum(full[2:])-v)
        beta += mass*(full[1]-a)
        rows.append((mass, a, v))
    return c, beta, tuple(rows)


ACTUAL = make_model(MIX)
PAPER = make_model(((ONE, ONE),))
C, B, ROWS = ACTUAL
C0, B0, ((_, A0, V0),) = PAPER
(_, AL, VL), (_, AH, VH) = ROWS


def boundary(P, w):
    """Positive N below this value violate the relaxed test. w=0 is a limit."""
    if isinstance(P, (int, Q)):
        P, w = Q(P), Q(w)
    k = 8*w + 63
    return 10*P*(9*P-k)/(k*(P+k))


def violation(P, N, w):
    P, N, w = Q(P), Q(N), Q(w)
    upper = 1/(w+C)
    return 1-1/P-(w+C0)*upper-V0*upper/(1+P/N*V0*upper)


def certificates():
    check(sum(p*s for p, s in MIX) == 1, "isotropy")
    check(sum(p*(s-1)**2 for p, s in MIX) == Q(1, 2), "scale variance")
    check(kernel(ONE, ONE, ONE) == (0, 9, 2, 6), "Hermite kernel")
    check(PAPER == (Q(27, 4), Q(9, 2), ((1, Q(9, 2), Q(5, 4)),)), "paper")
    check(ACTUAL == (Q(63, 8), Q(81, 16),
                     ((Q(2, 3), Q(81, 64), Q(7, 32)), (Q(1, 3), Q(81, 4), 8))),
          "actual constants")
    # Polynomial in the two marginal variances, degree <=1 in each
    # for the nonconstant cross terms of this degree-three activation.
    for hi in [Q(1, 2), Q(7, 4)]:
        for hj in [Q(3, 4), Q(3, 2)]:
            for g in [Q(1, 4), ONE, Q(3, 2)]:
                check(kernel(hi, hj, g) == (0, 9*hi*hj*g, 2*g*g, 6*g**3),
                      "non-unit diagonal covariance")
    check(1/(1+C) == Q(8, 71), "resolvent upper bound")
    check(violation(Q(64), Q(8), ONE) == Q(30815, 686144), "64,8")
    check(boundary(Q(64), ONE) == Q(64640, 1917), "w=1 boundary")
    check(boundary(Q(64), ZERO) == Q(36480, 889), "w down to 0")
    # After multiplying by k P (k N + 10 P), difference is a polynomial
    # of degree <=2 in each of P,k, and <=1 in N. Tensor interpolation.
    for P in map(Q, (1, 8, 64)):
        for N in map(Q, (1, 19)):
            for w in map(Q, (0, 1, 5)):
                k = 8*w+63
                num = 10*P*(9*P-k)-k*N*(P+k)
                check(violation(P, N, w)*k*P*(k*N+10*P) == num, "boundary polynomial")
    for P in (Q(71, 9), Q(8), Q(64), Q(2**12)):
        b = boundary(P, ONE)
        if b > 0:
            h = min(b/2, Q(1, 10**20))
            check(violation(P, b-h, ONE) > 0 == violation(P, b, ONE)
                  and violation(P, b+h, ONE) < 0, "open boundary")
    # Di <= k_i D0 coefficient by coefficient. Thus the true
    # isotropic contribution exceeds the paper contribution by >7/16.
    caps = [max(ONE, a/A0, v/V0) for _, a, v in ROWS]
    weight = sum(p*v/k for (p, _, v), k in zip(ROWS, caps))
    check(caps == [1, Q(32, 5)] and weight == Q(9, 16), "denominator caps")
    check(C-C0+min(ZERO, weight-V0) == MARGIN, "Eq. 19 residual")

    # A separate q-only test. Clear all three positive denominators.
    # x = u/q, t = (P/N)*q. Degrees <=4 in x and <=3 in t.
    def cleared(x, t):
        a, b, c = AL*x+VL, AH*x+VH, A0*x+V0
        e = C-C0-MARGIN+(B-B0)*x
        return ((e+ROWS[0][0]*a/(1+t*a)+ROWS[1][0]*b/(1+t*b)-c/(1+t*c))
                * prod(1+t*z for z in (a, b, c)))
    tx = [coefficients([cleared(Q(x), Q(t)) for t in range(4)]) for x in range(5)]
    poly = [coefficients(list(row)) for row in zip(*tx)]
    # Subtract (1+x)(2 - 23xt + 68x^2 t^2). The remainder is
    # coefficientwise nonnegative. The subtracted quadratic is positive.
    lower = [(2, 2), (0, -23, -23), (0, 0, 68, 68), ()]
    for row, low in zip(poly, lower):
        for j, val in enumerate(row):
            check(val >= (low[j] if j < len(low) else 0), "polynomial minorant")
    check(23**2 < 4*2*68, "quadratic discriminant")
    gap = MARGIN/(18*(18+MARGIN))
    check(gap == Q(7, 5310) and (168+B0)*Q(1, 10**6) < gap, "density tolerance")
    print("PASS: Wick coefficients, ratio thresholds, residual, q-only and density margins")
    print("actual =", C, B, " / ", " ; ".join(" ".join(map(str, row)) for row in ROWS))
    print("P=64: w=1", boundary(Q(64), ONE), "| w->0+", boundary(Q(64), ZERO))
    print("E19/P < -7/16 with normalized traces; q_paper - q_actual > 7/5310 at w=1")
    for j, row in enumerate(poly):
        print("cleared t^%s (ascending x):" % j, " ".join(map(str, row)))


def root_interval(model, P, N, w, digits):
    """Certified bracket using monotonicity in u at fixed q.
    F(u) = u/q + P B(q,u) u - 1. H(u) = V(q,u) q + B(q,u) u - 1.
    F and H increase in u. Opposite signs certify the outer bisection.
    If the signs never split, bound the outer distance by H/(w+c).
    """
    c, beta, rows = model
    gamma = P/N
    target = Q(1, 10**(digits+2))

    def values(q, u):
        b = beta
        h = (w+c)*q + beta*u - 1
        for mass, a, v in rows:
            y = a*u + v*q
            factor = mass/(1+gamma*y)
            b += a*factor
            h += y*factor
        return u/q + P*u*b-1, h

    lo, hi = ZERO, ONE/(w+c)
    slope_u = beta + sum(m*a for m, a, v in rows)
    while hi-lo > target:
        q = (lo+hi)/2
        left, right = ZERO, q
        while True:
            u = (left+right)/2
            f, h = values(q, u)
            if f <= 0 <= h:
                hi = q
                break
            if h <= 0 <= f:
                lo = q
                break
            if f > 0:
                right = u
            else:
                left = u
            # Both signs agree. Clamp in case q is exactly the outer root.
            if (right-left)*slope_u*2 <= target*(w+c):
                a, b = values(q, left)[1], values(q, right)[1]
                if a >= 0:
                    hi = q
                elif b <= 0:
                    lo = q
                else:
                    return max(lo, q-b/(w+c)), min(hi, q-a/(w+c))
                break
    return lo, hi


def display(num, digits, up):
    scaled = num*10**digits
    k = -((-scaled.numerator)//scaled.denominator) if up else scaled.numerator//scaled.denominator
    return f"{k//10**digits}.{k%10**digits:0{digits}d}"


def run_case(P, N, w, digits):
    check(min(P, N, w) > 0, "P,N,w must all be positive")
    al, ah = root_interval(ACTUAL, P, N, w, digits)
    pl, ph = root_interval(PAPER, P, N, w, digits)
    check(0 < al <= ah < 1/(C+w) and 0 < pl <= ph, "root enclosures")
    if 1/ah-1/pl <= MARGIN:
        raise ArithmeticError("insufficient separation at this precision; increase --digits")
    row = [str(P), str(N), str(w), str(violation(P, N, w)),
           display(al, digits, False), display(ah, digits, True),
           display(pl, digits, False), display(ph, digits, True)]
    print(f"P={P}, N={N}, w={w}    actual [{row[4]}, {row[5]}]   paper [{row[6]}, {row[7]}]")
    return row



def finite_check():
    """Optional finite-d diagnostic. NumPy only. No limit claim from sampling."""
    import numpy as np
    rng = np.random.default_rng(20261220)

    def matrix(d, p, n, audit=False):
        W = rng.standard_normal((p, d))/np.sqrt(d)
        T = W@W.T
        g = np.where(rng.random(n) < 2/3, 0.25, 1.0)
        eta = (W @ rng.standard_normal((d, n)))*np.sqrt(g)
        noise = 0.5*T
        var = np.diag(noise)[:, None]
        m = eta**3 + eta**2 + 3*eta*var + var - 1
        m1 = 3*(eta**2+var)+2*eta
        m2 = 3*eta+1
        U = (m@m.T+noise*(m1@m1.T)+2*noise**2*(m2@m2.T))/n+6*noise**3
        if audit:
            # Independent integration of (11). A pair of coordinates needs
            # only two independent standard normals. Order 4 covers degree 6.
            nodes, weights = np.polynomial.hermite_e.hermegauss(4)
            weights /= np.sqrt(2*np.pi)
            U2 = np.zeros_like(U)
            for i in range(p):
                for j in range(p):
                    a = np.sqrt(noise[i, i])
                    b = noise[i, j]/a
                    c = np.sqrt(max(0, noise[j, j]-b**2))
                    for z, wz in zip(nodes, weights):
                        for v, wv in zip(nodes, weights):
                            f = eta[i]+a*z
                            l = eta[j]+b*z+c*v
                            U2[i, j] += wz*wv*np.mean((f**3+f**2-1)*(l**3+l**2-1))
            np.testing.assert_allclose(U2, U, rtol=2e-12, atol=2e-11)
            print("PASS: pairwise quadrature vs. (11), max abs error", np.max(abs(U-U2)))
        R = np.linalg.inv(U+np.eye(p))
        return np.trace(R)/p, np.einsum("ij,ji->", T, R)/p

    matrix(9, 7, 11, audit=True)
    print("Seed 20261220; finite-d diagnostic only. P=N=1, w=1, 4 replicates.")
    for d in (64, 128, 256, 512):
        vals = np.array([matrix(d, d, d) for _ in range(4)])
        print(f"d={d:4}: mean(q)={vals[:,0].mean():.8f}  mean(u)={vals[:,1].mean():.8f}")



def plot_regions(path):
    """Optional plot. Matplotlib, NumPy and a Japanese font are required."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.patches import Rectangle
    import numpy as np
    available = {f.name for f in font_manager.fontManager.ttflist}
    choice = next((name for name in ["Noto Sans CJK JP", "Noto Sans JP", "Yu Gothic",
                                     "Meiryo", "Hiragino Sans", "IPAexGothic"]
                   if name in available), None)
    if not choice:
        raise RuntimeError("Install Noto Sans CJK JP or a supported Japanese font for --plot.")
    plt.rcParams.update({"font.family": choice, "mathtext.fontset": "dejavusans",
                         "axes.unicode_minus": False, "axes.linewidth": 0.8})
    ink, dark, teal, pale = "#112e45", "#214f7b", "#5bc6b8", "#e1f3f1"
    sub, edge = "#395a70", "#00726c"
    fig = plt.figure(figsize=(12.6, 7.2), facecolor="white")
    def label(x, y, text, size, color=ink, bold=False, **kwargs):
        fig.text(x, y, text, fontsize=size, va="center", color=color,
                 fontweight="bold" if bold else "normal", **kwargs)
    label(.067, .936, "反例 A で式 (19) が破れる次元比", 21, bold=True)
    label(.067, .872, "色は矛盾を示すために使った評価を表す。すべての色の領域と境界曲線上で、同じ反例が成立する。", 11, sub)
    ax = fig.add_axes([.082, .157, .547, .627], facecolor=pale)
    p = np.sort(np.r_[np.linspace(0, 100, 2501), 7, 71/9, 64])
    start = np.maximum(0., boundary(p, 1))
    extra = np.maximum(0., boundary(p, 0))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 90)
    ax.set_xticks([0, 20, 40, 64, 80, 100])
    ax.set_yticks([0, 20, 40, 60, 80])
    ax.fill_between(p, 0, start, color=dark, lw=0)
    ax.fill_between(p, start, extra, color=teal, lw=0)
    ax.plot(p[extra > 0], extra[extra > 0], color=edge, ls=(0, (4, 3)), lw=1.35)
    ax.plot(p[start > 0], start[start > 0], color=ink, lw=1.35)
    ax.grid(color="#82a5b8", alpha=.19, lw=.65)
    ax.tick_params(length=0, pad=7, colors=sub, labelsize=10.5)
    for k in ("top", "right"):
        ax.spines[k].set_visible(False)
    for k in ("bottom", "left"):
        ax.spines[k].set_color(sub)
    ax.set_xlabel(r"$P=p/d$", size=12, color=ink, labelpad=8)
    ax.set_ylabel(r"$N=n/d$", size=12, color=ink, labelpad=8)
    ax.axvline(64, lw=1.4, color="white", ls=(0, (3, 3)))
    ax.plot([64, 64], [float(boundary(Q(64), ZERO)), 90], lw=1.4,
            color=sub, ls=(0, (3, 3)))
    for y, s, col in [(64, "(64, 64)", ink), (8, "(64, 8)", "white")]:
        ax.scatter([64], [y], s=52, facecolors=col, edgecolors="none", zorder=6)
        ax.annotate(s, (64, y), xytext=(9, 0), va="center", textcoords="offset points",
                    fontsize=10.7, color=col, weight="bold")
    for y, col in [(boundary(Q(64), ONE), dark), (boundary(Q(64), ZERO), edge)]:
        ax.scatter([64], [float(y)], s=62, fc="white", ec=col, lw=2, zorder=6)
    ax.text(6, 76, "全域で成立", color=edge, fontsize=16, fontweight="bold")
    ax.text(6, 68, r"$P>0,\ N>0,\ z=-1$", color=ink, fontsize=12)
    ax.annotate("41.035", xy=(64, float(boundary(Q(64), ZERO))), xytext=(41, 46),
                weight="bold", color=edge, fontsize=10, va="center",
                arrowprops=dict(arrowstyle="-", color=edge, lw=1))
    ax.annotate("33.719", xy=(64, float(boundary(Q(64), ONE))), xytext=(72, 30),
                weight="bold", color="white", fontsize=10, va="center",
                arrowprops=dict(arrowstyle="-", color="white", lw=1))
    for tick in ax.get_xticklabels():
        if tick.get_text()=="64":
            tick.set_weight("bold")
            tick.set_color(ink)
    label(.675, .772, r"$P=64$  での比較", 15, bold=True)
    for y, color, heading, formula, detail in [
        (.672, dark, "上界 8/71 を使う", r"$0<N<64640/1917$", "式 (19) の緩めた必要条件が破れる。"),
        (.485, teal, "評価点を変えて広げる", r"$0<N<36480/889$", "負の実軸で同じ評価を使ったときの和集合。"),
        (.298, pale, "実行列の極限を使う", r"$0<N<\infty$", "上の二領域の外側も、z = −1 で矛盾する。")]:
        fig.add_artist(Rectangle((.675, y-.014), .017, .028, transform=fig.transFigure,
                                 facecolor=color, edgecolor=edge if color==pale else color, lw=.8))
        label(.704, y, heading, 12.5, bold=True)
        label(.704, y-.057, formula, 14.2, dark)
        label(.704, y-.111, detail, 9.4, sub)
    label(.675, .074, "両軸と無限大は対象外。表示範囲の外にも続く。", 9.1, sub)
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)



def check_resultants(table):
    """Optional independent elimination with SymPy, using printed (18),(19).
    Counting roots of a resultant alone does not establish admissibility.
    The monotone brackets already establish this for both positive branches.
    """
    from sympy import symbols, Rational as F, together, resultant, Poly, QQ
    q, u = symbols("q u")
    for row in table:
        P, N, w = (F(s) for s in row[:3])
        D0 = 1+P/N*(F(9, 2)*u+F(5, 4)*q)
        D1 = 1+P/N*(F(81, 64)*u+F(7, 32)*q)
        D2 = 1+P/N*(F(81, 4)*u+8*q)
        true_b = F(81, 16)+F(27, 32)/D1+F(27, 4)/D2
        true_v = w+F(63, 8)+F(7, 48)/D1+F(8, 3)/D2
        actual = q-u-P*q*u*true_b, 1-q*true_v-u*true_b
        printed = (u*(1/q+F(9, 2)*P+P*F(9, 2)/D0)-1,
                   P*(w+F(27, 4))+P*F(5, 4)/D0+(1-P)/q-u/q**2)
        for offset, equations in [(4, actual), (6, printed)]:
            a, b = [together(f).as_numer_denom()[0] for f in equations]
            poly = Poly(resultant(a, b, u), q, domain=QQ)
            low, high = (F(s) for s in row[offset:offset+2])
            check(not poly.is_zero and poly.count_roots(low, high) == 1,
                  "resultant did not isolate one q in this interval; try more digits")
    print(f"PASS: both rational resultant root counts for {len(table)} case(s)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--P", type=Q)
    parser.add_argument("--N", type=Q)
    parser.add_argument("--w", type=Q, default=ONE)
    parser.add_argument("--digits", type=int, default=10)
    parser.add_argument("--csv", help="write outward-rounded q brackets")
    parser.add_argument("--finite", action="store_true", help="optional direct finite-d check with NumPy")
    parser.add_argument("--plot", help="write figure with NumPy, Matplotlib and a Japanese font")
    parser.add_argument("--resultants", action="store_true", help="optional independent root count with SymPy")
    args = parser.parse_args()
    if (args.P is None) != (args.N is None) or args.digits < 3:
        parser.error("supply --P and --N together, use --digits >= 3")
    certificates()
    cases = [(1, 1), (7, 1), (8, 64), (64, 8), (64, Q(64640, 1917)),
             (64, 38), (64, 64), (64, 4096), (4096, 63)]
    if args.P is not None:
        cases = [(args.P, args.N)]
    table = [run_case(Q(p), Q(n), args.w, args.digits) for p, n in cases]
    if args.resultants:
        check_resultants(table)
    if args.plot:
        plot_regions(args.plot)
    if args.finite:
        finite_check()
    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["P", "N", "w", "relaxed_lhs_minus_rhs", "actual_lo",
                             "actual_hi", "paper_lo", "paper_hi"])
            writer.writerows(table)


if __name__ == "__main__":
    main()
