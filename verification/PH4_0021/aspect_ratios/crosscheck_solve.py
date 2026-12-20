"""PH4_0021 の二つの連立式を float の二分法で解く (crosscheck_equations.py と同じ式、z = -w)。crosscheck_matrix.py が使う。
gaussian=True は S = 1 (全部の標本で g = 1/2, h = 1) で、実際の式が論文の式と同じになる場合。"""

PAPER = dict(a=4.5, b=4.5, v=1.25, c0=6.75)
MIX = dict(beta=81 / 16, c=63 / 8, comps=[(2 / 3, 81 / 64, 7 / 32), (1 / 3, 81 / 4, 8.0)])
GAUSS = dict(beta=4.5, c=6.75, comps=[(1.0, 4.5, 1.25)])


def bisect(f, lo, hi, it=90):
    flo = f(lo)
    for _ in range(it):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def actual_q(P, N, w=1.0, gaussian=False):
    K = GAUSS if gaussian else MIX
    gam = P / N

    def VB(q, u):
        V, B = w + K["c"], K["beta"]
        for pi, ai, vi in K["comps"]:
            D = 1 + gam * (ai * u + vi * q)
            V += pi * vi / D
            B += pi * ai / D
        return V, B

    def u_of(q):
        return bisect(lambda u: u * (1 + P * q * VB(q, u)[1]) - q, 0.0, q)

    def H(q):
        u = u_of(q)
        V, B = VB(q, u)
        return q * V + u * B - 1

    return bisect(H, 1e-15, 1 / (w + K["c"]))


def paper_q(P, N, w=1.0):
    gam = P / N
    A, B, V, C0 = PAPER["a"], PAPER["b"], PAPER["v"], PAPER["c0"]

    def r_of(q):
        return bisect(lambda r: r / q + P * r * (B + A / (1 + gam * (A * r + V * q))) - 1, 0.0, q)

    def H0(q):
        r = r_of(q)
        return (w + C0) * q + B * r + (A * r + V * q) / (1 + gam * (A * r + V * q)) - 1

    return bisect(H0, 1e-15, 1 / (w + C0))
