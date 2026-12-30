"""Optional construction from the short seed by constrained optimization.

After eliminating side 6, 19 copies of the four stationarity equations,
one closure equation and one level equation give 114 equations. The
unknowns are 18 coefficients, the level and 19 sets of 5 unknowns
(t1, t2, t3, t5, mu). All arrays are zero-based. The system uses the
lengths normalized by a4, including in the multiplier equation.
"""

import json
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq

if not __debug__:
    raise RuntimeError("Run Python without -O or -OO.")
ctx.prec = 360
RHO = arb(2) ** (-200)
PAIRS = [(i, j) for i in range(5) for j in range(i + 1, 5)]
FEATURES = [("c", i, j) for i, j in PAIRS if (i, j) != (3, 4)] + [("s", i, j) for i, j in PAIRS]
FREE = [0, 1, 2, 4]
COUNT = 19
NCOEFF = len(FEATURES) - 1
assert FEATURES[NCOEFF] == ("s", 3, 4)


def midpoint(x):
    return arb(x.mid())


def lengths(L):
    L = [Fraction(str(x)) for x in L]
    return [arb(fmpq((x / L[3]).numerator, (x / L[3]).denominator)) for x in L]


def contact(coef, t, a):
    """Return f,g, gradients and Hessians, plus the 19 features and gradients."""
    z = arb(0)
    f = z
    gf = [z] * 5
    Hf = [[z] * 5 for _ in range(5)]
    g = sum((a[i] * a[i] for i in range(5)), z) - a[5] * a[5]
    gg = [z] * 5
    Hg = [[z] * 5 for _ in range(5)]
    phi = []
    dphi = []

    def add_pair(G, H, i, j, w, d1, d2):
        G[j] = G[j] + w * d1
        G[i] = G[i] - w * d1
        H[i][i] = H[i][i] + w * d2
        H[j][j] = H[j][j] + w * d2
        H[i][j] = H[i][j] - w * d2
        H[j][i] = H[j][i] - w * d2

    C = {(i, j): (t[j] - t[i]).cos() for i, j in PAIRS}
    S = {(i, j): (t[j] - t[i]).sin() for i, j in PAIRS}
    for k, (ty, i, j) in enumerate(FEATURES):
        c, s = (C[i, j], S[i, j])
        v, d1, d2 = (2 * c, -2 * s, -2 * c) if ty == "c" else (-2 * s, -2 * c, 2 * s)
        phi.append(v)
        D = [z] * 5
        D[j] = D[j] + d1
        D[i] = D[i] - d1
        dphi.append(D)
        f = f + coef[k] * v
        add_pair(gf, Hf, i, j, coef[k], d1, d2)
    for i, j in PAIRS:
        w = a[i] * a[j]
        c, s = (C[i, j], S[i, j])
        g = g + w * 2 * c
        add_pair(gg, Hg, i, j, w, -2 * s, -2 * c)
    return (f, g, gf, gg, Hf, Hg, phi, dphi)


def system(X, a):
    """Assemble Lagrange multiplier equations and their Jacobian."""
    coef = list(X[:NCOEFF]) + [arb(1)]
    c0 = X[NCOEFF]
    n = len(X)
    F = []
    J = [[arb(0)] * n for _ in range(6 * COUNT)]
    PH = []
    for m in range(COUNT):
        b = NCOEFF + 1 + 5 * m
        t = [None] * 5
        t[3] = arb(0)
        for u, i in enumerate(FREE):
            t[i] = X[b + u]
        mu = X[b + 4]
        f, g, gf, gg, Hf, Hg, phi, dphi = contact(coef, t, a)
        PH.append(phi)
        r = 6 * m
        for u, i in enumerate(FREE):
            F.append(gf[i] - mu * gg[i])
            for w, j in enumerate(FREE):
                J[r + u][b + w] = Hf[i][j] - mu * Hg[i][j]
            J[r + u][b + 4] = -gg[i]
            J[r + 4][b + u] = gg[i]
            J[r + 5][b + u] = gf[i]
            for k in range(NCOEFF):
                J[r + u][k] = dphi[k][i]
        F.append(g)
        F.append(f - c0)
        for k in range(NCOEFF):
            J[r + 5][k] = phi[k]
        J[r + 5][NCOEFF] = arb(-1)
    return (F, J, PH)


def initial(d, a):
    X = [arb(x) for x in d["coefficients"][:NCOEFF]] + [arb(d["level"])]
    for t in d["contacts"]:
        t = [arb(x) for x in t]
        _, _, gf, gg, *_ = contact(X[:NCOEFF] + [arb(1)], [t[0], t[1], t[2], arb(0), t[4]], a)
        mu = sum((midpoint(gf[i] * gg[i]) for i in FREE), arb(0)) / sum(
            (midpoint(gg[i] * gg[i]) for i in FREE), arb(0)
        )
        X += [t[0], t[1], t[2], t[4], midpoint(mu)]
    return [midpoint(x) for x in X]


def newton(X, a, verbose=True):
    """Candidate generation only. The interval inclusion is checked later."""
    n = len(X)
    for s in range(12):
        F, J, _ = system(X, a)
        r = max(abs(float(x.mid())) for x in F)
        if verbose:
            print("Newton", s, f"residual {r:.2e}")
        if r < 1e-100:
            return X
        if not r < 1000.0:
            return None
        try:
            dX = arb_mat([[midpoint(x) for x in l] for l in J]).solve(
                arb_mat([[midpoint(x)] for x in F])
            )
        except ZeroDivisionError:
            return None
        X = [midpoint(X[i] - dX[i, 0]) for i in range(n)]
    return None


def krawczyk(X, a):
    """Bound the image of the radius 2^-200 box under x -> x - Y F(x)."""
    n = len(X)
    F0, J0, _ = system(X, a)
    try:
        Y = arb_mat([[midpoint(x) for x in l] for l in J0]).inv()
    except ZeroDivisionError:
        return (False, None, None, float("inf"), float("inf"))
    Y = arb_mat([[midpoint(Y[i, j]) for j in range(n)] for i in range(n)])
    B = [arb(x.mid(), RHO) for x in X]
    _, J1, PH = system(B, a)
    M = Y * arb_mat(J1)
    YF = Y * arb_mat([[x] for x in F0])
    ok = True
    worst = norm = arb(0)
    for i in range(n):
        s = arb(0)
        for j in range(n):
            s = s + abs((arb(1) if i == j else arb(0)) - M[i, j])
        e = abs(YF[i, 0]) / RHO + s
        ok = ok and bool(e < 1) and bool(s < 1)
        worst = worst.max(e.upper())
        norm = norm.max(s.upper())
    return (ok, B, PH, worst, norm)


def minors(PH):
    """Compute each maximal minor of the 19 by 20 evaluation matrix."""
    EV = [[arb(1)] + PH[m] for m in range(COUNT)]
    return [
        arb_mat([[EV[m][k] for k in range(20) if k != q] for m in range(COUNT)]).det()
        for q in range(20)
    ]


def binary_interval(x):
    """Output endpoints that strictly enclose the entire Arb ball."""
    c = float(x.mid())
    eps = abs(c) * 2.3e-16 + 1e-300
    lo, hi = c - eps, c + eps
    assert arb(lo) < x < arb(hi)
    return f"{lo:.17g} {hi:.17g}"


def construct(directory, output):
    import verify

    ctx.prec = 360
    d = json.loads((directory / "seed.json").read_text())
    assert tuple(d["lengths"]) == verify.LENGTHS
    a = lengths(d["lengths"])
    X = newton(initial(d, a), a)
    assert X is not None and len(X) == 114
    ok, B, PH, worst, norm = krawczyk(X, a)
    assert ok and norm < arb("1.3e-51") and worst < arb("1.2e-39")
    print("114-variable Krawczyk test at 360 bits, radius 2^-200")
    print("  norm bound", norm.str(7), "rowwise inclusion factor", worst.str(7))

    names = ["cos" if ty == "c" else "sin" for ty, i, j in FEATURES]
    labels = [f"{name}{i + 1}{j + 1}" for name, (_, i, j) in zip(names, FEATURES)]
    for label, det in zip(["constant"] + labels, minors(PH)):
        assert not det.contains(0)
        print(f"  determinant omitting {label:8s} {det.str(11)}")

    def decimal(x):
        return x.mid().str(90, radius=False)

    rebuilt = {
        "lengths": d["lengths"],
        "functions": labels,
        "coefficients": [decimal(x) for x in X[:18]] + ["1"],
        "level": decimal(X[18]),
        "angles": "t1,...,t6 in radians, t4=0",
        "contacts": [],
    }
    projected = list(B[:19])
    with (output / "intervals.txt").open("w", encoding="ascii") as f:
        for val in d["lengths"]:
            print(val, file=f)
        print(19, file=f)
        for k, (ty, i, j) in enumerate(FEATURES):
            print(ty, i, j, binary_interval(B[k]) if k < 18 else "1 1", file=f)
        print(binary_interval(B[18]), file=f)
        print(19, file=f)
        for m in range(19):
            b = 19 + 5 * m
            t = [B[b], B[b + 1], B[b + 2], arb(0), B[b + 3]]
            projected.extend(t[:3])
            # Check orientation in gauge 4 to identify the solution uniquely.
            wr = sum((a[j] * t[j].cos() for j in range(4)), arb(0))
            wi = sum((a[j] * t[j].sin() for j in range(4)), arb(0))
            assert (1 if m == 0 else -1) * (t[4].sin() * wr - t[4].cos() * wi) > 0
            x = -(wr + a[4] * t[4].cos()) / a[5]
            y = -(wi + a[4] * t[4].sin()) / a[5]
            t.append(arb.atan2(y, x))
            print(" ".join(f"{float(v.mid()):.17g}" for v in t), file=f)
            rebuilt["contacts"].append([decimal(v) for v in t])
    (output / "example.json").write_text(json.dumps(rebuilt, indent=2) + "\n")
    (output / "table.txt").write_bytes((directory / "table.txt").read_bytes())
    # The 114-variable root projects to the 76-variable equations by closure
    # and stationarity. Compare every coordinate to BOTH fixed centers.
    for ref in (json.loads((directory / "example.json").read_text()), rebuilt):
        center = verify.witness(ref)
        assert len(projected) == len(center) == 76
        assert all(abs(v - y) < arb(2) ** (-190) for v, y in zip(projected, center))
    print("  both fine boxes contain the projected 114-variable root")
    print("  20 nonzero maximal minors")


if __name__ == "__main__":
    import sys

    construct(Path(sys.argv[1]), Path(sys.argv[2]))
