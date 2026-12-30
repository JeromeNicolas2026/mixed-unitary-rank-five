"""Verify the M(5) certificate from table.txt, example.json and trace.txt using Arb.

Indices in this file start at zero. The phase with index 3 is fixed at 1
in the 76-variable system. All three gauges are used in the global proof.
The witness is fixed before the subdivision trace is read.
"""

import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from multiprocessing import Pool
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq

if not __debug__:
    raise RuntimeError("Run Python without -O or -OO.")

DATA = Path(__file__).resolve().parents[1] / "data"
LENGTHS = (615, 622, 611, 1974, 1994, 1963)
CHARTS = ((3, 4, 5), (4, 5, 3), (5, 3, 4))
PAIRS = [(i, j) for i in range(5) for j in range(i + 1, 5)]
BASIS = [("cos", i, j) for i, j in PAIRS[:-1]] + [("sin", i, j) for i, j in PAIRS]
ZERO = arb(0)


def lengths():
    return [arb(fmpq(a, 1974)) for a in LENGTHS]


def midpoint(x):
    return arb(x.mid())


def dyadic(decimal, bits=300):
    """Round the exact decimal string to a nearby multiple of 2^-bits."""
    scale = 1 << bits
    x = arb(fmpq(round(Fraction(decimal) * scale), scale))
    assert x.is_exact()
    return x


def coefficients(x):
    """Hermitian upper triangle for f = 2 Re sum M_ij z_j conj(z_i)."""
    M = {ij: acb(0) for ij in PAIRS}
    for (name, i, j), c in zip(BASIS, list(x[:18]) + [arb(1)]):
        M[i, j] += acb(c, 0) if name == "cos" else acb(0, c)
    return M


def norm_squared(x, a, p):
    value = sum((a[j] * a[j] for j in (0, 1, 2, p)), ZERO)
    for k in range(3):
        value += 2 * a[p] * a[k] * x[k].cos()
        for l in range(k + 1, 3):
            value += 2 * a[k] * a[l] * (x[k] - x[l]).cos()
    return value


def phases(x, chart, tau, a):
    """Solve closure for q,r. Obtain angular derivatives by implicit
    differentiation of closure. None means the box needs refinement.
    """
    p, q, r = CHARTS[chart]
    z = [None] * 6
    for k in range(3):
        z[k] = acb(x[k].cos(), x[k].sin())
    z[p] = acb(1)
    w = acb(a[p]) + sum((a[k] * z[k] for k in range(3)), acb(0))
    R = norm_squared(x, a, p)
    if not R > 0:
        return None
    y = 1 / R
    c = -(1 + (a[q] * a[q] - a[r] * a[r]) * y) / (2 * a[q])
    h = y - c * c
    if not h > 0:
        return None
    z[q] = w * acb(c, tau * h.sqrt())
    z[r] = -(w + a[q] * z[q]) / a[r]
    # G + i K = a_q a_r z_r conj(z_q)
    G = (R - a[q] * a[q] - a[r] * a[r]) / 2
    K2 = (a[q] * a[r]) ** 2 - G * G
    if not K2 > 0:
        return None
    K = tau * K2.sqrt()
    T = [[ZERO] * 3 for _ in range(6)]
    S = [[[ZERO] * 3 for _ in range(3)] for _ in range(6)]
    A = [z[k] * z[r].conjugate() for k in range(3)]
    B = [z[k] * z[q].conjugate() for k in range(3)]
    for k in range(3):
        T[k][k] = arb(1)
        T[q][k] = a[k] * a[r] * A[k].imag / K
        T[r][k] = -a[k] * a[q] * B[k].imag / K
    for k in range(3):
        for l in range(k, 3):
            yy = T[q][k] * T[q][l]
            vv = T[r][k] * T[r][l]
            e = G * yy + a[r] * a[r] * vv
            g = a[q] * a[q] * yy + G * vv
            if k == l:
                e += a[k] * a[r] * A[k].real
                g += a[k] * a[q] * B[k].real
            S[q][k][l] = S[q][l][k] = e / K
            S[r][k][l] = S[r][l][k] = -g / K
    return z, T, S


def evaluate(ph, M, second=True):
    """Evaluate f, grad f, Hess f by the chain rule in the three free angles."""
    z, T, S = ph
    f = ZERO
    g = [ZERO] * 3
    H = [[ZERO] * 3 for _ in range(3)]
    for i, j in PAIRS:
        u = 2 * M[i, j] * z[j] * z[i].conjugate()
        c, s = u.real, u.imag
        f += c
        d = [T[j][k] - T[i][k] for k in range(3)]
        for k in range(3):
            g[k] -= s * d[k]
            if second:
                for l in range(k, 3):
                    H[k][l] -= c * d[k] * d[l] + s * (S[j][k][l] - S[i][k][l])
    for k in range(3):
        for l in range(k):
            H[k][l] = H[l][k]
    return f, g, H


def interior_matrix_inverse(A):
    """Return one point matrix. Accuracy affects speed or success only."""
    n = len(A)
    W = arb_mat([[midpoint(x) for x in row] for row in A]).inv()
    return arb_mat([[midpoint(W[i, j]) for j in range(n)] for i in range(n)])


def system(x):
    assert len(x) == 76
    a, M = lengths(), coefficients(x)
    F, PH, HH = [], [], []
    J = [[ZERO] * 76 for _ in range(76)]
    for m in range(19):
        b, r = 19 + 3 * m, 4 * m
        ph = phases(x[b : b + 3], 0, 1 if m == 0 else -1, a)
        assert ph is not None
        z, T, _ = ph
        f, g, H = evaluate(ph, M)
        PH.append(z)
        HH.append(H)
        F.extend([f - x[18]] + g)
        J[r][18] = arb(-1)
        for k in range(3):
            J[r][b + k] = g[k]
            for l in range(3):
                J[r + 1 + k][b + l] = H[k][l]
        for s, (name, i, j) in enumerate(BASIS[:-1]):
            u = z[j] * z[i].conjugate()
            v, dv = (2 * u.real, -2 * u.imag) if name == "cos" else (-2 * u.imag, -2 * u.real)
            J[r][s] = v
            for k in range(3):
                J[r + 1 + k][s] = dv * (T[j][k] - T[i][k])
    return F, J, PH, HH


def witness(d):
    ctx.prec = 330
    assert tuple(d["lengths"]) == LENGTHS
    assert d["functions"] == [f"{name}{i + 1}{j + 1}" for name, i, j in BASIS]
    assert len(d["contacts"]) == 19 and len(d["coefficients"]) == 19
    assert d["coefficients"][-1] == "1"
    values = d["coefficients"][:18] + [d["level"]]
    for t in d["contacts"]:
        assert len(t) == 6 and Fraction(t[3]) == 0
        values.extend(t[:3])
    return [dyadic(v) for v in values]


def inclusion(x, bits):
    rho = arb(2) ** (-bits)
    box = [arb(v, rho) for v in x]
    F, J, _, _ = system(x)
    _, Jbox, PH, HH = system(box)
    Y = interior_matrix_inverse(J)
    P = Y * arb_mat(Jbox)
    W = Y * arb_mat([[v] for v in F])
    norm = residual = factor = ZERO
    for i in range(76):
        s = sum((abs(arb(int(i == j)) - P[i, j]) for j in range(76)), ZERO)
        e = abs(W[i, 0]) / rho
        norm = norm.max(s)
        residual = residual.max(e)
        factor = factor.max(s + e)
    print(f"76 variables, 330 bits, radius 2^-{bits}")
    print("  norm of I-YJ(B) at most", norm.upper().str(7))
    print("  ||YF(x)|| / radius at most", residual.upper().str(7))
    print("  rowwise inclusion factor at most", factor.upper().str(7))
    assert factor < 1
    if bits == 39:
        assert norm < arb("0.023") and residual < arb("0.261")
    else:
        assert norm < arb("7.88e-48") and residual < arb("1.55e-32")
    return box, PH, HH


def local(d, table=DATA / "table.txt"):
    from decimal import Decimal

    x = witness(d)
    values = d["coefficients"][:18] + [d["level"]] + [u for t in d["contacts"] for u in t[:3]]
    printed = table.read_text(encoding="ascii").split()
    assert printed == [f"{Decimal(v):.12f}" for v in values]
    centers = [arb(v) for v in printed]
    inclusion(centers, 39)
    box, PH, HH = inclusion(x, 190)
    assert all(abs(v - y) + arb(2) ** (-190) < arb(2) ** (-39) for v, y in zip(centers, x))
    print("  fine box inside the box from the printed table")
    assert arb("3.06744326214362") < box[18] < arb("3.06744326214364")
    # Keep the first three angles of contact 1 and switch the closure branch.
    opposite = phases(box[19:22], 0, -1, lengths())
    assert opposite is not None
    other_height = evaluate(opposite, coefficients(box), second=False)[0]
    assert arb("2.74120") < other_height < arb("2.74121")
    print("  contact 1 with the opposite sign has height in (2.74120, 2.74121)")
    # Positions are distinct by the rank test. This also verifies the last
    # two angles in the data, which are not used in the 76-variable system.
    lower_bounds = (arb("0.147"), arb("0.037"), arb("0.003"))
    for m, z in enumerate(PH):
        for k, angle in enumerate(d["contacts"][m]):
            t = arb(angle)
            assert abs(z[k] - acb(t.cos(), t.sin())) < arb(2) ** (-175)
        for size, lower in enumerate(lower_bounds, start=1):
            leading = [[-HH[m][i][j] for j in range(size)] for i in range(size)]
            assert arb_mat(leading).det() > lower
    print("  leading principal minors of -H exceed 0.147, 0.037, 0.003 at all 19 contacts")
    print("  19 negative definite Hessians and 114 phase errors below 2^-175")
    print("  level", box[18].str(43))
    return box, PH


def rank(PH):
    # The minor uses the same fixed coordinates on every computer.
    rows = []
    for z in PH:
        diag = [(z[i] * z[i].conjugate()).real for i in range(6)]
        off = [
            v
            for i in range(6)
            for j in range(i + 1, 6)
            for v in ((z[i] * z[j].conjugate()).real, (z[i] * z[j].conjugate()).imag)
        ]
        rows.append(diag + off)
    cols = [0, 28, 7, 12, 18, 20, 17, 29, 10, 9, 13, 19, 25, 16, 8, 23, 24, 15, 6]
    assert len(set(cols)) == 19
    det = arb_mat([[row[j] for j in cols] for row in rows]).det()
    assert not det.contains(0)
    print("  19 by 19 determinant of the Hermitian coordinates", det.str(15))
    C = [
        [sum((z[i] * z[j].conjugate() for z in PH), acb(0)) / 19 for j in range(5)]
        for i in range(5)
    ]
    d5 = acb_mat(C).det()
    assert d5.real > 0
    print("  leading 5 by 5 principal determinant of C", d5.real.str(15))

    assert arb("-0.000003601") < det < arb("-0.000003600")
    assert arb("0.03456") < d5.real < arb("0.03457")
    det5 = acb_mat([z[:5] for z in PH[:5]]).det()
    assert arb("-0.057") < det5.real < arb("-0.056")
    assert arb("0.091") < det5.imag < arb("0.093")
    print("  phase determinant for first 5 contacts", det5.str(15))
    restricted = []
    for z in PH:
        row = [arb(1)]
        for name, i, j in BASIS[:-1]:
            u = z[j] * z[i].conjugate()
            row.append(2 * u.real if name == "cos" else -2 * u.imag)
        restricted.append(row)
    canonical = arb_mat(restricted).det()
    assert arb("-0.89539") < canonical < arb("-0.89537")
    print("  canonical 19 by 19 determinant", canonical.str(15))


STATE = {}


def start_worker(strings, boxes):
    ctx.prec = 80
    # The parent checks inclusion of the 330-bit witness intervals.
    hull = [arb(d, arb(2) ** (-150)) for d in strings]
    a = lengths()
    kappa = arb(fmpq(sum(v * v for v in LENGTHS[3:]), 3 * 1974**2))
    STATE.update(a=a, M=coefficients(hull), level=hull[18], kappa=kappa, boxes=boxes)
    return hull


def unique(box, published=False):
    """Bound the operator norm in coordinates scaled by the three radii."""
    _, chart, tau, center, radii = box
    rb = [arb(r) for r in radii]
    for m in (1, 2, 4, 8):
        H = None
        for indices in product(range(m), repeat=3):
            x = [
                arb(center[k]) + rb[k] * arb(fmpq(2 * indices[k] + 1 - m, m)) + arb(0, rb[k] / m)
                for k in range(3)
            ]
            ph = phases(x, chart, tau, STATE["a"])
            if ph is None:
                H = None
                break
            h = evaluate(ph, STATE["M"])[2]
            H = h if H is None else [[H[i][j].union(h[i][j]) for j in range(3)] for i in range(3)]
        if H is None:
            continue
        try:
            Y = interior_matrix_inverse(H)
        except ZeroDivisionError:
            continue
        N = Y * arb_mat(H)
        rows = [
            sum((abs(arb(int(i == j)) - N[i, j]) * rb[j] for j in range(3)), ZERO)
            for i in range(3)
        ]
        if all(rows[i] < rb[i] for i in range(3)):
            # The published boxes satisfy a stronger bound on the first attempt.
            # Other choices of boxes need only satisfy the strict contraction above.
            if published:
                assert m == 1 and all(rows[i] < arb("0.66") * rb[i] for i in range(3)), (
                    "Additional margin check failed for the published trace", box
                )
            return True
    return False


def check_contacts(boxes, PH, published=False):
    """Check membership, sign, and uniqueness in every recorded neighborhood."""
    assert {row[0] for row in boxes} == set(range(19))
    if published:
        assert len(boxes) == 31, "Unexpected number of published neighborhoods"
    a = STATE["a"]
    for row in boxes:
        m, chart, tau, c, r = row
        assert chart in range(3) and tau in (-1, 1)
        assert all(0 < v < 1 for v in r)
        p, q, _ = CHARTS[chart]
        z = PH[m]
        u = [v * z[p].conjugate() for v in z]
        w = acb(a[p]) + sum((a[k] * u[k] for k in range(3)), acb(0))
        assert tau * (u[q] * w.conjugate()).imag > 0
        # A chord of length < r/2 implies shortest angular distance < r.
        for k in range(3):
            assert abs(u[k] - acb(arb(c[k]).cos(), arb(c[k]).sin())) < arb(r[k]) / 2
        assert unique(row, published), row
    print(f"  {len(boxes)} uniqueness boxes confirmed for 19 contacts")
    if published:
        print("  all 31 scaled contraction bounds are below 0.66 without subdivision")


def test(c, r, chart, tau, hint):
    """A trace label is a hint. Each successful test proves its own reason."""
    a, M = STATE["a"], STATE["M"]
    if hint == "C":
        for _, ca, sign, center, radius in STATE["boxes"]:
            if (ca, sign) != (chart, tau):
                continue
            for k in range(3):
                delta = arb(c[k]) - arb(center[k])
                # Guess an integer shift. The inclusion uses the true 2*pi.
                j = round(float(delta.mid()) / 6.283185307179586)
                if not abs(delta - 2 * j * arb.pi()) + arb(r[k]) < arb(radius[k]):
                    break
            else:
                return "C"
    x = [arb(c[k], r[k]) for k in range(3)]
    if hint in ("R", "X", "C"):
        if norm_squared(x, a, CHARTS[chart][0]) < STATE["kappa"]:
            return "R"
    ph = phases(x, chart, tau, a)
    if ph is None:
        return None
    f, g, H = evaluate(ph, M)
    if f < STATE["level"]:
        return "V"
    if any(v > 0 or v < 0 for v in g):
        return "G"
    pc = phases([arb(t) for t in c], chart, tau, a)
    if pc is None:
        return None
    fc, gc, _ = evaluate(pc, M, False)
    h = [arb(t) for t in r]
    U = fc
    for i in range(3):
        U += abs(gc[i]) * h[i] + ZERO.max(H[i][i].upper()) * h[i] * h[i] / 2
        for j in range(i + 1, 3):
            U += abs(H[i][j]) * h[i] * h[j]
    if U < STATE["level"]:
        return "V"
    for i in range(3):
        if abs(gc[i]) > sum((abs(H[i][j]) * h[j] for j in range(3)), ZERO):
            return "G"
    try:
        Y = interior_matrix_inverse(H)
    except ZeroDivisionError:
        return None
    N = Y * arb_mat(H)
    v = Y * arb_mat([[u] for u in gc])
    if any(abs(v[i, 0]) > sum((abs(N[i, j]) * h[j] for j in range(3)), ZERO) for i in range(3)):
        return "G"
    if hint not in ("X", "R", "C"):
        if norm_squared(x, a, CHARTS[chart][0]) < STATE["kappa"]:
            return "R"
    return None


def bisect(center, radii, k):
    """Use binary64 as a compact dyadic representation. Both children
    are checked with exact rational arithmetic, including fallback splits.
    """
    left, right, r = list(center), list(center), list(radii)
    r[k] /= 2
    left[k] -= r[k]
    right[k] += r[k]
    x, h, a, b, d = map(Fraction, (center[k], radii[k], left[k], right[k], r[k]))
    assert d > 0 and a - d == x - h and a + d == x == b - d and b + d == x + h
    return (tuple(left), tuple(r)), (tuple(right), tuple(r))


def verify_leaf(leaf, depth=0):
    c, r, chart, tau, hint = leaf
    reason = test(c, r, chart, tau, hint)
    if reason:
        return reason
    if depth >= 6:
        raise ArithmeticError(f"unverified box {leaf}")
    k = max(range(3), key=r.__getitem__)
    new_hint = "C" if hint == "C" else "X"
    return "".join(
        verify_leaf((child, rad, chart, tau, new_hint), depth + 1) for child, rad in bisect(c, r, k)
    )


def read_trace(path):
    with open(path, encoding="ascii") as f:
        n = int(f.readline())
        boxes = []
        for _ in range(n):
            line = f.readline().split()
            assert len(line) == 9
            boxes.append(
                (*map(int, line[:3]), tuple(map(float, line[3:6])), tuple(map(float, line[6:])))
            )
        trace = f.readline().strip()
        assert not f.read().strip()
    return boxes, trace


def partition(trace):
    """Rebuild the six forests. Root endpoints are exact dyadics."""
    pos, leaves = 0, []
    for chart in range(3):
        for tau in (-1, 1):
            counts = Counter()
            for ijk in product(range(26), repeat=3):
                center = tuple(-3.125 + 0.25 * i for i in ijk)
                stack = [(center, (0.125,) * 3)]
                while stack:
                    c, r = stack.pop()
                    symbol = trace[pos]
                    pos += 1
                    if symbol in "012":
                        left, right = bisect(c, r, int(symbol))
                        stack.extend((right, left))
                        counts["split"] += 1
                    else:
                        assert symbol in "RVGC"
                        counts[symbol] += 1
                        leaves.append((c, r, chart, tau, symbol))
            print(
                f"  gauge {chart + 4}, sign {tau:+d}  "
                + " ".join(f"{key}={counts[key]}" for key in ("R", "V", "G", "C", "split"))
            )
    assert pos == len(trace)
    print(f"  {pos} nodes, {len(leaves)} original leaves")
    return leaves


def global_check(path, box, PH, workers):
    boxes, trace = read_trace(path)
    strings = [v.mid().str(60, radius=False) for v in box[:19]]
    hull = start_worker(strings, boxes)
    assert all(w.contains(v) for w, v in zip(hull, box[:19]))
    assert arb.pi() < arb(3.25)
    print("Global certificate, 80 bits")
    # Regeneration may select other neighborhoods in its temporary directory.
    check_contacts(boxes, PH, published=path.resolve() == (DATA / "trace.txt").resolve())
    leaves = partition(trace)
    counts, extra = Counter(), 0
    with Pool(workers, initializer=start_worker, initargs=(strings, boxes)) as pool:
        for reasons in pool.imap(verify_leaf, leaves, chunksize=320):
            counts.update(reasons)
            extra += int(len(reasons) > 1)
    print(f"  {len(leaves)} original leaves proved, {extra} required subdivision")
    print(
        f"  {sum(counts.values())} terminal boxes after refinement, "
        + " ".join(f"{k}={counts[k]}" for k in "RVGC")
    )


def main(directory, workers):
    with open(directory / "example.json", encoding="ascii") as f:
        d = json.load(f)
    box, PH = local(d, directory / "table.txt")
    rank(PH)
    global_check(directory / "trace.txt", box, PH, workers)
    print("VERIFIED: exactly 19 maximizers with independent matrices.")


if __name__ == "__main__":
    main(
        Path(sys.argv[1]) if len(sys.argv) > 1 else DATA,
        int(sys.argv[2]) if len(sys.argv) > 2 else 2,
    )
