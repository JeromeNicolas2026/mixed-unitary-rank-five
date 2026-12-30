// Optional subdivision generator. The proof does not assume this code is correct.
// Usage: cover intervals.txt trace.txt [one-based contact to omit for testing]
// Side indices start at zero. The chart index 0,1,2 fixes side 4,5,6.
// Each subdivision tree is stored in prefix order. Letters R,V,G,C suggest
// chart, value, gradient or uniqueness tests. Digits denote split directions.
// The independent Arb verifier reconstructs the covering, checks both
// endpoints of every split and proves all leaf exclusions without trusting
// the system math library or these binary64 bounds.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using namespace std;
typedef double D;
static inline D dn(D x) { return nextafter(x, -INFINITY); }
static inline D up(D x) { return nextafter(x, INFINITY); }
struct Iv {
    D a, b;
    Iv(D x = 0) : a(x), b(x) {}
    Iv(D x, D y) : a(x), b(y) {}
};
static inline Iv operator+(Iv x, Iv y) { return Iv(dn(x.a + y.a), up(x.b + y.b)); }
static inline Iv operator-(Iv x, Iv y) { return Iv(dn(x.a - y.b), up(x.b - y.a)); }
static inline Iv operator-(Iv x) { return Iv(-x.b, -x.a); }
static inline Iv operator*(Iv x, Iv y) {
    D p = x.a * y.a, q = x.a * y.b, r = x.b * y.a, s = x.b * y.b;
    return Iv(dn(min(min(p, q), min(r, s))), up(max(max(p, q), max(r, s))));
}
static inline Iv square(Iv x) {
    D p = x.a * x.a, q = x.b * x.b;
    if (x.a <= 0 && x.b >= 0)
        return Iv(0, up(max(p, q)));
    return Iv(max(0., dn(min(p, q))), up(max(p, q)));
}
static bool INVALID = false; // division or square root failed, subdivide this box
static inline Iv inv(Iv x) {
    if (x.a <= 0 && x.b >= 0) {
        INVALID = true;
        return Iv(1);
    }
    return Iv(dn(1 / x.b), up(1 / x.a));
}
static inline Iv square_root(Iv x) {
    if (x.a <= 0) {
        INVALID = true;
        return Iv(1);
    }
    return Iv(dn(sqrt(x.a)), up(sqrt(x.b)));
}
static inline D mag(Iv x) { return max(fabs(x.a), fabs(x.b)); }
static inline D addu(D x, D y) { return up(x + y); } // positive upper bounds
static inline D mulu(D x, D y) { return up(x * y); }
// Heuristic padding for libm. Every exclusion is rechecked in Arb.
static const D EPS = 1e-15;
static Iv cosI(Iv t) {
    D ca = cos(t.a), cb = cos(t.b), lo = min(ca, cb) - EPS, hi = max(ca, cb) + EPS;
    D k0 = floor(t.a / M_PI) - 1, k1 = ceil(t.b / M_PI) + 1;
    for (D k = k0; k <= k1; k++) {
        D m = k * M_PI;
        if (m >= t.a - 1e-9 && m <= t.b + 1e-9) {
            if (fmod(fabs(k), 2) < .5)
                hi = 1;
            else
                lo = -1;
        }
    }
    return Iv(max(-1., lo), min(1., hi));
}
static Iv sinI(Iv t) {
    static const D H = M_PI / 2;
    D sa = sin(t.a), sb = sin(t.b), lo = min(sa, sb) - EPS, hi = max(sa, sb) + EPS;
    D k0 = floor((t.a - H) / M_PI) - 1, k1 = ceil((t.b - H) / M_PI) + 1;
    for (D k = k0; k <= k1; k++) {
        D m = H + k * M_PI;
        if (m >= t.a - 1e-9 && m <= t.b + 1e-9) {
            if (fmod(fabs(k), 2) < .5)
                hi = 1;
            else
                lo = -1;
        }
    }
    return Iv(max(-1., lo), min(1., hi));
}
// ---------------- Second-order jets in three variables. Value, gradient, Hessian
// (00,11,22,01,02,12)
struct J {
    Iv v, g[3], h[6];
};
static const int IJ[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
static J cst(Iv c) {
    J r;
    r.v = c;
    return r;
}
static J operator+(const J &x, const J &y) {
    J r;
    r.v = x.v + y.v;
    for (int i = 0; i < 3; i++)
        r.g[i] = x.g[i] + y.g[i];
    for (int i = 0; i < 6; i++)
        r.h[i] = x.h[i] + y.h[i];
    return r;
}
static J operator-(const J &x, const J &y) {
    J r;
    r.v = x.v - y.v;
    for (int i = 0; i < 3; i++)
        r.g[i] = x.g[i] - y.g[i];
    for (int i = 0; i < 6; i++)
        r.h[i] = x.h[i] - y.h[i];
    return r;
}
static J operator*(Iv c, const J &x) {
    J r;
    r.v = c * x.v;
    for (int i = 0; i < 3; i++)
        r.g[i] = c * x.g[i];
    for (int i = 0; i < 6; i++)
        r.h[i] = c * x.h[i];
    return r;
}
static J operator*(const J &x, const J &y) {
    J r;
    r.v = x.v * y.v;
    for (int i = 0; i < 3; i++)
        r.g[i] = x.v * y.g[i] + y.v * x.g[i];
    for (int k = 0; k < 6; k++) {
        int i = IJ[k][0], j = IJ[k][1];
        r.h[k] = x.v * y.h[k] + y.v * x.h[k] +
                 (i == j ? Iv(2) * (x.g[i] * y.g[i]) : x.g[i] * y.g[j] + x.g[j] * y.g[i]);
    }
    return r;
}
static J comp(const J &x, Iv v, Iv d1, Iv d2) {
    J r;
    r.v = v;
    for (int i = 0; i < 3; i++)
        r.g[i] = d1 * x.g[i];
    for (int k = 0; k < 6; k++) {
        int i = IJ[k][0], j = IJ[k][1];
        r.h[k] = d1 * x.h[k] + d2 * (i == j ? square(x.g[i]) : x.g[i] * x.g[j]);
    }
    return r;
}
static Iv Hij(const Iv *h, int i, int j) {
    if (i > j)
        swap(i, j);
    if (i == j)
        return h[i];
    return i == 0 ? (j == 1 ? h[3] : h[4]) : h[5];
}
// ---------------- Inputs, charts and objective
static Iv A[6], PC[5][5], RC[5][5], C0;
static const int CHART[3][3] = {{3, 4, 5}, {4, 5, 3}, {5, 3, 4}};
static J CC[6], SS[6];
static Iv Rmod(const Iv *t, int ca) {
    int p = CHART[ca][0];
    Iv R = square(A[p]) + square(A[0]) + square(A[1]) + square(A[2]);
    for (int u = 0; u < 3; u++)
        R = R + Iv(2) * A[p] * A[u] * cosI(t[u]);
    for (int u = 0; u < 3; u++)
        for (int v = u + 1; v < 3; v++)
            R = R + Iv(2) * A[u] * A[v] * cosI(t[u] - t[v]);
    return R;
}
static void phases(const Iv *t, int ca, int tau) {
    int p = CHART[ca][0], q = CHART[ca][1], r = CHART[ca][2];
    for (int u = 0; u < 3; u++) {
        Iv c = cosI(t[u]), s = sinI(t[u]);
        J a = cst(c), b = cst(s);
        a.g[u] = -s;
        a.h[u] = -c;
        b.g[u] = c;
        b.h[u] = -s;
        CC[u] = a;
        SS[u] = b;
    }
    CC[p] = cst(1);
    SS[p] = cst(0);
    J wr = cst(A[p]), wi = cst(0);
    for (int u = 0; u < 3; u++) {
        wr = wr + A[u] * CC[u];
        wi = wi + A[u] * SS[u];
    }
    J R = cst(square(A[p]) + square(A[0]) + square(A[1]) + square(A[2]));
    for (int u = 0; u < 3; u++) {
        Iv k = Iv(2) * A[p] * A[u];
        R.v = R.v + k * CC[u].v;
        R.g[u] = R.g[u] - k * SS[u].v;
        R.h[u] = R.h[u] - k * CC[u].v;
    }
    for (int u = 0; u < 3; u++)
        for (int v = u + 1; v < 3; v++) {
            Iv k = Iv(2) * A[u] * A[v], d = t[u] - t[v], cd = cosI(d), sd = sinI(d);
            int m = u == 0 ? (v == 1 ? 3 : 4) : 5;
            R.v = R.v + k * cd;
            R.g[u] = R.g[u] - k * sd;
            R.g[v] = R.g[v] + k * sd;
            R.h[u] = R.h[u] - k * cd;
            R.h[v] = R.h[v] - k * cd;
            R.h[m] = R.h[m] + k * cd;
        }
    // y=1/R,  P/R=(1+d y)/(2 a_q) where d=a_q^2-a_r^2,  (S/R)^2=y-(P/R)^2
    Iv i1 = inv(R.v), i2 = square(i1);
    J y = comp(R, i1, -i2, Iv(2) * i2 * i1);
    Iv k = inv(Iv(2) * A[q]), d = square(A[q]) - square(A[r]), pr = k * (Iv(1) + d * i1);
    J PR = comp(y, pr, k * d, Iv(0));
    Iv h = i1 - square(pr), h1 = Iv(1) - Iv(2) * k * d * pr, h2 = -(Iv(2) * square(k * d)),
       s0 = square_root(h), is = inv(s0);
    J SR =
        comp(y, s0, Iv(.5) * h1 * is, Iv(.5) * h2 * is - Iv(.25) * square(h1) * is * is * is);
    if (tau < 0)
        SR = Iv(-1) * SR;
    CC[q] = Iv(-1) * (wr * PR + wi * SR);
    SS[q] = wr * SR - wi * PR;
    Iv ir = -inv(A[r]);
    CC[r] = ir * (wr + A[q] * CC[q]);
    SS[r] = ir * (wi + A[q] * SS[q]);
}
static J F(const Iv *t, int ca, int tau) {
    phases(t, ca, tau);
    J f = cst(0);
    int p = CHART[ca][0];
    for (int i = 0; i < 5; i++)
        for (int j = i + 1; j < 5; j++) {
            J a, b; // cos and sin of t_j-t_i
            if (i == p) {
                a = CC[j];
                b = SS[j];
            } else if (j == p) {
                a = CC[i];
                b = Iv(-1) * SS[i];
            } else {
                a = CC[i] * CC[j] + SS[i] * SS[j];
                b = CC[i] * SS[j] - SS[i] * CC[j];
            }
            f = f + (Iv(2) * PC[i][j]) * a - (Iv(2) * RC[i][j]) * b;
        }
    return f;
}
static bool inverse3(const D m[3][3], D Y[3][3]) {
    D d = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
          m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
          m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if (!(fabs(d) > 1e-14))
        return false;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            int a = (j + 1) % 3, b = (j + 2) % 3, c = (i + 1) % 3, e = (i + 2) % 3;
            Y[i][j] = (m[a][c] * m[b][e] - m[a][e] * m[b][c]) / d;
        }
    return true;
}
// ---------------- Contacts and uniqueness boxes
struct Ct {
    int num, chart, tau;
    D x[3], r[3];
    bool ok;
};
static vector<Ct> CT;
static bool unique(const Ct &c, const D *r) {
    Iv B[3];
    for (int i = 0; i < 3; i++)
        B[i] = Iv(dn(c.x[i] - r[i]), up(c.x[i] + r[i]));
    INVALID = false;
    J f = F(B, c.chart, c.tau);
    if (INVALID)
        return false;
    D m[3][3], Y[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            Iv e = Hij(f.h, i, j);
            m[i][j] = .5 * (e.a + e.b);
        }
    if (!inverse3(m, Y))
        return false;
    for (int i = 0; i < 3; i++) {
        D s = 0;
        for (int j = 0; j < 3; j++) {
            Iv e = Iv(i == j ? 1 : 0);
            for (int k = 0; k < 3; k++)
                e = e - Iv(Y[i][k]) * Hij(f.h, k, j);
            s = addu(s, mulu(mag(e), r[j]));
        }
        if (!(up(s / r[i]) < .999))
            return false;
    }
    return true;
}
static D dmod(D x) { return remainder(x, 2 * M_PI); }
// ---------------- Subdivision and evaluation
static long NB, NV, NG, NC, NS, NR, TOT = 0;
static D rmin_ = 9, margin = 9;
static bool failed = false;
static D KAPPA;
static string TR;
static void visit(const D *c, const D *r, int ca, int tau, int depth) {
    if (failed)
        return;
    NB++;
    Iv B[3];
    for (int i = 0; i < 3; i++)
        B[i] = Iv(dn(c[i] - r[i]), up(c[i] + r[i]));
    if (Rmod(B, ca).b < KAPPA) {
        NR++;
        TR += 'R';
        return;
    }
    for (auto &k : CT)
        if (k.chart == ca && k.tau == tau && k.ok) {
            bool in = true;
            for (int i = 0; i < 3 && in; i++)
                if (!(fabs(dmod(c[i] - k.x[i])) + r[i] < k.r[i] * (1 - 1e-9)))
                    in = false;
            if (in) {
                NC++;
                TR += 'C';
                return;
            }
        }
    INVALID = false;
    J b = F(B, ca, tau);
    bool mv = INVALID;
    D weight[3] = {r[0], r[1], r[2]};
    if (!mv) {
        if (b.v.b < C0.a) {
            NV++;
            margin = min(margin, C0.a - b.v.b);
            TR += 'V';
            return;
        }
        for (int i = 0; i < 3; i++)
            if (b.g[i].a > 0 || b.g[i].b < 0) {
                NG++;
                TR += 'G';
                return;
            }
        Iv P[3];
        for (int i = 0; i < 3; i++)
            P[i] = Iv(c[i]);
        J m = F(P, ca, tau);
        if (INVALID)
            mv = true;
        if (!mv) {
            D U = m.v.b, Q = 0;
            for (int i = 0; i < 3; i++)
                U = addu(U, mulu(mag(m.g[i]), r[i]));
            for (int i = 0; i < 3; i++)
                Q = addu(Q, mulu(max(0., b.h[i].b), mulu(r[i], r[i])));
            for (int k = 3; k < 6; k++)
                Q = addu(Q, mulu(mag(b.h[k]), mulu(2 * r[IJ[k][0]], r[IJ[k][1]])));
            U = addu(U, .5 * Q);
            if (U < C0.a) {
                NV++;
                margin = min(margin, C0.a - U);
                TR += 'V';
                return;
            }
            for (int i = 0; i < 3; i++) {
                D e = 0;
                for (int j = 0; j < 3; j++)
                    e = addu(e, mulu(mag(Hij(b.h, i, j)), r[j]));
                if (m.g[i].a > e || m.g[i].b < -e) {
                    NG++;
                    TR += 'G';
                    return;
                }
            }
            D mm[3][3], Y[3][3];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) {
                    Iv e = Hij(b.h, i, j);
                    mm[i][j] = .5 * (e.a + e.b);
                }
            if (inverse3(mm, Y))
                for (int i = 0; i < 3; i++) {
                    Iv g(0);
                    for (int k = 0; k < 3; k++)
                        g = g + Iv(Y[i][k]) * m.g[k];
                    D e = 0;
                    for (int j = 0; j < 3; j++) {
                        Iv z(0);
                        for (int k = 0; k < 3; k++)
                            z = z + Iv(Y[i][k]) * Hij(b.h, k, j);
                        e = addu(e, mulu(mag(z), r[j]));
                    }
                    if (g.a > e || g.b < -e) {
                        NG++;
                        TR += 'G';
                        return;
                    }
                }
            for (int j = 0; j < 3; j++) {
                weight[j] = 0;
                for (int i = 0; i < 3; i++)
                    weight[j] += mag(Hij(b.h, i, j));
                weight[j] *= r[j];
            }
        }
    }
    NS++;
    int k = 0;
    for (int i = 1; i < 3; i++)
        if (weight[i] > weight[k])
            k = i;
    D rx = max(r[0], max(r[1], r[2]));
    if (r[k] < rx / 16)
        for (int i = 0; i < 3; i++)
            if (r[i] == rx)
                k = i;
    if (r[k] < 1e-9 || depth > 120) {
        failed = true;
        printf("unresolved box, chart %d, tau %+d, center (%.10f, %.10f, %.10f), radii %.1e "
               "%.1e %.1e\n",
               ca, tau, c[0], c[1], c[2], r[0], r[1], r[2]);
        return;
    }
    TR += char('0' + k);
    D r2[3] = {r[0], r[1], r[2]};
    r2[k] = .5 * r[k];
    rmin_ = min(rmin_, r2[k]);
    for (int s = -1; s <= 1; s += 2) {
        D c2[3] = {c[0], c[1], c[2]};
        c2[k] = c[k] + s * r2[k];
        visit(c2, r2, ca, tau, depth + 1);
    }
}
int main(int ac, char **av) {
    if (ac < 3 || ac > 4)
        return 2;
    FILE *f = fopen(av[1], "r");
    if (!f)
        return 2;
    for (int i = 0; i < 6; i++) {
        D x;
        if (fscanf(f, "%lf", &x) != 1)
            return 2;
        A[i] = Iv(x) * inv(Iv(1974));
    }
    int n;
    if (fscanf(f, "%d", &n) != 1 || n != 19)
        return 2;
    while (n--) {
        char ty;
        int i, j;
        D a, b;
        if (fscanf(f, " %c %d %d %lf %lf", &ty, &i, &j, &a, &b) != 5)
            return 2;
        if (i < 0 || j >= 5 || i >= j || (ty != 'c' && ty != 's'))
            return 2;
        (ty == 'c' ? PC : RC)[i][j] = Iv(a, b);
    }
    if (fscanf(f, "%lf %lf", &C0.a, &C0.b) != 2 || fscanf(f, "%d", &n) != 1 || n != 19)
        return 2;
    vector<vector<D>> base(n, vector<D>(6));
    for (auto &t : base)
        for (D &x : t)
            if (fscanf(f, "%lf", &x) != 1)
                return 2;
    fclose(f);
    int omit = ac > 3 ? atoi(av[3]) : 0;
    KAPPA = ((square(A[3]) + square(A[4]) + square(A[5])) * inv(Iv(3))).a;
    printf("level c0 in [%.17g, %.17g] ; chart threshold R >= %.10f\n", C0.a, C0.b, KAPPA);
    for (int m = 0; m < n; m++) {
        if (m + 1 == omit) {
            printf("contact %d omitted (negative test)\n", omit);
            continue;
        }
        printf("contact %2d :", m + 1);
        for (int ca = 0; ca < 3; ca++) {
            Ct c;
            c.num = m;
            c.chart = ca;
            int p = CHART[ca][0], q = CHART[ca][1];
            for (int i = 0; i < 3; i++)
                c.x[i] = dmod(base[m][i] - base[m][p]);
            Iv X[3];
            for (int i = 0; i < 3; i++)
                X[i] = Iv(c.x[i]);
            Iv wr = A[p], wi(0), R = Rmod(X, ca);
            for (int i = 0; i < 3; i++) {
                wr = wr + A[i] * cosI(X[i]);
                wi = wi + A[i] * sinI(X[i]);
            }
            // tau = sign of Im(z_q conj(w))
            D tq = dmod(base[m][q] - base[m][p]);
            Iv im = sinI(Iv(tq)) * wr - cosI(Iv(tq)) * wi;
            if (im.a > 1e-9)
                c.tau = 1;
            else if (im.b < -1e-9)
                c.tau = -1;
            else {
                printf(" inconclusive sign\n");
                return 1;
            }
            J g = F(X, ca, c.tau);
            D e = max(mag(g.g[0]), max(mag(g.g[1]), mag(g.g[2])));
            if (R.b < KAPPA) {
                c.ok = false;
                continue;
            }
            D r = .25;
            c.ok = false;
            for (; r > 1e-9; r *= .85) {
                D rr[3] = {r, r, r};
                if (unique(c, rr)) {
                    for (int i = 0; i < 3; i++)
                        c.r[i] = r;
                    c.ok = true;
                    break;
                }
            }
            if (!c.ok) {
                printf(" no uniqueness box found\n");
                return 1;
            }
            for (int it = 0; it < 40; it++) {
                bool ch = false;
                for (int i = 0; i < 3; i++) {
                    D rr[3] = {c.r[0], c.r[1], c.r[2]};
                    rr[i] *= 1.15;
                    if (unique(c, rr)) {
                        c.r[i] = rr[i];
                        ch = true;
                    }
                }
                if (!ch)
                    break;
            }
            printf("  chart %d tau %+d R=%.3f uniqueness %.1e %.1e %.1e, |f-c0|<=%.0e, "
                   "|grad|<=%.0e ;",
                   ca, c.tau, .5 * (R.a + R.b), c.r[0], c.r[1], c.r[2], mag(g.v - C0), e);
            CT.push_back(c);
        }
        printf("\n");
    }
    fflush(stdout);
    for (int ca = 0; ca < 3 && !failed; ca++)
        for (int tau = -1; tau <= 1 && !failed; tau += 2) {
            NB = NV = NG = NC = NS = NR = 0;
            rmin_ = margin = 9;
            for (int i = 0; i < 26 && !failed; i++)
                for (int j = 0; j < 26 && !failed; j++)
                    for (int k = 0; k < 26 && !failed; k++) {
                        D c[3] = {-3.125 + .25 * i, -3.125 + .25 * j, -3.125 + .25 * k},
                          r[3] = {.125, .125, .125};
                        visit(c, r, ca, tau, 0);
                    }
            TOT += NB;
            printf("chart %d tau %+d : %ld boxes ; R %ld, V %ld, G %ld, C %ld, bisections "
                   "%ld ; smallest radius %.1e ; smallest V margin %.1e%s\n",
                   ca, tau, NB, NR, NV, NG, NC, NS, rmin_, margin, failed ? " ; FAILED" : "");
            fflush(stdout);
        }
    if (ac > 2 && !failed) {
        FILE *g = fopen(av[2], "w");
        if (!g)
            return 2;
        fprintf(g, "%d\n", (int)CT.size());
        for (auto &c : CT)
            fprintf(g, "%d %d %d %.17g %.17g %.17g %.17g %.17g %.17g\n", c.num, c.chart,
                    c.tau, c.x[0], c.x[1], c.x[2], c.r[0], c.r[1], c.r[2]);
        fprintf(g, "%s\n", TR.c_str());
        if (ferror(g) || fclose(g))
            return 2;
    }
    printf("total %ld boxes\n%s\n", TOT,
           failed ? "INCOMPLETE"
                  : "Complete candidate trace. Verify independently with verify.py.");
    return failed;
}
