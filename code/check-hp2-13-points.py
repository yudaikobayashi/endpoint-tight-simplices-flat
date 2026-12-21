"""Proposition C(1): a tight simplex of 13 points in HP^2 in closed form.

    x_t = ( e^{i g_1 th t}, e^{j g_2 th t}, e^{k g_3 th t} ) / sqrt(3),  th = 2 pi / 13,  t in Z_13,
    (g_1, g_2, g_3) = (1, 3, 9).

Exact part (rational arithmetic in the group ring Q[Z_13], no floating point):
  * the 12 numbers +-g_k +- g_l (k < l) are exactly the nonzero residues mod 13;
  * they are the 12 differences of the planar difference set {0,1,3,9} of Z_13,
    g = (d_i + d_j - d_k - d_l)/2 for the three splittings of {0,1,3,9} into pairs;
  * |<x_s,x_t>|^2 = 5/18 for all s != t (exact evaluation in Q(zeta_13));
  * the frame operator sum_t x_t x_t^* equals (13/3) I (reduced to g_k +- g_l != 0 mod 13).
Numeric part (floating point): direct check of the same statements, flatness, and the data file.
"""
import ctypes, os, itertools
from fractions import Fraction as Fr
import numpy as np

try:  # run at Idle priority on Windows
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

P = 13
g = (1, 3, 9)

# ---------- exact part ----------
S = sorted({(eps * (g[a] + sgn * g[b])) % P for a, b in itertools.combinations(range(3), 2) for sgn in (1, -1) for eps in (1, -1)})
print("{+-g_k +- g_l : k<l} mod 13 =", S, "  equals Z_13\\{0}:", S == list(range(1, P)))
pairs_count = len([(a, b, s, e) for a, b in itertools.combinations(range(3), 2) for s in (1, -1) for e in (1, -1)])
print("number of signed sums:", pairs_count, "(12, so every nonzero residue occurs exactly once)")

Dset = (0, 1, 3, 9)
diffs = sorted((x - y) % P for x in Dset for y in Dset if x != y)
print("differences of {0,1,3,9}:", diffs, "  planar difference set:", diffs == list(range(1, P)))
half = pow(2, -1, P)
splits = [((0, 1), (3, 9)), ((0, 3), (1, 9)), ((0, 9), (1, 3))]
gs = [((x + y - z - w) * half) % P for (x, y), (z, w) in splits]
print("(d_i+d_j-d_k-d_l)/2 for the three splittings:", gs, "  equals (1,3,9):", tuple(gs) == g)


class QZ:
    """element sum_i c_i zeta^i of the group ring Q[Z_13]; zeta = exp(2 pi i/13) maps it to Q(zeta)."""
    def __init__(self, c=None):
        self.c = list(c) if c is not None else [Fr(0)] * P
    @staticmethod
    def mono(k, coef=Fr(1)):
        z = QZ(); z.c[k % P] += coef; return z
    def __add__(self, o): return QZ([a + b for a, b in zip(self.c, o.c)])
    def __sub__(self, o): return QZ([a - b for a, b in zip(self.c, o.c)])
    def __mul__(self, o):
        if isinstance(o, QZ):
            r = [Fr(0)] * P
            for i, a in enumerate(self.c):
                if a:
                    for j, b in enumerate(o.c):
                        if b:
                            r[(i + j) % P] += a * b
            return QZ(r)
        return QZ([a * o for a in self.c])
    def value(self):
        """rational value in Q(zeta): since 1 + zeta + ... + zeta^12 = 0, the element is rational iff c_1 = ... = c_12."""
        assert all(x == self.c[1] for x in self.c[1:]), "not rational"
        return self.c[0] - self.c[1]


def cos_(k):  # cos(2 pi k/13) = (zeta^k + zeta^-k)/2
    return QZ.mono(k, Fr(1, 2)) + QZ.mono(-k, Fr(1, 2))


one = QZ.mono(0)
vals = set()
for tau in range(1, P):
    # <x_s, x_t> = (1/3) sum_k e^{u_k phi_k}, phi_k = g_k th tau; u_1,u_2,u_3 = i,j,k are orthonormal imaginary units, so
    # |<x_s,x_t>|^2 = (1/9) [ (sum_k cos phi_k)^2 + sum_k sin^2 phi_k ],  sin^2 = 1 - cos^2.
    c = [cos_(gk * tau) for gk in g]
    tot = c[0] + c[1] + c[2]
    val = (tot * tot + (one - c[0] * c[0]) + (one - c[1] * c[1]) + (one - c[2] * c[2])) * Fr(1, 9)
    vals.add(val.value())
print("exact |<x_s,x_t>|^2 for s != t:", vals, "  tight value (n-d)/(d(n-1)) =", Fr(13 - 3, 3 * 12))
# frame operator: diagonal entries (1/3)*13; off-diagonal (k,l) entries are (1/3) sum_t of products of cos/sin of
# g_k th t and g_l th t, i.e. sums over t of cos or sin of (g_k +- g_l) th t, which vanish because g_k +- g_l != 0 mod 13.
print("g_k +- g_l != 0 mod 13 for k != l:", all((g[a] + s * g[b]) % P for a in range(3) for b in range(3) if a != b for s in (1, -1)))

# ---------- numeric part ----------
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
                     a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2])
def qconj(q): return np.array([q[0], -q[1], -q[2], -q[3]])
U = [np.array([0, 1, 0, 0.]), np.array([0, 0, 1, 0.]), np.array([0, 0, 0, 1.])]
th = 2 * np.pi / P
X = [[(np.cos(gk * th * t) * np.array([1, 0, 0, 0.]) + np.sin(gk * th * t) * U[k]) / np.sqrt(3) for k, gk in enumerate(g)] for t in range(P)]
def hip(x, y): return sum(qmul(qconj(a), b) for a, b in zip(x, y))
G = np.array([[hip(x, y) @ hip(x, y) for y in X] for x in X])
off = G[~np.eye(P, dtype=bool)]
print("numeric: |<x_s,x_t>|^2 in [%.16f, %.16f], 5/18 = %.16f, max | |x_t|^2 - 1 | = %.1e"
      % (off.min(), off.max(), 5 / 18, np.abs(np.diag(G) - 1).max()))
F = np.zeros((3, 3, 4))
for x in X:
    for k in range(3):
        for l in range(3):
            F[k, l] += qmul(x[k], qconj(x[l]))
T = np.zeros((3, 3, 4))
for k in range(3): T[k, k, 0] = P / 3
print("numeric: max |sum_t x_t x_t^* - (13/3) I| = %.1e" % np.abs(F - T).max())
print("numeric: flat w.r.t. the standard basis, max | |x_t(k)|^2 - 1/3 | = %.1e"
      % max(abs(q @ q - 1 / 3) for x in X for q in x))

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "hp2-13-points.csv")
with open(out, "w", newline="\n") as f:
    f.write("# 13-point tight simplex in HP^2: row t = x_t in H^3 as 12 reals (x1_1,x1_i,x1_j,x1_k, x2_..., x3_...); "
            "point = x_t x_t^* (scalars act on the right)\n")
    for x in X:
        f.write(",".join("%.17g" % v for v in np.concatenate(x)) + "\n")
print("wrote data/hp2-13-points.csv")
