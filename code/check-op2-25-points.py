"""Proposition C(2): a tight simplex of 25 points in OP^2 in closed form.

Octonions: Cayley-Dickson double of the quaternions, (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c)),
real coordinates x_0..x_7 (a = x_0 + x_1 i + x_2 j + x_3 k, b = x_4 + ...), complex coordinates
z_0..z_3 = x_0 + i x_1, x_2 + i x_3, x_4 + i x_5, x_6 + i x_7.
Herm_3(O): X = [[xi_1, x, z], [conj x, xi_2, y], [conj z, conj y, xi_3]]  (x = X_12, y = X_23, z = X_13),
X o Y = (XY + YX)/2, <X,Y> = tr(X o Y).
For (s,t) in Z_5^2, g_{s,t} fixes the diagonal and multiplies the complex coordinate z_r of x, y, z by
zeta^{<A_r,(s,t)>}, zeta^{<B_r,(s,t)>}, zeta^{<C_r,(s,t)>}, zeta = exp(2 pi i/5), with exponent vectors A, B, C below.
p_{s,t} = g_{s,t}(p_0), p_0 = (1/3)[[1, w, w^2], [conj w, 1, w], [conj w^2, conj w, 1]], w = (1 + j + (0,1) + (0,j))/2.

Exact part (rational / Gaussian-rational arithmetic, no floating point):
  1. the Cayley-Dickson algebra is alternative with multiplicative norm (checked on the basis, multilinearly);
  2. g_{s,t} is an automorphism of Herm_3(O) for all (s,t): it suffices that the three relations
        C(uv) = A(u)B(v),  A(u conj v) = C(u) conj(B v),  B(conj(u) v) = conj(A u) C(v)
     hold; writing each product in complex coordinates, this means: every monomial z_a^{+-} z_b^{+-} occurring in
     the output coordinate z_c has matching exponents mod 5 -- checked for all monomials;
  3. the 12 vectors A_r, B_r, C_r represent the 12 classes of (Z_5^2 minus 0) modulo +-1 once each;
  4. p_0 is a primitive idempotent (p_0 o p_0 = p_0, tr p_0 = 1), flat (diagonal 1/3), and each of its 12 complex
     off-diagonal coordinates has modulus 1/6;
  5. hence <g p_0, p_0> = 1/3 + (1/18) * sum over the 12 classes of cos(2 pi chi(g)/5) = 11/36 (evaluated exactly in
     Q[Z_5]) for every g != 1, and sum_g g p_0 = (25/3) e.
Numeric part: the 25 points from the closed formula (Gram, idempotency, tightness) and the data file.
"""
import ctypes, os, itertools
from fractions import Fraction as Fr
import numpy as np

try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

# ---------------- exact octonions ----------------
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return [a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2]
def qconj(q): return [q[0], -q[1], -q[2], -q[3]]
def omul(x, y):
    a, b, c, d = x[:4], x[4:], y[:4], y[4:]
    l = [u - v for u, v in zip(qmul(a, c), qmul(qconj(d), b))]
    r = [u + v for u, v in zip(qmul(d, a), qmul(b, qconj(c)))]
    return l + r
def oconj(x): return [x[0]] + [-v for v in x[1:]]
E = [[1 if i == j else 0 for j in range(8)] for i in range(8)]
T = [[omul(E[i], E[j]) for j in range(8)] for i in range(8)]   # integer structure constants

def assoc(a, b, c):
    return [u - v for u, v in zip(omul(omul(a, b), c), omul(a, omul(b, c)))]
bad = 0
for a, b, c in itertools.product(E, repeat=3):
    s1 = [u + v for u, v in zip(assoc(a, b, c), assoc(b, a, c))]
    s2 = [u + v for u, v in zip(assoc(a, b, c), assoc(a, c, b))]
    bad += any(s1) + any(s2)
print("1. linearised alternative laws on all basis triples: failures =", bad)
# norm: x conj(x) = |x|^2 (polarised on basis pairs) and conj is an anti-automorphism
bad = 0
for a, b in itertools.product(range(8), repeat=2):
    s = [u + v for u, v in zip(omul(E[a], oconj(E[b])), omul(E[b], oconj(E[a])))]
    bad += s != [2 * (a == b)] + [0] * 7
    bad += oconj(omul(E[a], E[b])) != omul(oconj(E[b]), oconj(E[a]))
print("   x conj(y) + y conj(x) = 2<x,y> and conj(xy) = conj(y)conj(x) on basis pairs: failures =", bad,
      "(alternative + this involution => composition algebra of dim 8 = octonions)")

# ---------------- exact Gaussian rationals ----------------
class GQ:
    __slots__ = ("re", "im")
    def __init__(self, re=0, im=0): self.re, self.im = Fr(re), Fr(im)
    def __add__(self, o): return GQ(self.re + o.re, self.im + o.im)
    def __mul__(self, o): return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    def nz(self): return self.re != 0 or self.im != 0
    def __repr__(self): return "%s%+si" % (self.re, self.im)

# real coordinate x_{2r} = (Z_r + conj Z_r)/2,  x_{2r+1} = (Z_r - conj Z_r)/(2i)
COEF = {(0, +1): GQ(Fr(1, 2)), (0, -1): GQ(Fr(1, 2)), (1, +1): GQ(0, Fr(-1, 2)), (1, -1): GQ(0, Fr(1, 2))}

def complex_form(bil):
    """bil(x, y) real bilinear O x O -> O, given on basis vectors. Returns dict
    (r, sigma, q, tau, c) -> coefficient of Z_r^sigma W_q^tau in the output coordinate z_c (sigma, tau = +-1 for z / conj z)."""
    K = {}
    for r, q, c in itertools.product(range(4), range(4), range(4)):
        for sig, tau in itertools.product((1, -1), repeat=2):
            acc = GQ()
            for u, v in itertools.product((0, 1), repeat=2):
                out = bil(E[2 * r + u], E[2 * q + v])
                zc = GQ(out[2 * c], out[2 * c + 1])          # output complex coordinate z_c
                acc = acc + zc * COEF[(u, sig)] * COEF[(v, tau)]
            if acc.nz():
                K[(r, sig, q, tau, c)] = acc
    return K

A = [(3, -3), (2, 2), (1, -1), (1, 1)]    # on x = X_12
B = [(2, -1), (2, 1), (1, 3), (1, 2)]     # on y = X_23
C = [(0, 1), (0, -2), (-1, 0), (-2, 0)]   # on z = X_13
def ok(K, inx, iny, out):
    fails = 0
    for (r, sig, q, tau, c) in K:
        lhs = [(sig * inx[r][i] + tau * iny[q][i]) % 5 for i in range(2)]
        if lhs != [out[c][i] % 5 for i in range(2)]:
            fails += 1
    return fails
K1 = complex_form(lambda u, v: omul(u, v))
K2 = complex_form(lambda u, v: omul(u, oconj(v)))
K3 = complex_form(lambda u, v: omul(oconj(u), v))
print("2. monomials of uv:", len(K1), " exponent failures for C(uv) = A(u)B(v):", ok(K1, A, B, C))
print("   monomials of u conj(v):", len(K2), " failures for A(u conj v) = C(u) conj(B v):", ok(K2, C, B, A))
print("   monomials of conj(u) v:", len(K3), " failures for B(conj(u) v) = conj(A u) C(v):", ok(K3, A, C, B))
def show(K):
    rows = {}
    for (r, sig, q, tau, c), k in sorted(K.items(), key=lambda kv: kv[0][4]):
        assert k.im == 0 and abs(k.re) == 1
        rows.setdefault(c, []).append("%s %s*%s" % ("+" if k.re > 0 else "-", ("x%d" if sig == 1 else "conj(x%d)") % r,
                                                    ("y%d" if tau == 1 else "conj(y%d)") % q))
    for c in sorted(rows):
        print("     (xy)_%d = %s" % (c, " ".join(rows[c])))
print("   complex form of the product (complex coordinates x_r of x, y_q of y):")
show(K1)

cls = set()
for v in A + B + C:
    v = (v[0] % 5, v[1] % 5); w = ((-v[0]) % 5, (-v[1]) % 5)
    cls.add(min(v, w))
print("3. number of +- classes:", len(cls), " zero vector among them:", (0, 0) in cls)

# ---------------- exact Herm_3(O) with rational entries ----------------
def herm(d, x, y, z):
    Z0 = [0] * 8
    M = [[None] * 3 for _ in range(3)]
    for i in range(3): M[i][i] = [Fr(d[i])] + [Fr(0)] * 7
    M[0][1], M[1][0] = x, oconj(x); M[1][2], M[2][1] = y, oconj(y); M[0][2], M[2][0] = z, oconj(z)
    return M
def mm(X, Y):
    Z = [[[Fr(0)] * 8 for _ in range(3)] for _ in range(3)]
    for i, k, j in itertools.product(range(3), repeat=3):
        Z[i][k] = [u + v for u, v in zip(Z[i][k], omul(X[i][j], Y[j][k]))]
    return Z
def jor(X, Y):
    P1, P2 = mm(X, Y), mm(Y, X)
    return [[[(u + v) / 2 for u, v in zip(P1[i][k], P2[i][k])] for k in range(3)] for i in range(3)]
h = Fr(1, 2)
w = [h, 0, h, 0, h, 0, h, 0]          # (1 + j + e4 + e6)/2 ; complex coordinates (1/2,1/2,1/2,1/2)
w2 = omul(w, w)
print("4. w^2 =", [str(v) for v in w2], " w^3 =", [str(v) for v in omul(w2, w)])
third = lambda o: [Fr(v) / 3 for v in o]
p0 = herm([Fr(1, 3)] * 3, third(w), third(w), third(w2))
pp = jor(p0, p0)
print("   p0 o p0 == p0:", pp == p0, "  tr p0 =", sum(p0[i][i][0] for i in range(3)))
mods = []
for o in (third(w), third(w), third(w2)):
    mods += [o[2 * r] ** 2 + o[2 * r + 1] ** 2 for r in range(4)]
print("   squared moduli of the 12 complex coordinates of p0:", set(mods), "(= 1/36)")

class QZ5:
    def __init__(self, c=None): self.c = list(c) if c else [Fr(0)] * 5
    def add_mono(self, k, coef): self.c[k % 5] += coef; return self
    def value(self):
        assert all(x == self.c[1] for x in self.c[1:]); return self.c[0] - self.c[1]
vals = set()
for s, t in itertools.product(range(5), repeat=2):
    if (s, t) == (0, 0): continue
    # each complex coordinate (squared modulus 1/36) spans a real plane of squared norm 2*(1/36) in <.,.> = tr(X o Y),
    # rotated by the angle 2 pi chi(g)/5:  contribution (1/18) cos(2 pi chi/5) = (1/36)(zeta^chi + zeta^-chi)
    acc = QZ5().add_mono(0, Fr(1, 3))
    for v in A + B + C:
        chi = v[0] * s + v[1] * t
        acc.add_mono(chi, Fr(1, 36)).add_mono(-chi, Fr(1, 36))
    vals.add(acc.value())
print("5. exact <g p0, p0> for g != 1:", vals, "  tight value (25-3)/(3*24) =", Fr(22, 72))

# ---------------- numeric part ----------------
Tn = np.array(T, float)
def om(x, y): return np.einsum('i,j,ijk->k', x, y, Tn)
def ocj(x): y = -x.copy(); y[0] = x[0]; return y
def mat(v):
    Z = np.zeros((3, 3, 8))
    for i in range(3): Z[i, i, 0] = v[i]
    Z[0, 1], Z[1, 0] = v[3:11], ocj(v[3:11]); Z[1, 2], Z[2, 1] = v[11:19], ocj(v[11:19]); Z[0, 2], Z[2, 0] = v[19:27], ocj(v[19:27])
    return Z
def unmat(Z): return np.concatenate([[Z[0, 0, 0], Z[1, 1, 0], Z[2, 2, 0]], Z[0, 1], Z[1, 2], Z[0, 2]])
def mmn(X, Y): return np.einsum('ijk,abi,bcj->ack', Tn, X, Y)
def jo(x, y): X, Y = mat(x), mat(y); return unmat((mmn(X, Y) + mmn(Y, X)) / 2)
Wt = np.concatenate([np.ones(3), 2 * np.ones(24)])
def ip(x, y): return float((Wt * x * y).sum())
z5 = np.exp(2j * np.pi / 5)
def c4(v): return np.array([[q.real, q.imag] for q in v]).ravel()
pts = []
for s, t in itertools.product(range(5), repeat=2):
    a = c4([z5 ** (A[r][0] * s + A[r][1] * t) / 2 for r in range(4)])
    b = c4([z5 ** (B[r][0] * s + B[r][1] * t) / 2 for r in range(4)])
    c = c4([(-1 if r == 0 else 1) * z5 ** (C[r][0] * s + C[r][1] * t) / 2 for r in range(4)])
    assert np.abs(om(a, b) - c).max() < 1e-14
    pts.append(np.concatenate([[1 / 3] * 3, a / 3, b / 3, c / 3]))
pts = np.array(pts)
G = np.array([[ip(p, q) for q in pts] for p in pts])
off = G[~np.eye(25, dtype=bool)]
EID = np.concatenate([np.ones(3), np.zeros(24)])
print("numeric: max |p o p - p| = %.1e, Gram off-diagonal in [%.16f, %.16f] (11/36 = %.16f), max |sum p - (25/3) e| = %.1e"
      % (max(np.abs(jo(p, p) - p).max() for p in pts), off.min(), off.max(), 11 / 36, np.abs(pts.sum(0) - 25 / 3 * EID).max()))
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "op2-25-points.csv")
with open(out, "w", newline="\n") as f:
    f.write("# 25-point tight simplex in OP^2, row (s,t) in Z_5^2 (s-major): xi_1,xi_2,xi_3, X_12 (8 reals), X_23 (8), X_13 (8); "
            "Cayley-Dickson octonion coordinates as in check-op2-25-points.py\n")
    for p in pts:
        f.write(",".join("%.17g" % v for v in p) + "\n")
print("wrote data/op2-25-points.csv")
