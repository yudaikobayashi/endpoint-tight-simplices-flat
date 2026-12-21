"""Numerical checks of Theorem B in V = Herm_d(F), F = R, C, H (d = 2, 3, 4) and V = Herm_3(O).

  (a) sum over an orthonormal basis (b_c) of V of U_{b_c} = (1 - m/2) Id + (m/2) tr(.) e        (Lemma 3, step (3))
  (b) for tight simplices found by least squares (random starts) with n < D:
        sum_a M_a^2 = ((D - n)/d) e,   2 sum_a <N, Q_{M_a} N> = (D - n - d + 1)/(d - 1) |N|^2  for N in M     (Theorem B(i))
  (c) at the endpoint n = D - d + 1 (13 points in HP^2, 25 points in OP^2: the closed forms of Proposition C and
      random least-squares solutions): Q_M N = 0 for M, N in M' = M + R e, the idempotents of M' form a Jordan frame,
      and every point has <p_j, f_k> = 1/d (Theorem B(iii)).
Floating point only; this is a consistency check, not a proof.
"""
import ctypes, itertools
import numpy as np
from scipy.optimize import least_squares

try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

def cd_table(m):
    """multiplication tensor of R, C, H, O (m = 1, 2, 4, 8) by Cayley-Dickson doubling (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c))."""
    if m == 1:
        return np.ones((1, 1, 1))
    h = m // 2; T = cd_table(h)
    mul = lambda x, y: np.einsum('i,j,ijk->k', x, y, T)
    cj = lambda x: np.concatenate([[x[0]], -x[1:]])
    big = np.zeros((m, m, m))
    for i in range(m):
        for j in range(m):
            x, y = np.eye(m)[i], np.eye(m)[j]
            a, b, c, d = x[:h], x[h:], y[:h], y[h:]
            big[i, j] = np.concatenate([mul(a, c) - mul(cj(d), b), mul(d, a) + mul(b, cj(c))])
    return big

class Herm:
    def __init__(self, m, d):
        self.m, self.d = m, d
        self.T = cd_table(m)
        self.D = d + m * d * (d - 1) // 2
        self.off = [(k, l) for k in range(d) for l in range(k + 1, d)]
        I = np.eye(self.D)
        self.J = np.zeros((self.D, self.D, self.D))
        for a in range(self.D):
            for b in range(a, self.D):
                self.J[a, b] = self.J[b, a] = self.jordan_slow(I[a], I[b])
        self.e = self.vec(np.einsum('ij,r->ijr', np.eye(d), np.eye(m)[0]))
    def cj(self, x): return np.concatenate([[x[0]], -x[1:]])
    def mat(self, v):   # orthonormal coordinates -> F-matrix (d, d, m)
        d, m = self.d, self.m
        X = np.zeros((d, d, m))
        for k in range(d): X[k, k, 0] = v[k]
        for n_, (k, l) in enumerate(self.off):
            x = v[d + m * n_: d + m * (n_ + 1)] / np.sqrt(2)
            X[k, l] = x; X[l, k] = self.cj(x)
        return X
    def vec(self, X):
        d, m = self.d, self.m
        return np.concatenate([[X[k, k, 0] for k in range(d)]] + [np.sqrt(2) * X[k, l] for (k, l) in self.off])
    def mmul(self, X, Y): return np.einsum('ijr,jks,rst->ikt', X, Y, self.T)
    def jordan_slow(self, x, y):
        X, Y = self.mat(x), self.mat(y)
        return self.vec((self.mmul(X, Y) + self.mmul(Y, X)) / 2)
    def jo(self, x, y): return np.einsum('i,j,ijk->k', x, y, self.J)
    def L(self, x): return np.einsum('i,ijk->kj', x, self.J)
    def U(self, x): return 2 * self.L(x) @ self.L(x) - self.L(self.jo(x, x))
    def Q(self, x): return self.L(self.jo(x, x)) - self.L(x) @ self.L(x)
    def tr(self, x): return x @ self.e

def check_basis_identity(V):
    S = sum(V.U(b) for b in np.eye(V.D))
    target = (1 - V.m / 2) * np.eye(V.D) + (V.m / 2) * np.outer(V.e, V.e)
    return np.abs(S - target).max()

def find_tight(V, n, seed, tries=20):
    d = V.d; a2 = (n - d) / (d * (n - 1))
    iu = np.triu_indices(n, 1)
    rng = np.random.default_rng(seed)
    def res(z):
        P = z.reshape(n, V.D)
        Pp = np.einsum('ni,nj,ijk->nk', P, P, V.J)
        G = P @ P.T
        return np.concatenate([(Pp - P).ravel(), P @ V.e - 1, G[iu] - a2, P.sum(0) - n / d * V.e])
    Dd = V.D
    def jac(z):
        P = z.reshape(n, Dd)
        Jm = np.zeros((n * Dd + n + len(iu[0]) + Dd, n * Dd))
        for j in range(n):
            Jm[j * Dd:(j + 1) * Dd, j * Dd:(j + 1) * Dd] = 2 * V.L(P[j]) - np.eye(Dd)
            Jm[n * Dd + j, j * Dd:(j + 1) * Dd] = V.e
        for r_, (i, j) in enumerate(zip(*iu)):
            Jm[n * Dd + n + r_, i * Dd:(i + 1) * Dd] = P[j]
            Jm[n * Dd + n + r_, j * Dd:(j + 1) * Dd] = P[i]
        for j in range(n):
            Jm[n * Dd + n + len(iu[0]):, j * Dd:(j + 1) * Dd] = np.eye(Dd)
        return Jm
    for _ in range(tries):
        z0 = rng.normal(size=n * V.D) * 0.3
        r = least_squares(res, z0, jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        if np.abs(res(r.x)).max() < 1e-12:
            return r.x.reshape(n, V.D)
    return None

def theorem_b(V, P, rng, label):
    n, d, D = len(P), V.d, V.D
    a2 = (n - d) / (d * (n - 1))
    G = P @ P.T
    idem = max(np.abs(V.jo(p, p) - p).max() for p in P)
    tight = np.abs(P.sum(0) - n / d * V.e).max()
    # orthonormal basis of M = span{p_j}^perp
    u, s, vt = np.linalg.svd(P)
    Mb = vt[n:]
    sumM2 = sum(V.jo(M, M) for M in Mb)
    errs = []
    for _ in range(5):
        N = rng.normal(size=len(Mb)) @ Mb
        lhs = 2 * sum(N @ V.Q(M) @ N for M in Mb)
        rhs = (D - n - d + 1) / (d - 1) * (N @ N)
        errs.append((lhs, rhs))
    psd = min(np.linalg.eigvalsh((V.Q(M) + V.Q(M).T) / 2).min() for M in Mb)
    print("  %s: n=%d, idempotent %.1e, max|<p_i,p_j> - a^2| %.1e, tight %.1e | sum M_a^2 - ((D-n)/d) e: %.1e | "
          "2 sum <N,Q N> vs (D-n-d+1)/(d-1)|N|^2: %s | min eig Q_M %.1e"
          % (label, n, idem, np.abs(G[np.triu_indices(n, 1)] - a2).max(), tight, np.abs(sumM2 - (D - n) / d * V.e).max(),
             ", ".join("%.10g/%.10g" % e for e in errs[:2]), psd))
    if n == D - d + 1:
        Mp = np.vstack([Mb, V.e / np.sqrt(d)])
        comm = max(np.abs(V.Q(x) @ y).max() for x in Mp for y in Mp)
        x = rng.normal(size=d) @ Mp
        A = Mp @ V.L(x) @ Mp.T            # L_x on M' in the basis Mp (M' is invariant)
        ev, vecs = np.linalg.eig(A.T)
        fr = []
        for k in range(d):
            f = np.real(vecs[:, k]) @ Mp
            ff = V.jo(f, f); c = (ff @ f) / (f @ f)
            fr.append(f / c)
        fr = np.array(fr)
        print("     endpoint: max |Q_M N| on M' = %.1e; frame: max|f o f - f| %.1e, Gram of frame - I %.1e, sum - e %.1e; "
              "max |<p_j,f_k> - 1/d| = %.1e"
              % (comm, max(np.abs(V.jo(f, f) - f).max() for f in fr), np.abs(fr @ fr.T - np.eye(d)).max(),
                 np.abs(fr.sum(0) - V.e).max(), np.abs(P @ fr.T - 1 / d).max()))

rng = np.random.default_rng(0)
print("(a) sum_c U_{b_c} = (1-m/2) Id + (m/2) tr(.) e:")
algs = {}
for m, name in [(1, 'R'), (2, 'C'), (4, 'H'), (8, 'O')]:
    for d in ([2, 3, 4] if m < 8 else [3]):
        V = Herm(m, d); algs[(m, d)] = V
        x, y = rng.normal(size=V.D), rng.normal(size=V.D)
        jid = np.abs(V.jo(V.jo(V.jo(x, x), y), x) - V.jo(V.jo(x, x), V.jo(y, x))).max()
        print("  Herm_%d(%s): D=%d, Jordan identity %.1e, identity error %.1e" % (d, name, V.D, jid, check_basis_identity(V)))

print("(b) tight simplices with n < D - d + 1 (least squares from random starts):")
for (m, d, n, name) in [(2, 3, 6, 'CP^2'), (4, 3, 10, 'HP^2'), (4, 3, 12, 'HP^2'), (8, 3, 20, 'OP^2'), (8, 3, 24, 'OP^2')]:
    V = algs[(m, d)]
    P = find_tight(V, n, seed=n)
    if P is None:
        print("  %s n=%d: no solution found" % (name, n)); continue
    theorem_b(V, P, rng, name)

print("(c) endpoint n = D - d + 1:")
# closed forms
V = algs[(4, 3)]
th = 2 * np.pi / 13
P = []
for t in range(13):
    x = [np.cos(g * th * t) * np.eye(4)[0] + np.sin(g * th * t) * np.eye(4)[k + 1] for k, g in enumerate((1, 3, 9))]
    X = np.array([[np.einsum('i,j,ijk->k', x[k], V.cj(x[l]), V.T) / 3 for l in range(3)] for k in range(3)])
    P.append(V.vec(X))
P13 = np.array(P)
theorem_b(V, P13, rng, 'HP^2 closed form (Prop. C)')
V = algs[(8, 3)]
z5 = np.exp(2j * np.pi / 5)
A = [(3, -3), (2, 2), (1, -1), (1, 1)]; B = [(2, -1), (2, 1), (1, 3), (1, 2)]; C = [(0, 1), (0, -2), (-1, 0), (-2, 0)]
def c4(v): return np.array([[q.real, q.imag] for q in v]).ravel()
P = []
for s, t in itertools.product(range(5), repeat=2):
    a = c4([z5 ** (A[r][0] * s + A[r][1] * t) / 2 for r in range(4)])
    b = c4([z5 ** (B[r][0] * s + B[r][1] * t) / 2 for r in range(4)])
    c = c4([(-1 if r == 0 else 1) * z5 ** (C[r][0] * s + C[r][1] * t) / 2 for r in range(4)])
    X = np.zeros((3, 3, 8))
    for k in range(3): X[k, k, 0] = 1 / 3
    X[0, 1], X[1, 0], X[1, 2], X[2, 1], X[0, 2], X[2, 0] = a / 3, V.cj(a) / 3, b / 3, V.cj(b) / 3, c / 3, V.cj(c) / 3
    P.append(V.vec(X))
theorem_b(V, np.array(P), rng, 'OP^2 closed form (Prop. C)')
for (m, d, n, name) in [(4, 3, 13, 'HP^2 random start'), (8, 3, 25, 'OP^2 random start')]:
    V = algs[(m, d)]
    P = find_tight(V, n, seed=100 + n)
    if P is None:
        print("  %s n=%d: no solution found" % (name, n)); continue
    theorem_b(V, P, rng, name)
    if n == 13:
        def inv(Q):   # sorted T_ijk = <p_i o p_j, p_k>, i<j<k: invariant under automorphisms and relabelling
            return np.sort([V.jo(Q[i], Q[j]) @ Q[k] for i, j, k in itertools.combinations(range(13), 3)])
        print("     max difference of sorted invariants <p_i o p_j, p_k> to the closed form: %.3f "
              "(nonzero => not equivalent to Proposition C(1))" % np.abs(inv(P) - inv(P13)).max())
