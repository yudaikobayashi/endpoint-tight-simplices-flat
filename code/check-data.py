"""Checks the coordinate files in data/ in an independent floating-point model of Herm_3(O).

Octonions here use the Fano-plane convention e_i e_{i+1} = e_{i+3} (indices 1..7 mod 7); the data files use the
Cayley-Dickson coordinates of check-op2-25-points.py and are mapped by an explicit isomorphism (built from a basic triple).
  data/hp2-13-points.csv       13 points of HP^2 (Proposition C(1))
  data/op2-25-points.csv       25 points of OP^2 (Proposition C(2))
  data/op2-27-points.csv       27 points of OP^2 (Theorem D), numerical solution in the matrix model
  data/op2-27-model-points.csv 27 points of Theorem D in the 13-coordinate model (closed form)
For the two 27-point sets a permutation sigma with T'_{sigma i, sigma j, sigma k} = T_{ijk}, T_ijk = <p_i o p_j, p_k>, is searched;
since each set is a basis, such a sigma defines an algebra isomorphism carrying one simplex onto the other.
"""
import ctypes, os, itertools
import numpy as np

try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name):
    return np.loadtxt(os.path.join(HERE, "..", "data", name), delimiter=",", comments="#")

# ---------- Fano octonions ----------
FANO = np.zeros((8, 8, 8)); FANO[0, 0, 0] = 1
for i in range(1, 8):
    FANO[0, i, i] = FANO[i, 0, i] = 1; FANO[i, i, 0] = -1
for i in range(7):
    a, b, c = i + 1, (i + 1) % 7 + 1, (i + 3) % 7 + 1
    for (x, y, z) in [(a, b, c), (b, c, a), (c, a, b)]:
        FANO[x, y, z] = 1; FANO[y, x, z] = -1
def omul(x, y, T=FANO): return np.einsum('i,j,ijk->k', x, y, T)
def oconj(x): y = -x.copy(); y[0] = x[0]; return y
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2, a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])
def qconj(q): return np.array([q[0], -q[1], -q[2], -q[3]])
CD = np.zeros((8, 8, 8))
for i in range(8):
    for j in range(8):
        x, y = np.eye(8)[i], np.eye(8)[j]
        a, b, c, d = x[:4], x[4:], y[:4], y[4:]
        CD[i, j] = np.concatenate([qmul(a, c) - qmul(qconj(d), b), qmul(d, a) + qmul(b, qconj(c))])
# CD basis: e1 = i, e2 = j, e3 = k = e1 e2, e4 = l, e5 = e1 e4, e6 = e2 e4, e7 = e3 e4
E = np.eye(8)
for a, b, c in [(1, 2, 3), (1, 4, 5), (2, 4, 6), (3, 4, 7)]:
    assert np.allclose(omul(E[a], E[b], CD), E[c])
I_, J_ = E[1], E[2]; K_ = omul(I_, J_); L_ = E[3]
PHI = np.array([E[0], I_, J_, K_, L_, omul(I_, L_), omul(J_, L_), omul(K_, L_)]).T
rng = np.random.default_rng(0)
err = max(np.abs(PHI @ omul(x, y, CD) - omul(PHI @ x, PHI @ y)).max() for x, y in [(rng.normal(size=8), rng.normal(size=8)) for _ in range(20)])
print("CD -> Fano isomorphism: homomorphism error %.1e, orthogonality error %.1e" % (err, np.abs(PHI.T @ PHI - np.eye(8)).max()))

def mat(v):
    X = np.zeros((3, 3, 8))
    for i in range(3): X[i, i, 0] = v[i]
    for (i, j), sl in zip([(0, 1), (1, 2), (0, 2)], [slice(3, 11), slice(11, 19), slice(19, 27)]):
        X[i, j] = PHI @ v[sl]; X[j, i] = oconj(X[i, j])
    return X
def mm(X, Y):
    return np.einsum('ijr,jks,rst->ikt', X, Y, FANO)
def jor(X, Y): return 0.5 * (mm(X, Y) + mm(Y, X))
def tr(X): return X[0, 0, 0] + X[1, 1, 0] + X[2, 2, 0]
def ip(X, Y): return tr(jor(X, Y))
IDN = np.zeros((3, 3, 8)); IDN[0, 0, 0] = IDN[1, 1, 0] = IDN[2, 2, 0] = 1

def report(Ps, name, flat=True):
    n = len(Ps); a2 = (n - 3) / (3 * (n - 1))
    G = np.array([[ip(P, Q) for Q in Ps] for P in Ps]); off = G[~np.eye(n, dtype=bool)]
    s = "%s: n=%d, max|p o p - p| %.1e, max|tr p - 1| %.1e, Gram off-diag in [%.15f, %.15f] (tight %.15f), max|sum - (n/3)e| %.1e" % (
        name, n, max(np.abs(jor(P, P) - P).max() for P in Ps), max(abs(tr(P) - 1) for P in Ps), off.min(), off.max(), a2,
        np.abs(sum(Ps) - n / 3 * IDN).max())
    if flat:
        s += ", flat (diagonal 1/3) %.1e" % max(abs(P[i, i, 0] - 1 / 3) for P in Ps for i in range(3))
    print(s)
    return G

# 13 points of HP^2 as points of Herm_3(H) inside Herm_3(O) (H = span of 1, e1, e2, e3 in the CD model)
X13 = load("hp2-13-points.csv")
Ps = []
for row in X13:
    x = [np.concatenate([row[4 * k: 4 * k + 4], np.zeros(4)]) for k in range(3)]
    v = np.concatenate([[x[0] @ x[0], x[1] @ x[1], x[2] @ x[2]], omul(x[0], oconj(x[1]), CD), omul(x[1], oconj(x[2]), CD), omul(x[0], oconj(x[2]), CD)])
    Ps.append(mat(v))
report(Ps, "hp2-13-points (in Herm_3(H) inside Herm_3(O))")
report([mat(v) for v in load("op2-25-points.csv")], "op2-25-points")
P27 = [mat(v) for v in load("op2-27-points.csv")]
report(P27, "op2-27-points", flat=False)
def vec(X):
    return np.concatenate([[X[0, 0, 0], X[1, 1, 0], X[2, 2, 0]], np.sqrt(2) * X[0, 1], np.sqrt(2) * X[1, 2], np.sqrt(2) * X[0, 2]])
Vm = np.array([vec(P) for P in P27]); ev = vec(IDN) / np.sqrt(3)
target = (1 - 4 / 13) * np.eye(27) + (9 - (1 - 4 / 13)) * np.outer(ev, ev)
print("   frame operator = (1 - a^2) Id + c e e^T (projective 2-design): error %.1e" % np.abs(Vm.T @ Vm - target).max())

# ---------- the model of Section 5 (only to compare the tensors T) ----------
w = np.exp(2j * np.pi / 3)
PH = {'-1': -1, '-w': -w, '-w2': -w * w}
ROW_A = {1: ('v', 3, '-w'), 2: ('b', 8, '-w'), 3: ('v', 9, '-1'), 4: ('v', 5, '-w2'), 5: ('b', 7, '-w'), 6: ('b', 11, '-w'),
         7: ('b', 5, '-w'), 8: ('b', 2, '-w'), 9: ('v', 1, '-w2'), 10: ('v', 6, '-1'), 11: ('b', 6, '-w'), 12: ('v', 2, '-w')}
ROW_B = {1: ('b', 9, '-w2'), 2: ('b', 12, '-w'), 3: ('b', 1, '-w'), 4: ('v', 7, '-1'), 5: ('b', 4, '-w2'), 6: ('b', 10, '-1'),
         7: ('v', 4, '-1'), 8: ('v', 12, '-w'), 9: ('b', 3, '-1'), 10: ('v', 11, '-w2'), 11: ('v', 10, '-w2'), 12: ('v', 8, '-w')}
def idx(t, k): return 1 + k if t == 'v' else 14 + k
C = np.zeros((27, 27, 27), complex)
for x in range(27): C[0, x, x] = C[x, 0, x] = 1
for i in range(13):
    for j in range(13):
        d = (j - i) % 13
        if d == 0:
            C[idx('v', i), idx('v', j), idx('b', i)] = 1; C[idx('v', i), idx('b', j), 0] = 1
        else:
            t, l, p = ROW_A[d]; C[idx('v', i), idx('v', j), idx(t, (l + i) % 13)] = PH[p] / 2
            t, l, p = ROW_B[d]; C[idx('v', i), idx('b', j), idx(t, (l + i) % 13)] = PH[p] / 2
perm = np.array([0] + list(range(14, 27)) + list(range(1, 14)))
for i in range(13):
    for j in range(13):
        C[idx('b', i), idx('b', j)] = np.conj(C[idx('v', i), idx('v', j)])[perm]
        C[idx('b', j), idx('v', i)] = C[idx('v', i), idx('b', j)]
def mul(x, y): return np.einsum('i,j,ijk->k', x, y, C)
M27 = load("op2-27-model-points.csv")
Q = [np.concatenate([[1 / 3], r[0::2] + 1j * r[1::2], r[0::2] - 1j * r[1::2]]) for r in M27]
T1 = np.array([[[3 * mul(mul(Q[i], Q[j]), Q[k])[0].real for k in range(27)] for j in range(27)] for i in range(27)])
T2 = np.array([[[ip(jor(P27[i], P27[j]), P27[k]) for k in range(27)] for j in range(27)] for i in range(27)])
r1, r2 = np.round(T1, 8), np.round(T2, 8)
print("distinct values of T (model / matrix data):", len(np.unique(r1)), len(np.unique(r2)), " same multiset:",
      np.array_equal(np.sort(r1.ravel()), np.sort(r2.ravel())))
def find_iso():
    def ext(pm):
        k = len(pm)
        if k == 27: return pm
        for c in range(27):
            if c in pm or r1[k, k, k] != r2[c, c, c]: continue
            if all(r1[a, a, k] == r2[pm[a], pm[a], c] and r1[a, k, k] == r2[pm[a], c, c] and
                   all(r1[a, b, k] == r2[pm[a], pm[b], c] for b in range(a, k)) for a in range(k)):
                res = ext(pm + [c])
                if res: return res
        return None
    return ext([])
sig = find_iso()
if sig is None:
    print("no tensor-preserving bijection found")
else:
    err = max(abs(T1[i, j, k] - T2[sig[i], sig[j], sig[k]]) for i, j, k in itertools.product(range(27), repeat=3))
    print("tensor-preserving bijection model -> matrix data found; max |T - T'| = %.1e (so the two simplices are equivalent under F_4)" % err)
