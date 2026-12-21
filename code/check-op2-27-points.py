"""Theorem D: a tight simplex of 27 points in OP^2, the orbit of a Z_3^3 through a fixed point of an element of order 13.

The algebra A (Section 5 of the paper): complex basis e, u_k, ubar_k (k in Z_13), real form = {xi e + sum (z_k u_k + conj(z_k) ubar_k)},
    u_k o u_k = ubar_k,   u_k o ubar_k = e,
    u_i o u_j   = (phi/2) X_{i+l}   and   u_i o ubar_j = (phi'/2) X'_{i+l'}   for j - i = delta != 0, read from ROW_A / ROW_B,
    ubar_i o ubar_j = conj(u_i o u_j) (u <-> ubar, coefficients conjugated),  e = identity.
w = exp(2 pi i/3). Coefficients are stored exactly as (a + b w) / 2^h with integers a, b, h.

Exact checks (integer arithmetic): commutativity; the F_3^3-grading deg u_k = chi_k = g^k in F_27 = F_3[g]/(g^3 - g - 1);
g has order 13 and chi_0..chi_12 represent the 13 points of PG(2,3); the line through chi_0, chi_1 is {0,1,3,9};
every product u_i o u_j, u_i o ubar_j (i != j) lands on the third/fourth point of the line through chi_i, chi_j;
fully linearised Jordan identity on all 27^4 basis quadruples; associativity of the trace form tau(x) = 3 * (e-coefficient);
non-associativity; the automorphisms s: u_k -> u_{k+1} and psi: u_k -> w u_{3k};
S = sum u_k:  S o S = (1 - 3w) conj(S),  S o conj(S) = 13 e;  hence p_b = e/3 + b S + conj(b S) is idempotent iff
|b|^2 = 1/117 and b^3 = (4 + 3w)/4563; the ternary simplex code [13,3,9] has all nonzero weights 9, so the 27 points
p_x = e/3 + sum_k (b w^{<x,chi_k>} u_k + c.c.) have <p_x, p_y> = 4/13 for x != y and sum p_x = 9 e.
Numeric checks: idempotency and Gram matrix of the 27 points in floating point, the order of the symmetry group
(permutations of the 27 points preserving T_ijk = <p_i o p_j, p_k>), and the data file.
"""
import ctypes, os, itertools, sys
from fractions import Fraction as Fr
from collections import Counter
import numpy as np

try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

# ---------- Z[w], w^2 + w + 1 = 0 ----------
W0, W1, W2 = (1, 0), (0, 1), (-1, -1)
def zmul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)
def zneg(x): return (-x[0], -x[1])
def zconj(x): return (x[0] - x[1], -x[1])
PH = {'-1': zneg(W0), '-w': zneg(W1), '-w2': zneg(W2)}
# u_0 o u_delta and u_0 o ubar_delta, delta = 1..12: (type of target: 'v' = u, 'b' = ubar; index; phase)
ROW_A = {1: ('v', 3, '-w'), 2: ('b', 8, '-w'), 3: ('v', 9, '-1'), 4: ('v', 5, '-w2'), 5: ('b', 7, '-w'), 6: ('b', 11, '-w'),
         7: ('b', 5, '-w'), 8: ('b', 2, '-w'), 9: ('v', 1, '-w2'), 10: ('v', 6, '-1'), 11: ('b', 6, '-w'), 12: ('v', 2, '-w')}
ROW_B = {1: ('b', 9, '-w2'), 2: ('b', 12, '-w'), 3: ('b', 1, '-w'), 4: ('v', 7, '-1'), 5: ('b', 4, '-w2'), 6: ('b', 10, '-1'),
         7: ('v', 4, '-1'), 8: ('v', 12, '-w'), 9: ('b', 3, '-1'), 10: ('v', 11, '-w2'), 11: ('v', 10, '-w2'), 12: ('v', 8, '-w')}
def flip(t): return 'b' if t == 'v' else 'v'
def prod(x, y):
    """product of basis elements: (coefficient in Z[w], power h of 1/2, label)."""
    if x == 'e': return (W0, 0, y)
    if y == 'e': return (W0, 0, x)
    (tx, i), (ty, j) = x, y
    if tx == 'b' and ty == 'v': return prod(y, x)
    if tx == 'b' and ty == 'b':
        c, h, lab = prod(('v', i), ('v', j))
        return (zconj(c), h, lab if lab == 'e' else (flip(lab[0]), lab[1]))
    d = (j - i) % 13
    if ty == 'v':
        if d == 0: return (W0, 0, ('b', i))
        t, l, ph = ROW_A[d]
    else:
        if d == 0: return (W0, 0, 'e')
        t, l, ph = ROW_B[d]
    return (PH[ph], 1, (t, (l + i) % 13))
B = ['e'] + [('v', k) for k in range(13)] + [('b', k) for k in range(13)]

print("non-commuting basis pairs:", sum(1 for x in B for y in B if prod(x, y) != prod(y, x)))

# ---------- grading and PG(2,3) ----------
def gmul(a): return (a[2] % 3, (a[0] + a[2]) % 3, a[1] % 3)       # multiplication by g, g^3 = g + 1
chi = [(1, 0, 0)]
for k in range(13): chi.append(gmul(chi[-1]))
print("g^13 = 1:", chi[13] == (1, 0, 0), "  chi_0..chi_12 distinct up to sign:",
      len({min(c, tuple((-v) % 3 for v in c)) for c in chi[:13]}) == 13)
chi = chi[:13]
def neg(c): return tuple((-v) % 3 for v in c)
def deg(x):
    if x == 'e': return (0, 0, 0)
    return chi[x[1]] if x[0] == 'v' else neg(chi[x[1]])
bad = sum(1 for x in B for y in B if deg(prod(x, y)[2]) != tuple((a + b) % 3 for a, b in zip(deg(x), deg(y))))
print("grading violations:", bad, "  distinct degrees:", len({deg(x) for x in B}))
def on_line(k, i, j):   # chi_k in span(chi_i, chi_j)
    return any(tuple((a * p + b * q) % 3 for p, q in zip(chi[i], chi[j])) == chi[k] for a in range(3) for b in range(3))
print("line through chi_0, chi_1:", [k for k in range(13) if on_line(k, 0, 1)])
lines = sorted({tuple(sorted(k for k in range(13) if on_line(k, i, j))) for i in range(13) for j in range(13) if i != j})
print("all 13 lines are translates of {0,1,3,9}:", len(lines) == 13 and
      all(tuple(sorted((x + t) % 13 for x in (0, 1, 3, 9))) in lines for t in range(13)))
bad = 0
for i in range(13):
    for j in range(13):
        if i == j: continue
        for y in (('v', j), ('b', j)):
            l = prod(('v', i), y)[2][1]
            bad += not (on_line(l, i, j) and l not in (i, j))
print("products u_i o u_j, u_i o ubar_j (i != j) off the line through i, j:", bad)

# ---------- Jordan identity (fully linearised), trace form ----------
def mono(c, h, lab, z):
    c2, h2, lab2 = prod(lab, z)
    return (zmul(c, c2), h + h2, lab2)
def total(terms):
    lab = terms[0][2]; s = [0, 0]
    for c, h, l in terms:
        assert l == lab and h <= 3
        s[0] += c[0] * 2 ** (3 - h); s[1] += c[1] * 2 ** (3 - h)
    return lab, tuple(s)
def pp(x, y, z, t):
    c1, h1, l1 = prod(x, y); c2, h2, l2 = prod(z, t); c3, h3, l3 = prod(l1, l2)
    return (zmul(zmul(c1, c2), c3), h1 + h2 + h3, l3)
cnt = bad = 0
for a, b, c, d in itertools.product(B, repeat=4):
    lhs = [mono(*mono(*prod(a, b), c), d), mono(*mono(*prod(b, d), c), a), mono(*mono(*prod(d, a), c), b)]
    rhs = [pp(a, b, c, d), pp(b, d, c, a), pp(d, a, c, b)]
    cnt += 1
    bad += total(lhs) != total(rhs)
print("linearised Jordan identity ((ab)c)d+((bd)c)a+((da)c)b = (ab)(cd)+(bd)(ca)+(da)(cb): %d quadruples, %d failures" % (cnt, bad))
def ecoef(m):
    c, h, lab = m
    return (c[0] * 2 ** (3 - h), c[1] * 2 ** (3 - h)) if lab == 'e' else (0, 0)
bad = sum(ecoef(mono(*prod(x, y), z)) != ecoef(mono(*prod(y, z), x)) for x, y, z in itertools.product(B, repeat=3))
print("trace form tau((xy)z) = tau(x(yz)) failures:", bad)
epairs = sorted({(x, y) for x in B for y in B if prod(x, y)[2] == 'e' and x != 'e' and y != 'e'})
print("basis pairs (x,y), x,y != e, with an e-component in x o y:", len(epairs),
      " all of the form (u_k, ubar_k) with coefficient 1:", all({x[1]} == {y[1]} and x[0] != y[0] and prod(x, y)[:2] == (W0, 0) for x, y in epairs),
      " => tau(x o x) = 3 xi^2 + 6 sum |z_k|^2 > 0 on the real form")
l1 = mono(*prod(('v', 0), ('v', 0)), ('v', 1)); r1 = mono(*prod(('v', 0), ('v', 1)), ('v', 0))
print("non-associative: (u0 u0) u1 =", l1, " vs  (u0 u1) u0 =", r1, " different:", total([l1]) != total([r1]))

# ---------- automorphisms ----------
def check_aut(phi):
    """phi: basis label -> (coef in Z[w], label); checks phi(x o y) = phi(x) o phi(y) on all basis pairs."""
    bad = 0
    for x, y in itertools.product(B, repeat=2):
        c, h, lab = prod(x, y)
        cl, ll = phi(lab)
        cx, lx = phi(x); cy, ly = phi(y)
        c2, h2, l2 = prod(lx, ly)
        bad += (zmul(c, cl), h, ll) != (zmul(zmul(cx, cy), c2), h2, l2)
    return bad
def s_map(x): return (W0, x) if x == 'e' else (W0, (x[0], (x[1] + 1) % 13))
def psi_map(x):
    if x == 'e': return (W0, 'e')
    return (W1 if x[0] == 'v' else W2, (x[0], (3 * x[1]) % 13))
def grade_map(xv):
    def f(x):
        if x == 'e': return (W0, 'e')
        e = sum(a * b for a, b in zip(xv, deg(x))) % 3
        return ([W0, W1, W2][e], x)
    return f
print("s: u_k -> u_{k+1} automorphism failures:", check_aut(s_map))
print("psi: u_k -> w u_{3k} automorphism failures:", check_aut(psi_map))
print("grading maps u_k -> w^{<x,chi_k>} u_k, x in F_3^3, failures:", sum(check_aut(grade_map(xv)) for xv in itertools.product(range(3), repeat=3)))

# ---------- S = sum u_k ----------
def sum_products(t1, t2):
    acc = {}
    for i in range(13):
        for j in range(13):
            c, h, lab = prod((t1, i), (t2, j))
            a0 = acc.setdefault(lab, [Fr(0), Fr(0)]); a0[0] += Fr(c[0], 2 ** h); a0[1] += Fr(c[1], 2 ** h)
    return {k: tuple(v) for k, v in acc.items() if v != [0, 0]}
SS = sum_products('v', 'v'); SSb = sum_products('v', 'b')
print("S o S: all coefficients on ubar_k equal (1 - 3w) and nothing else:", set(SS.values()) == {(Fr(1), Fr(-3))} and
      all(k[0] == 'b' for k in SS) and len(SS) == 13)
print("S o conj(S) =", SSb)
# span{e, u_0, ubar_0}: idempotents eps_r = (e + w^r u_0 + w^{2r} ubar_0)/3, r = 0,1,2 (group algebra of Z_3)
print("u0 o u0 = ubar0, ubar0 o ubar0 = u0, u0 o ubar0 = e:", prod(('v', 0), ('v', 0)) == (W0, 0, ('b', 0)),
      prod(('b', 0), ('b', 0)) == (W0, 0, ('v', 0)), prod(('v', 0), ('b', 0)) == (W0, 0, 'e'))
# fiducial equation: p = e/3 + bS + conj(bS);  p o p = p  <=>  1/9 + 26|b|^2 = 1/3  and  (2/3) b + conj(b)^2 (1 - 3w^2) = b
#   <=> |b|^2 = 1/117 and b^3 (1 - 3w) = |b|^2/3 = 1/351, i.e. b^3 = (1 - 3 w^2)/(351 * 13) = (4 + 3w)/4563
print("|1 - 3w|^2 = 13:", zmul((1, -3), zconj((1, -3))) == (13, 0), "  1 - 3w^2 = 4 + 3w:", (1 + 3, 3) == (4, 3),
      "  351*13 =", 351 * 13, "  N(4+3w) =", zmul((4, 3), zconj((4, 3)))[0])

# ---------- code and Gram ----------
words = [tuple(sum(a * b for a, b in zip(xv, c)) % 3 for c in chi) for xv in itertools.product(range(3), repeat=3)]
wts = Counter(sum(1 for v in wd if v) for wd in words)
print("weight distribution of the code {(<x,chi_k>)_k}:", dict(wts))
# <p_x, p_y> = tau(p_x o p_y) = 3/9 + 6 Re sum_k b conj(b) w^{c_k - c'_k} = 1/3 + (6/117) (#zeros - #nonzeros/2)
gram = {Fr(1, 3) + Fr(6, 117) * (sum(1 for a, b in zip(u, v) if a == b) - Fr(sum(1 for a, b in zip(u, v) if a != b), 2))
        for u in words for v in words if u != v}
print("exact Gram values <p_x,p_y>, x != y:", gram, "  tight value (27-3)/(3*26) =", Fr(24, 78))
print("each coordinate of sum_x p_x on u_k: sum_x w^{c_k(x)} = 0 since c_k takes each value 9 times:",
      all(Counter(wd[k] for wd in words) == Counter({0: 9, 1: 9, 2: 9}) for k in range(13)))

# ---------- numeric ----------
N = 27
wn = np.exp(2j * np.pi / 3)
idx = {lab: n for n, lab in enumerate(B)}
Cst = np.zeros((N, N, N), complex)
for x, y in itertools.product(B, repeat=2):
    c, h, lab = prod(x, y)
    Cst[idx[x], idx[y], idx[lab]] = (c[0] + c[1] * wn) / 2 ** h
perm = np.array([idx['e']] + [idx[('b', k)] for k in range(13)] + [idx[('v', k)] for k in range(13)])
def mul(x, y): return np.einsum('i,j,ijk->k', x, y, Cst)
def cj(x): return np.conj(x)[perm]
def ipr(x, y): return 3 * mul(x, cj(y))[0]
pts_all = []
for r in range(3):
    b = (4 + 3 * wn) ** (1 / 3) / 4563 ** (1 / 3) * wn ** r
    pts = []
    for xv in itertools.product(range(3), repeat=3):
        c = np.array([sum(a * q for a, q in zip(xv, chi[k])) % 3 for k in range(13)])
        z = b * wn ** c
        pts.append(np.concatenate([[1 / 3], z, np.conj(z)]))
    G = np.array([[ipr(p, q).real for q in pts] for p in pts])
    off = G[~np.eye(N, dtype=bool)]
    print("numeric, cube root %d: |b|^2*117 = %.15f, max|p o p - p| = %.1e, Gram off-diag in [%.15f, %.15f] (4/13 = %.15f), "
          "max|sum - 9e| = %.1e" % (r, 117 * abs(b) ** 2, max(np.abs(mul(p, p) - p).max() for p in pts), off.min(), off.max(),
                                     4 / 13, np.abs(sum(pts) - 9 * np.eye(N)[0]).max()))
    pts_all.append(pts)
# the three fixed points of s form a Jordan frame
fp = [np.concatenate([[1 / 3], np.full(13, (4 + 3 * wn) ** (1 / 3) / 4563 ** (1 / 3) * wn ** r), np.conj(np.full(13, (4 + 3 * wn) ** (1 / 3) / 4563 ** (1 / 3) * wn ** r))]) for r in range(3)]
print("fixed points of s: pairwise inner products", [float(round(ipr(fp[a], fp[b]).real, 15)) for a, b in [(0, 1), (0, 2), (1, 2)]],
      " max|sum - e| = %.1e" % np.abs(sum(fp) - np.eye(N)[0]).max())

# symmetry group: permutations sigma with T[s i, s j, s k] = T[i, j, k]; since the 27 points are a basis of A, these are
# exactly the automorphisms of A (equivalently elements of F_4) preserving the point set.
pts = pts_all[0]
Tt = np.array([[[ipr(mul(pts[i], pts[j]), pts[k]).real for k in range(N)] for j in range(N)] for i in range(N)])
vals = np.unique(np.round(Tt, 9))
gapmin = np.min(np.diff(vals)) if len(vals) > 1 else 0
print("distinct values of T_ijk:", len(vals), " smallest gap between them: %.3g" % gapmin)
iu = {v: k for k, v in enumerate(vals)}
Cl = np.vectorize(iu.get)(np.round(Tt, 9))
auts = []
def ext(perm_):
    k = len(perm_)
    if k == N:
        auts.append(tuple(perm_)); return
    for c in range(N):
        if c in perm_ or Cl[k, k, k] != Cl[c, c, c]: continue
        good = True
        for a in range(k):
            pa = perm_[a]
            if Cl[a, a, k] != Cl[pa, pa, c] or Cl[a, k, k] != Cl[pa, c, c]:
                good = False; break
            for b2 in range(a, k):
                if Cl[a, b2, k] != Cl[pa, perm_[b2], c]:
                    good = False; break
            if not good: break
        if good: ext(perm_ + [c])
ext([])
def compose(p, q): return tuple(p[q[i]] for i in range(N))
def order(p):
    e = tuple(range(N)); q = p; k = 1
    while q != e: q = compose(p, q); k += 1
    return k
print("order of the symmetry group of the 27-point simplex:", len(auts), " element orders:", sorted(Counter(order(p) for p in auts).items()))

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "op2-27-model-points.csv")
with open(out, "w", newline="\n") as f:
    f.write("# 27-point tight simplex in the 13-coordinate model of Herm_3(O) (paper, Section 5): row x in F_3^3 (lexicographic), "
            "p_x = e/3 + sum_k (z_k u_k + conj(z_k) ubar_k); columns Re z_0, Im z_0, ..., Re z_12, Im z_12 (cube root r = 0)\n")
    for p in pts_all[0]:
        f.write(",".join("%.17g" % v for v in np.ravel(np.column_stack([p[1:14].real, p[1:14].imag]))) + "\n")
print("wrote data/op2-27-model-points.csv")
