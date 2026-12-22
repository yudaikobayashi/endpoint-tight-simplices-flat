"""Independent checks for Section 6 (Theorem E, Corollary, Proposition on OP^2) and Section 7.

Theorem E is proved without a computer; the exhaustive searches here confirm its combinatorial parts by another method.
Exact (integer / modular arithmetic):
  1. factorisations of N = 2d^2-2d+1, 4 <= d <= 13
  2. the congruences used in the proof of Lemma "cover"
  3. Lemma "cover" for (9,29), (12,53) by periodic orbits: T(2j) = T(j)^2 - 2(d-1), and 2 generates (Z/p)^*, so T(1) mod a
     prime q = 1 mod p is a point of period dividing (p-1)/2 of x -> x^2 - 2(d-1) on F_q. All q start values are tried and the
     multiplicities are recovered by Fourier inversion in F_q. One prime q suffices; three are used.
     (search-covers.cpp does the direct search over all multisets, also for (7,17).)
  4. multisets for p = 13 (d = 3), p = 5 (d = 4), and the example d = 22, p = 37
  5. Z/25: no homomorphism maps the 24 short roots of F_4 bijectively onto the nonzero elements (all 25^4 cases)
  6. sizes excluded by the Gale dual of the gap theorem
Numerical (double precision):
  7. Hesse SIC: all of GL_2(3) is induced by (anti)unitaries fixing the fiducial point; Hoggar lines: the stabiliser of the
     fiducial point is transitive on the 63 nontrivial Pauli elements
"""
import itertools
from math import gcd, comb
import numpy as np

def factor(n):
    f, q = [], 2
    while n > 1:
        while n % q == 0: f.append(q); n //= q
        q += 1
    return f

def is_cover(g, d, p):
    N = 2*d*d - 2*d + 1; u = N // p; c = [0]*p
    for a, b in itertools.combinations(g, 2):
        for v in (a+b, a-b, b-a, -a-b): c[v % p] += 1
    return N % p == 0 and len(g) == d and c[0] == u-1 and all(x == u for x in c[1:])

print("1. d, N, prime divisors, all > d:")
bad = []
for d in range(4, 14):
    N = 2*d*d - 2*d + 1; f = factor(N); ok = min(f) > d
    if not ok: bad.append(d)
    print("  ", d, N, f, ok)
assert bad == [7, 9, 12]
print("   next d with a prime divisor <= d:", next(d for d in range(14, 99) if min(factor(2*d*d-2*d+1)) <= d))

order = lambda a, p: next(k for k in range(1, p) if pow(a, k, p) == 1)
assert order(5, 17) == 16 and order(2, 29) == 28 and order(2, 53) == 52
assert pow(2, 4, 17) == 16 and (8 - 25) % 17 == 0 and pow(2, 14, 29) == 28 and pow(2, 12, 29) == 7
assert {gcd(a, b) for a in (15, 17) for b in (17, 33)} == {1, 3, 17}
assert {gcd(a, b) for a in (16383, 16385) for b in (4089, 4103)} == {1, 3, 29}
assert pow(2, 6, 53) == 11 and pow(11, 13, 53) == 52 and gcd(53, 11**13 - 1) == 1
print("2. congruences in the proof of the lemma: ok")

def is_prime(n): return n > 1 and all(n % i for i in range(2, int(n**.5) + 1))
def periodic(d, p, q):
    """all multisets satisfying (cover), from the points of period dividing (p-1)/2 of x^2-2(d-1) on F_q"""
    assert q > 2*d and (q-1) % p == 0 and order(2, p) == p-1
    h = (p-1)//2; found = set(); per = 0; pinv = pow(p, -1, q)
    z = next(y for y in (pow(a, (q-1)//p, q) for a in range(2, q)) if y != 1)
    pw = [pow(z, i, q) for i in range(p)]
    for a in range(q):
        T = [2*d] + [0]*(p-1); x, j = a, 1
        for _ in range(h):
            T[j] = T[p-j] = x; x = (x*x - 2*(d-1)) % q; j = 2*j % p
        if x != a: continue
        per += 1
        M = [sum(T[j]*pw[-j*r % p] for j in range(p))*pinv % q for r in range(p)]
        if sum(M) == 2*d and M[0] % 2 == 0:
            g = [0]*(M[0]//2) + [r for r in range(1, h+1) for _ in range(M[r])]
            if is_cover(g, d, p): found.add(tuple(g))
    return per, sorted(found)
print("3. periodic orbits, d, p, q, number of periodic points, multisets:")
for d, p in ((3, 13), (4, 5), (9, 29), (12, 53)):
    for q in list(q for q in range(2*p+1, 200*p, 2*p) if is_prime(q) and q > 10*p)[:3]:
        per, sol = periodic(d, p, q); print("  ", d, p, q, per, sol)
        assert sol == {3: [(1, 3, 4), (2, 5, 6)], 4: [(0, 0, 1, 2), (1, 1, 2, 2)]}.get(d, [])

for d, p in ((3, 13), (4, 5)):
    print("4. all multisets for", (d, p), [g for g in itertools.combinations_with_replacement(range((p+1)//2), d) if is_cover(g, d, p)])
assert is_cover([0]*4 + list(range(1, 19)), 22, 37)
print("   d=22, p=37: 0^4,1,...,18 satisfies (cover)")

a = np.array(list(itertools.product(range(25), repeat=4)))
roots = [2*s*np.eye(4, dtype=int)[i] for i in range(4) for s in (1, -1)] + [np.array(e) for e in itertools.product((1, -1), repeat=4)]
v = np.sort((a @ np.array(roots).T) * 13 % 25, axis=1)          # 13 = 1/2 mod 25
n = int((v == np.arange(1, 25)).all(axis=1).sum())
print("5. homomorphisms to Z/25 bijective on the short roots:", n, "of", len(a)); assert n == 0
s = np.array(list(itertools.product(range(5), repeat=4)))        # the same count for Z_5^2 is positive (Proposition C(2))
r5 = (s @ np.array(roots).T) * 3 % 5
good = [i for i in range(len(s)) if (np.bincount(r5[i], minlength=5) == [4, 5, 5, 5, 5]).all()]
pairs = sum(len(set((5*r5[i] + r5[j]).tolist()) - {0}) == 24 for i in good for j in good)
print("   homomorphisms to Z_5^2 bijective on the short roots:", pairs); assert pairs > 0

for m, F in ((2, "C"), (4, "H")):
    ex = []
    for k in range(3, 6):
        D1 = k + m*comb(k, 2)
        A = [d for d in range(2, 200) if D1-k+2 <= d+k < D1]
        assert A == list(range(m*comb(k, 2)-k+2, m*comb(k, 2)))
        ex += [(d, d+k) for d in A]
    print("6. excluded (d,N) over", F, ex)

# 7. Hesse SIC
w = np.exp(2j*np.pi/3); X = np.roll(np.eye(3), 1, axis=0); Z = np.diag([1, w, w*w])
D = {(i, j): np.linalg.matrix_power(X, i) @ np.linalg.matrix_power(Z, j) for i in range(3) for j in range(3)}
f = np.array([0, 1, -1])/2**.5; P = np.outer(f, f)
def induced(M):
    """is there an (anti)unitary U fixing P with U D_v U^* ~ D_{Mv}?  Uses: U permutes the 9 points g_v P -> g_{Mv} P, a basis"""
    E = np.array([(D[v] @ P @ D[v].conj().T).ravel() for v in D]); Q = {v: E[i] for i, v in enumerate(D)}
    im = np.array([Q[((M[0]*v[0]+M[1]*v[1]) % 3, (M[2]*v[0]+M[3]*v[1]) % 3)] for v in D])
    tri = lambda B: np.einsum('aij,bjk,cki->abc', *(B.reshape(9, 3, 3),)*3)
    t, t2 = tri(E), tri(im); det = (M[0]*M[3]-M[1]*M[2]) % 3
    return np.abs((t if det == 1 else t.conj()) - t2).max() < 1e-12
GL = [M for M in itertools.product(range(3), repeat=4) if (M[0]*M[3]-M[1]*M[2]) % 3]
print("7. Hesse: elements of GL_2(3) induced by (anti)unitaries fixing the fiducial:", sum(map(induced, GL)), "of", len(GL))
assert all(map(induced, GL))
# Hoggar lines: automorphisms of G = Z_2^6 preserving t(u,v) = tr(p p_u p_v)
I, x, z = np.eye(2), np.array([[0, 1], [1, 0]]), np.diag([1, -1])
one = [I, x, z, x @ z]
D = [np.kron(np.kron(one[a & 3], one[a >> 2 & 3]), one[a >> 4]) for a in range(64)]   # D_a D_b = +-D_{a xor b}
f = np.array([1+1j, 0, -1, 1, -1j, -1, 0, 0])/6**.5; P = np.outer(f, f.conj())
V = np.array([d @ f for d in D]); Gr = np.abs(V.conj() @ V.T)**2
assert np.allclose(Gr, 1/9 + 8/9*np.eye(64))
t = (V.conj() @ V.T); t = (f.conj() @ V.T)[:, None] * t * (V.conj() @ f)[None, :]
def extend(im):
    """im: images of 0..2^k-1 under a linear map; extend to all of Z_2^6 preserving t"""
    k = len(im)
    if k == 64: return im
    for y in range(64):
        if y in im: continue
        new = im + [i ^ y for i in im]
        if np.abs(t[np.ix_(new, new)] - t[:2*k, :2*k]).max() < 1e-9:
            r = extend(new)
            if r: return r
hit = [y for y in range(1, 64) if np.abs(t[y, y] - t[1, 1]) < 1e-9 and extend([0, y])]
print("   Hoggar: images of a nontrivial element under the stabiliser of the fiducial:", len(hit), "of 63"); assert len(hit) == 63
print("all checks passed")
