# Exact check of the 28 points in HP^3 (blog of itstorque, 2026-12-22), in Z[zeta_28].
# q = a + b j, a,b complex; an element of Z[zeta_28] is a tuple of 12 integers.
PHI = [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1]  # Phi_28


def red(c):
    c = list(c)
    for n in range(len(c) - 1, 11, -1):
        t = c[n]
        if t:
            for k in range(13):
                c[n - 12 + k] -= t * PHI[k]
    return tuple((c + [0] * 12)[:12])


def z(n, s=1):
    c = [0] * 28
    c[n % 28] = s
    return red(c)


POW = [z(n) for n in range(28)]
O, ONE, I = (0,) * 12, z(0), z(7)
add = lambda x, y: tuple(p + q for p, q in zip(x, y))
neg = lambda x: tuple(-p for p in x)


def mul(x, y):
    c = [0] * 23
    for i, p in enumerate(x):
        if p:
            for j, q in enumerate(y):
                c[i + j] += p * q
    return red(c)


def conj(x):
    r = O
    for n, p in enumerate(x):
        if p:
            r = add(r, tuple(p * t for t in POW[-n % 28]))
    return r


# quaternions (a, b) = a + b j ; k = i j
def qmul(p, q):
    (a, b), (c, d) = p, q
    return (add(mul(a, c), neg(mul(b, conj(d)))), add(mul(a, d), mul(b, conj(c))))


qconj = lambda q: (conj(q[0]), neg(q[1]))
qadd = lambda p, q: (add(p[0], q[0]), add(p[1], q[1]))
Q0 = (O, O)


def Q(r, i, j, k):
    s = lambda x, n: tuple(n * t for t in x)
    return (add(s(ONE, r), s(I, i)), add(s(ONE, j), s(I, k)))


assert qmul(Q(0, 1, 0, 0), Q(0, 0, 1, 0)) == Q(0, 0, 0, 1)
assert qmul(Q(0, 0, 1, 0), Q(0, 1, 0, 0)) == Q(0, 0, 0, -1)

T = [[Q(0, 1, 0, 0), Q0, Q0, Q0], [Q0, Q0, Q0, Q(1, 0, 0, 0)],
     [Q0, Q(0, 0, 1, 0), Q0, Q0], [Q0, Q0, Q(1, 0, 0, 0), Q0]]


def app(M, v):
    out = []
    for row in M:
        s = Q0
        for m, x in zip(row, v):
            s = qadd(s, qmul(m, x))
        out.append(s)
    return out


x = [Q(1, 1, 0, 0), Q0, Q(1, 0, 0, -1), Q(1, 0, 0, -1)]
y = [Q0, Q(1, 0, 0, -1), Q(-1, 0, 0, 1), Q(0, 1, -1, 0)]
seeds = [x, app(T, x), app(T, app(T, x)), y]
V = [[qmul((POW[4 * m * r % 28], O), v[r]) for r in range(4)] for v in seeds for m in range(7)]


def absq(v, w):
    s = Q0
    for p, q in zip(v, w):
        s = qadd(s, qmul(qconj(p), q))
    return add(mul(s[0], conj(s[0])), mul(s[1], conj(s[1])))


N = len(V)
vals = {absq(V[i], V[j]) for i in range(N) for j in range(i)}
norms = {absq(v, v) for v in V}
print(N, "points; |<v,w>|^2 values:", vals, "; |v|^4 values:", norms)
assert N == 28 and vals == {(8,) + (0,) * 11} and norms == {(36,) + (0,) * 11}
print("exact: all squared overlaps are 8/36 = 2/9 =", "(N-d)/(d(N-1)) with N=28, d=4: 24/108")
