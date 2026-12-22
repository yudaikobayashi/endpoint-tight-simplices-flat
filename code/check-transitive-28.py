"""Checks for the theorem: for 4<=d<=28 no tight simplex of N=2d^2-2d+1 points in HP^(d-1) has a
transitive symmetry group.  Integer and modular arithmetic only, except part 5.

A cover (d,p): residues g_1..g_d mod p such that the 2d(d-1) residues +-g_k+-g_l (k<l) cover 0
exactly u-1 times and every nonzero residue exactly u times, u=N/p.  A multiset {+-g_k} is stored as
(n_0,n_1,...,n_h), h=(p-1)/2.  Two exhaustive searches are used: power sums in F_p (search_power) and
periodic points of x^2-(2d-2) in F_l (search_fl).  A third one, without algebra, is search-covers-dfs.cpp."""
import sys, itertools, math, random
from math import comb, factorial

def low_priority():
    if sys.platform == "win32":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint]
        k.SetPriorityClass(k.GetCurrentProcess(), 0x40)
def N(d): return 2*d*d-2*d+1
def factor(n):
    f, q = {}, 2
    while q*q <= n:
        while n % q == 0: f[q] = f.get(q,0)+1; n //= q
        q += 1
    if n > 1: f[n] = f.get(n,0)+1
    return f
def is_cover(n, d, p):
    """direct integer check from the definition"""
    if sum(n) != d or min(n) < 0: return False
    g = [c for c, m in enumerate(n) for _ in range(m)]
    cov = [0]*p
    for i in range(d):
        for j in range(i):
            for s in (1,-1):
                for t in (1,-1): cov[(s*g[i]+t*g[j]) % p] += 1
    u = N(d)//p
    return cov[0] == u-1 and all(c == u for c in cov[1:])
def canon(n, p):
    """representative under multiplication by F_p^*"""
    h = (p-1)//2; best = None
    for a in range(1, h+1):
        m = [n[0]]+[0]*h
        for c in range(1, h+1):
            x = a*c % p; m[min(x, p-x)] = n[c]
        if best is None or m > best: best = m
    return tuple(best)
def order(a, p):
    k, x = 1, a % p
    while x != 1: x = x*a % p; k += 1
    return k
def show(n):
    return "{"+", ".join(f"{c}^{m}" if m > 1 else str(c) for c, m in enumerate(n) if m)+"}"

def search_power(d, p):
    u = N(d)//p; assert u*p == N(d) and p >= 5
    h = (p-1)//2
    free = [m for m in range(1, h) if (4*d-4**m) % p == 0]
    sols = set(); cand = 0
    # scaling by F_p^*: first free parameter only up to 2m-th powers (or 0)
    ranges = []
    for i, m in enumerate(free):
        if i == 0:
            pw = {pow(s, 2*m, p) for s in range(1, p)}; reps = [0]; seen = set()
            for x in range(1, p):
                if x not in seen: reps.append(x); seen |= {x*y % p for y in pw}
            ranges.append(reps)
        else: ranges.append(range(p))
    nmax = max(n for n in range(d+1) if n*(n-1) <= u-1)
    n0max = max(n for n in range(d+1) if 2*n*(n-1) <= u-1)
    hinv = pow(h, -1, p)
    for par in itertools.product(*ranges):
        P = [None]*(h+1); it = iter(par); ok = True
        for m in range(1, h):
            rhs = -2*sum(comb(2*m, 2*j)*P[j]*P[m-j] for j in range(1, m)) % p
            co = (4*d-4**m) % p
            if co: P[m] = rhs*pow(co, -1, p) % p
            else:
                if rhs: ok = False; break
                P[m] = next(it)
        if not ok: continue
        for n0 in range(n0max+1):
            P[h] = (d-n0) % p; cand += 1
            opts = []
            for c in range(1, h+1):
                ci = pow(c, -2, p); s, x = 0, 1
                for m in range(1, h+1): x = x*ci % p; s += P[m]*x
                r = s*hinv % p
                opts.append(range(r, nmax+1, p))
            if any(len(o) == 0 for o in opts): continue
            for nn in itertools.product(*opts):
                if n0+sum(nn) == d and is_cover((n0,)+nn, d, p): sols.add(canon((n0,)+nn, p))
    return free, cand, sols

def isprime(n): return n > 1 and all(n % q for q in range(2, int(n**.5)+1))
def search_fl(d, p, l):
    assert l % p == 1 and isprime(l) and l > 2*d
    z = next(x for a in range(2, l) for x in [pow(a, (l-1)//p, l)] if x != 1)
    seen, cosets = set(), []
    for a in range(1, p):
        if a in seen: continue
        orb, x = [], a
        while True:
            orb.append(x); x = 2*x % p
            if x == a or x == p-a: break
        cosets.append(orb); seen |= set(orb) | {p-y for y in orb}
    o = len(cosets[0]); c = 2*d-2; per = []
    for x in range(l):
        y = x
        for _ in range(o): y = (y*y-c) % l
        if y == x: per.append(x)
    h = (p-1)//2; pinv = pow(p, -1, l); zz = [pow(z, i, l) for i in range(p)]
    # contribution of (coset, start value) to p*M(r), r=0..h
    contr = []
    for orb in cosets:
        row = []
        for x in per:
            v = [0]*(h+1); y = x
            for j in orb:
                for r in range(h+1): v[r] += y*(zz[j*r % p]+zz[-j*r % p])
                y = (y*y-c) % l
            row.append([a % l for a in v])
        contr.append(row)
    sols, cand = set(), 0
    for ch in itertools.product(*contr):
        cand += 1; n = []
        for r in range(h+1):
            M = (2*d+sum(v[r] for v in ch))*pinv % l
            if M > 2*d or (r == 0 and M % 2): break
            n.append(M//2 if r == 0 else M)
        else:
            if sum(n) == d and is_cover(n, d, p): sols.add(canon(n, p))
    return len(cosets), len(per), cand, sols

low_priority()
print("1. table: r = number of K-orbits; r|N, r|d!, 3r>=d (d>=4 forces r>1)")
for d in range(4, 29):
    n = N(d); all_r = [r for r in range(1, n+1) if n % r == 0 and factorial(d) % r == 0]
    left = [r for r in all_r if 3*r >= d]
    msg = []
    for r in left:
        kill = [p for p in sorted(factor(n//r)) if not search_power(d, p)[2]] if n//r > 1 else []
        msg.append(f"r={r}: |A|={n//r} " + (f"no cover p={kill}" if kill else "GROUP THEORY"))
    print(f" d={d} N={n}={factor(n)} r|(N,d!)={all_r} left={left}", "; ".join(msg))

print("1b. both searches, for all pairs (d,p) used")
for d, p in [(3,13),(4,5),(7,17),(9,29),(12,53),(14,73),(16,37),(22,37),(24,5),(24,13),(24,17),(28,89),(29,5),(29,13)]:
    fr, cand, s = search_power(d, p); l = next(l for l in range(2*d+1, 9999) if l % p == 1 and isprime(l))
    assert s == search_fl(d, p, l)[3]
    print(f"  d={d} p={p} u={N(d)//p} l={l} ord_p(2)={order(2, p)} free m={fr} covers={[show(x) for x in sorted(s)]}")

print("2. cover criterion against exhaustive search (all d<=60, primes p|N, p<=101, at most one free parameter)")
def classify(d, p):
    """predicted covers when d is not 4^(m-1) mod p, 1<=m<=(p-3)/2, and p(p-1)>u-1"""
    out = set()
    for w in range(-2*d, 2*d+1):
        if w*(w+1) == 2*(d-1) and (w*w+1) % p == 0:
            m = (w*w+1)//p
            if (w+m+1) % 2 == 0 and w+m+1 >= 0: out.add(((w+m+1)//2,)+(m,)*((p-1)//2))
    return out
tested = 0; withcov = []
for d in range(3, 61):
    for p in factor(N(d)):
        u = N(d)//p; free = [m for m in range(1, (p-1)//2) if (d-4**(m-1)) % p == 0]
        if p <= 101 and p*(p-1) > u-1 and not free:
            s = search_power(d, p)[2]; assert s == classify(d, p), (d, p, s); tested += 1
            if s: withcov.append((d, p, [show(x) for x in s]))
print("  agree in", tested, "cases; with covers:", withcov)

print("3. the two cases with 4^(m-1)=d: (9,29) and (16,37), the computations of the paper")
mu7 = [x for x in range(1, 29) if pow(x, 7, 29) == 1]
print("  mu_7 mod 29:", mu7, " pairs x<y with 2+x+y=0:", [(x, y) for x in mu7 for y in mu7 if 1 < x < y and (2+x+y) % 29 == 0])
mu6 = [x for x in range(1, 37) if pow(x, 6, 37) == 1]; bad = []
for a, b in itertools.combinations([x for x in mu6 if x != 1], 2):
    if (1+2*(a*a+b*b)-6*(1+2*(a+b))**2) % 37 == 0: bad.append((a, b))
print("  mu_6 mod 37:", mu6, " solutions of S_2=6 S_1^2:", bad)

sg = lambda x: (x+18) % 37-18
print("  a,b,6S_1^2,S_2:", [(sg(a), sg(b), sg(6*(1+2*(a+b))**2), sg(1+2*(a*a+b*b))) for a, b in itertools.combinations([x for x in mu6 if x != 1], 2)])
assert not bad

print("4. trace identities for diagonal and involutive elements: exact on small integers")
for a in range(0, 12):
    for b in range(0, 12): assert a*(2*a-1)+b*(2*b-1)-4*a*b == 2*(a-b)**2-(a+b)

print("5. numerical test of sum_x <v_k(x),v_l(x)>=0 for the 13 points in HP^2, arbitrary u_k,u_l")
def mul(a, b):
    return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
con = lambda a: (a[0], -a[1], -a[2], -a[3])
def unit():
    v = [random.gauss(0, 1) for _ in range(3)]; s = math.sqrt(sum(x*x for x in v)); return (0,)+tuple(x/s for x in v)
g = (1, 3, 9); worst = 0
for _ in range(50):
    U = [unit() for _ in range(3)]
    for k, l in ((0, 1), (0, 2), (1, 2)):
        s = 0
        for t in range(13):
            x = []
            for c in range(3):
                q = [math.cos(2*math.pi*g[c]*t/13), 0, 0, 0]; q[c+1] = math.sin(2*math.pi*g[c]*t/13); x.append(tuple(q))
            vk = mul(mul(con(x[k]), U[k]), x[k]); vl = mul(mul(con(x[l]), U[l]), x[l]); s += sum(p*q for p, q in zip(vk, vl))
        worst = max(worst, abs(s))
print("  largest |sum| =", worst)
