# Test of the theorem from the definitions, on random small sets: python check.py seconds seed nmax
#  (1) in every triangulation T: edges that do not cut T >= sum of k(p) over inner points p of degree 3
#  (2) (3i+h-3) tr(P) >= sum over inner pairs tr(L) tr(R) + sum over inner p of k_p tr(P-p), k_p = 1 for shallow p, else 2
#  (3) the lines through a shallow point split the rest as claimed
import sys, random, time
from itertools import combinations
def o(a, b, c): return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])
def hull(P, S): return frozenset(e for e in combinations(sorted(S), 2) if len({o(P[e[0]], P[e[1]], P[z]) > 0 for z in S if z not in e}) < 2)
def triangulations(P):                                    # all of them, by flips
    n = len(P); E = list(combinations(range(n), 2)); X = {e: set() for e in E}
    for e, f in combinations(E, 2):
        a, b, c, d = (P[z] for z in e + f)
        if not set(e) & set(f) and (o(a, b, c) > 0) != (o(a, b, d) > 0) and (o(c, d, a) > 0) != (o(c, d, b) > 0): X[e].add(f); X[f].add(e)
    T = set()
    for e in E:
        if not X[e] & T: T.add(e)
    seen = {frozenset(T)}; todo = list(seen)
    while todo:
        T = todo.pop()
        for e in T:
            for f in X[e]:
                if X[f] & T == {e}:
                    U = (T - {e}) | {f}
                    if U not in seen: seen.add(U); todo.append(U)
    return seen
def tr(P, S): return len(triangulations([P[z] for z in S]))
def test(P):
    n = len(P); A = range(n); H = hull(P, A); corner = {v for e in H for v in e}; h = len(H); inner = set(A) - corner; i = n - h
    all_T = triangulations(P); cut = dict.fromkeys(all_T, 0); total = 0; eq = 0
    for e in combinations(A, 2):
        if e in H: continue
        s = [o(P[e[0]], P[e[1]], p) for p in P]; L = [z for z in A if s[z] >= 0]; R = [z for z in A if s[z] <= 0]; need = hull(P, L) | hull(P, R)
        c = 0
        for T in all_T:
            if need <= T: cut[T] += 1; c += 1
        x = tr(P, L) * tr(P, R); assert c >= x; total += x
    kp = {}
    for p in inner:
        c = [c for c in corner if p in {v for e in hull(P, [z for z in A if z != c]) for v in e}]; kp[p] = 1 if c else 2
        if c:
            sizes = sorted(min(x, n - 2 - x) for q in A if q != p for x in [sum(o(P[p], P[q], z) > 0 for z in P)])
            w = sorted(min(x, n - 2 - x) for x in range(1, n - 2)); extra = list(sizes)
            for x in w: extra.remove(x)
            assert len(extra) == 2 and extra[0] == extra[1] >= 1, P
        total += kp[p] * tr(P, [z for z in A if z != p])
    for T in all_T:
        k = 0
        for p in inner:
            N = [a + b - p for a, b in T if p in (a, b)]
            if len(N) == 3:
                f = 0
                for x in range(3):
                    a, b = N[x], N[x - 1]
                    if o(P[p], P[a], P[b]) < 0: a, b = b, a
                    f += any(o(P[p], P[a], P[z]) > 0 and o(P[p], P[z], P[b]) > 0 for z in A if z not in (p, a, b))
                assert f >= kp[p], P; k += f
        assert len(T) == 3*i + 2*h - 3 and len(T) - h - cut[T] >= k, P; eq += len(T) - h - cut[T] == k
    assert (3*i + h - 3) * len(all_T) >= total, P
    return len(all_T), eq, total / ((3*i + h - 3) * len(all_T))
r = random.Random(int(sys.argv[2])); end = time.time() + float(sys.argv[1]); sets = tri = tight = 0; best = 0
while time.time() < end:
    n = r.randint(5, int(sys.argv[3])); m = r.choice((0, 1, 2)); P = []
    while len(P) < n:
        p = (r.randint(-10**4, 10**4), r.randint(-10**4, 10**4))
        if m == 1 and p[0]**2 + p[1]**2 < 5*10**7: continue
        if m == 2 and P and r.random() < .5: q = r.choice(P); p = (q[0] + r.randint(-900, 900), q[1] + r.randint(-900, 900))
        if all(o(a, b, p) for a, b in combinations(P, 2)): P.append(p)
    a, b, c = test(P); sets += 1; tri += a; tight += b; best = max(best, c)
print("%d sets, %d triangulations, all three statements hold; (1) is an equality for %d; right side / left side of (2) at most %.4f" % (sets, tri, tight, best))
