"""python proof_cone.py mu x [seconds]: the finite list of chains.pdf, all decisions in whole numbers.
x = p/q, every sum is multiplied by q^m.  settled: U(x) L(x) (x-1)/(x-2) <= mu^m.  good: U*(x) L(x) and U(x) L*(x) <= mu^m.
covered by another chain with m edges: t_k(U) t_j(L) <= t_k(U') t_j(L') for all k, j, t_k(U) = sum u_i x^i (min(i,k)+1).
Doubles only guess which chain covers which, the guess is then checked."""
import sys, time
from fractions import Fraction as Fr
from math import log
import numpy as np
mu, x = Fr(sys.argv[1]), Fr(sys.argv[2]); lim = float(sys.argv[3]) if len(sys.argv) > 3 else 50; t0 = time.time()
assert x > 2
p, q = x.numerator, x.denominator; c = (x-1)/(x-2)
def conv(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i in range(1, len(a)):
        if a[i]:
            for j in range(1, len(b)): r[i+j] += a[i]*b[j]
    return r
def valley(a, b):                       # D(r,s) = a[r+1] b[s+1] + D(r+1,s) + D(r,s+1) counts what is cut off
    n, k = len(a)-1, len(b)-1; w = conv(a, b); up = [0]*(k+1)
    for r in range(n-1, -1, -1):
        row = [0]*(k+1)
        for s in range(k-1, -1, -1): row[s] = a[r+1]*b[s+1]+up[s]+row[s+1]; w[r+s+1] += row[s]
        up = row
    return w
def tests(a, X):                        # t_1 .. t_m times q^m
    m = len(a)-1; y = [a[i]*X[i] for i in range(m+1)]; s = [0]*(m+2)
    for i in range(m, 0, -1): s[i] = s[i+1]+y[i]
    t = [2*s[1]]
    for k in range(2, m+1): t.append(t[-1]+s[k])
    return t
def logs(t): return np.array([log(v) for v in t])
def covers(A, B):                       # does A cover B, whole numbers: max_k B_k/A_k * max_j B_j/A_j <= 1
    def top(b, a):
        n, d = b[0], a[0]
        for y, z in zip(b, a):
            if y*d > n*z: n, d = y, z
        return n, d
    (n1, d1), (n2, d2) = top(B[0], A[0]), top(B[1], A[1]); return n1*n2 <= d1*d2
def star(a, X, m):                      # sum a_i x^i (1 + sum_{j<=i} (x-1)^-j) times q^m
    z, g, s = 1/(x-1), Fr(1), Fr(0)
    pw = Fr(1)
    for i in range(1, m+1):
        pw *= z; g += pw
        if a[i]: s += a[i]*X[i]*g
    return s
assert valley([0, 1], [0, 1]) == [0, 1, 1]
K = {1: [([0, 1], [0, 1])]}; last = m = total = 1; tried = 0; worst = 0.
while m < 2*last:
    m += 1; X = [p**i*q**(m-i) for i in range(m+1)]; top = mu**m*q**(2*m); new = {}
    for a in range(max(1, m-last), m//2+1):
        for ia, A in enumerate(K.get(a, [])):
            for ib, B in enumerate(K.get(m-a, [])):
                if a == m-a and ia > ib: continue
                for f in (0, 1):
                    for g in (0, 1):
                        U, L = valley(A[f], B[g]), conv(A[1-f], B[1-g]); tried += 1
                        P = sum(u*w for u, w in zip(U, X))*sum(u*w for u, w in zip(L, X))
                        if P*c > top: new[tuple(U), tuple(L)] = P
        if time.time()-t0 > lim: print("time is up at %d edges, %d chains so far" % (m, total)); sys.exit()
    if not new: continue
    kept = []
    for (U, L), P in sorted(new.items(), key=lambda z: -z[1]):
        T = (tests(U, X), tests(L, X)); lu, ll = logs(T[0]), logs(T[1]); done = False
        for (S, su, sl) in kept:
            if (lu-su).max()+(ll-sl).max() < 1e-9 and covers(S, T): done = True; break
            if (lu-sl).max()+(ll-su).max() < 1e-9 and covers(S[::-1], T): done = True; break
        if done: continue
        Q = max(star(U, X, m)*sum(u*w for u, w in zip(L, X)), star(L, X, m)*sum(u*w for u, w in zip(U, X)))
        if Q > top: print("FAILS at %d edges" % m, U, L); sys.exit()
        worst = max(worst, float(Q/q**(2*m))**(1/m)); kept.append((T, lu, ll)); K.setdefault(m, []).append((list(U), list(L)))
    last = m; total += len(kept)
    if "-v" in sys.argv: print(m, len(new), len(kept), flush=True)
print("PROVED: no chain with m edges has more than %s^m triangulations (x = %s): %d chains in the list, longest %d edges, %d sums tried, largest Q %.4f, %.1f s" % (mu, x, total, last, tried, worst, time.time()-t0))
