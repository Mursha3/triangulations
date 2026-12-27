# The same bound in whole numbers only, written separately. python exact.py N tau_millionths ...
# For each tau: is 2 t(n) >= tau^(n-2) for all n from N/2 - 1 to N? 
# t[n] = (a, e) are integers, and no set has fewer than a * 2^e triangulations. A row of t(i,h) has one common factor 2^E.
# Long numbers are cut to about BITS bits, always rounded down, so every number stays a lower bound.
import sys, time
try: from gmpy2 import mpz as Z
except ImportError: Z = int
N, taus, t0 = int(sys.argv[1]), [int(x) for x in sys.argv[2:]], time.time()
BITS, CAP, E = 160, 700, 0
def up(a, b): return a // b if E else -(-a // b)          # with E = 0 the counts are integers, so bounds are rounded up
def unit(a, e): return a << e if e >= 0 else a >> -e       # rounded down
known = {}
def put(n, h, *v):
    for x in v: known[n, h] = Z(x); h += 1
put(3,3, 1); put(4,3, 1,2); put(5,3, 2,3,5); put(6,3, 4,6,9,14); put(7,3, 11,13,19,28,42); put(8,3, 32,30,43,62,90,132); put(9,3, 96,89,102,145,207,297,429)
put(10,3, 305,272,250,352,497,704,1001,1430); put(11,3, 991,849,776,878,1230,1727,2431,3432,4862); put(12,3, 3297,2694,2453,2236,3114,4344,6071,8502,11934,16796)
put(13,3, 11204,9022,7865,7147,8025,11139,15483,21554,30056,41990,58786); put(14,6, 23128,20979,29004,40143,55626,77180,107236,149226,208012)
put(15,7, 68448,76473,105477,145620,201246,278426,385662,534888,742900); put(16,8, 203748,280221,385698,531318,732564,1010990,1396652,1931540,2674440)
least = {14: 20979, 15: 68448}
def edges_up_to(n, k):                                    # pairs of points with at most k points on one side
    if 2 * k >= n - 3: return n * (n - 1) // 2
    return 3 * (k + 2) * (k + 1) // 2 + sum(3 * j - n + 3 for j in range(n // 3, k + 1))
def lines(n):                                             # sums of t(left) t(right): hull point, inner point, shallow point; all pairs
    f = {k: unit(t[k + 2][0] * t[n - k][0], t[k + 2][1] + t[n - k][1] - E) for k in range(1, (n - 2) // 2 + 1)}; K = max(f); even = n % 2 == 0
    hull = sum((1 if even and k == K else 2) * v for k, v in f.items())
    inner = Z(0); best = None                             # from the halving line outwards: 1 or 2 lines per step, two more at the end
    for k in range(K, 0, -1): best = f[k] if best is None or f[k] < best else best; inner += best if even and k == K else 2 * best
    inner += 2 * best; every = Z(0); low = f[1]; have = cum = 3
    every = 3 * f[1]
    for k in range(1, K + 1):
        cum = cum + 3 * (k + 1) + (3 * k - n + 3 if k >= n // 3 else 0) if 2 * k < n - 3 else n * (n - 1) // 2
        low = min(low, f[k]); every += (cum - have) * low; have = cum
    return hull, inner, hull + 2 * best, every, f[1]
t, row = {}, {}
for n in range(3, N + 1):
    if n >= 5: H, I, S, every, f1 = lines(n)
    if 5 <= n <= 60:                                      # the running count above against the formula
        c = 3
        for k in range(1, (n - 2) // 2 + 1): c = c + 3 * (k + 1) + (3 * k - n + 3 if k >= n // 3 else 0) if 2 * k < n - 3 else n * (n - 1) // 2; assert c == edges_up_to(n, k)
    cur = {}
    for h in range(3, n + 1):
        i = n - h
        if (n, h) in known: cur[h] = known[n, h]; continue
        if i == 0: cur[h] = row[n - 1] * (4 * n - 10) // (n - 1); continue
        r = row[h]; b = max(2 * r + (n - 7 >> E), up(10 * i * r, 4 * i + h), least.get(n, 0))
        # twice the right side of the theorem, with q shallow points; the smallest value is at q = 0, q = i or next to the crossing
        every2 = 2 * (every - h * f1); base = h * H + i * I; q = {0, i}; step = S - I
        if step > 0:
            c = (every2 - base) // step
            if 0 <= c < i: q |= {int(c), int(c) + 1}
        b = max(b, up(min(max(base + x * step, every2) + 2 * (2 * i - x) * r for x in q), 2 * (3 * i + h - 3))); cur[h] = b
    low = min(cur.values()); cut = low.bit_length() - BITS
    if cut > 64:                                          # cut the whole row; very large entries are lowered to low * 2^CAP
        top = low << CAP; cur = {h: min(v, top) >> cut for h, v in cur.items()}; E += cut; low = low >> cut
    t[n] = (low, E); row = cur
    if n in (16, 17, 18, 19, 20, 24, 32, 40) or n % 2000 == 0: print(n, t[n][0] if n < 50 else "%d bits" % (t[n][0].bit_length() + t[n][1]), "%.0f s" % (time.time() - t0), flush=True)
for tau in taus:
    bad = [n for n in range(N // 2 - 1, N + 1) if (2 * t[n][0] << t[n][1]) * Z(10) ** (6 * (n - 2)) < Z(tau) ** (n - 2)]
    print("N %d: 2 t(n) >= %.6f^(n-2) " % (N, tau / 1e6) + ("HOLDS for all n >= %d" % (N // 2 - 1) if not bad else "fails for %d values of n" % len(bad)), "%.0f s" % (time.time() - t0), flush=True)
