# Lower bound for the number of triangulations of every set of n points in general position.
# python bound.py N [old]    N even; prints tau with t(n) >= tau^(n-2)/2 for all n >= N/2 - 1. "old" = without the new theorem.
import sys, numpy as np
# exact t(i,h), rows n = i+h, h = 3,4,... (Aichholzer et al., SoCG 2016, Table 2); 0 = not known
T = {3: [1], 4: [1, 2], 5: [2, 3, 5], 6: [4, 6, 9, 14], 7: [11, 13, 19, 28, 42], 8: [32, 30, 43, 62, 90, 132],
     9: [96, 89, 102, 145, 207, 297, 429], 10: [305, 272, 250, 352, 497, 704, 1001, 1430],
     11: [991, 849, 776, 878, 1230, 1727, 2431, 3432, 4862], 12: [3297, 2694, 2453, 2236, 3114, 4344, 6071, 8502, 11934, 16796],
     13: [11204, 9022, 7865, 7147, 8025, 11139, 15483, 21554, 30056, 41990, 58786],
     14: [0, 0, 0, 23128, 20979, 29004, 40143, 55626, 77180, 107236, 149226, 208012],
     15: [0, 0, 0, 0, 68448, 76473, 105477, 145620, 201246, 278426, 385662, 534888, 742900],
     16: [0, 0, 0, 0, 0, 203748, 280221, 385698, 531318, 732564, 1010990, 1396652, 1931540, 2674440]}
MIN = {14: 20979, 15: 68448}                              # exact t(n)
N, new = int(sys.argv[1]), len(sys.argv) < 3
B = np.log(2.71 if new else 2.632); SAFE = 1 - 1e-10      # A[n] = t(n) / e^(B n); SAFE is more than all rounding in one step
A = np.zeros(N + 3)
for n in range(3, N + 1):
    h = np.arange(n + 1.); i = n - h; u = np.exp(-B * n); row = np.zeros(n + 1)
    if n >= 5:
        p = np.append(prev, 0) * np.exp(-B)               # t(i-1,h)
        if n >= 7: row = 2 * p + (n - 7) * u              # Aichholzer et al. 2016
        if n >= 6: row = np.maximum(row, 5 * i / (2 * i + h / 2) * p)                    # Sharir, Sheffer, Welzl 2011
        m = (n - 2) // 2; f = A[2:m + 3] * A[n - m:n + 1][::-1] * np.exp(2 * B)          # f[k] = t(k+2) t(n-k), k points on one side
        g = np.minimum.accumulate(f[1:]); s = np.minimum.accumulate(f[1:][::-1])[::-1]   # smallest f over 1..k and over k..m
        ext = 2 * f[1:].sum() - (f[m] if n % 2 == 0 else 0)
        inn = 2 * s.sum() - (s[-1] if n % 2 == 0 else 0) + 2 * s[0]                      # Aichholzer, Hurtado, Noy 2004
        sh = ext + 2 * g[-1]                              # lines through a shallow point
        k = np.arange(m + 1); j = np.maximum(k - n // 3 + 1, 0); E = 3 * (k + 2) * (k + 1) // 2 + j * (3 * (n // 3) - n + 3) + 3 * j * (j - 1) // 2
        E[m] = n * (n - 1) // 2                           # at least E[k] pairs have at most k points on one side
        pairs = (np.diff(E, prepend=0) * np.append(g[0], g)).sum() - h * g[0]
        if new:
            best = np.inf
            for q in (0 * i, i, np.clip((pairs - (h * ext + i * inn) / 2) / max((sh - inn) / 2, 1e-300), 0, i)):    # q shallow points
                best = np.minimum(best, np.maximum((h * ext + q * sh + (i - q) * inn) / 2, pairs) + (2 * i - q) * p)
        else: best = (h * ext + i * inn) / 2
        row = np.maximum(row, best / (3 * i + h - 3)); row[n] = p[n - 1] * (4 * n - 10) / (n - 1)                # last: convex position
    if n in T: row[3:] = np.where(np.array(T[n]) > 0, np.array(T[n]) * u, np.maximum(row[3:], MIN.get(n, 0) * u))
    row[:3] = 0; prev = np.minimum(row, 1e200) * SAFE; A[n] = prev[3:].min()
    if n in (16, 17, 18, 19, 20, 24, 32, 40): print(n, "t >= %.6g" % (A[n] / u))
n = np.arange(3, N + 1); x = np.exp((np.log(2 * A[3:N + 1]) + n * B) / (n - 2)) * SAFE
for a in sorted({N // 2 - 1, *[z for z in (999, 1999, 3999, 7999, 15999, 24999, 35064) if 2 * z + 2 <= N]}):
    print("t(n) >= tau^(n-2)/2 for n >= %d: tau = %.6f" % (a, np.floor(x[a - 3:2 * a].min() * 1e6) / 1e6), flush=True)
