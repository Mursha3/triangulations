import sys
import time
from fractions import Fraction
from math import log

import numpy as np


def convolution(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i in range(1, len(a)):
        if a[i]:
            for j in range(1, len(b)):
                out[i + j] += a[i] * b[j]
    return out


def valley_sum(a, b):
    out = convolution(a, b)
    above = [0] * len(b)
    for r in range(len(a) - 2, -1, -1):
        row = [0] * len(b)
        for s in range(len(b) - 2, -1, -1):
            row[s] = a[r + 1] * b[s + 1] + above[s] + row[s + 1]
            out[r + s + 1] += row[s]
        above = row
    return out


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rays(a, powers):
    m = len(a) - 1
    tail = [0] * (m + 2)
    for i in range(m, 0, -1):
        tail[i] = tail[i + 1] + a[i] * powers[i]
    t = [2 * tail[1]]
    for k in range(2, m + 1):
        t.append(t[-1] + tail[k])
    return t


def largest_ratio(a, b):
    n, d = a[0], b[0]
    for x, y in zip(a, b):
        if x * d > n * y:
            n, d = x, y
    return n, d


def covers(big, small):
    n1, d1 = largest_ratio(small[0], big[0])
    n2, d2 = largest_ratio(small[1], big[1])
    return n1 * n2 <= d1 * d2


def logs(t):
    return np.array([log(v) for v in t])


def is_covered(pair, kept):
    upper, lower = logs(pair[0]), logs(pair[1])
    for other, other_upper, other_lower in kept:
        if (upper - other_upper).max() + (lower - other_lower).max() < 1e-9 and covers(other, pair):
            return True
        if (upper - other_lower).max() + (lower - other_upper).max() < 1e-9 and covers(other[::-1], pair):
            return True
    return False


def at_s(a, powers, x):
    total, s, term = Fraction(0), Fraction(1), Fraction(1)
    for i in range(1, len(a)):
        term /= x - 1
        s += term
        total += a[i] * powers[i] * s
    return total


def open_sums(chains, m, last, powers, bound):
    found = {}
    tried = 0
    for size in range(max(1, m - last), m // 2 + 1):
        for i, a in enumerate(chains.get(size, [])):
            for j, b in enumerate(chains.get(m - size, [])):
                if 2 * size == m and i > j:
                    continue
                for f in (0, 1):
                    for g in (0, 1):
                        upper, lower = valley_sum(a[f], b[g]), convolution(a[1 - f], b[1 - g])
                        value = dot(upper, powers) * dot(lower, powers)
                        tried += 1
                        if value > bound:
                            found[tuple(upper), tuple(lower)] = value
    return sorted(found, key=found.get, reverse=True), tried


def main():
    mu, x, limit = Fraction(sys.argv[1]), Fraction(sys.argv[2]), float(sys.argv[3])
    assert x > 2
    start = time.time()
    p, q = x.numerator, x.denominator
    chains = {1: [([0, 1], [0, 1])]}
    last = m = total = 1
    sums = 0
    while m < 2 * last:
        m += 1
        powers = [p ** i * q ** (m - i) for i in range(m + 1)]
        top = mu ** m * q ** (2 * m)
        found, tried = open_sums(chains, m, last, powers, top * (x - 2) / (x - 1))
        sums += tried
        kept = []
        for upper, lower in found:
            pair = rays(upper, powers), rays(lower, powers)
            if is_covered(pair, kept):
                continue
            if max(at_s(upper, powers, x) * dot(lower, powers), dot(upper, powers) * at_s(lower, powers, x)) > top:
                sys.exit("FAILED: a chain with %d edges is not good" % m)
            kept.append((pair, logs(pair[0]), logs(pair[1])))
            chains.setdefault(m, []).append((upper, lower))
        if kept:
            last = m
            total += len(kept)
        if time.time() - start > limit:
            sys.exit("out of time at %d edges with %d chains" % (m, total))
    print("PROVED: no chain with m edges has more than %s^m triangulations" % sys.argv[1])
    print("%d chains, the longest with %d edges, %d sums [%.0f s]" % (total, last, sums, time.time() - start))


main()
