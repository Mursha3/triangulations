import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from math import log

import numpy as np
import torch
from scipy.special import bdtr

UP = 1 + 1e-9
start = time.time()


def read_list(name):
    with open(name) as f:
        mu, x, members, places = f.readline().split()
        members, places = int(members), int(places)
        grid = np.array(f.readline().split(), int)
        pairs = np.zeros((2, members, places))
        edges = np.zeros(members, int)
        for r in range(members):
            words = f.readline().split()
            edges[r] = int(words[0])
            at = 1
            for side in (0, 1):
                n = int(words[at])
                pairs[side, r, :n] = np.array(words[at + 1:at + 1 + n], float)
                at += n + 1
    return float(mu), float(x), grid, pairs, edges


def valley_rays(grid, x, p):
    y = 1 / x
    P = grid[p]
    places = len(grid)
    out = np.zeros((p + 1, places + 1))
    for q in range(p + 1):
        Q = grid[q]
        s = np.arange(P + Q - 1)
        upper = bdtr(np.minimum(P - 1, s), s, 0.5)
        lower = np.where(s >= Q, bdtr(np.maximum(s - Q, 0), s, 0.5), 0)
        mass = np.zeros(P + Q + 1)
        mass[P + Q - 1 - s] = y * np.exp(s * log(2 * y)) * np.clip(upper - lower, 0, None)
        mass[P + Q] += 1
        total = np.cumsum(mass)
        moment = np.cumsum(mass * np.arange(P + Q + 1))
        k = np.minimum(grid, P + Q)
        out[q, :places] = moment[k] + total[k] + (total[-1] - total[k]) * (grid + 1)
        out[q, places] = moment[-1] + total[-1]
    return out


def make_tables(grid, x):
    places = len(grid)
    valley = np.zeros((places + 1, places, places))
    with ProcessPoolExecutor() as pool:
        for p, rays in enumerate(pool.map(partial(valley_rays, grid, x), range(places))):
            valley[:, p, :p + 1] = rays.T
            valley[:, :p + 1, p] = rays.T
    index = grid[:, None] + grid[None, :]
    flat = np.stack([np.minimum(index, k) + 1.0 for k in grid] + [index + 1.0])
    return valley, flat


def check_good(grid, x, pairs, edges):
    s = np.concatenate([[1.0], 1 + np.cumsum((x - 1) ** -np.arange(1.0, grid[-1] + 1))])[grid] * UP
    at_one, at_s = pairs.sum(2), pairs @ s
    good = np.maximum(at_s[0] * at_one[1], at_one[0] * at_s[1]) * UP
    print("good: largest value %.6f, at a member with %d edges" % (good.max(), edges[good.argmax()]))
    assert good.max() <= 1


def check_edge(mu, x, rays):
    t = 2 * x / mu ** 0.5
    ratio = ((t / rays[0]).max(1) * (t / rays[1]).max(1)).min()
    print("the edge is covered: %.9f" % ratio)
    assert ratio <= UP


def on_grid(t, step):
    a = t[:, :-1]
    slope = (a[:, 1:] - a[:, :-1]) / step
    before = torch.cat([a[:, :1] / 2, slope[:, :-1]], 1)
    after = torch.cat([slope[:, 1:], torch.zeros_like(slope[:, :1])], 1)
    left = (before - slope).clamp(min=0)
    right = (slope - after).clamp(min=0)
    excess = step * left * right / (left + right + 1e-300)
    excess = torch.where(step > 1, excess, torch.zeros_like(excess)) / a[:, :-1]
    a = a * (1 + excess.max(1, keepdim=True).values * 1.001 + 1e-9)
    a[:, -1] = torch.maximum(a[:, -1], t[:, -1] * UP)
    return a


def distance_to_cover(upper, lower, members, sample):
    upper, lower = torch.log(upper), torch.log(lower)
    some_upper, some_lower = upper[:, sample].float()[:, None], lower[:, sample].float()[:, None]
    some = members[:, :, sample].float()
    guess = torch.stack([(some_upper - some[z]).amax(2) + (some_lower - some[1 - z]).amax(2) for z in (0, 1)], 2)
    guess = guess.flatten(1)
    best = torch.full((len(upper),), 9.0, dtype=upper.dtype, device=upper.device)
    left = torch.arange(len(upper), device=upper.device)
    tries = 4
    while len(left):
        tries = min(tries, guess.shape[1])
        choice = guess[left].topk(tries, largest=False).indices
        member, flip = choice // 2, choice % 2
        distance = (upper[left][:, None] - members[flip, member]).amax(2)
        distance += (lower[left][:, None] - members[1 - flip, member]).amax(2)
        best[left] = torch.minimum(best[left], distance.min(1).values)
        left = left[best[left] > 1e-9]
        if tries == guess.shape[1]:
            break
        tries *= 8
    return best


def main():
    mu, x, grid, pairs, edges = read_list(sys.argv[1])
    limit = float(sys.argv[2])
    count, places = pairs.shape[1:]
    assert x > 2 and grid[0] == 1 and (np.diff(grid) > 0).all() and (pairs >= 0).all()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    tensor = partial(torch.tensor, dtype=torch.float64, device=device)
    valley, flat = map(tensor, make_tables(grid, x))
    print("mu %.6f, x %.6f, %d members, %d places up to %d [%.0f s]" % (mu, x, count, places, grid[-1], time.time() - start))

    rays = pairs @ (np.minimum(grid[:, None], grid[None, :]) + 1.0)
    check_good(grid, x, pairs, edges)
    check_edge(mu, x, rays)

    members = torch.log(tensor(rays))
    pairs = tensor(pairs)
    step = tensor(np.diff(grid))
    sample = torch.tensor(np.unique(np.linspace(0, places - 1, 14).round().astype(int)), device=device)
    c = (x - 1) / (x - 2) * UP
    sums = not_settled = 0
    worst = -9.0
    for b in range(count):
        for flip_b in (0, 1):
            upper_b, lower_b = valley @ pairs[flip_b, b], flat @ pairs[1 - flip_b, b]
            for flip_a in (0, 1):
                upper = pairs[flip_a, :b + 1] @ upper_b.T
                lower = pairs[1 - flip_a, :b + 1] @ lower_b.T
                value = upper[:, 0] * lower[:, 0] / 4 * UP
                open_ = torch.nonzero(value * c > 1)[:, 0]
                sums += b + 1
                not_settled += len(open_)
                if len(open_) == 0:
                    continue
                distance = distance_to_cover(on_grid(upper[open_], step), on_grid(lower[open_], step), members, sample)
                worst = max(worst, distance.max().item())
                if worst > 1e-9:
                    a = open_[distance.argmax()].item()
                    sys.exit("NOT COVERED: the sum of members %d and %d" % (a, b))
        if b % 200 == 0:
            print("%d of %d members, %d sums [%.0f s]" % (b + 1, count, sums, time.time() - start), flush=True)
        if time.time() - start > limit:
            sys.exit("out of time")
    print("CONFIRMED: %d members, %d sums, %d not settled, all of them covered" % (count, sums, not_settled))
    print("worst %.3g [%.0f s]" % (worst, time.time() - start))


if __name__ == "__main__":
    main()
