#!/usr/bin/env python3
"""Exact atom-carving check with no dominant state and a chained seed.

The first state is targeted all-high, the second all-low. In the first,
players 1 and 2 need their predecessor, so no state has universally dominant
adoption. This finite fixture does not optimize the general convex oracle.
"""
from collections import defaultdict
from fractions import Fraction as F

# The rank histogram below is copied unchanged from check_chart.py, so that this
# program is self-contained and runs under python3 -I.
K = 512
LAST_BAND = 9
FINE = 12


def cdf(x, s):
    x = min(1, max(x, 0))
    return 2 * s * x if x <= F(1, 2) else s + (2 * x - 1) * (1 - s)


def bands():
    for ell in range(1, LAST_BAND + 1):
        lo, hi = F(1, 2**(ell + 1)), F(1, 2**ell)
        yield lo, hi
        yield 1 - hi, 1 - lo


BANDS = tuple(bands())
MASS = sum(hi - lo for lo, hi in BANDS)
assert MASS == 1 - F(1, 2**LAST_BAND)


def under(q, lo, hi, count):
    """Number of the count midpoint-grid samples in [lo,hi] strictly below q."""
    raw = (q - lo) / (hi - lo) * count - F(1, 2)
    ceiling = -(-raw.numerator // raw.denominator)
    return max(0, min(ceiling, count))


def chart_hist(s, pos):
    qgrid = 1 << (4 + FINE)
    ans = {}
    for ell in range(K):
        a, b = cdf(F(ell, K), s), cdf(F(ell + 1, K), s)
        mass = sum((hi - lo) * (under(b, lo, hi, qgrid)
                                - under(a, lo, hi, qgrid))
                   for lo, hi in BANDS) / (MASS * qgrid)
        if mass:
            ans[ell + pos] = mass
    assert sum(ans.values()) == 1
    return ans

PRIORS = (F(1, 2), F(1, 2))
ACTORS = range(3)
SEED_RANK = (-3, -2, -1)
ALPHAS = (F(1, 64), F(1, 128), F(1, 256))
REPAIR = F(1, 1024)
BULK = tuple(range(K // 4, 3 * K // 8))
SHAPE = (F(5, 8), F(1, 2), F(3, 8))
MODES = ((F(3, 4), (0, 1, 2)), (F(1, 4), (2, 1, 0)))


def gain(actor, earlier):
    return 1 if actor == 0 else (-1 + 3 * (actor - 1 in earlier))


def packet(actor, recipient_rank):
    # Existing earlier seed labels of every earlier actor, recipient rank
    # for the sponsor, independent uniform safe-bulk labels for the rest.
    return tuple({SEED_RANK[j]: F(1)} if j < actor else
                 {recipient_rank: F(1)} if j == actor else
                 {label: F(1, len(BULK)) for label in BULK}
                 for j in ACTORS)


def main():
    packets = [(ALPHAS[i], packet(i, SEED_RANK[i])) for i in ACTORS]
    packets += [(REPAIR, packet(2, t)) for t in (0, 1)]
    # All packets are carved from state 0's one target atom A={0,1,2}.
    # Preserve its exact mass, subtracting proportionally from both modes.
    carved = sum(weight for weight, _ in packets)
    assert carved < 1
    body_raw = [defaultdict(F) for _ in ACTORS]
    combined_sides = [[F(0), F(0)] for _ in ACTORS]
    assert all(SHAPE[j]>SHAPE[j+1] for j in range(2))
    for mode_weight, order in MODES:
        for j,i in enumerate(order):
            # Both modes use one shared uniform time quantile; inverse CDF
            # order follows descending midpoint shape. Global integer rank
            # offsets keep the prescribed order even in equal bins.
            v = gain(i, set(order[:j]))
            row_weight = (1-carved)*mode_weight*v
            combined_sides[i][0] += row_weight*SHAPE[j]
            combined_sides[i][1] += row_weight*(1-SHAPE[j])
            for t, mass in chart_hist(SHAPE[j],j).items():
                body_raw[i][t] += row_weight*mass
    assert all(min(v)>0 for v in combined_sides)
    before = tuple(sorted(t for t,numerator in body_raw[i].items() if numerator < 0)
                   for i in ACTORS)
    assert before == ([], [], [0,1])

    full = [defaultdict(F, state) for state in body_raw]
    for weight, profiles in packets:
        assert all(sum(profiles[i].values()) == 1 for i in ACTORS)
        for i in ACTORS:
            for t, mass in profiles[i].items():
                if i == 0:
                    expected = 1
                else:
                    p_pred = sum(other_mass for q,other_mass in profiles[i-1].items()
                                 if q<t)
                    expected = -1 + 3*p_pred
                full[i][t] += weight*mass*expected
    minima = tuple(PRIORS[0]*min(v.values()) for v in full)
    assert min(minima)>0
    # In state 1 all use a distinguished low-only symbol and gain -2,
    # irrespective of actions: it stays inactive. In state 0 all finite
    # ranks strictly activate in order as verified against earlier ranks.
    seed_numerators = tuple(PRIORS[0]*full[i][SEED_RANK[i]] for i in ACTORS)
    assert min(seed_numerators)>0
    assert gain(1,set())<0 and gain(2,set())<0
    assert gain(1,{0})>0 and gain(2,{0,1})>0
    print("no dominant state; exact joint target: state 0 all, state 1 none")
    print("seed reachability 0 -> 1 -> 2; pooled lows have gain -2")
    print("carved conditional state-0 mass", carved,
          "; deficient player-2 body ranks before repair", before[2])
    print("seed labels' strict unconditional numerators", ", ".join(map(str,seed_numerators)))
    print("minimum strict unconditional numerator by actor", ", ".join(map(str,minima)))
    print("PASS: exact atom masses, seed ancestry, safe-bulk and boundary labels")


if __name__ == "__main__":
    main()
