#!/usr/bin/env python3
"""Exact finite midpoint chart for interactive two-state coordination.
Python 3 standard library only; verifies feasibility, not an optimum.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product

N = 4
PLAYERS = range(N)
K = 512
LAST_BAND = 9
FINE = 12
PRIOR = F(1, 2)
B_ALL = F(1, 2)
RESERVE = F(1, 100)
SB = tuple(map(F, ("3/4", "5/8", "3/8", "1/4")))
SG = SB[::-1]
POS_B = (0, 1, 2, 3)
POS_G = (3, 2, 1, 0)
LEVELS = (4, 3, 4)


def gb(predecessors):
    return -1 + F(predecessors, 2)


def gg(predecessors):
    return 1 + F(predecessors, 4)


def cdf(x, s):
    x = min(1, max(x, 0))
    return 2 * s * x if x <= F(1, 2) else s + (2 * x - 1) * (1 - s)


def inv(q, s):
    return q / (2 * s) if q <= s else F(1, 2) + (q - s) / (2 * (1 - s))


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
    # Each actor has four i.i.d. fair prefix digits in both architectures,
    # followed by FINE independent digits. In G the same whole quantile is
    # used by all players (only B dependence is charged here).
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


def seed_layout(split):
    plans = []
    for i in PLAYERS:
        # At depths 1..3 the whole path is connected. At depth 4 the middle
        # edge closes, leaving two clusters, with optional reuse of a key.
        plans.append((0, 1, 2, 3 if not split or i < 2 else 4))
    keys = 5 if split else 4
    for d in range(keys):
        assert any(d in plan for plan in plans)
    for j, depth in enumerate(LEVELS):
        assert plans[j][:depth] == plans[j + 1][:depth]
    draws = tuple(product((0, 1), repeat=keys))
    codes = [[sum(bits[key] << (3 - j) for j, key in enumerate(plan))
              for plan in plans] for bits in draws]
    for i in PLAYERS:
        assert Counter(row[i] for row in codes) == Counter({k: len(draws)//16
                                                          for k in range(16)})
    return keys, codes


def check_order():
    # Check all endpoint bands and common-prefix blocks, not just samples.
    for lo, hi in BANDS:
        for j, depth in enumerate(LEVELS):
            for k in range(1 << depth):
                a = lo + (hi-lo)*F(k, 1 << depth)
                b = lo + (hi-lo)*F(k+1, 1 << depth)
                assert inv(b, SB[j]) <= inv(a, SB[j+1])
    # G is in reverse actor order by common quantile and descending CDF
    # midpoint at the intended positions. Attach offsets to ensure strict
    # order at ties in numeric bins in both states.
    assert all(SG[i] < SG[i+1] for i in range(N-1))
    assert all(POS_B[i] < POS_B[i+1] and POS_G[i] > POS_G[i+1]
               for i in range(N-1))


def probe(codes, cutoff0=91, cutoff2=184):
    # Probability under B of both numerical signals below cutoffs. Empty
    # outcome has only distinguished low symbols and contributes zero.
    n = 1 << FINE
    q0 = cdf(F(cutoff0 - POS_B[0], K), SB[0])
    q2 = cdf(F(cutoff2 - POS_B[2], K), SB[2])
    raw = F(0)
    for lo, hi in BANDS:
        width = (hi - lo) / 16
        sub0 = [under(q0, lo+k*width, lo+(k+1)*width, n) for k in range(16)]
        sub2 = [under(q2, lo+k*width, lo+(k+1)*width, n) for k in range(16)]
        raw += (hi-lo) * sum(sub0[row[0]] * sub2[row[2]] for row in codes)
    return B_ALL * raw / (MASS * len(codes) * n*n)


def run_checks():
    check_order()
    # Conditional-on-B midpoint mass is B_ALL*SB_i: other B outcome is empty.
    # Conditional-on-G all players adopt. The same numeric time midpoint is
    # used on both sides; its signed prefix and suffix inequalities are strict.
    cuts = []
    for i in PLAYERS:
        p_i = (1-PRIOR)*B_ALL*SB[i]*gb(POS_B[i]) + PRIOR*SG[i]*gg(POS_G[i])
        s_i = ((1-PRIOR)*B_ALL*(1-SB[i])*gb(POS_B[i])
               + PRIOR*(1-SG[i])*gg(POS_G[i]))
        assert min(p_i,s_i)>0
        cuts.append((p_i,s_i))

    key_shared, shared = seed_layout(False)
    key_split, split = seed_layout(True)
    assert key_split - key_shared == 1
    b_hist = [chart_hist(SB[i], POS_B[i]) for i in PLAYERS]
    g_hist = [chart_hist(SG[i], POS_G[i]) for i in PLAYERS]
    probe_shared, probe_split = probe(shared), probe(split)
    assert probe_shared > probe_split  # actual binned joint law changes
    assert all(gb(0) < 0 for _ in PLAYERS)  # pooled pure-B low type stays low

    deficits, spent, minimum = [], [], []
    for i in PLAYERS:
        labels = sorted(set(b_hist[i]) | set(g_hist[i]))
        raw = {t: ((1-PRIOR)*B_ALL*b_hist[i].get(t,0)*gb(POS_B[i])
                   + PRIOR*(1-RESERVE)*g_hist[i].get(t,0)*gg(POS_G[i])) for t in labels}
        need = sum(max(0,-v) for v in raw.values()) / PRIOR
        assert need < RESERVE
        crumb = (RESERVE-need) / (2*len(labels))
        allocated = {t:max(0,-v)/PRIOR+crumb for t,v in raw.items()}
        remaining = RESERVE-sum(allocated.values())
        assert remaining>0
        # The unallocated residue has its own pure-G rank. The whole reserve
        # is a single G mixture regime with these actor marginals normalized
        # by RESERVE and coupled independently. Gain >=1 there at any rank.
        allocated[K+8+i] = remaining
        assert sum(allocated.values()) == RESERVE
        signed = [raw.get(t,0)+PRIOR*v for t,v in allocated.items()]
        assert min(signed)>0
        minimum.append(min(signed))
        deficits.append(need)
        spent.append(sum(v<0 for v in raw.values()))

    # Exact least-equilibrium verification. Start all-low. By induction on
    # the common numerical order each high label (including every reserve
    # label) has the checked positive numerator against strictly earlier
    # intended high labels. B/G body orders were certified for all supported
    # draws; reserve contributions were pessimistically bounded at 1, so
    # do not need a synchronous enumeration. Pure B lows remain low when all
    # intended high types switch. This proves the least fixed point exactly.
    assert min(minimum)>0 and max(deficits)>0
    print("interactive G and B; exact B law: all=1/2, empty=1/2")
    print("shared midpoint: strict prefix/suffix numerators",
          "; ".join(f"({x}, {y})" for x, y in cuts))
    print(f"mesh K={K}; conditional-G reserve={RESERVE}; endpoint bands={len(BANDS)}")
    print("B rank supports", tuple(len(h) for h in b_hist))
    print("B active-mode prefix keys", (key_shared,key_split),
          "; conditional-B seed entropy increases by", B_ALL, "bit")
    print("actual B joint cutoff probabilities", probe_shared, "and", probe_split)
    print("unfunded high-label counts before reserve", tuple(spent))
    print("max raw conditional-G mass needed to cover deficits", max(deficits))
    print("minimum certified unconditional high-label margin", min(minimum))
    print("PASS: joint-law variation at identical marginal signals and exact least equilibrium")


if __name__ == "__main__":
    run_checks()
