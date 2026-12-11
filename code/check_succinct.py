#!/usr/bin/env python3
"""Exact arithmetic for the succinct additive-graph reduction.

Checks two positive fixtures and one negative fixture by enumerating their graph
orders; checks the public-conditioned gap inequalities, denominator clearing,
and perturbation margins.  It does not solve unrestricted signaling games.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import permutations


@dataclass(frozen=True)
class Parameters:
    n: int
    threshold: int

    @property
    def m(self):
        return self.n + 1

    @property
    def a(self):
        return 100 * self.n * self.m

    @property
    def delta(self):
        return Q(1, self.a)

    @property
    def denominator(self):
        return 10**5 * self.n**2 * self.m * self.a**2

    @property
    def eta(self):
        return Q(1, self.denominator)

    @property
    def g(self):
        return Q(2 * (self.n + self.threshold) + 1, 2 * self.n)

    @property
    def zeta(self):
        return self.eta / 10

    @property
    def aux_clock(self):
        return (Q(4) / (self.n * self.eta)).__ceil__()


def order_costs(order, arcs):
    seen = set()
    incoming = {i: {j for j, dst in arcs if dst == i} for i in order}
    costs = {}
    for i in order:
        costs[i] = 1 + len(incoming[i] - seen)
        seen.add(i)
    return costs


def feedback_arc_min(n, arcs):
    best = None
    for order in permutations(range(n)):
        ranks = {i: k for k, i in enumerate(order)}
        backward = sum(ranks[i] > ranks[j] for i, j in arcs)
        assert sum(order_costs(order, arcs).values()) == n + backward
        if best is None or backward < best[0]:
            best = backward, order
    return best


def check_yes_graph_labels(params, arcs, order):
    n, g, zeta = params.n, params.g, params.zeta
    role_costs = order_costs(order, arcs)
    for actor in range(n):
        costs = [role_costs[(actor + s) % n] for s in range(n)]
        assert sum(costs) == sum(role_costs.values())
        good_probs = [(c + Q(1, 8*n)) / (n*g) for c in costs]
        assert all(0 < q < 1 for q in good_probs)
        assert sum(good_probs) < 1
        for c, q in zip(costs, good_probs):
            assert n*g*q-c == Q(1, 8*n)
            assert n*g*q-c > zeta*(n*q+1)
    assert params.delta > zeta


def check_clock_identity(size):
    # Two deterministic rank displacements for the correlated promise.
    # Enumerate modest size to check the closed-form signed numerators.
    signed = [{i: Q(0) for i in range(1, size+2)} for _ in range(2)]
    marginal = [{i: Q(0) for i in range(1, size+2)} for _ in range(2)]
    for start in range(1, size+1):
        for labels in [(start, start+1), (start+1, start)]:
            for i in range(2):
                value = 1 if labels[i] < labels[1-i] else -1
                signed[i][labels[i]] += Q(value, 2*size)
                marginal[i][labels[i]] += Q(1, 2*size)
    for i in range(2):
        assert signed[i][1] == Q(1, 2*size)
        assert signed[i][size+1] == -Q(1, 2*size)
        assert all(signed[i][r] == 0 for r in range(2, size+1))
        assert all(marginal[i][r] == Q(1, size) for r in range(2, size+1))
        assert marginal[i][1] == marginal[i][size+1] == Q(1, 2*size)


def check_promise(params):
    n, m, eta, zeta, L = (
        params.n, params.m, params.eta, params.zeta, params.aux_clock
    )
    assert n*eta/4 >= Q(1, L)
    assert n*(eta-zeta)/4 > (1+zeta)*Q(1, 2*L)
    assert n*(eta-zeta)*Q(3, 4*L) > zeta/L
    assert n*(eta-zeta)*Q(3, 4*L) > (-1+zeta)*Q(1, 2*L)
    assert m-n > zeta
    assert 1 > zeta


def check_gap(params):
    n, m, delta, eta, zeta = (
        params.n, params.m, params.delta, params.eta, params.zeta
    )
    tau = delta**2/100
    priced_tc = tau**2/(100*n*m)
    # Exceptional mass with a public signal: Markov on the AC likelihood
    # ratio (mean <=1), and Pinsker on conditional total correlation.
    exceptional = 32*n*(eta+zeta)/delta**2 + priced_tc/(2*tau**2)
    assert exceptional == Q(669, 125000) / (n*m)
    assert exceptional < Q(6, 1000)/(n*m)
    assert delta**2/32 + 6*tau + zeta < delta**2/8
    subsidy = Q(9, 4)*n*m*delta
    assert subsidy == Q(9, 400)
    assert subsidy + 2*n*m*tau + exceptional*n*m + 2*n*zeta < Q(1, 2)
    assert priced_tc == delta**4/(10**6*n*m)
    denom = params.denominator
    for value in [params.g, eta, Q(m, 2), Q(2), (1+delta)/n]:
        assert (denom*value).denominator == 1
    return priced_tc


if __name__ == "__main__":
    check_clock_identity(17)
    cases = [
        ("cycle-5", 5, {(j, (j+1) % 5) for j in range(5)}, 1, 1),
        ("two-cycles-5", 5, {(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)}, 1, 2),
        ("cycle-7", 7, {(j, (j+1) % 7) for j in range(7)}, 1, 1),
    ]
    for name, n, arcs, k, expected in cases:
        params = Parameters(n, k)
        minimum, order = feedback_arc_min(n, arcs)
        assert minimum == expected
        check_promise(params)
        tc_floor = check_gap(params)
        if minimum <= k:
            check_yes_graph_labels(params, arcs, order)
            print(f"{name}: min-backward={minimum}, K={k}, strict product witness")
        else:
            print(f"{name}: min-backward={minimum}, K={k}, conditional TC > {tc_floor}")
        print(f"  clearing denominator={params.denominator}, auxiliary clock={params.aux_clock}")
    for n in [2, 3, 10, 50, 100, 1000]:
        params = Parameters(n, n)
        check_promise(params)
        check_gap(params)
    print("PASS: corrected paid labels, promise rows, public-TV gap, integer clearing")
