# Code

Five self-contained Python 3 programs. They use only the standard library. Probabilities, incentives and least
equilibria are computed in exact rational arithmetic (`fractions.Fraction`); `check_pricing.py` encloses natural
logarithms in rational intervals. No program reads or writes data files and none uses the network. The saved output
of each program is in `outputs/`, under the name of the program; its first line is the command and its last three
lines are the shell timing.

The theorems of the paper are established by its proofs. The programs check finite instances of the constructions
and the arithmetic of some constants. No program solves the convex program of Theorem 1, implements the ellipsoid
method of Theorem 3, builds the signaling game of Theorem 4 or tests a lower bound.

Run times below were measured with Python 3.11 on a Windows 11 laptop; they vary with the load of the machine. Run
every command from this folder. On Windows, compare a fresh output with the saved one using
`diff --strip-trailing-cr`, since Python writes carriage returns to the console there.

## check_midpoint.py

Command: `python3 -I check_midpoint.py` (a few seconds).

What it checks:
- Partial-adoption midpoint: three players, two states with odds 1; in B the targets {1,2}, {2,3} and the empty set
  with masses 1/2, 1/4 and 1/4, in G all adopt. For one hand-written mode array it checks the cutoff monotonicity,
  that the B mode weights reproduce the B target, the two midpoint inequalities (strict here) and the pooled low
  numerator (negative). No signal law or equilibrium is built.
- Role reversal (Section 5), for eps = 1/16 and 1/64 with r = 1/8: the gain identities of the example; one midpoint
  certificate with B gap eps/8; that a non-monotone cut array is rejected; the finite design with labels (s, s+1),
  s uniform on 1..K in B, and (s+1, s), s uniform on 0..K+1 in G, with K = ceil(12/eps) (the text's design uses ceil(6/eps)), for which every label has
  a positive gain against the labels with a lower number, so that full adoption is the least equilibrium; and the
  constant-gain control, where one label per player gives each player the margin r eps.
- Shared bits: four actors with edge depths (3,1,3) and 0, 1 or 2 reused keys; it checks that the keys-to-labels
  map is injective and that each marginal takes 8 values, and reads off H = number of keys and TC = 12 - H.
- Circuit sketch: the 120 orders of one NO instance (complete graph on four vertices plus a gate); every valid
  balanced order has every interior prefix sum at most -1, and 24 orders are balanced.

What it does not check: the printed "every main gap <= 9eps" comes from a hand derivation in a comment (the program
checks only the arithmetic 67/8 < 9; the paper proves the gap bound (5+3r) eps); "H=TC=log2(K)" is not computed;
the lower bound TC_B >= log2(1/eps) - O(1) is not checked; rank order in the shared-bit layout is not checked. In
the circuit part everything except the order enumeration is arithmetic on constants: "hidden lower", "YES upper"
and "same >20x gap for TC and Wyner" are printed from formulas, and no mechanism is built and no entropy or
Wyner quantity is computed. The YES side uses a different graph (the empty graph), and only its after-set mass
arithmetic is checked.

Last line of output: `star N=5: odds=2^-2500, NO balanced orders=24, K=106; hidden lower>=4975/4, YES upper<=39, same >20x gap for TC and Wyner`.

## check_chart.py

Command: `python3 -I check_chart.py` (under half a minute).

What it checks: four players and two states with prior 1/2; in G all adopt, in B all adopt with probability 1/2 and
none with probability 1/2 (an all-or-none target, not a partial one). It checks the midpoint inequalities for one
shape, the order of the binned ranks in B over every endpoint band and every shared-prefix block, that two key
layouts (4 and 5 keys) with identical marginals give different joint cutoff probabilities, and the strict
activation of every high label once a G reserve of mass 1/100 covers the deficient labels. This is a valid
least-equilibrium certificate for this chart.

What it does not check: "seed entropy increases by 1/2 bit" comes from the key count, not from a distribution. The
repair is a good-state reserve, not the seed and repair packets of Proposition 1 of the paper. Its endpoint bands
are truncated at depth 9 (the paper's construction uses two end bands instead).

Last line of output: `PASS: joint-law variation at identical marginal signals and exact least equilibrium`.

## check_seed.py

Command: `python3 -I check_seed.py` (under half a minute).

What it checks: three players and two states; the target is all adopt in state 0 and none in state 1. In state 0
player 0 gains 1 and player i > 0 gains -1 + 3 if player i-1 adopted earlier, so no state is a dominance state. Two
ordered modes (masses 3/4 and 1/4) share one quantile. Three seed packets (masses 1/64, 1/128, 1/256) and two repair
packets for the deficient labels 0 and 1 of player 2 are carved from the one atom. It checks that every label
numerator in state 0 is strictly positive, seed and bulk labels included: a valid least-equilibrium certificate
for state 0. The rank histogram of `check_chart.py` is copied into the program, so it runs on its own.

What it does not check: the state-1 gains (-2) and the pooled low gain are fixed in the code, and the reachability
chain is hard-coded and checked only by four gain signs.

Last line of output: `PASS: exact atom masses, seed ancestry, safe-bulk and boundary labels`.

## check_pricing.py

Command: `python3 -I check_pricing.py` (under a minute).

What it checks: the rounded dynamic program over the subset lattice of Section 5.1 (Theorem 3), on one state and
one cohort, the full set of n = 3 or 4 actors, at multiplier scales 1, 2^20 and 2^128 and four support-price pairs
(1,0), (0,1), (1/3,1/6) and (0,0). For each it checks that the program's c* equals the exhaustive minimum over all
orders of the minimum cut price; that the proxy of the returned order is within 8n+2 of the exhaustive minimum of
the proxy over all orders; and that the explicit column t_k = 1/(n(1+d_k)), with the rest at a cheapest cut, costs
at most the proxy plus 4n+2. It then checks a finite-column fixture of four hand-made columns: a feasible witness
and the identity that every resource column sums to 4.

What it does not check: it uses natural logarithms while the paper uses bits, and the tolerances 8n+2 and 4n+2 are
its own constants. The comparison is against the proxy c0* + phi(log(1+d_k)), not against the true minimum over cut
distributions, so the lower half of the pricing estimate is not tested; the comparison reuses the program's own
`phi` and `log_iv`. In its own fixtures the linear price alone decides the order (on the n = 3 fixture every order
passes the tolerance). The finite-column fixture does not come from a game or from the pricing routine, and the
printed "dual supporting price (1/2,1/2)" is not computed; no linear program is solved. Several states or cohorts,
the smoothing, the strict reference, the multiplier bound, the ellipsoid stopping rule and the bisection are not
tested, and the routine is not an implementation of the ellipsoid method.

Last line of output: `finite-column LP fixture: rational feasible witness, dual supporting price (1/2,1/2)`.

## check_succinct.py

Command: `python3 -I check_succinct.py` (a few seconds).

What it checks: the constants of the reduction of Section 6 (Theorem 4) and the graph orders. For three graphs (a
five-cycle, two three-cycles sharing a vertex, a seven-cycle) it enumerates all orders and checks that the
unsubsidized cost equals N plus the number of backward arcs. For the affirmative graphs it checks the cyclic-shift
sums, that the good-state label probabilities sum below one, and the robustness margin. It checks the signed
numerators of the auxiliary clock for one modest length, and the scalar inequalities of the promise and of the
negative-instance argument (the exceptional fraction, the prefix inequality, the subsidy and the final margin, the
floor delta^4/(10^6 N M)), the integer clearing of denominators and the perturbation margins, for N = 2, 3, 5, 7,
10, 50, 100 and 1000. In short: rational margins, the positive label design on small graphs, the minimum number of
backward arcs of a small negative instance, and the public-pooling inequalities.

What it does not check: it never builds the signaling game or computes an equilibrium. For the negative graph it
checks only that the minimum number of backward arcs (2) exceeds K (1); the printed "conditional TC > ..." is the
constant delta^4/(10^6 N M) of the theorem evaluated at N = 5, not a quantity computed for that instance. The
assertion that the paid margin equals 1/(8N) holds by the definition of the label probabilities. That the clock
design reaches the target as the least equilibrium is not checked here. The negative direction of the reduction
rests on the proof alone.

Last line of output: `PASS: corrected paid labels, promise rows, public-TV gap, integer clearing`.
