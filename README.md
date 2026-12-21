# A Uniform Information Frontier for Coordination Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25108379 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25108380 .

## What this is

A paper (`paper/uniform_frontier.pdf`, with its LaTeX source `paper/uniform_frontier.tex` and the two input files
`paper/computational_explicit.tex` and `paper/computational_succinct.tex`) and the programs that check its
constructions on finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: five Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer who sees the payoff state sends private messages to the players of a binary-action coordination game,
and the players coordinate in the least equilibrium. The designer wants a prescribed law of the set of adopters in
every state. The messages can be generated from a hidden common seed and are then dependent across players. The
paper prices two resources at once: the hidden randomness (the entropy of the seed, or its mutual information with
the messages) and the actual dependence (the total correlation of the messages), both conditional on the state and
in bits.

## What is in the paper

1. Uniform frontier (Theorem 1). A finite convex program over orders of adoption, with one cutoff on a common
   activation axis in all states, describes the set of attainable budgets of the two resources up to an additive
   error O(n^2 log(n+1) + n log(m+1)) bits for n players and m states. The error does not depend on the prior, the
   payoffs or the distance to infeasibility. The matching construction shares binary digits of private activation
   ranks between adjacent players. The bound holds with free public disclosure when costs are measured conditional
   on the disclosure; the construction needs none.
2. Exact feasibility (Theorem 2). A target law is exactly implementable if and only if three explicit conditions
   hold; no dominance state is needed.
3. Explicit tables (Theorem 3). For explicit rational payoff tables, the program's uniform budget excess at a
   given rational budget vector can be evaluated, with additional additive error O(n log(n+1)) and a certified
   feasible midpoint array, in time polynomial in the length of the table (which grows exponentially with n).
4. Succinct payoffs (Theorem 4). For gains given as sums of pairwise effects, deciding whether a deterministic
   statewise target can be implemented with conditionally independent private messages is strongly NP-hard, even
   when a correlated implementation is guaranteed and public disclosure is free; in the negative instances the
   dependence cost is at least an inverse polynomial.

## What is known and is used as such

Theorem 2 is not new in substance. Its first two conditions are the strict sequential obedience and the low-action
obedience of Morris, Oyama and Takahashi (2024), whose Theorem A.1 gives necessity and, with a dominance state,
sufficiency; their Supplement B.2.6 and B.2.7 relax the dominance state to a sequence of states and show that the
atom cannot simply be dropped. The same set of exactly implementable laws is decided in general in the companion
text When Do Finitely Many Private Messages Suffice? (Atashbar, 2026, Zenodo, doi:10.5281/zenodo.25105734). The
paper proves Theorem 2 because its construction gives the upper half of Theorem 1. The algorithm of Theorem 3
assembles known tools: the dual form of sequential obedience (Morris, Oyama and Takahashi, Proposition A.1), a
dynamic program over subsets (Held and Karp, 1962) and the ellipsoid method with an approximate pricing oracle and
termination on collected columns (Groetschel, Lovasz and Schrijver, 1988; Jansen, 2003; Papadimitriou and
Roughgarden, 2008; Jiang and Leyton-Brown, 2015). Feedback arc set is NP-complete (Karp, 1972). Total correlation is
due to Watanabe (1960). Label counts, finite implementation, the value of message capacity and expected
communication are studied in four companion texts by the same author (Zenodo, 2026; DOIs 10.5281/zenodo.25105024,
10.5281/zenodo.25105734, 10.5281/zenodo.25105799 and 10.5281/zenodo.25105864), and sharp prices of dependence and
of hidden randomness when favorable news is rare in two further companion texts, The Cost of Private Correlation in
Coordination Games (Zenodo, 2026, doi:10.5281/zenodo.25107860) and Hidden Randomness in Coordination Games
(Zenodo, 2026, doi:10.5281/zenodo.25108196).

## Limits

- Binary actions, finite supermodular games; the costs are conditional on the state and say nothing about the size
  of the alphabet, which can be very large.
- The constant in Theorem 1 is absolute but not optimized. The error of Theorem 3 is for the program; the actual
  frontier is within the larger error of Theorem 1. Theorem 4 separates zero from an inverse-polynomial cost and says
  nothing about approximation within the error of Theorem 1.
- The large-factor hardness reduction for payoff circuits at the end of Section 6 is a sketch and is not claimed
  as proved.
- The lower bounds, the polynomial running time, the ellipsoid stopping rule and the negative direction of the
  reduction rest on the proofs alone. No program solves the convex program, implements the ellipsoid method or tests
  a lower bound as a statement about all designs.
- `check_pricing.py` tests only the order-selection step, for one state and one full cohort, and only against the
  proxy of the pricing estimate; `check_succinct.py` does not build the signaling game; `check_chart.py` funds its
  deficient labels from a good-state reserve rather than by the seed and repair packets of the paper.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library and exact rational arithmetic; `check_pricing.py`
encloses natural logarithms in rational intervals. Run every command from the folder `code/`:

- `python3 -I check_midpoint.py` (a few seconds): the partial-adoption midpoint, the role-reversal example with its
  constant-gain control, a shared-bit key count, and the order enumeration of one circuit instance.
- `python3 -I check_chart.py` (under half a minute): a four-player chart with two shared-key layouts.
- `python3 -I check_seed.py` (under half a minute): a seed-and-repair example without a dominance state.
- `python3 -I check_pricing.py` (under a minute): the rounded order-pricing routine of Theorem 3 on small tables.
- `python3 -I check_succinct.py` (a few seconds): the constants and graph orders of the reduction of Theorem 4.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex uniform_frontier.tex` three times in `paper/`, with the two input files in the same
folder. The reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for separate checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A Uniform Information Frontier for Coordination Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25108379 (all versions); https://github.com/tatashbar/uniform-information-frontier-coordination-games.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
