# Programs for the paper on private memory in quitting games

This folder contains the programs for the finite computations stated in the paper "Private Memory Tradeoffs
in Quitting Games", including the explicit regret floors of its Section 9 and Appendix B. The theorems rest
on the written proofs. The programs check the stated examples, the stored rational data and the numerical
inequalities used in the proofs; none of them computes a numerical regret floor by optimization. The output of
each Python program, as printed by the command given below, is in the subfolder `outputs`, in the file
`outputs/<name>.txt`; the first line of each output file is the command. The output of
`check_fourier_blocks.js` is in `outputs/check_fourier_blocks_js.txt` (first line the command); the formulas
written by the two `write_*.js` programs are saved unchanged in `outputs` under the names given in their
section below.

## Requirements and how to run

- Python 3.11.0 was used for the saved outputs; Python 3.10 or later is needed (`int.bit_count`). All Python
  programs use only the standard library (`fractions`, `itertools`, `math`, `json`, `pathlib`, `sys`). Run
  every command from this folder: several programs import `check_six_player_table.py`,
  `check_six_player_calendars.py` or `check_seven_player_center.py` from the same folder and read the two
  JSON files next to them.
- The arithmetic is exact: payoffs, probabilities, values and regrets are Python `Fraction`s and every test
  is an exact comparison. Decimal numbers in the outputs are printed conversions of exact values.
- The three JavaScript files need Node.js and no further modules; run them as `node <file>` from this folder.
  Node.js v26.15.0 was used for the saved outputs. `check_fourier_blocks.js` computes with exact BigInt
  fractions; it has a Python version with the same checks, `check_fourier_blocks.py`. The two `write_*.js`
  programs only write formulas to standard output; they decide nothing.
- Players are numbered from 0. In the six-player table the players are 0, 1 (pair A), 2 (C1), 3, 4 (pair B)
  and 5 (C2); C1 and C2 are the two designated players. A coalition is indexed by s = sum of 2^i over its
  quitting players i; index 0 is Never.
- Times are those of one core of a personal computer. No program prints its run time.

## Data files

- `moderate_two_anchor_payoffs.json`: the six-player payoff table R^six of Section 9 and Appendix B, 64 coalitions times 6 players, rational numbers as strings.
- `moderate_two_anchor_cap_duals.json`: 199 stored nonnegative rational dual vectors, one for each linear
  system of the bound on mixed rows (Lemma B.4); each is checked by the programs below, not produced by them.

## check_six_player_table.py

Rebuilds the six-player table from its parameters (Z = 1/100, P = 1/3, favourite payoff 64, q = 10^-10),
asserts that it equals `moderate_two_anchor_payoffs.json`, and checks the sign pattern of the singleton
matrix, the 199 stored duals (mixed-row cap 140), positivity of the inverse singleton matrices, the
weak-support exclusions, the paid weighted scores, the nonzero principal minors used in the diffuse condition
and the shooting determinant. It supports the description of the table in Section 9 and the remark after Lemma 6.4 on principal
minors, at this one table. Its weighted scores use weights of its own, not those of Lemma 7.1. It does not
show the conclusions of the theorems, that the table belongs to the families of Theorems 2 and 3, or the floors
of Propositions 9.1 and 9.2.
Command: `python3 check_six_player_table.py`. Expected output: one line beginning `PASS moderate two
anchors`. Run time: under 1 s.

## check_six_player_calendars.py

For depth k = 1, 2, 3 it builds the periodic calendar of 4, 6 and 8 dates at the six-player table and, for
every player and every starting date, compares the honest value with never quitting and with quitting at each
date of one period; quitting at the same date one period later gives the same gain times a smaller
probability of reaching it, so this covers every deterministic stop date, and randomized deviations are
mixtures of these. It supports the first three rows of Table 1 and the values quoted in Sections 6.5 and 9 (regret below 2.079 x 10^-10, 10^-20,
10^-30). Command: `python3 check_six_player_calendars.py`. Expected last line: `period 8 regret
2.078290603138708e-30 ...`. Run time: under 1 s.

## check_six_player_one_state_calendars.py

Designated player C2 quits with the same probability d on every date: d = 1/100 and d = 1/1000 give
calendars of 43 and 408 dates. The program computes the exact largest regret over all players and starting
dates (starts inside the long block of C2-only dates are covered by an affine argument written in its
comments; for d = 1/100 the result is also compared with the date-by-date computation). It supports
rows 4 and 5 of Table 1 and the values quoted in Section 6.6 (regret below 0.130547 and 0.0141428). These are upper bounds
for two calendars, not minima, and they are not a computation of the rate in Theorem 3. Command:
`python3 check_six_player_one_state_calendars.py`. Expected last line: `d=1/1000, period=408, bridge=405,
regret~0.0141427961821, actor=2, block-phase=1`. Run time: 2 s.

## check_nine_twelve_player_calendars.py

For k = 3 and k = 4 designated players (nine and twelve players) it builds a rational payoff table of the
construction of Section 6 (a single rational table; it is not shown that it lies in the families of
Theorem 2, and no radius is computed) and a periodic calendar of 15 and 20 dates, and checks every player, starting date, stop date in
one period and Never. It asserts that the largest regret is positive and below 10^-48 and that only the
designated players have positive regret. It supports the last two rows of Table 1 (2.000 x 10^-57). With
`--emit 3` or `--emit 4` it prints the full table and calendar as JSON. Command:
`python3 check_nine_twelve_player_calendars.py`. Expected output: two JSON lines with
`"worst_regret_decimal": "1.9999998000e-57"`. Run time: 2 s.

## check_one_constant_anchor.py

Proposition 6.16 (one designated player with a constant quit probability), at nine and twelve players and
smaller parameters (zeta = 10^-13, q = 10^-18). For each designated player the program (1) splits that
player's single row into rows of hazard d = p/16 and one residual with the same total survival and asserts,
exactly, that the largest regret does not increase (`split_regret` is at most `base_regret`; both print as 2.0 x 10^-87);
(2) sets that player's hazard to d on every date of this short calendar and prints the exact largest regret
(`frozen_regret`, about 7.7 x 10^5 for k = 3); (3) evaluates the coupling bound of the proof for a bridge
of N = 10^60 rows (`compressed_raw_upper`, about 1.5 x 10^-40). Step (1) supports the splitting property in
the proof of Proposition 6.16 at these tables. Step (2) is a diagnostic of a short calendar and is not the
bound of the proposition. Step (3) is arithmetic on a formula whose validity rests on the written coupling
argument; the long calendar is not built or evaluated. Command: `python3 check_one_constant_anchor.py`.
Expected output: seven JSON lines. Run time: 48 s.

## check_fourier_blocks.py and check_fourier_blocks.js

For k = 2 at p = 1/100, F = 10^5, zeta = 10^-7, g = 1, t = 6 the programs form the two 2-by-2 Fourier
blocks of the scaled singleton matrix of Lemma 6.2 and assert that each entry of the inverse of the constant
block exceeds the absolute value of the corresponding entry of the inverse of the other block (so the scaled
inverse is positive), that the two shooting determinants have the stated signs and sizes, and the paid
scores. This illustrates the Fourier argument of Lemma 6.2 at one parameter point; the proof covers small p
and is not replaced by it. These parameters differ from those of the six-player table. Commands:
`python3 check_fourier_blocks.py` or `node check_fourier_blocks.js`; saved outputs
`outputs/check_fourier_blocks.txt` and `outputs/check_fourier_blocks_js.txt`. Expected output: a JSON object
with `"minimum_inverse_sign_reserve": 0.004875622420575776`. All assertions are exact and pass in both
versions; the two outputs differ only in the last digit of two printed decimals (`819.9152512702541` against
`...542`, `402.011039797994` against `402.01103979799404`), because the Node version divides two rounded
numbers while Python rounds the exact fraction once. Run time: under 1 s.

## check_seven_player_center.py

Exact checks for a seven-player variant with three named pairs and one designated player (sign pattern,
cone vertices and duals, principal determinants, matching determinant at q = 0 and q = 10^-150). This
variant is not discussed in the paper; the file is included because `check_six_player_table.py` uses its
exact Gaussian elimination. Command: `python3 check_seven_player_center.py`. Expected first line: `PASS
rational M ...`. Run time: 3 s.

## check_floor_constant_clocks.py and check_floor_one_state_clocks.py

The two programs for the explicit floors of Section 9, proved in Appendix B. They check the 64-outcome table against its rule, the 199 stored duals
with all right-hand sides relaxed by 2 (cap 141), the inverse singleton matrices for the four multiplicity
patterns, the tag weights, and every rational inequality with the constants used in the proofs of
Proposition 9.1 (both designated players with constant quit probabilities: initial regret above 10^-300) and,
for the second program, Proposition 9.2 (both with at most one private live state: above 10^-350). The bounds
themselves follow from the written proofs; the programs check the numbers those proofs use and do not
compute an optimum or the true size of the floor. The facts checked are listed in Appendix B.7. For the
gap of Lemma B.6 the second program checks a variant with other constants; the constants of the text are
checked by the first. Commands: `python3 check_floor_constant_clocks.py` and
`python3 check_floor_one_state_clocks.py`. Expected last lines: `Certified: initial regret is greater than
10^-300 under two literal constant anchor hazards` and `constant anchors regret > 1e-300; two general
order-one clocks > 1e-350.` Run time: under 1 s each.

## check_regret_independently.py

A second computation, by a different method, of the regret of the five six-player calendars above. It reads
only the payoff table from `moderate_two_anchor_payoffs.json` and rebuilds the calendars from their
definition. For each player it finds the best value against the others' profile over all stopping times,
including Never, by policy iteration on the stopping problem of the periodic chain, and certifies it by the
exact Bellman equation at every date (the map over one period is a contraction because the others' survival
over a period is below one). The honest value is the exact solution of the periodic recursion. Regret is
computed at every date of every calendar, including every date of the 408-date calendar. It confirms the
values of `check_six_player_calendars.py` and `check_six_player_one_state_calendars.py`. With
`--emitted <file>` it reads a nine- or twelve-player table and calendar written by
`python3 check_nine_twelve_player_calendars.py --emit 3 > table3.json` and gives the largest regret
`1.999999799994e-57` for k = 3 and k = 4. Command: `python3 check_regret_independently.py`. Expected last
line: `PASS`. Run time: 3 s.

## write_moment_test_formula.js and write_feasible_fixture_formula.js

`write_moment_test_formula.js` writes the first-order formula over the reals of the finite test of Section 8
(Theorem 4) for a rational payoff table, a moment order H and two caps, in Wolfram Language (a
`Print[Resolve[...]]` command) or, with the argument `smt`, in SMT-LIB (logic NRA). It only builds the
formula: it calls no solver and decides nothing. Saved outputs:

- `node write_moment_test_formula.js --table moderate_two_anchor_payoffs.json --h 1 --caps 2:1,5:1 >
  outputs/moment_test_formula_six_player_h1.wl`: the test for the six-player table with one live state for
  each designated player (players 2 and 5) and H = 1, over 20 compiled dates; 884,988 bytes, one line.
- `node write_moment_test_formula.js > outputs/moment_test_formula_two_player.wl` and
  `node write_moment_test_formula.js smt > outputs/moment_test_formula_two_player.smt2`: the same generator
  on its built-in two-player example (7,561 and 5,961 bytes).

No decision of these formulas has been run, so they give no numerical capped regret floor and no rejection;
a nonlinear SMT solver may return unknown. The six-player formula is for H = 1 only, and Theorem 4 needs the
test at increasing H until it rejects.

`write_feasible_fixture_formula.js` writes the formula for a small two-player example in which the hazards
and the two controllers are fixed to explicit values, the payoff of every finite absorption is 0 and Never
pays -1. Saved output: `node write_feasible_fixture_formula.js > outputs/feasible_fixture_formula.wl`
(7,497 bytes). That example does not satisfy the assumptions of the floor theorem, so its formula is meant
to be satisfiable and can never be a rejection; since no solver was run, the programs do not establish its
truth either.

## What the programs do not show

- Theorem 1 (a positive floor under two fixed private state caps), the lower bound of Theorem 3, the
  termination of the test in Theorem 4, and the open-family and logarithmic-length statements of Theorem 2
  rest on the written proofs. The programs check single rational tables and finite calendars.
- The nine- and twelve-player values are for single rational tables and say nothing about the size of the
  open neighbourhood.
- The values of `check_one_constant_anchor.py` for the short frozen calendar are large; the small bound for
  the long calendar is a formula evaluated, not a computed regret.
- The floors 10^-300 and 10^-350 of Propositions 9.1 and 9.2 are conservative bounds proved on paper; the programs check
  the arithmetic in those proofs, and no program estimates the minimum regret.
