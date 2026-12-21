# Private Memory Tradeoffs in Quitting Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25078036 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25078037 .

Series. This paper is Part 7 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 2:
[Logarithmic-Period Approximation in Tournament Quitting Games](https://github.com/tatashbar/tournament-quitting-games-logarithmic-period),
doi:10.5281/zenodo.25039623. Part 3:
[Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum](https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence),
doi:10.5281/zenodo.25059070. Part 4:
[Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game](https://github.com/tatashbar/quitting-game-robust-nonattainment),
doi:10.5281/zenodo.25067942. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 6:
[Public-State Complexity of Targeted Equilibria in Quitting Games](https://github.com/tatashbar/quitting-games-public-state-complexity),
doi:10.5281/zenodo.25077892. Part 8:
[The Rank Boundary for Periodic Equilibrium in Quitting Games](https://github.com/tatashbar/quitting-games-rank-boundary),
doi:10.5281/zenodo.25080276. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current list of parts, with
a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).


## What this is

A paper (`paper/memory.pdf`, with its LaTeX source `paper/memory.tex`) and the programs that check its finite
examples and the arithmetic of its explicit floors, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the programs (Python, and three JavaScript files that were run with Node.js), the two data files
  `moderate_two_anchor_payoffs.json` and `moderate_two_anchor_cap_duals.json`, and `README.md`, which describes
  every program.
- `code/outputs/`: the saved output of each Python program, in the file `<name of the program>.txt`; the
  output of `check_fourier_blocks.js` and the sentences written by the two other JavaScript files are in the
  same folder. No sentence has been decided by a solver.

## Summary

In an undiscounted quitting game each player chooses at every date whether to continue or to quit, and the game
ends as soon as somebody quits. A strategy is a law of the date at which the player quits, and such a law may
need a long memory, only to count time. We measure this memory by private finite-state clocks: a player with a
clock of order m has m hidden states, and its stopping laws are the discrete phase-type laws. A constant quit
probability needs one state. The paper asks which players can be restricted to small clocks while all other
players and all deviations stay unrestricted.

The paper proves four theorems and two propositions.

1. Two fixed caps. Suppose that in a game joint quits pay each quitter at least its solo-quit payoff, perpetual
   continuation pays every player less than quitting alone, the game has no exact Nash equilibrium in independent
   strategies, two players a and b are mandatory (each belongs to the set of final quitters with probability
   bounded below in every profile of small regret), and every principal submatrix of solo-quit payoffs containing
   both is nonsingular. Then the regret of profiles in which a and b use clocks of fixed orders is bounded below
   by a positive constant. The constant is obtained by compactness and is not computed.
2. Open families. For every k at least 2 there is a nonempty open set of games with 3k players (k pairs and k
   designated players), a ball of unquantified radius around tables fixed by asymptotic choices of parameters,
   with no exact equilibrium and with periodic profiles of regret epsilon and period of order log(1/epsilon).
   Any one designated player may use a constant quit probability, but every two players satisfy the hypotheses
   of statement 1, so no two players can both be capped.
3. Memory cost of one cap. In a six-player subfamily, if one designated player uses a clock of order at most m,
   each of the four pair members needs at least c_m log(1/epsilon)/epsilon private states, with
   c_m at least c e^(-Cm)/m^2; profiles with calendars of length O(log(1/epsilon)/epsilon) exist. For each fixed
   m the order in epsilon is attained; nothing is proved about the true dependence on m.
4. A finite test. For tables given by rational data and fixed caps there are first-order sentences over the reals
   whose falsity proves a lower bound on the capped regret, and which are false for large index under the
   hypotheses of statement 1. The test has not been run.
5. Explicit floors at one table. At one six-player table built by the construction, with parameters outside the
   range of statement 3, the regret exceeds 10^-300 when both designated players use constant quit
   probabilities, and 10^-350 when both use clocks with one live state. These bounds are conservative and are
   not estimates of the smallest regret.

## What is not claimed

- The floor of statement 1 is not computed, and on the families of statement 2 it tends to zero as the caps
  grow.
- The families are balls of unquantified radius; there is no explicit member for k at least 3 and no explicit
  radius. The six-player table of statement 5 is not shown to belong to the families.
- Statement 3 is for six players and for explicit parameter ranges; its constants are not evaluated, and it says
  nothing about the uncapped designated player or about a cap on a pair member.
- The test of statement 4 has not been run, and no bound on its running time is given.
- The floors of statement 5 hold at one table, for clocks with at most one live state; they do not cover two or
  more live states. It is not claimed that the infimum of the regret over all profiles is zero at that table.
- Several ingredients come from Parts 1 to 5 of the series and from the literature (see below).
- The results concern initial Nash regret and exact equilibria in independent strategies, without correlation
  and without public signals.
- The results have not yet been peer reviewed.

## Relation to earlier work

The exclusion of exact equilibria in the families uses the exclusion of certain quitters and the lock of a lone
quitter from Parts 1 and 5. The calendars of length O(log(1/epsilon)) are of the kind built in Parts 2, 4 and 5,
and the growth mechanism behind lower bounds of order log(1/epsilon) is that of Parts 2 and 5. The limit in the
absorption coordinate extends the clock limit of Part 3 and uses the absorption paths of Ashkenazi-Golan,
Krasikov, Rainer and Solan (2024). Solan (2001) showed that the minimal period of periodic approximate
equilibria of his three-player games tends to infinity, without a rate. Part 6 of the series
counts the states of a public signal; here there is no public signal and the restricted clocks are private.

Earlier public notes in the repository elazarg/UniformEquilibrium of E. Gershuni (folder math/exports) are
related. Notes of 23 and 28 October 2026 (commits 5ecc8b8 and 2c351fb) state, for fixed tables of certain
four-player families, a positive lower bound on the regret of every stationary profile, in which all players
use one state. Notes of 18 November 2026 (commits b414fa1, 9437db5 and cead5ed) state floors for all profiles
with a fixed bound on the period, a least period of order log(1/epsilon) at one table, and introduce compulsory
first-exit coalitions; the paper uses this notion. These notes concern other tables, and their floors restrict
every player. The proofs of these notes were not verified here. What this paper adds is the setting with only
two private clocks restricted and everything else free, and statements 1 to 5 in it.

## How to run

The programs are written in Python 3 (3.10 or later) and use only the standard library. `code/README.md` gives
the command of each program, the statement of the paper that it supports and the last line that it prints. Run
every command from the folder `code/`, since several programs import others from the same folder:

- `python3 check_six_player_table.py` rebuilds the six-player table and checks its stored data.
- `python3 check_six_player_calendars.py` and `python3 check_six_player_one_state_calendars.py` compute the
  exact regret of the six-player calendars.
- `python3 check_nine_twelve_player_calendars.py` does the same for one nine-player and one twelve-player table.
- `python3 check_regret_independently.py` computes the regret of the six-player calendars by another method.
- `python3 check_one_constant_anchor.py` checks the splitting step of the one-state construction (about 48 seconds).
- `python3 check_floor_constant_clocks.py` and `python3 check_floor_one_state_clocks.py` check the numerical
  facts used in the proofs of the explicit floors.
- `python3 check_fourier_blocks.py` checks the Fourier blocks of the role matrix at one parameter point.

All arithmetic is exact (Python fractions). The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex memory.tex` three times in `paper/`. The reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Private Memory Tradeoffs in Quitting Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25078036 (all versions); https://github.com/tatashbar/quitting-games-private-memory.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
