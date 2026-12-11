"""Six-player table with C2 quitting with the same probability d on every date (Section 6.6 and Table 1).

Usage: python3 check_six_player_one_state_calendars.py [denominator ...]   (default 100 1000)
For d = 1/100 and d = 1/1000 it builds the calendar of 43 and 408 dates (the depth-1 rows of A,
C1, B with C2 hazard d added, then a bridge of rows on which only C2 quits with hazard d) and
computes the exact largest regret over all players and starting dates. Starts inside the bridge
are covered by an affine argument stated in the comments below; for d = 1/100 the result is
also compared with the date-by-date computation of check_six_player_calendars.py. The values are
upper bounds for these two calendars only, not minima.
"""
from fractions import Fraction as F
from sys import argv

from check_six_player_calendars import calendar, row
from check_six_player_table import P, center

CONTROLS = {100: (43, F(130547, 10**6)),
            1000: (408, F(141428, 10**7))}


def repeat(v, s, n):
    if s == 1:
        return v * n, s
    power = s**n
    return v * (1 - power) / (1 - s), power


def whole_cycle(blocks):
    value, survival = F(0), F(1)
    for a, s in blocks:
        value += survival * a
        survival *= s
    assert survival < 1
    return value / (1 - survival)


def block_regret(matrix, i, blocks):
    honest, wait, quit_endpoints = [], [], []
    for probs, count in blocks:
        a, s = row(matrix, i, probs)
        w, r = row(matrix, i, probs, 0)
        q, _ = row(matrix, i, probs, 1)
        honest.append(repeat(a, s, count))
        wait.append(repeat(w, r, count))
        wlast, rlast = repeat(w, r, count - 1)
        quit_endpoints.append(max(q, wlast + rlast * q))
    best = whole_cycle(wait)
    value, survival = F(0), F(1)
    for (w, s), q in zip(wait, quit_endpoints):
        best = max(best, value + survival * q)
        value += survival * w
        survival *= s
    return best - whole_cycle(honest)


def run(depth, denom):
    matrix, _ = center()
    d = F(1, denom)
    last = calendar(depth)
    assert last[-1][5] == P and sum(last[-1]) == P
    # Use the largest number of full bridge rows whose total survival
    # is still at least the literal bridge survival. No residual is
    # needed here: the omitted residual changes the total by at most d.
    low, high = 0, denom
    lo_survival = 1 - P
    assert (1 - d)**high < lo_survival
    while high - low > 1:
        mid = (low + high) // 2
        if (1 - d)**mid >= lo_survival:
            low = mid
        else:
            high = mid
    length = low
    assert length >= 2
    outside = [((p[:5] + [d]), 1) for p in last[:-1]]
    probs = [F(0)] * 5 + [d]
    bridge = (probs, length)
    regular = outside + [bridge]
    starts = [regular[k:] + regular[:k] for k in range(len(regular))]
    starts.append([(probs, 1)] + outside + [(probs, length - 1)])
    # For any other start inside the bridge, just k bridge dates
    # remain before the same outside phase. Honest payoffs are affine
    # in (1-d)**k. The best deviation is to stop at the first bridge
    # date, its last, or resume the outside phase with an optimized
    # deviation. Each of these payoff advantages is affine in
    # (1-d)**k, so maximum at k=1 or k=length suffices. For C2, its
    # wait map in the bridge is identity and Quit pays zero; the same
    # conclusion follows by comparing with the honest affine value.
    answer = max((block_regret(matrix, i, x), i, k)
                 for k, x in enumerate(starts) for i in range(6))
    loss, actor, phase = answer
    if depth == 1 and denom in CONTROLS:
        period_ref, upper = CONTROLS[denom]
        assert len(outside) + length == period_ref and loss < upper
    if depth == 1 and denom == 100:
        from check_six_player_calendars import regret
        expanded = [p for p, repeat_count in regular for _ in range(repeat_count)]
        assert regret(matrix, expanded)[0] == loss
    print(f'd={d}, period={len(outside)+length}, bridge={length}, '
          f'regret~{float(loss):.12g}, actor={actor}, block-phase={phase}')
    return loss


if __name__ == '__main__':
    for denom in (map(int, argv[1:]) if len(argv) > 1 else (100, 1000)):
        run(1, denom)
