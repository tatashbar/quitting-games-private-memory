"""Second computation, by a different method, of the regret of the periodic profiles at the
six-player table.

Usage: python3 check_regret_independently.py [payoff_table.json]
       python3 check_regret_independently.py --emitted <file.json>
The second form reads a nine- or twelve-player table and calendar written by
python3 check_nine_twelve_player_calendars.py --emit 3 (or --emit 4).

The payoff table is read from the JSON file (keys: coalition index s = sum of 2^i over the quitting
players i, zero-based; values: six rational payoff strings; index 0 is Never). The periodic profiles
are rebuilt here from their definition: Z = 1/100, q = 10^-10, P = 1/3; players 0,1 (role A),
2 (C1), 3,4 (role B), 5 (C2).
  * depth k (periods 4, 6, 8 for k = 1, 2, 3): z_1 = Z, z_{j+1} = g z_j/(1+z_j) with g = q/(1+q);
    the A pair quits jointly with probability z/(1+z) for z = z_k, ..., z_1 (one row each), then C1
    quits with probability P; then the same for the B pair and C2.
  * one-state C2 profiles (d = 1/100 and 1/1000): the depth-1 rows for A, C1, B with C2 quitting
    with probability d on each of them, followed by L rows on which only C2 quits, with probability
    d, where L is the largest integer with (1-d)^L >= 1 - P (43 and 408 dates).

Method (different from the other programs in this folder): for each player i the best value against the
others' profile, over all stopping times including Never, is found by policy iteration on the
optimal-stopping problem of the periodic chain and then certified by the exact Bellman equation
    U(t) = max( Q(t), c(t) + s(t) U(t+1) )
at every date t of the period (Q = value of quitting at t, c = payoff when only others quit at t,
s = probability that no other player quits at t). The one-period map is a contraction because the
others' survival over a period is below one, so this fixed point is the optimal value. The honest
value H(t) is the exact solution of the periodic recursion under the profile. Regret at phase t is
U(t) - H(t), computed at every date of the period with Python Fractions (no floating point).
"""
import json
import sys
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path


def load_table(path):
    raw = json.loads(Path(path).read_text())
    n = max(len(v) for v in raw.values())
    assert sorted(int(k) for k in raw) == list(range(1 << n)), "table must have all coalitions"
    return n, {int(k): [Fr(x) for x in v] for k, v in raw.items()}


def outcomes(probs):
    """All quitting sets (bit masks) of the players with positive probability, with their weights."""
    live = [j for j, x in probs.items() if x != 0]
    for bits in product((0, 1), repeat=len(live)):
        w = Fr(1)
        mask = 0
        for j, b in zip(live, bits):
            w *= probs[j] if b else 1 - probs[j]
            if b:
                mask |= 1 << j
        yield mask, w


def solve_cycle(alpha, beta):
    """Exact solution of V(t) = alpha[t] + beta[t] V(t+1 mod T)."""
    T = len(alpha)
    a, b = Fr(0), Fr(1)          # V(0) = a + b V(0) after one turn
    for t in range(T):
        a += b * alpha[t]
        b *= beta[t]
    assert b < 1
    V = [Fr(0)] * T
    V[0] = a / (1 - b)
    for t in range(T - 1, 0, -1):
        V[t] = alpha[t] + beta[t] * V[(t + 1) % T]
    return V


def regrets(n, R, calendar):
    """calendar: list of dicts player -> quit probability. Returns list of (regret, player, date)."""
    T = len(calendar)
    out = []
    for i in range(n):
        bit = 1 << i
        hc, hs, Q, c, s = [], [], [], [], []
        for row in calendar:
            full = {j: Fr(row.get(j, 0)) for j in range(n)}
            cash = Fr(0)
            surv = Fr(0)
            for mask, w in outcomes(full):
                if mask:
                    cash += w * R[mask][i]
                else:
                    surv += w
            hc.append(cash)
            hs.append(surv)
            others = dict(full)
            others[i] = Fr(0)
            q = cq = sq = Fr(0)
            for mask, w in outcomes(others):
                q += w * R[mask | bit][i]
                if mask:
                    cq += w * R[mask][i]
                else:
                    sq += w
            Q.append(q)
            c.append(cq)
            s.append(sq)
        H = solve_cycle(hc, hs)
        # policy iteration on the stopping set
        stop = set()
        for _ in range(10 * T + 10):
            alpha = [Q[t] if t in stop else c[t] for t in range(T)]
            beta = [Fr(0) if t in stop else s[t] for t in range(T)]
            U = solve_cycle(alpha, beta)
            cont = [c[t] + s[t] * U[(t + 1) % T] for t in range(T)]
            new = {t for t in range(T) if Q[t] > cont[t] or (t in stop and Q[t] == cont[t])}
            if new == stop:
                break
            stop = new
        else:
            raise AssertionError("policy iteration did not settle")
        # certificate: Bellman equation at every date (Never is the policy with empty stop set)
        for t in range(T):
            assert U[t] == max(Q[t], c[t] + s[t] * U[(t + 1) % T])
        for t in range(T):
            out.append((U[t] - H[t], i, t))
    return out


Z, q, P = Fr(1, 100), Fr(1, 10**10), Fr(1, 3)


def depth_calendar(k):
    g = q / (1 + q)
    z = [Z]
    for _ in range(k - 1):
        z.append(g * z[-1] / (1 + z[-1]))
    rows = []
    for pair, single in (((0, 1), 2), ((3, 4), 5)):
        for x in reversed(z):
            rows.append({pair[0]: x / (1 + x), pair[1]: x / (1 + x)})
        rows.append({single: P})
    return rows


def one_state_calendar(d):
    L = 0
    while (1 - d) ** (L + 1) >= 1 - P:
        L += 1
    head = [{**r, 5: d} for r in depth_calendar(1)[:3]]
    return head + [{5: d}] * L, L


def report(name, n, R, cal):
    res = regrets(n, R, cal)
    top = max(r for r, _, _ in res)
    assert top >= 0
    at = [(i, t) for r, i, t in res if r == top]
    print(f"{name}: {len(cal)} dates, {n} players, largest regret over all players and phases "
          f"{float(top):.12e}, attained at (player, date) {at}")
    return top, at


def main(argv):
    if len(argv) >= 3 and argv[1] == "--emitted":
        data = json.loads(Path(argv[2]).read_text())
        n = data["players"]
        R = {int(k): [Fr(x) for x in v] for k, v in data["payoffs"].items()}
        assert sorted(R) == list(range(1 << n))
        cal = [{int(j): Fr(x) for j, x in row.items()} for row in data["strategy"]]
        w = report(f"emitted table k={data['k']}", n, R, cal)
        print("exact largest regret", w[0])
        print("PASS")
        return
    path = argv[1] if len(argv) > 1 else Path(__file__).with_name("moderate_two_anchor_payoffs.json")
    n, R = load_table(path)
    assert n == 6 and R[0] == [Fr(-1)] * 6
    for k in (1, 2, 3):
        w = report(f"depth {k}", n, R, depth_calendar(k))
        ratio = w[0] / q**k
        print(f"  ratio to q^{k}: {float(ratio):.12f}")
        assert 0 < w[0] < 100 * q**k
    for d, bound in ((Fr(1, 100), Fr(130547, 10**6)), (Fr(1, 1000), Fr(141428, 10**7))):
        cal, L = one_state_calendar(d)
        w = report(f"one-state C2, d = {d}, bridge {L}", n, R, cal)
        assert w[0] < bound
    print("PASS")


if __name__ == "__main__":
    main(sys.argv)
