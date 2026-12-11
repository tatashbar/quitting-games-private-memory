"""Exact arithmetic for the two explicit floors of the paper (Propositions 9.1 and 9.2).

Usage: python3 check_floor_one_state_clocks.py
The proofs carry the performance-difference, conditional-suffix and infinite-horizon arguments.
This program checks with Fractions the table and its eventwise guards, the stored duals after
relaxation, the tag weights, and every numerical inequality used for the floors 10^-300 (two
constant clocks) and 10^-350 (two clocks with at most one live state). It does not compute an
optimum. Standard library only.
"""
from itertools import product
from fractions import Fraction as F

from check_six_player_table import (
    DUALS, Q, ROLES, TABLE, cap_systems, center, dot, gauss, json, payoff_data,
)


def e(k):
    return F(1, 10**k)


def inv(matrix):
    return list(map(list, zip(*[
        gauss(matrix, [F(i == j) for i in range(len(matrix))])[1]
        for j in range(len(matrix))
    ])))


def check():
    table = json.loads(TABLE.read_text())
    assert table == payoff_data()
    table = {int(mask): [F(x) for x in values] for mask, values in table.items()}
    n, M, B = 6, F(128), F(106)
    q, qc, eta, s = Q, e(12), e(17), e(13)
    assert q == e(10) and all(abs(x) < B for row in table.values() for x in row)
    assert table[0] == [-1] * n
    for i, role in enumerate(ROLES):
        qi = qc if role % 2 else q
        assert table[1 << i][i] == 0
        for J in range(1, 1 << n):
            if J & (1 << i):
                continue
            assert table[J | (1 << i)][i] == qi
            roles = {ROLES[j] for j in range(n) if J & (1 << j)}
            if roles - {role, (role + 1) % 4}:
                assert table[J][i] - qi >= qi/2
            elif (role + 1) % 4 in roles:
                assert qi - table[J][i] >= qi/2
    assert all(x > 0 for mask, row in table.items() if mask.bit_count() >= 2 for x in row)

    G, _ = center()
    cap = F(141)
    f = ((1 + cap/n)**n - 1 - cap)/cap
    E = q*(1+f/2)
    relaxed = 0
    systems = list(cap_systems(G, q))
    stored_duals = json.loads(DUALS.read_text())
    assert len(systems) == len(stored_duals) == 199
    for (A, rhs, k), (kind, sparse_y) in zip(systems, stored_duals):
        y = [F(0)] * len(rhs)
        for i, v in sparse_y:
            y[i] = F(v)
        assert min(y) >= 0
        dual = [dot(col, y) for col in zip(*A)]
        relaxed_rhs = dot([b + 2 for b in rhs], y)
        if kind == "empty":
            assert min(dual) >= 0 and relaxed_rhs < 0
        else:
            assert kind == "cap" and len(dual) == k
            assert min(dual) >= 1 and relaxed_rhs < cap
        relaxed += 1

    inverse_by_multiplicity = {}
    for a, b in product((1, 2), repeat=2):
        T = [row[:] for row in G]
        T[0][0], T[2][2] = -F(a-1,a), -F(b-1,b)
        I = inv(T)
        mass = sum(sum(row) for row in I)
        assert min(x for row in I for x in row)>0
        assert 1 < mass < 2 and E*mass < F(1,2)
        inverse_by_multiplicity[a,b] = I
    for mask in range(1 << n):
        if mask & 36 != 36:  # both actual anchors, actors 2 and 5
            continue
        ids = [i for i in range(n) if mask & (1 << i)]
        a = sum(ROLES[i] == 0 for i in ids)
        b = sum(ROLES[i] == 2 for i in ids)
        if a and b:
            I = inverse_by_multiplicity[a,b]
            w = [sum(col) for col in zip(*I)]
            w = [x/sum(w) for x in w]
        elif a:
            w = [F(0),F(4,5),F(0),F(1,5)]
        elif b:
            w = [F(0),F(1,5),F(0),F(4,5)]
        else:
            w = [F(0),F(1,2),F(0),F(1,2)]
        ws = [w[ROLES[i]]/sum(ROLES[j]==ROLES[i] for j in ids) for i in ids]
        assert sum(ws) == 1 and min(ws) >= 0
        for j in ids:
            assert dot(ws, [table[1 << j][i] for i in ids]) > F(2,3)

    er0 = e(300)
    g, Rband, er_gap = e(44), F(10**6), e(88)
    for j in range(5):
        u = Rband**j*g
        assert er_gap <= u*u and 1-8*u >= F(1,2)
        assert u+8*B*u+er_gap <= 850*u
        h = 3400*u/qc
        assert h <= F(1,60)
        assert (Rband-8*B)*u-q*h > Rband*u/2
        assert 4*u-856*er_gap/(Rband*u) > 2*u

    def trimmed(er, exponent, upper):
        dt = e(exponent)
        assert qc/2-(2*M+qc/2)*(eta+n*dt)>qc/4
        assert 4*er/(s*qc)<eta
        value = eta**-5*dt+2*er/(s*eta**6)+124*M*dt*eta**-4
        assert value < upper
        return dt

    delta = trimmed(er0, 100, e(12))
    I = inverse_by_multiplicity[2,2]
    V = [sum(col) for col in zip(*I)]
    nu, h0 = e(9), e(3)
    for c in (1,3):
        u = min(I[c][j]/V[j] for j in range(4))/2
        w = [I[c][j]-u*V[j] for j in range(4)]
        assert min(w)>0 and sum(w)<1 and u>F(".065")
        A = F(3,2)*q*sum(w)
        assert A*f<u/2 and u/(2*(1+f))>nu
        assert u-(A+u)*15*h0>nu
        assert (2*M+nu+1)*n*delta<nu*h0/2
        for j in range(4):
            assert dot(w,[G[i][j] for i in range(4)]) == F(j==c)-u
    D = n*er0/delta**2
    j = e(10)
    assert nu/2*(1-er0-s-D)-M*(s+D)-er0>j
    assert min(G[1][3],G[3][1])-qc>3

    er = er0
    R = e(59)
    delta = trimmed(er, 145, R)
    assert er/delta <= delta and er/(j/2) <= er_gap
    assert 2*er+2*qc*g < g*j/2
    assert 4*R<j*g

    er = e(350)
    dmax = e(54)
    assert F(1,2**100) < 3*j*j/4 and 800/j<10**13
    assert er/(3*j/4)<=er0 and er/(j/2)<=min(er0,er_gap)
    assert 2*er+2*qc*dmax<g*j*j/2
    R = e(83)
    delta = trimmed(er, 169, R)
    assert er/delta<=delta and 4*R<j*dmax/10**13
    print("PASS: literal moderate table, eventwise guards,", relaxed, "relaxed duals,")
    print("all tag weights, mandatory 1e-10, no-common-zero gap 1e-44,")
    print("constant anchors regret > 1e-300; two general order-one clocks > 1e-350.")


if __name__ == "__main__":
    check()
