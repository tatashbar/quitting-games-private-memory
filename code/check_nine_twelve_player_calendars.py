"""Finite periodic calendars for the alternating construction with k = 3 and k = 4 designated
players (nine and twelve players), checked in exact rational arithmetic.

Usage: python3 check_nine_twelve_player_calendars.py [--emit k]
Without arguments it prints one line per k (Table 1 of the paper). With --emit k (k = 3 or 4) it
prints the payoff table (all coalitions) and the hazards of the calendar as JSON.
For each k the program builds a rational payoff table (p = 1/(10^5 k^4), zeta = 10^-7,
q = 10^-12, F = 10^12, depth-4 trains), the periodic calendar, and for every player and every
starting date compares the honest value with never quitting and with quitting at each date of one
period. It asserts that the largest regret is positive and below 10^-48 and that only the
designated (singleton) players have positive regret. The tables are single rational points; no
radius of an open payoff neighbourhood is computed.
"""
import json
import sys
from fractions import Fraction as D
from itertools import combinations
from math import prod

def sets(xs):
    return (s for n in range(len(xs)+1) for s in combinations(xs,n))

def compile_game(k, depth=4):
    p=D(1,10**5*k**4); zeta=D(1,10**7)
    q=D(1,10**12); theta=D(1,100); qC=q*theta
    g=D(1); T=D(k*k+2)
    F=D(10**12)
    nr=2*k
    roles=[tuple([3*j,3*j+1]) if role%2==0 else tuple([3*j+2])
           for role in range(nr) for j in [role//2]]
    role_of={i:j for j,xs in enumerate(roles) for i in xs}
    train=[zeta]
    for _ in range(depth-1):
        train.insert(0,q*train[0]/((1+q)*(1+train[0])))
    rho=D(1); S=D(0); J=D(0)
    for z in train:
        b=1/(1+z)**2
        S+=rho*2*z*b; J+=rho*z*z*b; rho*=b
    A=(rho,S,J)
    C=(1-p,p,D(0))
    E=q*train[0]/(1+train[0])
    X=(1+q)*zeta
    adverse=[]
    for focal in range(nr):
        anchor=focal%2
        own_q=qC if anchor else q
        entering=D(0) if anchor else E
        exit=D(0) if anchor else X
        rho=D(1); fixed=D(0); coeff=None
        for j in range(1,nr):
            opponent=(focal+j)%nr
            b,s,m=C if opponent%2 else A
            if j==1:
                coeff=rho*s
                fixed+=rho*m*own_q/2
            else:
                favor=(zeta*F*(T if anchor else g)) if opponent%2 else F
                fixed+=rho*(s*favor+m*3*own_q/2)
            rho*=b
        bad=(exit-fixed-rho*entering)/coeff
        assert bad<0
        adverse.append(bad)
    def immediate(i, coalition):
        focal=role_of[i]
        own_q=qC if focal%2 else q
        if not coalition:
            return D(-1)
        if len(coalition)==1:
            j=coalition[0]
            if i==j: return D(0)
            other=role_of[j]
            if other==focal: return D(-1)
            if other==(focal+1)%nr: return adverse[focal]
            return (zeta*F*(T if focal%2 else g)) if other%2 else F
        if i in coalition:
            return own_q
        if any(role_of[j] not in (focal,(focal+1)%nr) for j in coalition):
            return 3*own_q/2
        return own_q/2
    rows=[]
    for r, xs in enumerate(roles):
        if r%2:
            rows.append({xs[0]:p})
        else:
            for z in train:
                rows.append({i:z/(1+z) for i in xs})
    def lottery(row):
        xs=list(row)
        for outcome in sets(xs):
            pr=prod(row[j] if j in outcome else 1-row[j] for j in xs)
            yield tuple(outcome),pr
    def summed_cycle(surv,cash):
        period=len(surv); survival=prod(surv)
        assert survival<1
        vals=[]
        for t in range(period):
            v=D(0); r=D(1)
            for d in range(period):
                u=(t+d)%period
                v+=r*cash[u]; r*=surv[u]
            vals.append(v/(1-survival))
        return vals
    res=[]; period=len(rows)
    true_phases=[]
    for i in range(3*k):
        truthful_rho=[]; truthful_cash=[]
        opp_rho=[]; opp_cash=[]; quit_val=[]
        for row in rows:
            L=list(lottery(row))
            truthful_rho.append(next(w for s,w in L if not s))
            truthful_cash.append(sum(w*immediate(i,s) for s,w in L if s))
            opp={j:w for j,w in row.items() if j!=i}
            L=list(lottery(opp))
            opp_rho.append(next(w for s,w in L if not s))
            opp_cash.append(sum(w*immediate(i,s) for s,w in L if s))
            quit_val.append(sum(w*immediate(i,tuple(sorted((*s,i)))) for s,w in L))
        V=summed_cycle(truthful_rho,truthful_cash)
        U=summed_cycle(opp_rho,opp_cash)
        for t,row in enumerate(rows):
            if i in row:
                assert V[t]==quit_val[t] # exact genuine active matching
            r=D(1); deviation=D(0)
            for d in range(period):
                u=(t+d)%period
                deviation=max(deviation,r*(quit_val[u]-U[u])); r*=opp_rho[u]
            res.append((U[t]+deviation-V[t],i,t))
        true_phases.append(V)
    maximum=max(res)
    assert D(0)<maximum[0]<D(1,10**48)
    # Verify that only an anchor can have positive regret.
    # The exact calculation tests every deviation phase, not just thin heads.
    assert all(e==0 for e,i,t in res if role_of[i]%2==0)
    rec={"k":k,"depth":depth,"players":3*k,"period":period,"p":str(p),
         "zeta":str(zeta),"q":str(q),"F":str(F),
         "worst_regret_decimal":format(float(maximum[0]),".10e"),
         "worst_regret_fraction":str(maximum[0]),
         "worst_actor_zero_based":maximum[1],"worst_date_zero_based":maximum[2]}
    return rec,rows,immediate,adverse

if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--emit":
        k=int(sys.argv[2]); rec,rows,reward,bad=compile_game(k)
        rec["strategy"]=[{i:str(v) for i,v in row.items()} for row in rows]
        rec["adverse_by_role"]=[str(v) for v in bad]
        rec["payoffs"]={str(sum(1<<i for i in s)):[str(reward(i,s)) for i in range(3*k)]
                        for s in sets(list(range(3*k)))}
        print(json.dumps(rec,indent=2))
    else:
        for k in (3,4):
            rec,*_=compile_game(k)
            # Emit rational worst value only via --emit to keep the ordinary output concise.
            del rec["worst_regret_fraction"]
            print(json.dumps(rec))

