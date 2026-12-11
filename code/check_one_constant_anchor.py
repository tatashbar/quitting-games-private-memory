"""One designated player with a constant quit probability (Proposition 6.16), nine and twelve players.

Usage: python3 check_one_constant_anchor.py
       python3 check_one_constant_anchor.py --emit k a          (JSON of the frozen calendar)
       python3 check_one_constant_anchor.py --certificate k a   (JSON of the bound below)
Builds the same kind of table and calendar as check_nine_twelve_player_calendars.py, with smaller
parameters (zeta = 10^-13, q = 10^-18). For k = 3, 4 and each designated player a:
  1. splits a's single row of hazard p into rows of hazard d = p/16 and one residual row with the
     same total survival, and asserts, in exact arithmetic over all players, phases, stop dates and
     Never, that the largest regret does not increase ("split_regret" <= "base_regret");
  2. sets a's hazard to d on every date of this short calendar and prints the exact largest regret
     ("frozen_regret"). This short calendar is a diagnostic only: its regret is large, and it is not
     the calendar of Proposition 6.16;
  3. evaluates the formula base + 4 B T d_N (1 + 1/funding) for a bridge of N = 10^60 rows
     ("compressed_raw_upper"). This is arithmetic on a bound whose validity rests on the coupling
     argument in the proof of Proposition 6.16; the long calendar itself is not built or evaluated.
The run takes about one minute.
"""
import json
import sys
from fractions import Fraction as D
from itertools import combinations
from math import prod

def sets(xs):
    return (s for n in range(len(xs)+1) for s in combinations(xs,n))

def compile_game(k, depth=4):
    p=D(1,10**5*k**4); zeta=D(1,10**13)
    q=D(1,10**18); theta=D(1,100); qC=q*theta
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
    assert D(0)<maximum[0]<D(2,10**87)
    # Verify that only an anchor can have positive regret.
    # The exact calculation tests every deviation phase, not just thin heads.
    assert all(e==0 for e,i,t in res if role_of[i]%2==0)
    rec={"k":k,"depth":depth,"players":3*k,"period":period,"p":str(p),
         "zeta":str(zeta),"q":str(q),"F":str(F),
         "worst_regret_decimal":format(float(maximum[0]),".10e"),
         "worst_regret_fraction":str(maximum[0]),
         "worst_actor_zero_based":maximum[1],"worst_date_zero_based":maximum[2]}
    return rec,rows,immediate,adverse


def exact_all_phase(rows, payoff, n):
    size=len(rows)
    def lottery(row):
        for s in sets(list(row)):
            yield s,prod(v if j in s else 1-v for j,v in row.items())
    def cyc(survival,cash):
        a=D(0); w=D(1)
        for s,c in zip(survival,cash):
            a+=w*c; w*=s
        assert w<1
        result=[D(0)]*size
        result[0]=a/(1-w)
        v=result[0]
        for j in range(size-1,0,-1):
            v=cash[j]+survival[j]*v
            result[j]=v
        return result
    tests=[]
    for i in range(n):
        r0=[]; a0=[]; r1=[]; a1=[]; Q=[]
        for row in rows:
            L=list(lottery(row))
            r0.append(L[0][1]); a0.append(sum(w*payoff(i,s) for s,w in L if s))
            L=list(lottery({j:v for j,v in row.items() if j!=i}))
            r1.append(L[0][1]); a1.append(sum(w*payoff(i,s) for s,w in L if s))
            Q.append(sum(w*payoff(i,tuple(sorted((*s,i)))) for s,w in L))
        V=cyc(r0,a0); U=cyc(r1,a1)
        for t in range(size):
            bonus=D(0); rho=D(1)
            for j in range(size):
                u=(t+j)%size
                bonus=max(bonus,rho*(Q[u]-U[u]))
                rho*=r1[u]
            tests.append((U[t]+bonus-V[t],i,t))
    return max(tests)

def fixed_anchor_trial(k, aix):
    rec, rows, R, _ = compile_game(k)
    anchor=3*aix+2
    i=next(j for j,row in enumerate(rows) if anchor in row)
    assert len(rows[i])==1
    p=rows[i][anchor]
    d=p/16
    survival=D(1); pure=[]
    while survival*(1-d)>=1-p:
        pure.append({anchor:d})
        survival*=1-d
    residual=1-(1-p)/survival
    assert 0<=residual<d
    if residual:
        pure.append({anchor:residual})
    assert prod(1-row[anchor] for row in pure)==1-p
    split=rows[:i]+pure+rows[i+1:]
    raw_base=D(rec["worst_regret_fraction"])
    split_max=exact_all_phase(split,R,3*k)
    assert split_max[0]<=raw_base     # zero-loss pure bridge stretching, exact
    frozen=[{**row,anchor:d} for row in split]
    assert all(row[anchor]==d for row in frozen)
    bound=exact_all_phase(frozen,R,3*k)
    return {"k":k,"fixed_anchor_index":aix,"player_index":anchor,"period":len(split),
            "split_bridge_dates":len(pure),"d":str(d),"residual_present":bool(residual),
            "base_regret":float(raw_base),"split_regret":float(split_max[0]),
            "frozen_regret":float(bound[0]),"max_player":bound[1],"max_date":bound[2]},frozen,R,bound


def compressed_certificate(k,aix,N=10**60):
    rec,rows,R,bad=compile_game(k)
    p=D(rec["p"]); zeta=D(rec["zeta"]); F=D(rec["F"])
    B=max(D(1),F,zeta*F*(k*k+2),*(abs(v) for v in bad))
    funded=zeta/(1+zeta)
    base=D(rec["worst_regret_fraction"])
    # Let d denote the unique root (1-d)^N=1-p, d in (0,p).
    # Arithmetic bound from p=d*sum_j(1-d)^j≥Nd(1-p).
    upper_d=p/(N*(1-p))
    # Per-cycle changed date count ≤ original period, because the N bridge
    # rows are exactly split with d and aggregate p. Only OTHER dates change.
    eps_bound=base+4*B*len(rows)*upper_d*(1+1/funded)
    assert eps_bound<D(1,10**38)
    row0=next(j for j,row in enumerate(rows) if (3*aix+2) in row)
    return {"k":k,"anchor_index":aix,"player_index":3*aix+2,
            "N":N,"length":len(rows)-1+N,"p":str(p),
            "q":rec["q"],"funding":str(funded),
            "root_hazard":"d=1−(1−p)^(1/N)",
            "raw_regret_upper_decimal":float(eps_bound),
            "raw_regret_upper_exact":str(eps_bound),
            "replace_macro_row":row0,
            "offbridge_other_probabilities":[{j:str(v) for j,v in row.items()} for row in rows],
            "scale_B_exact":str(B)}

if __name__=="__main__":
    if len(sys.argv)==4 and sys.argv[1]=="--certificate":
        print(json.dumps(compressed_certificate(*map(int,sys.argv[2:])),indent=2))
    elif len(sys.argv)==4 and sys.argv[1]=="--emit":
        k,aix=map(int,sys.argv[2:])
        rec,rows,reward,worst=fixed_anchor_trial(k,aix)
        rec["exact_worst_regret"]=str(worst[0])
        rec["probabilities"]=[{j:str(v) for j,v in row.items()} for row in rows]
        rec["payoffs"]={str(sum(1<<i for i in s)):[str(reward(i,s)) for i in range(3*k)]
                        for s in sets(list(range(3*k)))}
        print(json.dumps(rec,indent=2))
    else:
        for k in (3,4):
            for i in range(k):
                rec,*_=fixed_anchor_trial(k,i)
                cert=compressed_certificate(k,i)
                rec["frozen_regret_per_F"]=rec["frozen_regret"]/10**12
                rec["compressed_raw_upper"]=cert["raw_regret_upper_decimal"]
                print(json.dumps(rec))

