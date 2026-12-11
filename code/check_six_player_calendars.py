"""Periodic calendars at the literal six-player table (first three rows of Table 1).

Usage: python3 check_six_player_calendars.py [depth ...]   (default depths 1 2 3)
For each depth k it builds the periodic calendar of 2k + 2 dates and, in exact arithmetic, for
every player and every starting date compares the honest value with never quitting and with
quitting at each date of one period (later stop dates give the same gain times a smaller
probability of reaching them). It asserts that the largest regret is below 100 q^k.
"""
from fractions import Fraction as F
from itertools import product
from sys import argv
from check_six_player_table import P,Q,Z,ROLES,center,payoff

def calendar(depth):
    u=[Z];gamma=Q/(1+Q)
    for _ in range(1,depth):u.append(gamma*u[-1]/(1+u[-1]))
    out=[]
    for i in (0,3):
        for z in reversed(u):
            p=[F(0)]*6
            p[i]=p[i+1]=z/(1+z)
            out.append(p)
        p=[F(0)]*6
        p[i+2]=P
        out.append(p)
    return out

def row(M,i,p,dev=None):
    x=p[:]
    if dev is not None:x[i]=F(dev)
    support=[j for j,q in enumerate(x) if q]
    value=F(0);survive=F(1)
    for B in product((0,1),repeat=len(support)):
        J=tuple(j for j,b in zip(support,B) if b)
        w=F(1)
        for j,b in zip(support,B):w*=x[j] if b else 1-x[j]
        if J:value+=w*payoff(M,Q,i,J)
        else:survive=w
    return value,survive

def forever(rows,t):
    v=F(0);S=F(1)
    for k in range(len(rows)):
        a,b=rows[(t+k)%len(rows)];v+=S*a;S*=b
    assert S<1
    return v/(1-S)

def regret(M,cal):
    w=F(0);idx=None
    for i in range(len(ROLES)):
        honest=[row(M,i,p) for p in cal]
        wait=[row(M,i,p,0) for p in cal]
        quit=[row(M,i,p,1)[0] for p in cal]
        for t in range(len(cal)):
            best=forever(wait,t);S=F(1);v=F(0)
            for k in range(len(cal)):
                j=(t+k)%len(cal)
                best=max(best,v+S*quit[j])
                a,b=wait[j];v+=S*a;S*=b
            loss=best-forever(honest,t)
            if loss>w:w,idx=loss,(i,t)
    return w,idx

if __name__=="__main__":
    M,_=center()
    for depth in (map(int,argv[1:]) if len(argv)>1 else (1,2,3)):
        cal=calendar(depth);value,at=regret(M,cal)
        assert value<100*Q**depth
        print("period",len(cal),"regret",float(value),"ratio to q^depth",float(value/Q**depth),"max at",at)
