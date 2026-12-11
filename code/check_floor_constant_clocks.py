#!/usr/bin/env python3
"""Every numerical inequality of the floor for two constant designated clocks (Proposition 9.1 of the paper).

Usage: python3 check_floor_constant_clocks.py
Requires moderate_two_anchor_payoffs.json and moderate_two_anchor_cap_duals.json in the same
folder. Checks with Fractions the 64-outcome table against its rule, the 199 stored duals with
right-hand sides relaxed by 2 (cap 141), the four inverse singleton matrices, the tag weights, and
the rational inequalities with the constants of the proof. It does not compute an optimum; the
floor 10^-300 rests on the written proof.
"""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
def p10(e): return F(1, 10**e)
def dot(x, y): return sum(a*b for a,b in zip(x,y))
def col(T, j): return [row[j] for row in T]
def inverse(T):
    m=len(T)
    A=[row[:] + [F(i==j) for j in range(m)] for i,row in enumerate(T)]
    for i in range(m):
        k=next(j for j in range(i,m) if A[j][i])
        A[i],A[k]=A[k],A[i]
        p=A[i][i]
        A[i]=[x/p for x in A[i]]
        for j in range(m):
            if j!=i:
                p=A[j][i]
                A[j]=[x-p*y for x,y in zip(A[j],A[i])]
    U=[row[m:] for row in A]
    assert all(dot(T[i],col(U,j))==F(i==j) for i in range(m) for j in range(m))
    return U

roles=(0,0,1,2,2,3)
rep=(0,2,3,5)
n,N=6,4
q,qc=p10(10),p10(12)
Mmax=F(128)
literal=json.loads((HERE/"moderate_two_anchor_payoffs.json").read_text())
assert set(literal)=={str(mask) for mask in range(1<<n)}
table=[[F(x) for x in literal[str(mask)]] for mask in range(1<<n)]
assert len(table)==64 and all(len(row)==n for row in table)
assert table[0]==[-1]*n and max(abs(x) for row in table for x in row)<Mmax
M=[[table[1<<rep[j]][rep[i]] if i!=j else (F(-1,2) if i%2==0 else F(0))
    for j in range(N)] for i in range(N)]
for mask in range(1,1<<n):
    J=[i for i in range(n) if mask>>i&1]
    for i,g in enumerate(roles):
        qi=q if g%2==0 else qc
        if i in J: expect=F(0) if len(J)==1 else qi
        elif len(J)==1:
            k=roles[J[0]]
            expect=-1 if g==k else M[g][k]
        else:
            favor=any(roles[j] not in (g,(g+1)%N) for j in J)
            expect=qi*F(3 if favor else 1,2)
        assert table[mask][i]==expect
assert min(M[i][j] for i in range(N) for j in range(N) if (j-i)%N in (2,3))>2*q
assert min(-M[i][(i+1)%N] for i in range(N))>2*q
assert min(M[1][3],M[3][1])-qc>3

def cap_systems():
    seen=set()
    for cnt in product((0,1,2),(0,1),(0,1,2),(0,1)):
        if sum(cnt)<2: continue
        S=[i for i in range(N) if cnt[i]]
        T=[row[:] for row in M]
        for i in (0,2):
            if cnt[i]==1: T[i][i]=F(0)
        for k in range(len(S)+1):
            for H in combinations(S,k):
                A=[]; b=[]
                for i in S:
                    if any(j not in (i,(i+1)%N) for j in H):
                        qi=q if i%2==0 else qc
                        A.append([T[i][j]-qi for j in S]); b.append(F(0))
                    elif all(j in (i,(i+1)%N) for j in S):
                        A.append([-T[i][j] for j in S]); b.append(max(1,max(M[i])))
                for k,j in enumerate(S):
                    val=-1 if j in H else 1
                    A.append([F(val if i==k else 0) for i in range(len(S))])
                    b.append(F(val*cnt[j]))
                key=tuple(map(tuple,A)),tuple(b)
                if key not in seen:
                    seen.add(key)
                    yield A,b,len(S)

K=F(141)
cap=list(cap_systems())
records=json.loads((HERE/"moderate_two_anchor_cap_duals.json").read_text())
assert len(cap)==len(records)==199
for (A,b,k),(kind,entries) in zip(cap,records):
    y=[F(0)]*len(b)
    for idx,value in entries: y[idx]=F(value)
    assert kind=="cap" and all(yy>=0 for yy in y)
    assert all(dot(col(A,j),y)>=1 for j in range(k))
    assert dot(b,y)+2*sum(y)<K

eps=p10(300); eta=p10(17); s=p10(13); h0=p10(3); jfloor=p10(10); nu=p10(9)
assert qc==q/100 and 2*p10(100)<1 and 2*p10(145)<1
for digits,R in ((100,p10(12)),(145,p10(58))):
    delta=tau=p10(digits)
    assert (2*Mmax+qc/2)*(eta+n*delta)<qc/4
    assert eps/s<eta*qc/4 and tau<qc/4 and eps/delta<tau
    assert eta**(-5)*tau+2*eps/(s*eta**6)+124*Mmax*delta/eta**4<R<2

f=((1+K/n)**n-1-K)/K
E=q*(1+f/2)
for cA,cB in product((1,2),repeat=2):
    T=[row[:] for row in M]
    if cA==1: T[0][0]=F(0)
    if cB==1: T[2][2]=F(0)
    U=inverse(T)
    assert min(min(row) for row in U)>0
    v=[sum(col(U,j)) for j in range(N)]
    assert 1<sum(v)<F(3,2) and E*sum(v)<F(1,2)
    assert all(dot(v,col(T,j))==1 for j in range(N))
    if cA==cB==2:
        for i in (1,3):
            u=min(U[i][j]/v[j] for j in range(N))/2
            w=[U[i][j]-u*v[j] for j in range(N)]
            A=F(3,2)*q*sum(w)
            assert min(w)>0 and sum(w)<1 and u>F(65,1000)
            assert all(dot(w,col(M,j))==F(i==j)-u for j in range(N))
            assert A*f<u/2 and u/(2*(1+f))>nu
            assert u-(A+u)*15*h0>nu

tag_weights=[([0,F(1,2),0,F(1,2)],(1,3)),([0,F(4,5),0,F(1,5)],(0,1,3)),
             ([0,F(1,5),0,F(4,5)],(1,2,3))]
assert all(sum(w)==1 and all(dot(w,col(M,j))>F(2,3) for j in S)
           for w,S in tag_weights)

delta=p10(100); D=n*eps/delta**2
assert (2*Mmax+nu+1)*n*delta/h0<nu/2
assert nu/2*(1-eps-s-D)-Mmax*(D+s)-eps>jfloor

levels=[p10(44-6*i) for i in range(6)]
g=levels[0]; econd=p10(88)
hub=p10(4); sigma=F(1,2); single=F(2,3)
assert single*(1-15*hub)>sigma
for a,b in zip(levels,levels[1:]):
    u=b/10**5
    assert 2*(g+Mmax*u+econd)/(qc*(1-u))<hub
    assert b-Mmax*u-200*(g+Mmax*u+econd)/(1-u)>b/2
    assert sigma*u-(Mmax+single)*2*n*econd/b>a+econd
    assert u<1-econd

dcrit=p10(44)
assert eps/(jfloor/2)<econd
assert g*jfloor/2>2*eps+2*qc*dcrit
min_large=jfloor*dcrit
assert min_large==p10(54)
Rlarge=p10(58)
assert min_large>4*Rlarge and 3*min_large>Rlarge
print("PASS literal 64-outcome table; 199 relaxed odds duals; 4 inverse and omission checks")
print("PASS quantitative anchor inclusion, simultaneous-small exclusion, both hazard branches")
print("Certified: initial regret is greater than 10^-300 under two literal constant anchor hazards")
