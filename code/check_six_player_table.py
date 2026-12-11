"""Exact checks of the literal six-player payoff table (Section 9 and Appendix B of the paper).

Usage: python3 check_six_player_table.py [--payoffs]
Roles in code: A, C1, B, C2 (players 0,1 = A; 2 = C1; 3,4 = B; 5 = C2). The pairs A and B are the
two quitting pairs. The program rebuilds the table from its parameters (Z = 1/100, P = 1/3,
favourite payoff 64, q = 10^-10), asserts that it equals moderate_two_anchor_payoffs.json, and
checks with Fractions: the sign pattern of the singleton matrix; the 199 stored rational duals of
moderate_two_anchor_cap_duals.json (mixed-row cap K = 140); positivity of the inverse singleton
matrices; the weak-support exclusions; the paid weighted scores; the nonsingular principal minors
(diffuse condition) and the shooting determinant. With --payoffs it prints the table as JSON.
The option --generate needs a module that is not included (it proposed the duals); the stored
duals are only checked, not produced. The theorems themselves rest on the written proofs.
"""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
from sys import argv
import json
from check_seven_player_center import gauss,dot

Z=F(1,100); P=F(1,3); FAV=F(64); Q=F(1,10**10)

def center(q=Q):
    r=FAV;z=Z;p=P; b0=(1+z)**-2
    hh=3*p+(1-p)*b0
    ll=(1-p)*(2+p)*b0/p-1/(p*r)
    M0=[[F(-1,2),-ll*z*r,r,z*r],
        [r,F(0),-hh*r,6*z*r],
        [r,z*r,F(-1,2),-ll*z*r],
        [-hh*r,6*z*r,r,F(0)]]
    beta0=[b0,1-p,b0,1-p];solo0=[2*z*b0,p,2*z*b0,p]
    k=1+q;gamma=q/k
    b=(1+k*z)**-2; j=b*z*z/(1-gamma*gamma)
    bs=[b,1-p,b,1-p];ms=[j,0,j,0];ss=[1-x-y for x,y in zip(bs,ms)]
    db=-2*k*(1+k*z)**-3; dj=(db*z*z+2*b*z)/(1-gamma*gamma)
    bd=[db,-1,db,-1];jd=[dj,0,dj,0];sd=[-u-v for u,v in zip(bd,jd)]
    M=[row[:] for row in M0];D=[]
    for i in range(4):
        x0=z if i%2==0 else F(0);x=k*x0;qi=q if i%2==0 else q/100
        d=[k*F(i==h and i%2==0) for h in range(4)]
        for l in range(1,4):
            h=(i+l)%4
            y=(x0-M0[i][h]*solo0[h])/beta0[h]
            assert y>0 if l<3 else y==0
            m=qi*F(1 if l==1 else 3,2)
            M[i][h]=(x-bs[h]*y-m*ms[h])/ss[h]
            d=[u/bs[h] for u in d]
            d[h]+=(-M[i][h]*sd[h]-m*jd[h]-y*bd[h])/bs[h]
            x0=x=y
        assert x==0
        D.append(d)
    det,_=gauss(D)
    assert det
    return M,det

def cap_systems(M,q):
    seen=set()
    for cnt in product((0,1,2),(0,1),(0,1,2),(0,1)):
        if sum(cnt)<2:continue
        S=[i for i in range(4) if cnt[i]]
        T=[row[:] for row in M]
        for i in (0,2):
            if cnt[i]==1:T[i][i]=F(0)
        for k in range(len(S)+1):
            for H in combinations(S,k):
                A=[];b=[]
                for i in S:
                    if any(j!=i and j!=(i+1)%4 for j in H):
                        a=q if i%2==0 else q/100
                        A.append([T[i][j]-a for j in S]);b.append(F(0))
                    elif all(j==i or j==(i+1)%4 for j in S):
                        A.append([-T[i][j] for j in S]);b.append(max(1,max(M[i])))
                for k,j in enumerate(S):
                    val=-1 if j in H else 1
                    A.append([F(val if i==k else 0) for i in range(len(S))]);b.append(F(val*cnt[j]))
                key=(tuple(map(tuple,A)),tuple(b))
                if key not in seen:
                    seen.add(key)
                    yield A,b,len(S)

DUALS=Path(__file__).with_name("moderate_two_anchor_cap_duals.json")
TABLE=Path(__file__).with_name("moderate_two_anchor_payoffs.json")

def cap_check(M,q,K):
    records=json.loads(DUALS.read_text())
    Qs=list(cap_systems(M,q))
    assert len(records)==len(Qs)
    for (A,b,k),(kind,entries) in zip(Qs,records):
        y=[F(0)]*len(b)
        for index,val in entries:y[index]=F(val)
        assert all(t>=0 for t in y)
        cols=[[A[i][j] for i in range(len(b))] for j in range(k)]
        if kind=="cap":
            assert all(dot(a,y)>=1 for a in cols) and dot(b,y)<=K
        else:
            assert kind=="empty"
            assert all(dot(a,y)>=0 for a in cols) and dot(b,y)<0
    return len(Qs)

def generate():
    from verify_moderate_paid_examples import propose_dual
    M,_=center();K=F(140)
    out=[]
    for A,b,k in cap_systems(M,Q):
        kind,y=propose_dual(A,b,k,K)
        out.append([kind,[(i,str(u)) for i,u in enumerate(y) if u]])
    print(json.dumps(out,separators=(",",":")))

ROLES=(0,0,1,2,2,3)

def payoff(M,q,i,J):
    g=ROLES[i];qi=q if g%2==0 else q/100
    if not J:return F(-1)
    if i in J:return F(0) if len(J)==1 else qi
    if len(J)==1:
        h=ROLES[J[0]]
        return F(-1) if h==g else M[g][h]
    favor=any(ROLES[j] not in (g,(g+1)%4) for j in J)
    return qi*F(3 if favor else 1,2)

def payoff_data():
    M,_=center()
    ans={}
    for mask in range(1<<len(ROLES)):
        J=tuple(j for j in range(len(ROLES)) if mask&(1<<j))
        ans[str(mask)]=[str(payoff(M,Q,i,J)) for i in range(len(ROLES))]
    return ans

def payoffs():
    print(json.dumps(payoff_data(),sort_keys=True,indent=1))

def check():
    M,det=center();q=Q;K=F(140)
    assert json.loads(TABLE.read_text())==payoff_data()
    assert all(M[i][(i+1)%4]<-q for i in range(4))
    assert all(M[i][(i+k)%4]>q for i in range(4) for k in (2,3))
    nc=cap_check(M,q,K)
    f=((1+K/6)**6-1-K)/K
    E=q*(1+f/2)
    inv=None
    for cA,cB in product((1,2),repeat=2):
        T=[row[:] for row in M]
        if cA==1:T[0][0]=F(0)
        if cB==1:T[2][2]=F(0)
        V=[list(x) for x in zip(*[gauss(T,[F(i==j) for i in range(4)])[1] for j in range(4)])]
        assert min(min(row) for row in V)>0 # no-common-zero for recurrent partial pairs too
        if cA==2 and cB==2:inv=V
    assert inv
    V=[sum(inv[i][j] for i in range(4)) for j in range(4)]
    assert E*sum(V)<1 # full support excluded even weak tags
    # Three-role A,C1,B exclusion, other one symmetric.
    for a,c,b in ((0,1,2),(2,3,0)):
        F1=M[b][a];g=M[b][c]; F2=M[a][b];ell=-M[a][c]
        d=max(1/(2*F1),ell/g)
        assert F2-d/2>0
        bshare=(1+d)*E/(F2-d/2)
        assert bshare+(bshare/2+E)/min(F1,g)<1
    # No-A or no-B C anchored masks solved via literal priority signs above.
    # q higher terms can be charged to whole h by AMGM; paid C1+B only.
    W=list(map(F,(".001",".7","1","1.08"))) # pure C1 excepted
    paid=[]
    for w,c,b in ((W,1,2),(W[2:]+W[:2],3,0)):
        s=[dot(w,[M[i][j] for i in range(4)]) for j in range(4)]
        give=F(3,2)*q*sum(w)*f
        assert all(s[j]+give<0 for j in range(4) if j!=c)
        assert s[c]>0
        gb=M[b][c];p1=F(1,2)/gb
        assert gb>E
        margin=-(s[b]+s[c]*p1)*(1-E/gb)/(1+p1)-s[c]*E/gb-give
        assert margin>0
        paid.append(margin)
    for i in (0,2):
        u=min(inv[i][j]/V[j] for j in range(4))/2
        w=[inv[i][j]-u*V[j] for j in range(4)]
        assert u>F(3,2)*q*sum(w)*f
    assert q/2*((1+K/4)**4-1)<F(1,2)
    dcount=0
    for cnt in product((0,1,2),(0,1),(0,1,2),(0,1)):
        if sum(cnt)<2:continue
        ix=[i for i in range(4) if cnt[i]]
        T=[row[:] for row in M]
        for i in (0,2):
            if cnt[i]==1:T[i][i]=F(0)
        assert gauss([[T[i][j] for j in ix] for i in ix])[0]
        dcount+=1
    for a,b in ((1,2),(3,0)):
        loss=-2*M[a][b]-(q/200)*Z
        assert q/(1+q)*loss/(1+Z)>q/50
    print("PASS moderate two anchors, F",FAV,"p",P,"q",Q,"cap",K,"duals",nc,
        "diffuse",dcount,"two distinct anchor-paid reserves",[float(x) for x in paid],
        "shooting det",float(det),"max payoff",float(max(abs(v) for row in M for v in row)))

if __name__=="__main__":
    if "--generate" in argv:generate()
    elif "--payoffs" in argv:payoffs()
    else:check()
