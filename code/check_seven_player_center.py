"""Exact rational checks for a seven-player variant with three paid named pairs and one
designated player (roles 0, 1, 2 named pairs, role 3 designated).

Usage: python3 check_seven_player_center.py
Checks with Fractions the sign pattern of its singleton matrix, vertex and dual bounds for the
linear cones, principal determinants, and the matching determinant at q = 0 and q = 10^-150.
This variant is not discussed in the paper. The file also provides the exact Gaussian elimination
(gauss) and dot product used by check_six_player_table.py.
"""
from fractions import Fraction as F
from itertools import combinations, product

ROLES = range(4)
Z = list(map(F, ("0.02726915", "0.02044616", "0.01172259")))
H_C = F("0.01518127")
PORTS = [[F(a), F(b)] for a,b in
         (("4.32131629", "0.0406038154"),
          ("0.0282482836", "0.00486625357"),
          ("0.0714063129", "0.0493191007"),
          ("0.627079505", "0.00100647562"))]
WEIGHT = list(map(F, ("0.0009926813","0.966208506","0.000001","0.032797813")))
ABSENT = [list(map(F,s)) for s in (
    ("0.0014","0.6924","0.3062","0.0000001"),
    ("0.0000001","0.0000001","0.92193","0.07807"),
    ("0.06854","0.0000001","0.69007","0.24139"))]
PRIO = [[(2,-1),(1,1),(3,-1)],[(0,-1),(3,-1),(2,1)],
        [(0,-1),(1,-1),(3,1)],[(1,-1),(0,1),(2,-1)]]
Q_LITERAL=F(1,10**150)

def gauss(A,b=None):
    n=len(A)
    A=[list(map(F,row)) + ([] if b is None else [F(b[k])]) for k,row in enumerate(A)]
    det=F(1)
    for j in range(n):
        t=next((k for k in range(j,n) if A[k][j]),None)
        if t is None:return F(0), None
        if t!=j:A[t],A[j]=A[j],A[t]; det=-det
        pivot=A[j][j];det*=pivot
        A[j]=[v/pivot for v in A[j]]
        for k in range(n):
            if k==j:continue
            coef=A[k][j]
            A[k]=[v-coef*w for v,w in zip(A[k],A[j])]
    return det,None if b is None else [row[-1] for row in A]

def dot(a,b):return sum(x*y for x,y in zip(a,b))

def vertices(rows,n):
    rows=rows+[[F(-int(i==j)) for i in range(n)] for j in range(n)]
    out=[]
    for ix in combinations(range(len(rows)),n-1):
        _,x=gauss([[F(1)]*n]+[rows[i] for i in ix],[1]+[0]*(n-1))
        if x is not None and all(dot(row,x)<=0 for row in rows):
            out.append(tuple(x))
    return set(out)

def closest_positive(P,n):
    return bool(P) and all(max(x[i] for x in P)>0 for i in range(n))

def dominance_dual(A,k,r,limit=None):
    """Nonnegative L with L A >= r, plus exact rational l1 bound."""
    m=len(A)
    assert m
    normals=[[A[i][j] for i in range(m)] for j in range(k)]
    normals+=[[F(int(i==j)) for i in range(m)] for j in range(m)]
    rhs=list(r)+[F(0)]*m
    costs=[]
    for ix in combinations(range(k+m),m):
        _,x=gauss([normals[i] for i in ix],[rhs[i] for i in ix])
        if x is not None and all(dot(n,x)>=v for n,v in zip(normals,rhs)):
            cost=sum(x)
            if limit is not None and cost<limit:return cost
            costs.append(cost)
    return min(costs) if costs else None

def forced_coordinate_dual(A,k,limit=None):
    """Return j,Lambda such that A*u<=t, u>=0 implies u_j<=Lambda*t."""
    for j in range(k):
        L=dominance_dual(A,k,[F(int(i==j)) for i in range(k)],limit)
        if L is not None and (limit is None or L<limit):return j,L
    raise AssertionError(("no rational dual",A))

def moments(q):
    gamma=q/(1+q)
    beta=[(1+(1+q)*z)**-2 for z in Z]+[1-H_C]
    pair=[b*z*z/(1-gamma*gamma) for b,z in zip(beta,Z)]+[F(0)]
    mass=[1-b-c for b,c in zip(beta,pair)]
    bd=[-2*(1+q)*(1+(1+q)*z)**-3 for z in Z]+[F(-1)]
    jd=[(a*z*z+2*b*z)/(1-gamma*gamma)
        for a,b,z in zip(bd,beta,Z)]+[F(0)]
    sd=[-a-b for a,b in zip(bd,jd)]
    return beta,pair,mass,bd,jd,sd

def multi(i,j,q):
    s=dict(PRIO[i])[j]
    qi=q if i<3 else q/100
    return qi*(1-F(s,2))

def center(q=F(0)):
    beta,pair,mass,*_=moments(q)
    M=[[F(0) for _ in ROLES] for _ in ROLES]
    for i in ROLES:
        M[i][i]=F(-1,2) if i<3 else F(0)
        V=[(1+q)*Z[i] if i<3 else F(0)]+PORTS[i]+[F(0)]
        for k in range(3):
            j=(i+k+1)%4
            M[i][j]=(V[k]-beta[j]*V[k+1]-multi(i,j,q)*pair[j])/mass[j]
    return M

def match_det(M,q):
    beta,pair,mass,bd,jd,sd=moments(q)
    D=[]
    for i in ROLES:
        x=(1+q)*Z[i] if i<3 else F(0)
        d=[(1+q)*F(j==i and i<3) for j in ROLES]
        for k in range(3):
            j=(i+k+1)%4
            x=(x-M[i][j]*mass[j]-multi(i,j,q)*pair[j])/beta[j]
            d=[v/beta[j] for v in d]
            d[j]+=(-M[i][j]*sd[j]-multi(i,j,q)*jd[j]-x*bd[j])/beta[j]
        assert x==0
        D.append(d)
    return gauss(D)[0]

def check():
    M=center()
    for i in ROLES:
        for j,s in PRIO[i]: assert s*M[i][j]<0
    singleton_score=[dot(WEIGHT,[M[i][j] for i in ROLES]) for j in ROLES]
    assert max(singleton_score[:3])<0
    paid=-max(singleton_score[:3]); sets=0; paiddual=F(0)
    for n in range(1,4):
        for P in combinations(range(3),n):
            S=P+(3,)
            T=[[M[i][j] for j in S] for i in S]
            V=vertices(T,len(S))
            if 0 not in S:
                assert all(M[3][j]>0 for j in S if j!=3)
                continue
            if len(S)==4:
                assert not V
                d=dominance_dual(T,len(S),[F(1)]*len(S))
                assert d is not None
                paiddual=max(paiddual,d)
                continue
            assert closest_positive(V,len(S));sets+=1
            paid=min(paid,min(-dot(x,[singleton_score[j] for j in S]) for x in V))
            d=dominance_dual(T,len(S),[singleton_score[j]+F(".005") for j in S])
            assert d is not None
            paiddual=max(paiddual,d)
    assert paid>F("0.005") and paiddual<1000
    absmins=[]
    for omitted,w in enumerate(ABSENT):
        margin=min(-dot(w,[M[i][j] for i in ROLES]) for j in ROLES if j!=omitted)
        assert margin>F("0.1");absmins.append(margin)
    cones=0; diff=0; min_det=None; dualmax=F(0)
    for counts in product((0,1,2),(0,1,2),(0,1,2),(0,1)):
        if sum(counts)<2:continue
        S=[i for i in ROLES if counts[i]]
        T=[row.copy() for row in M]
        for i in range(3):
            if counts[i]==1:T[i][i]=F(0)
        det,_=gauss([[T[i][j] for j in S] for i in S])
        assert det
        min_det=abs(det) if min_det is None else min(min_det,abs(det));diff+=1
        for k in range(1,len(S)+1):
            for H in combinations(S,k):
                G=[]
                for i in S:
                    earlier=[]
                    for j,s in PRIO[i]:
                        if j in H and all(e==s for e in earlier):
                            G.append((i,s));break
                        if j in S:earlier.append(s)
                    else:
                        if all(M[i][j]<0 for j in S if j!=i):
                            G.append((i,1))
                A=[[-s*T[i][j] for j in H] for i,s in G]
                V=vertices(A,k)
                assert not closest_positive(V,k),(counts,H,G,V)
                _,dual=forced_coordinate_dual(A,k)
                dualmax=max(dualmax,dual)
                cones+=1
    det=match_det(M,F(0)); assert det
    MM=center(Q_LITERAL)
    err=max(abs(M[i][j]-MM[i][j]) for i in ROLES for j in ROLES)
    assert err<2000*Q_LITERAL
    assert max(abs(u) for row in MM for u in row)<200
    for i in ROLES:
        for j,s in PRIO[i]:assert s*MM[i][j]<-Q_LITERAL
    assert dualmax<23
    detlit=match_det(MM,Q_LITERAL); assert detlit
    assert 23*(F(200,25000)+F(4*200,10**5)+2001*4*Q_LITERAL*10**15)<F(1,2)
    assert 100000*10**15==10**20
    err_h=1000*Q_LITERAL*10**120+2001*Q_LITERAL
    assert err_h*paiddual< F("0.0001")
    assert err_h+err_h*paiddual<F("0.001")
    frozen=[dot(ABSENT[2],[MM[i][j] for i in ROLES]) for j in ROLES]
    assert all(frozen[j]<F("-2.48") for j in (0,1,3))
    assert frozen[2]<13
    assert MM[0][2]>185 and MM[0][3]>F("2.6")
    assert (MM[0][2]-err_h)/(F(1,2)+err_h)>100
    print("PASS rational M",[[round(float(v),8) for v in row] for row in M])
    print("mixed paid",float(paid),"retained C masks",sets,
          "absent",[float(v) for v in absmins])
    print("top-odds cones",cones,"diffuse determinants",diff,"min",float(min_det),
          "matching Jacobian determinant",float(det))
    print("largest forced-coordinate rational dual sum",float(dualmax))
    print("literal q=10^-150 matching determinant",float(detlit),
          "paid dual",float(paiddual),"mixed odds cap 10^20")

if __name__=="__main__":check()
