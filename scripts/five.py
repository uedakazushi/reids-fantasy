"""Exact checks for thm:five, prop:five-location and cor:five-simple. Run with Python 3."""
from fractions import Fraction

def q(x):
    return Fraction(str(x))

def below_length(y, n):
    """y < n^(1/3) - n^(-1/3), by a strictly increasing cubic."""
    return y**3 + 3*y < n - Fraction(1, n)

def f(a, b, d):
    return 2/a + 2/b + (a*a+b*b+d*d)/(a*b*d)

def g(a, b, d):
    assert a >= b > 0
    if d < a-b:
        return 4/(a-d)+2/d
    if d > a+b:
        return 4/b + 4/(d-b) - 2/d
    return f(a,b,d)

m = 1099
# Refine the upper bound on L only for the four lower bounds on side lengths.
low, high = q(10.22276), q(10.22277)
assert below_length(low,m) and not below_length(high,m)
for n, a in [(13,2.369),(16,2.539),(3,1.44),(52,3.75)]:
    assert below_length(high*q(a),m*n)
assert q(2.98)**2 <= q(2.369)*q(3.75)

rows = [
    (2.369,1.44,2.539,1,9.45),
    (2.369,1,2.539,1.44,9.72),
    (3.75,1,2.539,1,9.67),
    (2.369,1,2.539,1,10.14),
    (2.539,2.369,1,1,10.21),
]
for i,row in enumerate(rows):
    a,b,c,e,limit = map(q,row)
    start = q(1.32 if i==4 else 1)
    ends = {start,a-b,a+b,c-e,c+e}
    if i==3:
        ends.remove(a-b)
        ends.add(q(1.98))
    values = []
    for d in sorted(x for x in ends if x>=start):
        beta = max(b,q(2.98)-d) if i==3 else b
        values.append(g(a,beta,d)+g(c,e,d))
    assert max(values) < limit
    print(f'row {i+1}: max < {limit}')

D,A,B = map(q,[1.32,2.369,2.539])
assert (A+B+D)**2/(A*B)<q(6.45)
assert below_length(q(6.45),13*16*4)
assert below_length(high*D,m*3)
assert below_length(high*q(4.28),m*13*9)
for d in [q(1),D]:
    w = 4/(q(3.22)-2/d)
    assert w+d/4 < q(3.54) and w+d < q(4.28)
    assert w+q(2.25)*d<q(5.53) and w+3*d<q(6.31)

upper=q(10.23)
u=q(3.54)
individual=upper*(u+2*D)**2/u
assert (A+2*D)**2/A <= (u+2*D)**2/u
assert (individual+q(0.05))**3 < m*13*100
assert q(5.53)+D**2/A < q(6.27)
assert q(6.31)+D**2/B < q(7.02)
pair=upper**2*q(6.28)*q(7.03)
assert upper**2*q(6.27)*q(7.02)+q(0.1)*individual+q(0.05)**2 < pair
assert pair**3 < m*m*13*16*400

T=q(4.45)
assert T**3 - 2*T < 80
for k in (1,2):
    for l in (1,2):
        for s in range(10):
            for t in range(10):
                if s*t>19:
                    continue
                loss = Fraction(2*(13*k*k+16*l*l)+4+2*s*t+2*s*l+2*t*k,k*l)+2
                assert 208-loss >= 81
print('Remaining estimates and trace bounds OK')

# Proposition prop:five-location. Test endpoints with nonzero intersections
# imposed only on the five edges of the decomposition.
assert below_length(high*q(1.26),2*m)
for row in [(3.75,1.26,2.539,1.26,1.26,8.15),
            (3.75,2.539,1.26,1.26,1.26,8.72),
            (2.539,2.369,1.44,1,1,10.03)]:
    a,b,c,e,start,limit=map(q,row)
    ends={start,a-b,a+b,c-e,c+e}
    assert max(g(a,b,d)+g(c,e,d) for d in ends if d>=start)<limit

a,b,d=map(q,[2.36959,2.53996,1.30445])
assert below_length(high*a,m*13) and below_length(high*b,m*16)
for d0,limit in [(d,q(10.22275)),(D,q(10.21))]:
    assert g(b,a,d0)+g(q(1),q(1),d0)<limit
t=(a+b+d)**2/(a*b)-2
assert below_length((high*d*t)**2,(m*186)**2)
h=q(4.28)
assert upper*D-2-4*D/h-D**2/h**2<q(10.2)
assert q(10.2)**3-2*q(10.2)<m

def second_pairing(a,b,eps):
    """Compute Q(x0,N M x2) in the formal generators v,w,y,z,x."""
    p,r=13*eps,16*eps
    yz=(-eps-p*(1-2*a)-r*(1-2*b))//4
    gram=[[0,0,1,a,1],[0,0,b,1,1],[-1,-b,0,yz,0],
          [-a,-1,-yz,0,0],[-1,-1,0,0,0]]
    def pair(i,u):
        return sum(x*y for x,y in zip(gram[i],u))
    def act(u,i,j,n):
        v=u.copy()
        v[j]-=2*pair(i,u)
        v[i]+=2*pair(j,u)-n*pair(i,u)
        return v
    x0=[p,0,-2,0,1]
    x2=[0,-r,0,-2,1]
    assert sum(x*pair(i,x2) for i,x in enumerate(x0))==-eps
    u=act(act(x2,0,2,p),1,3,r)
    return sum(x*pair(i,u) for i,x in enumerate(x0))

for eps in (-1,1):
    cases={}
    for a in range(-3,6,2):
        for b in range(-4,6):
            if abs((1-2*a)*(1-2*b))>19:
                continue
            j=second_pairing(a,b,eps)
            assert j==-2*eps*(2*a*b-1+26*a*a*(2*b-1)+32*b*b*(2*a-1)-58*a*b)
            if abs(j)<186:
                cases[a,b]=j*eps
    assert cases=={(-1,0):54,(-1,1):30,(1,-1):-18,(1,0):54,(1,1):-2}
print('Five-edge localization and second iterate OK')

# The opposite triangle and its gluing map.
for d0 in (q(1),D):
    assert g(B,A,d0)+g(q(1.3),q(1),d0)<q(10.2)
assert below_length((2+D)**2,40**2)
assert below_length(upper*(q(1.3)+D)**2,m*21**2)
table={}
for (a,b),j in cases.items():
    if a==b==1:
        continue
    tau=4*a*b-2
    eta=Fraction(j+tau,(1-2*a)*(1-2*b)-1)
    table[j+2*tau]=abs(2*eta)
assert table=={50:52,18:12,-30:12}

counts=dict.fromkeys(table,0)
remaining=[]
for c in range(-39,40,2):
    for s in range(-20,21,2):
        for t in range(-20,21,2):
            if (1+c+s+t)%4:
                continue
            tr=-c*c-6*c+2*s*t-2*s-2*t-2
            j=c*(s-2)*(t-2)+s*t*(s+t-3)+3
            if tr+j in table:
                counts[tr+j]+=1
                if (tr-m)%table[tr+j]==0:
                    remaining.append((tr+j,c,s,t))
assert counts=={50:8,18:4,-30:0}
assert remaining==[(18,-5,0,4),(18,-5,4,0)]

def display_matrix(c,s,t,p,r):
    """Use the formal intersection matrix, then project onto the four-vector basis."""
    a,b=(1-s-r*c)//2,(1-t-p*c)//2
    yz=(-1-p*s-r*t-p*r*c)//4
    gram=[[0,c,1,a,1],[-c,0,b,1,1],[-1,-b,0,yz,0],
          [-a,-1,-yz,0,0],[-1,-1,0,0,0]]
    def pair(u,v):
        return sum(u[i]*gram[i][j]*v[j] for i in range(5) for j in range(5))
    def act(u,i,j,n):
        w=u.copy()
        vi,vj=sum(map(lambda x,y:x*y,gram[i],u)),sum(map(lambda x,y:x*y,gram[j],u))
        w[j]-=2*vi
        w[i]+=2*vj-n*vi
        return w
    x0,x2=[p,0,-2,0,1],[0,-r,0,-2,1]
    def project(u):
        return [x+y*pair(x0,u)-z*pair(x2,u) for x,y,z in zip(u,x2,x0)]
    v,w=project([1,0,0,0,0]),project([0,1,0,0,0])
    k=pair(v,w)
    assert k==(4 if p==13 else -4)
    cols=[]
    for u in (x0,x2,v,w):
        y=act(act(u,0,2,p),1,3,r)
        assert pair(y,w)%k==0 and pair(v,y)%k==0
        cols.append([pair(x2,y),pair(y,x0),pair(y,w)//k,pair(v,y)//k])
    return list(map(list,zip(*cols)))

G=display_matrix(0,3,-1,13,16)
assert G==[[0,-1,0,0],[1,-30,-24,-24],[0,6,5,4],[0,18,16,13]]
def mul(X,Y):
    return [[sum(x*y for x,y in zip(row,col))%11 for col in zip(*Y)] for row in X]
for _,c,s,t in remaining:
    F=display_matrix(c,s,t,1,1)
    assert F==([[0,-1,0,0],[1,-23,-8,52],[0,-7,-3,16],[0,-10,-4,21]] if s==0 else
               [[0,-1,0,0],[1,-23,-28,40],[0,-2,-3,4],[0,-13,-16,21]])
    tested=0
    for a in range(11):
        for b in range(11):
            for d in range(11):
                for e in range(11):
                    if (a*e-b*d+1)%11:
                        continue
                    tested+=1
                    U=[[0,-1,0,0],[1,0,0,0],[0,0,a,b],[0,0,d,e]]
                    V=[[0,1,0,0],[-1,0,0,0],[0,0,-e,b],[0,0,d,-a]]
                    Z=mul(mul(U,F),mul(V,G))
                    if Z[2][2:]==[1,0] and Z[3][2:]==[0,1]:
                        assert mul(Z,Z)[0][1]!=2198%11
    assert tested==1320
print("Opposite triangle: 8,4,0 -> 0,2,0 -> no compatible gluing modulo 11")

# Opposite positions of the two large monogons, cor:five-simple.
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt

def area_max(a,b,c,e,start,stop):
    ends={start,stop,a-b,c-e,a+b,c+e}
    return max(g(a,b,x)+g(c,e,x) for x in ends if start<=x<=stop)

one=q(1)
lo,hi=q(1.3),q(1.9)
assert area_max(A,one,B,one,one,lo)<low
assert area_max(A,one,B,one,hi,B+one)<low
assert area_max(q(2.9),one,A,one,lo,hi)<low
for a,b in [(A,B),(B,A)]:
    assert area_max(a,lo,b,one,lo,hi)<low
assert below_length(high*hi,m*7)
assert below_length(q(2.9)*high,m*4*13)
S=(A+1+hi)**2/A
assert below_length(S,13**2*13)
assert below_length(high*(lo+hi)**2/A,13*m*4**2)
assert below_length(high*(q(2.9)+hi)**2,m*121**2)
assert (S-2)**3-2*(S-2)<990
assert below_length(high*hi*(S-2),m*7001)
assert below_length(high*q(6.5),m*275)

def options(p,D):
    # A triangle with monogon half-widths (p,1), grouped by J-D tr.
    out=defaultdict(list)
    for c,s,t in product(range(-12,13),[0] if p==13 else range(-3,4),range(-120,121)):
        if (1-s-c)%2 or (1-t-p*c)%2 or (D-p*s-t-p*c)%4:
            continue
        l=(D-p-1)*c+s*t-s-t-1
        tr=2*l-c*c*p
        if abs(tr)>990:
            continue
        n=-(D-p*s-t)*l+p*c*(D*c+(s+1)*(t+1))+p*(s*s+1)+t*t+1
        J=n+D*tr
        if abs(J)>7000:
            continue
        delta=D**2*(2*c*c*p-l*l)-n*J
        out[n].append((c,s,t,J,delta))
    return out

@lru_cache(None)
def side_vectors(c,s,t,p,r,D):
    a,b=(1-s-r*c)//2,(1-t-p*c)//2
    yz=(D-p*s-r*t-p*r*c)//4
    mat=[[0,c,1,a,1],[-c,0,b,1,1],[-1,-b,0,yz,0],[-a,-1,-yz,0,0],[-1,-1,0,0,0]]
    def pair(u,v):
        return sum(u[i]*mat[i][j]*v[j] for i in range(5) for j in range(5))
    def act(u,i,j,n):
        w=u.copy()
        vi,vj=sum(map(lambda x,y:x*y,mat[i],u)),sum(map(lambda x,y:x*y,mat[j],u))
        w[j]-=2*vi
        w[i]+=2*vj-n*vi
        return w
    def G(u):
        return act(act(u,0,2,p),1,3,r)
    x0,x2=[p,0,-2,0,1],[0,-r,0,-2,1]
    def proj(u):
        return [x-Fraction(y*pair(x0,u),D)+Fraction(z*pair(x2,u),D) for x,y,z in zip(u,x2,x0)]
    v=proj(G(x2))
    om=[[int(i==j) for i in range(5)] for j in range(5)]
    return [(Fraction(pair(i,x2),D),Fraction(pair(x0,i),D),pair(v,i),pair(proj(G(v)),i),pair(proj(i),G(proj(i)))) for i in om]
def is_square(k):
    return k>=0 and isqrt(k)**2==k

def cross_ok(a,b,N,M,h,dg,df,D):
    # Recover Q(Y,u),Q(Z,u) on each side in the basis (Y,Z).
    first=[]
    for x,y,c,e,_ in a:
        v=N*c-e
        w=(M*c-(N*M-h)*v)/dg
        first.append((x,y,v,w))
    for x,y,c,e,_ in b:
        v=(M*(N*c-e)-h*c)/df
        for l,r,j,k in first:
            if (D*(l*x+r*y)+(j*c-k*v)/M).denominator!=1:
                return False
    return True

def check_degenerate(i,j,a,b,p,r,M,dg,df,rev):
    # Here p,r are the large half-widths. If both sides degenerate
    # the small-divisor argument is given in the text.
    if not dg:
        assert i[:3]==(-1,0,p-1)
        assert all(not u[2] for u in a)
    if not df:
        assert j[:3]==(-1,0,r-1)
        assert all(not u[2] for u in b)
    if not dg and not df:
        assert M==1124
        return 0
    # Take the nondegenerate side first, so the second side has A'=0.
    # Its five projected vectors are all multiples of Z.
    reverse_second=rev and bool(dg)
    if not dg:
        a,b=b,a
        dg,r=df,p
    assert M>0 and dg>0 and dg.denominator==1
    dg=int(dg)
    tested=0
    for l in range(2*M//r+1):
        k=2*M*l-r*l*l-dg
        if not is_square(k):
            continue
        for u in {-M+isqrt(k),-M-isqrt(k)}:
            C=2*l-2*u-M
            # If both monogon orders are reversed, reverse all paths
            # first. For a reversed second side use the reversed lifts.
            if reverse_second:
                coefs=(-u,-l,(C-u)//2,(C+r*l)//2,C)
            else:
                coefs=(l,u,(C+r*l)//2,(C-u)//2,C)
            assert (C+r*l)%2==0 and (C-u)%2==0
            tested+=1
            vals=[[-x*z-y*t-coef*(e-c)/dg for (z,t,*_),coef in zip(b,coefs)]
                  for x,y,c,e,_ in a]
            assert abs(vals[4][4])>=275 or any(v.denominator!=1 for row in vals for v in row)
    return tested

def examine(D):
    left,right=options(13,D),options(16,D)
    counts=[0]*4
    for n in left.keys() & right.keys():
        for i,j in product(left[n],right[n]):
            counts[0]+=1
            M=1099*D**2+i[3]+j[3]
            assert M!=0
            disc=(n*n-4*D**2)*M*M-4*i[4]*j[4]
            if not is_square(disc):
                continue
            counts[1]+=1
            dg,df=Fraction(i[4],D),Fraction(j[4],D)
            N=Fraction(-n,D)
            a=side_vectors(*i[:3],13,1,D)
            for rev in (False,True):
                b=side_vectors(j[0],j[2],j[1],1,16,D) if rev else side_vectors(*j[:3],16,1,D)
                if dg and df:
                    for root in {isqrt(disc),-isqrt(disc)}:
                        h=Fraction(-n*M+root,2*D)
                        assert not cross_ok(a,b,N,M,h,dg,df,D)
                    continue
                assert N*N==4
                if not dg and any(u[4]*M*M!=-df*u[2]**2 for u in a):
                    continue
                if not df and any(u[4]*M*M!=-dg*u[2]**2 for u in b):
                    continue
                assert D==-1 and N==2
                counts[2]+=1
                counts[3]+=check_degenerate(i,j,a,b,13,16,M,dg,df,rev)
    return counts

expected={-5:[6147,10,0,0],-3:[6661,8,0,0],-1:[6525,208,290,354],
          1:[5280,258,0,0],3:[6227,16,0,0],5:[5843,1,0,0]}
for D,counts in expected.items():
    assert examine(D)==counts
assert 13*(1124-209-275)**2>4*1124**2
print("Separate triangles: 290 degenerate cases, 354 one-sided solutions, none compatible")
