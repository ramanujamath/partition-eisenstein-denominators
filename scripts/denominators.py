"""Paper I: least Eisenstein denominator d_{l,a} for the partition series A_l.
Usage: python3 denominators.py 7 11 13"""
from fractions import Fraction
from math import comb
def bernoulli(n):
    B=[Fraction(1)]
    for m in range(1,n+1):
        B.append(-sum(comb(m+1,j)*B[j] for j in range(m))/Fraction(m+1))
    return B[n]
def divisor_sigma(n,k): return sum(d**k for d in range(1,n+1) if n%d==0)
import sys
NT=60
def mul(a,b,M):
    c=[0]*NT
    for i,x in enumerate(a):
        if x:
            for j in range(NT-i): c[i+j]=(c[i+j]+x*b[j])%M
    return c
def red(F,M):
    out=[]
    for x in F:
        x=Fraction(x); out.append(x.numerator*pow(x.denominator,-1,M)%M)
    return out
def Eis(v,M):
    c=-Fraction(2*v)/Fraction(bernoulli(v))
    return red([1]+[c*divisor_sigma(n,v-1) for n in range(1,NT)],M)
# partitions
PM=19*NT+20
p=[1]+[0]*PM
for k in range(1,PM+1):
    for n in range(k,PM+1): p[n]+=p[n-k]
def A(l,M):
    d=(l*l-1)//24
    P=[p[l*n-d] if l*n-d>=0 else 0 for n in range(NT)]
    prod=[1]+[0]*(NT-1)
    for n in range(1,NT):
        if l*n>=NT: break
        f=[0]*NT; f[0]=1; f[l*n]=-1; prod=mul(prod,f,M)
    return mul(prod,[x%M for x in P],M)
def Delta(M):
    e=[1]+[0]*(NT-1)
    for n in range(1,NT):
        f=[0]*NT; f[0]=1; f[n]=-1
        for _ in range(24): e=mul(e,f,M)
    return [0]+e[:NT-1]
def powr(a,k,M):
    r=[1]+[0]*(NT-1)
    for _ in range(k): r=mul(r,a,M)
    return r
def inlattice(F,v,M):
    # triangular basis Delta^j E4^a E6^b
    E4,E6,D=Eis(4,M),Eis(6,M),Delta(M)
    basis=[]
    j=0
    while 12*j<=v:
        r=v-12*j
        if r==2: j+=1; continue
        b = 1 if r%4 else 0; a=(r-6*b)//4
        basis.append(mul(powr(D,j,M),mul(powr(E4,a,M),powr(E6,b,M),M),M)); j+=1
    F=F[:]
    for j,B in enumerate(basis):
        c=F[j]; F=[(x-c*y)%M for x,y in zip(F,B)]
    return all(x==0 for x in F), len(basis)
# 1) example congruences
if 1:  # Example congruence for l=13
  for l,num,M in [(13,None,169)]:
    E4,D=Eis(4,M),Delta(M); E12=Eis(12,M)
    N=[(11*x+36*y)%M for x,y in zip(mul(D,powr(E4,3,M),M),powr(D,2,M))]
    lhs=mul(powr(E12,2,M),A(13,M),M)
    print("A13 example holds:",lhs==N)
# 2) minimal denominators
import sys
PRIMES=[int(x) for x in sys.argv[1:]] or [5,7,11,13]
for l in PRIMES:
    k=(l-1)//2; res=[]
    for a in range(1,k+5):
        M=l**a; E=Eis(l-1,M); Al=A(l,M)
        for d in range(0,k+10):
            ok,dim=inlattice(mul(powr(E,d,M),Al,M),d*(l-1),M)
            if ok: res.append((a,d)); break
        else: res.append((a,None))
    print("l=",l,"k=",k,"(precision a, min d):",res)
