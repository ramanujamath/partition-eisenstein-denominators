from fractions import Fraction
from math import comb
NT=42
def bern(n):
    B=[Fraction(1)]
    for m in range(1,n+1): B.append(-sum(comb(m+1,j)*B[j] for j in range(m))/Fraction(m+1))
    return B[n]
def sig(n,k): return sum(d**k for d in range(1,n+1) if n%d==0)
def mul(a,b,M):
    c=[0]*NT
    for i,x in enumerate(a):
        if x:
            for j in range(NT-i): c[i+j]=(c[i+j]+x*b[j])%M
    return c
def inv(a,M):
    b=[0]*NT; b[0]=pow(a[0],-1,M)
    for n in range(1,NT):
        b[n]=(-b[0]*sum(a[i]*b[n-i] for i in range(1,n+1)))%M
    return b
def fr(x,M): x=Fraction(x); return x.numerator*pow(x.denominator,-1,M)%M
def Eis(v,M):
    c=-Fraction(2*v)/bern(v); return [1]+[fr(c*sig(n,v-1),M) for n in range(1,NT)]
def powr(a,k,M):
    r=[1]+[0]*(NT-1)
    for _ in range(k): r=mul(r,a,M)
    return r
_D={}
def Delta(M):
    if M in _D: return _D[M]
    e=[1]+[0]*(NT-1)
    for n in range(1,NT):
        f=[0]*NT; f[0]=1; f[n]=-1
        for _ in range(24): e=mul(e,f,M)
    _D[M]=[0]+e[:NT-1]; return _D[M]
def basis(v,M):
    E4,E6,D=Eis(4,M),Eis(6,M),Delta(M); B=[]; j=0
    while 12*j<=v:
        r=v-12*j
        if r==2 or r<0: j+=1; continue
        b=1 if r%4 else 0; a=(r-6*b)//4
        B.append(mul(powr(D,j,M),mul(powr(E4,a,M),powr(E6,b,M),M),M)); j+=1
    return B
def inlat(F,v,M):
    if v<0: return all(x%M==0 for x in F)
    F=F[:]
    for j,B in enumerate(basis(v,M)):
        c=F[j]; F=[(x-c*y)%M for x,y in zip(F,B)]
    return all(x==0 for x in F)
PM=13*NT+5
p=[1]+[0]*PM
for k in range(1,PM+1):
    for n in range(k,PM+1): p[n]+=p[n-k]
def Fcoef(r,Nmax):
    a=[Fraction((-24)**j,(r-1)*2**(2*r-1))*sum((2*s-1)*comb(s,j)*comb(2*r,2*s) for s in range(j,r+1)) for j in range(r+1)]
    out=[]
    for N in range(Nmax):
        tot=Fraction(0); m=0
        ms=[]
        for m in range(-40,41):
            w=m*(3*m+1)//2
            if 0<=w<=N: ms.append(m)
        for m in ms:
            x=6*m+1; w=m*(3*m+1)//2
            tot+=(-1)**(m%2)*p[N-w]*sum(a[j]*N**j*x**(2*r-2*j) for j in range(r+1))
        out.append(tot)
    return out
def Fhecke(r,l,M):
    c=Fcoef(r,l*NT)
    return [fr(c[l*n]+(l**(2*r-1)*c[n//l] if n%l==0 else 0),M) for n in range(NT)]
