"""Paper II: numerical check of the prime-square lift (Theorem A) for overpartitions."""
from fractions import Fraction
from math import comb
def acoef(r,w):
    return [Fraction((-w)**j,(r-1)*2**(2*r-1))*sum((2*s-1)*comb(s,j)*comb(2*r,2*s) for s in range(j,r+1)) for j in range(r+1)]
def check(l,Nn,theta,w,fser,chi,tshift=0):
    # theta: dict exponent(=m^2 numerators over w) -> coefficient list of (m) ; we pass list of (m,b(m))
    M=l*l; k=(l-1)//2; Nmax=l*Nn
    def H(r):
        # f * (wD)^r g ; g = sum b(m) q^{(m^2 - t)/w} times q^{t/w}; with exponents integer after multiplying
        gser=[Fraction(0)]*Nmax
        for m,b in theta:
            e=(m*m-tshift)//w
            if 0<=e<Nmax: gser[e]+=b*Fraction(m*m)**r
        return [sum(fser[i]*gser[n-i] for i in range(n+1)) for n in range(Nmax)]
    Hs={}
    def Hr(r):
        if r not in Hs: Hs[r]=H(r)
        return Hs[r]
    def Fr(r):
        a=acoef(r,w); out=[Fraction(0)]*Nmax
        for j in range(r+1):
            h=Hr(r-j)
            for n in range(Nmax): out[n]+=a[j]*n**j*h[n]
        return out
    U=lambda s:[s[l*n] for n in range(Nn)]
    Dop=lambda s:[n*x for n,x in enumerate(s)]
    L = Hr(1) if l==5 else Fr(k-1)
    rhs=[ (1 if n==0 else 0) + x - 2*y - Fraction(l*w,24)*z for n,(x,y,z) in enumerate(zip(U(Fr(2*k)),U(Fr(k)),Dop(U(L))))]
    # lhs: chi * (f(z) g(l^2 z))|U
    gl=[Fraction(0)]*Nmax
    for m,b in theta:
        e=l*l*(m*m-tshift)//w
        if (l*l*(m*m-tshift))%w==0 and 0<=e<Nmax: gl[e]+=b
    # shift: (q^{t/w})(q^{l^2 t /w}) handled via s_l: only integer exponents after combining; tshift=0 here
    prod=[sum(fser[i]*gl[n-i] for i in range(n+1)) for n in range(Nmax)]
    lhs=[chi*x for x in U(prod)]
    def red(x): return x.numerator*pow(x.denominator,-1,M)%M
    return all(red(a-b)==0 for a,b in zip(lhs,rhs))
# overpartitions: g = eta1^2/eta2 = sum (-1)^m q^{m^2}, w=1, f = sum pbar(n) q^n
def pbar(N):
    # prod (1+q^n)/(1-q^n)
    s=[0]*N; s[0]=1
    for n in range(1,N):
        for _ in range(1):
            t=s[:]
            for i in range(n,N): t[i]+=t[i-n]  # /(1-q^n)
            s=t
            t=s[:]
            for i in range(N-1,n-1,-1): t[i]+=t[i-n]  # *(1+q^n)
            s=t
    return s
for l in [5,7,11,13]:
    Nn=8; N=l*Nn
    f=[Fraction(x) for x in pbar(N)]
    theta=[(m,(-1)**(m%2)) for m in range(-60,61)]
    print("overpartitions l=",l, check(l,Nn,theta,1,f,1))
