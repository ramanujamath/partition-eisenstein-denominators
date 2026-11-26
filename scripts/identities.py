"""Exact-arithmetic checks of the combinatorial identities used in Papers I and III:
inverse bracket identity, Euler-transformation identity (Paper I, Lemma 7.2),
identity (6.1) of Paper III, and the resonant-row inverse (Paper III, Lemma 4.4)."""
from fractions import Fraction as Fr
from math import comb, factorial
def ff(x,n):
    p=Fr(1)
    for i in range(n): p*=x-i
    return p
def rf(x,n):
    p=Fr(1)
    for i in range(n): p*=x+i
    return p
def alpha(x,t):
    x=Fr(x)
    if t==0: return Fr(1)
    if t==1: return -6*x*(2*x-1)/(x-1)
    return Fr(-6)**t*(2*x)*(2*x-1)/factorial(t)*ff(2*x-t-2,t-2)
def gamma(x,t):
    x=Fr(x); return Fr(6)**t*x/(x-t)*ff(2*x-1,t)/factorial(t)
def b(n): return Fr(24)**(n-1)*rf(Fr(3,2),n-1)/factorial(n-1)
x=Fr(37,7)
print("inverse:",all(sum(alpha(x,j)*gamma(x-j,t-j) for j in range(t+1))==(t==0) for t in range(8)))
r=Fr(29,11)
hyp=lambda r,n: Fr(24)**(n-1)*rf(2-r,n-1)*rf(Fr(3,2)-r,n-1)/(rf(2-2*r,n-1)*factorial(n-1))
print("Euler identity:",all(sum(alpha(r,t)*b(n-t) for t in range(n))==hyp(r,n) for n in range(1,9)))
print("vanishing at r=n-(s-1)/2:",all(sum(alpha(Fr(n)-Fr(s-1,2),t)*b(n-t) for t in range(n))==0 for n in range(2,9) for s in range(1,n+1)))
print("residue identity:",all(sum(alpha(Fr(c)-X/2,t)*b(c-t) for t in range(c))==Fr(6)**(c-1)/factorial(c-1)*ff(X,c)/(X-2*c+2) for c in range(2,7) for X in [Fr(31,3),Fr(17,5)]))
def astar(x,t): return Fr(t==0) if x==1 else alpha(x,t)
def g(x,t):
    if t>2*x-1 or t<0: return Fr(0)
    if x.denominator==1 and t==x:
        n=int(x); return Fr(-2*6**n*(n-1)*comb(2*n-1,n-1))
    return gamma(x,t)
print("resonant inverse:",all(sum(g(Fr(x2,2),t)*astar(Fr(x2,2)-t,a-t) for t in range(0,min(a,x2-1)+1))==(a==0) for x2 in range(1,15) for a in range(12)))
