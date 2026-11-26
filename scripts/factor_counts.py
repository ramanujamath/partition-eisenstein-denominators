"""Paper III: number of Eisenstein factors e_a(F_{u l}) extractable from Hecke images of brackets."""
from hecke import *
import sys
def maxfac(r,l,a):
    M=l**a; F=Fhecke(r,l,M); E=Eis(l-1,M); Ei=inv(E,M); v=2*r
    best=0; G=F
    for e in range(1,v//(l-1)+1):
        G=mul(G,Ei,M)
        if inlat(G,v-e*(l-1),M): best=e
        else: break
    return best
for l in [7,11,13]:
    k=(l-1)//2
    print("l=",l, "F_l factors mod l^2:",maxfac(l,l,2))
    for u in range(2,k+1):
        row=[(a,maxfac(u*l,l,a)) for a in range(1,2*u+1)]
        print("  u=",u,"F_{u l}: (a,max e)",row); sys.stdout.flush()
