#!/usr/bin/env python3
"""Recover low zeros of zeta from Taylor data of Xi at the centre (under RH).

Under RH the measure mu = sum_n a_n delta_{a_n}, a_n = 1/gamma_n^2, has moments c_k = p_{k+1}.
The (r+1)-point Gauss nodes of mu are the eigenvalues of H_r^{-1} K_r, built only from
p_1..p_{2r+2}.  They approximate the largest a_n, i.e. the lowest ordinates gamma_n = a_n^{-1/2}.
Floating point (mpmath).  Usage: python3 zero_recovery.py DPS R
"""
import sys
import mpmath as mp
DPS=int(sys.argv[1]); R_=int(sys.argv[2]); mp.mp.dps=DPS
def Xi(z):
    s=mp.mpf(1)/2+z
    return mp.mpf(1)/2*s*(s-1)*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
K=2*R_+2; Rad=mp.mpf(10); M=384
vals=[Xi(Rad*mp.e**(2j*mp.pi*k/M)) for k in range(M)]
co=[sum(vals[k]*mp.e**(-2j*mp.pi*k*n/M) for k in range(M))/M/Rad**n for n in range(2*K+1)]
g=[(co[2*n]/co[0]).real for n in range(K+1)]
p=[None]
for k in range(1,K+1):
    s=k*g[k]-sum((-1)**(i+1)*p[i]*g[k-i] for i in range(1,k))
    p.append(s*(-1)**(k+1))
r=R_
H=mp.matrix(r+1,r+1);Kk=mp.matrix(r+1,r+1)
for i in range(r+1):
    for j in range(r+1):
        H[i,j]=p[i+j+1];Kk[i,j]=p[i+j+2]
L=mp.cholesky(H)
Li=L**-1
S=Li*Kk*Li.T
S=(S+S.T)/2
nodes=sorted(mp.eigsy(S,eigvals_only=True),reverse=True)
print(f"dps={DPS}, {r+1}-point Gauss rule from p_1..p_{2*r+2}")
print(" n   recovered gamma_n            true gamma_n               correct digits")
for n,x in enumerate(nodes[:min(len(nodes),r+1)],start=1):
    gam=1/mp.sqrt(x); true=mp.zetazero(n).imag
    err=abs(gam-true)
    dig=-mp.log10(err/true) if err>0 else mp.inf
    print(f"{n:2d}  {mp.nstr(gam,16):>24}  {mp.nstr(true,16):>24}   {mp.nstr(dig,4)}")
