"""Exact Walsh recovery for a real selector, and noisy list/empirical-RMS checks."""
from itertools import product
from random import Random
import numpy as np

rng=Random(92361)
def wht(a):
    b=np.array(a,dtype=float).copy(); k=1
    while k<len(b):
        chunks=b.reshape(-1,2*k)
        left=chunks[:,:k].copy();right=chunks[:,k:].copy()
        chunks[:,:k]=left+right
        chunks[:,k:]=left-right
        k*=2
    return b


count=0
for p in range(1,7):
    m=2**p;K=m*m
    for trial in range(15):
        S=rng.sample(range(1,K),m)
        ideal=np.zeros(K);ideal[0]=.5;ideal[S]=.5/m
        if p<=3:
            # Direct finite trace of the occupied diagonal real frame.
            for y in range(K):
                chars=[(-1)**((s*((v&y).bit_count()%2))) for s,v in product((0,1),S)]
                assert abs(sum(chars)/(2*m)-wht(ideal)[y]) < 1e-12

        # Move adversarially up to 1/64 of the occupied mass, favoring
        # deletion of complete planted labels. This is more permissive
        # than requiring realized norm-bounded perturbations.
        pp=ideal.copy();budget=1/64
        for v in S:
            delta=min(pp[v],budget)
            pp[v]-=delta;pp[(v+K//2)%K]+=delta
            budget-=delta
            if budget<=0:
                break
        # Complement contamination with singular atoms and diffuse labels.
        pm=np.zeros(K)
        for i in range(9):
            pm[rng.randrange(K)]+=1/9
        R=(pp+pm)/2
        Q=wht(wht(R)**2)/K
        b=np.abs(wht(R))
        eta=1/(1024*np.sqrt(m))
        noise=np.array([rng.uniform(-1,1) for _ in range(K)])
        noise *= eta / np.sqrt(np.mean(noise**2))
        estimated=np.clip(b+noise,0,1)
        fake=wht(estimated**2)/K
        assert np.linalg.norm(fake-Q) <= 2*eta+1e-12
        heavy=set(np.flatnonzero(fake >= 1/(64*m)))
        assert len(heavy)<=129*m and len(heavy.intersection(S))>=59*m/64

        # Symbolically enumerated second moment for a single sample
        # of the squared probability-vector discrepancy.
        sqmean=np.dot(R,1-2*R+np.dot(R,R))
        assert abs(sqmean-(1-np.dot(R,R)))<1e-12
        count+=1
print(f"{count} selector laws passed; checked direct occupied traces through m=8 and RMS list stability through m=64")
