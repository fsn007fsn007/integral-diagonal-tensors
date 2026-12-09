"""Floating-point illustration (not used in any proof) of the infinite family of two-copy packing failures."""
import numpy as np
from math import log, floor
l=log(2); eta=l*(3*l-2)/(12*(1-l)); cnt=agree=0; K=1500; dis=[]
for k in range(3,K+1):
    n=0
    n=floor(l/-np.log1p(-1/k))
    s=np.arange(k+1); P=np.zeros(k+1); P[0]=1
    for _ in range(n):
        Q=P*s/k; Q[1:]+=P[:-1]*(k-s[1:]+1)/k; P=Q
    t=k//2+1; fail=P[t:].sum()>P[:k-t+1].sum()
    pred=0<(k-.5)*l-n<2*eta
    cnt+=fail; agree+=(fail==pred)
    if fail!=pred: dis.append((k,n))
print("2*eta=%.6f"%(2*eta),"observed density",cnt/(K-2),"prediction agrees",agree,"of",K-2,dis)
