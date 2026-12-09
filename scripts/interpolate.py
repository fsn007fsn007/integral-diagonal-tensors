"""Constructive check of the interpolation theorem: builds integer leg maps D(a) -> D(b) of order d.
Nodes lie in the residue classes prescribed by the proof; lattice membership is solved exactly."""
import random, sys, json
from itertools import combinations, product
from math import prod, comb
def binom(t, i):
    num = 1
    for s in range(i): num *= t-s
    f = 1
    for s in range(2, i+1): f *= s
    return num//f
def b(t, r): return [binom(t,i)*binom(r-1-t, r-1-i) for i in range(r)]
def primes_of(x):
    x=abs(x); s=set(); p=2
    while p*p<=x:
        while x%p==0: s.add(p); x//=p
        p+=1
    return s|({x} if x>1 else set())
def solve(cols, targets):
    """integer x with sum x_j cols[j] = target, via column HNF with transforms; None if impossible"""
    m=len(cols); h=len(cols[0]); A=[list(c) for c in cols]; U=[[int(i==j) for j in range(m)] for i in range(m)]
    piv=[]; c=0
    for row in range(h):
        while True:
            nz=[j for j in range(c,m) if A[j][row]]
            if len(nz)<=1: break
            q=min(nz,key=lambda j:abs(A[j][row]))
            for j in nz:
                if j!=q:
                    f=A[j][row]//A[q][row]
                    A[j]=[x-f*y for x,y in zip(A[j],A[q])]; U[j]=[x-f*y for x,y in zip(U[j],U[q])]
        if nz:
            A[c],A[nz[0]]=A[nz[0]],A[c]; U[c],U[nz[0]]=U[nz[0]],U[c]; piv.append((row,c)); c+=1
    out=[]
    for t in targets:
        t=list(t); x=[0]*m
        for row,c in piv:
            if t[row]%A[c][row]: return None
            f=t[row]//A[c][row]; t=[u-f*v for u,v in zip(t,A[c])]; x=[u+f*v for u,v in zip(x,U[c])]
        if any(t): return None
        # shorten with the kernel
        for k in U[len(piv):]:
            n=sum(v*v for v in k); f=(2*sum(u*v for u,v in zip(x,k))+n)//(2*n); x=[u-f*v for u,v in zip(x,k)]
        out.append(x)
    return out
def val(x,p):
    if x==0: return 10**9
    v=0
    while x%p==0: x//=p; v+=1
    return v
def assign(a, b, p):
    """injection i -> j with v_p(a_j) <= v_p(b_i), or None (sorted greedy matching is optimal)"""
    A=sorted(range(len(a)),key=lambda j:val(a[j],p)); B=sorted(range(len(b)),key=lambda i:val(b[i],p))
    J=[None]*len(b)
    for i,j in zip(B,A):
        if val(a[j],p)>val(b[i],p): return None
        J[i]=j
    return J
def build(a, bt, d, tries=400, seed=1):
    """Follows the proof: interpolation nodes modulo p^(h_p+1) for p in P, then a search over lifts."""
    rng=random.Random(seed); m=len(a); r=len(bt); D=(d-1)*(r-1); assert m>=D+2
    P=sorted(set().union(*map(primes_of,a)) | {p for p in range(2,m+1) if all(p%q for q in range(2,p))})
    t=[0]*m; M=1
    for p in P:
        J=assign(a,bt,p); assert J is not None
        tau=[0]*m
        for i,j in enumerate(J+[j for j in range(m) if j not in J]): tau[j]=i
        h=min(sum(val(a[j],p) for j in C)+sum(val(tau[x]-tau[y],p) for x,y in combinations(C,2))
              for C in combinations(range(m),D+1))
        q=p**(h+1); t=[x+M*((y-x)*pow(M,-1,q)%q) for x,y in zip(t,tau)]; M*=q
    for _ in range(tries):
        u=[x+M*rng.randrange(-3,4) for x in t]
        if len(set(u))<m: continue
        X=solve([[a[j]*u[j]**s for s in range(D+1)] for j in range(m)], [[bt[i]*i**s for s in range(D+1)] for i in range(r)])
        if X: return u,X,[list(c) for c in zip(*(b(x,r) for x in u))]
def check(a,bt,X,B,d):
    r=len(X)
    for idx in product(range(r),repeat=d):
        s=sum(a[j]*X[idx[0]][j]*prod(B[i][j] for i in idx[1:]) for j in range(len(a)))
        if s!=(bt[idx[0]] if len(set(idx))==1 else 0): return False
    return True
if __name__=="__main__":
    def family(m, ps):   # one prime for every (m-2)-subset
        a=[1]*m
        for T,p in zip(combinations(range(m),m-2),ps):
            for j in T: a[j]*=p
        return a
    ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
    cases=[(family(4,ps),[1,1],3),(family(5,ps),[1,1],4),(family(6,ps),[1,1],5),([6,10,15,7,11,13],[1,1,1],3),
           ([2,2,3,3,5,5,7,7],[1,1,1],4),
           # targets that are not unit tensors
           ([4,6,9,10],[1,6],3),([4,6,9,10,15,25],[1,2,-30],3),([8,12,18,27,5],[1,-12],4),([2,3,4,9,8,27],[1,6,0],3),([6,10,15,12,20],[1,60],4)]
    for a,bt,d in cases:
        R=build(a,bt,d)
        print("a=",a,"b=",bt,"d=",d, "verified=%s, largest entry has %d digits"%(check(a,bt,R[1],R[2],d),
              max(len(str(abs(x))) for M in R[1:] for row in M for x in row)) if R else "not found")
