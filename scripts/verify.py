"""Exact verification of every numerical claim in the paper. Python 3 standard library only.
(The certificates read from certificates.json were found by find_certificates.py.)"""
import json, os
from fractions import Fraction
from itertools import product
from math import comb, gcd

def occ(k, n):
    """W[s] = number of words in [k]^n using exactly s labels."""
    W = [1] + [0]*k
    for _ in range(n):
        W = [(s*W[s] if s else 0) + ((k-s+1)*W[s-1] if s else 0) for s in range(k+1)]
    return W
def onto(n, s): return sum((-1)**i*comb(s, i)*(s-i)**n for i in range(s+1))
def lower(k, n): return -(-k**n // (k-1)**n)

def restrict(a, mats):
    r = len(mats[0]); out = {}
    for idx in product(range(r), repeat=len(mats)):
        t = 0
        for j, w in enumerate(a):
            for M, i in zip(mats, idx): w *= M[i][j]
            t += w
        out[idx] = t
    return out
def is_unit(T): return all(v == (len(set(i)) == 1) for i, v in T.items())

print("== S4 witnesses")
a = (30, 154, 273, 715)
A1 = [[91,10,11,6],[-33,-39,-10,-7]]
C1 = [[197951481,-171621380,-5496143213,5245531530],[-226328465,196223859,6284033090,-5997495413]]
A2 = [[1848077,-1961726,9312495,-3210696],[126529,-134310,637582,-219821]]
B2 = [[-77,91,45,36],[78,-90,-44,-35]]
print(" symmetric witness (A,A,C):", is_unit(restrict(a, (A1,A1,C1))), restrict(a,(A1,A1,C1)))
print(" interpolation witness (A,B,B):", is_unit(restrict(a, (A2,B2,B2))), restrict(a,(A2,B2,B2)))
print(" pairwise gcds", [gcd(a[i],a[j]) for i in range(4) for j in range(i)])

print("== A>=B thresholds")
def AB(k, n): return onto(n,k-1), sum(comb(k-1,m)*onto(n,k-m) for m in range(2,k))
for k in range(3, 13):
    ub = next(n for n in range(1,400) if 2*(k-1)**n >= k*(k-1)*(k-2)**n)
    good = [n for n in range(1, ub+1) if AB(k,n)[0] >= AB(k,n)[1]]
    ex = ub
    while ex-1 in good: ex -= 1
    print(f" k={k} union={ub} exact={ex} sporadic={[n for n in good if n<ex]}")

print("== two-copy packing criterion, all k<=250")
bad = []
for k in range(3, 251):
    W = [1]+[0]*k; n = 0
    while True:
        n += 1
        W = [(s*W[s] if s else 0) + ((k-s+1)*W[s-1] if s else 0) for s in range(k+1)]
        if k**n > 2*(k-1)**n: break
        viol = [t for t in range(k//2+1, k+1) if sum(W[t:]) > sum(W[:k-t+1])]
        if viol: bad.append((k,n)); print("  fails", (k,n), "t:", viol, "ratio %.8f"%(k**n/(k-1)**n),
              "excess %.6f"%float(Fraction(sum(W[viol[0]:])-sum(W[:k-viol[0]+1]), k**n)))
print(" total", bad)
W = occ(51,35); hi, lo = sum(W[26:]), sum(W[:26])
print(" 51^35 =", 51**35, "\n hi =", hi, "\n lo =", lo, "\n diff =", hi-lo, "%.4e"%(hi-lo), hi+lo==51**35)

print("== packing certificates")
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "certificates", "certificates.json")
if os.path.exists(p):
    for c in json.load(open(p)):
        k, n, cp = c["k"], c["n"], c["copies"]; used = {}; tot = 0
        assert cp == lower(k, n)
        for miss, mult in c["groups"]:          # miss = list of missing-label sets
            assert mult > 0 and isinstance(mult, int)
            assert set().union(*map(set, miss)) == set(range(1,k+1))
            tot += mult
            for M in miss: used[tuple(M)] = used.get(tuple(M),0) + mult
        assert tot == k**n
        assert all(u <= cp*onto(n, k-len(M)) for M, u in used.items())
        print(f" k={k} n={n} copies={cp} groups={tot} patterns={len(c['groups'])} OK")
