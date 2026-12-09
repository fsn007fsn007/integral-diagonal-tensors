"""Search (scipy MILP) for packings attaining the lower bound; verify.py checks them exactly."""
import json, os, numpy as np
from itertools import combinations
from math import comb
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
def onto(n, s): return sum((-1)**i*comb(s, i)*(s-i)**n for i in range(s+1))
def covers(k, mx):
    S = [frozenset(c) for s in range(1,k) for c in combinations(range(1,k+1), s)]
    full = frozenset(range(1,k+1)); out = []
    def rec(start, cur, un):
        if un == full:
            if all(frozenset().union(*(cur[:i]+cur[i+1:])) != full for i in range(len(cur))): out.append(tuple(cur))
            return
        if len(cur) == mx: return
        for i in range(start, len(S)):
            if not S[i] <= un: rec(i+1, cur+[S[i]], un|S[i])
    rec(0, [], frozenset()); return S, out
res = []
for k, n in [(4,3),(4,4),(5,4),(5,5),(5,6),(5,7)]:
    c = -(-k**n//(k-1)**n); S, P = covers(k, k)
    ix = {s:i for i,s in enumerate(S)}; A = lil_matrix((len(S)+1, len(P)))
    for j,p in enumerate(P):
        for s in p: A[ix[s], j] = 1
        A[len(S), j] = 1
    cap = [c*onto(n,k-len(s)) for s in S]
    r = milp(np.zeros(len(P)), constraints=LinearConstraint(A.tocsr(), [0]*len(S)+[k**n], cap+[k**n]),
             integrality=np.ones(len(P)), bounds=Bounds(0, np.inf), options={"time_limit":300})
    print(k, n, c, len(P), r.status, r.message)
    if r.x is not None:
        x = [round(v) for v in r.x]
        res.append(dict(k=k,n=n,copies=c,groups=[[[sorted(s) for s in P[j]], x[j]] for j in range(len(P)) if x[j]]))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","certificates","certificates.json"),"w"))
