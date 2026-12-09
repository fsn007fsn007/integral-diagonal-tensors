"""Numerical audit (illustration, not part of any proof) of the normal approximation used in Section 5.3.
Compares the exact law of the number X of occupied cells (n balls, k cells) with
 (a) Volkova (1995), Theorem 1: sup_u |P(X<=u) - G((u+1/2-mu)/sigma)| <= Delta'  for sigma >= 10,
 (b) the local estimate of the paper: P(X<=u) = 1/2 + phi(0)/sigma (u+1/2-mu + kappa3/(6 sigma^2)) + O(sigma^-2),
 (c) the asymptotic formulas for sigma^2 and kappa3, and Volkova's formulas (Theorem 2 with m=1)."""
import numpy as np
from math import log, floor, sqrt, pi, erf, exp
from fractions import Fraction as Fr
l = log(2); eta = l*(3*l-2)/(12*(1-l)); phi0 = 1/sqrt(2*pi)

def law(k, n):
    s = np.arange(k+1); P = np.zeros(k+1); P[0] = 1
    for _ in range(n):
        Q = P*s/k; Q[1:] += P[:-1]*(k-s[1:]+1)/k; P = Q
    return P

print("   k     n  sigma   sup error   Volkova(4)  (4)ok | s2*local err | s2/k-lim  k3/k-lim | delta   sum-1 sign  predicted")
allok = True
window = [next(k for k in range(a, a+500) if .003 < ((k-.5)*l) % 1 < .025) for a in (1400, 3000, 6000)]   # predicted failures
for k in sorted([51, 139, 400, 1310, 1500, 2001, 3000, 4001, 8001]+window):
    n = floor((k-.5)*l); P = law(k, n); s = np.arange(k+1)
    mu = k*(1-(1-1/k)**n); c = s-mu
    s2 = (P*c**2).sum(); k3 = (P*c**3).sum(); k4 = (P*c**4).sum()-3*s2**2; sg = sqrt(s2)
    F = np.cumsum(P); x = (s+.5-mu)/sg
    Phi = np.array([.5*(1+erf(v/sqrt(2))) for v in x]); ph = phi0*np.exp(-x*x/2)
    err = abs(F-(Phi+k3/(6*sg**3)*(1-x*x)*ph)).max()
    b3, b4 = abs(k3)/s2, abs(k4)/s2
    assert b3 <= 1 and b4 <= 1
    D = (.05*b4+.1*b3**2+.08)/s2+(.05*b3+.17*b3*b4+.056)/sg**3+(.06*b4**2+.27*b4+.002)/s2**2
    t = k//2+1
    loc = max(abs(F[u]-.5-phi0/sg*(u+.5-mu+k3/(6*s2))) for u in (t-1, k-t))*s2
    dl = (k-.5)*l-n; val = F[t-1]+F[k-t]-1
    ok = err <= D
    if sg >= 10: allok &= ok
    print(f"{k:5d} {n:5d} {sg:6.2f}  {err:.3e}   {D:.3e}  {ok if sg>=10 else 'n/a'!s:5} | {loc:.5f}      | {s2/k-(1-l)/4:+.5f} {k3/k+l*(3*l-2)/8:+.6f} | {dl:.4f}  {'-' if val<0 else '+'}  {'-' if dl<2*eta else '+'}")
print("Volkova's bound respected in all cases with sigma>=10:", allok)

def exact(N, n):
    """mean, variance, third cumulant of empty cells: exact factorial moments vs Volkova's Theorem 2 (m=1)"""
    r = lambda j: Fr(N-j, N)**n
    m1 = N*r(1); m2 = N*(N-1)*r(2); m3 = N*(N-1)*(N-2)*r(3)
    v = m2+m1-m1**2; E3 = m3+3*m2+m1; k3 = E3-3*(m2+m1)*m1+2*m1**3
    A, B, C = Fr(N-1, N)**n, Fr(N-2, N-1)**n, Fr(N-3, N-2)**n
    n2, n3 = N*(N-1), N*(N-1)*(N-2)
    return v == A*(n2*B+N-N*N*A), k3 == A*B*(n3*C+3*n2-3*N*n2*A)+N*A*(1-3*N*A+2*N*N*A*A)
print("Volkova Thm 2 (m=1) variance and kappa3 formulas agree exactly:", all(all(exact(N, n)) for N in range(4, 30) for n in range(1, 30)))

# constant in the uniform bound: |kappa3|,|kappa4| <= sigma^2 and sigma>=10
print("uniform constant: sigma^2*Delta' <=", .05+.1+.08+(.05+.17+.056)/10+(.06+.27+.002)/100)
