"""Finite copy costs for Example 2.22 of Sheshadri (arXiv:2612.00999) over a DVR, from the valuation
criterion (Lemma 2.3 of the paper): T = D(1, pi), Q = D(1, pi^2). Exact integer arithmetic.
Prints the least number of copies of Q^n restricting to T^n and its n-th root, which tends to (1+sqrt 2)/2."""
from math import comb, sqrt
def cost(n):
    best = 0
    for e in range(2*n+1):
        num = sum(comb(n, s) for s in range(min(e, n)+1))      # target weights of valuation <= e
        den = sum(comb(n, s) for s in range(min(e//2, n)+1))   # source weights of valuation <= e
        best = max(best, -(-num//den))
    return best
for n in [1, 2, 3, 5, 10, 20, 50, 100, 200, 400]:
    c = cost(n); print(f"n={n:4d}  copies={c}  copies^(1/n)={c**(1/n):.6f}")
print("(1+sqrt2)/2 =", (1+sqrt(2))/2)
