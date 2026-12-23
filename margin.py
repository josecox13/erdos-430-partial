"""Empirical check: distribution of F(n)-n, F(n)=max_{m<n composite} m+p(m)."""
import numpy as np, sys
from numba import njit
from math import log

@njit(cache=True)
def run(M):
    lpf = np.zeros(M + 1, dtype=np.int64)
    for i in range(2, M + 1):
        if lpf[i] == 0:
            for j in range(i, M + 1, i):
                if lpf[j] == 0: lpf[j] = i
    G = np.zeros(M + 1, dtype=np.int64)   # F(n) - n
    F = 0
    for n in range(5, M + 1):
        m = n - 1
        if lpf[m] != m and m + lpf[m] > F: F = m + lpf[m]
        G[n] = F - n
    return G, lpf

M = int(float(sys.argv[1]))
G, lpf = run(M)
for lo, hi in [(10**5, 10**6), (10**6, 10**7), (10**7, M)]:
    if hi > M: continue
    n = np.arange(lo, hi); g = G[lo:hi]; L = np.log(n)
    sp = lpf[lo-1:hi-1] == np.arange(lo-1, hi-1)   # n-1 prime
    for c in [0.2, 0.5, 1.0]:
        print(f"[{lo:.0e},{hi:.0e}) c={c}: frac F-n<c log n: all {np.mean(g < c*L):.5f}, shifted primes {np.mean(g[sp] < c*L[sp]):.5f}")
    r = g/np.sqrt(n); k = int(np.argmin(r))
    print(f"   min (F-n)/sqrt(n): {r[k]:.4f} at n={lo+k}; over shifted primes {np.min(r[sp]):.4f}; median {np.median(r):.3f}")
