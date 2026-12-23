"""delta(w): proportion of reduced residues a mod w# for which no prime p <= w is
a witness, i.e. for every prime p <= w either p | a+1 or floor(a'/p) has a prime
factor < p, where a' is any representative of a with a' > w^2 (the test only
depends on a mod w#).  By Dirichlet's theorem, the upper relative density of bad
n among {P+1 : P prime} is at most delta(w).

Usage: python density.py
"""
import numpy as np
from numba import njit, prange
from math import gcd, prod

PR = [2, 3, 5, 7, 11, 13, 17, 19, 23]

@njit(cache=True)
def chunk_fail(lo, hi, W, ps):
    nf = 0; nt = 0
    for a in range(lo, hi):
        red = True
        for q in ps:
            if a % q == 0:
                red = False
                break
        if not red:
            continue
        nt += 1
        P = a + W
        good = False
        for j in range(ps.shape[0]):
            p = ps[j]
            if (P + 1) % p == 0:
                continue
            Q = P // p
            rough = True
            for i in range(j):
                if Q % ps[i] == 0:
                    rough = False
                    break
            if rough:
                good = True
                break
        if not good:
            nf += 1
    return nf, nt

@njit(parallel=True, cache=True)
def count_fail(W, ps):
    fails = np.zeros(256, dtype=np.int64)
    tot = np.zeros(256, dtype=np.int64)
    chunk = (W + 255) // 256
    for c in prange(256):
        x, y = chunk_fail(c * chunk, min(W, (c + 1) * chunk), W, ps)
        fails[c] = x
        tot[c] = y
    return fails.sum(), tot.sum()

for k in range(3, len(PR) + 1):
    ps = np.array(PR[:k], dtype=np.int64)
    W = prod(PR[:k])
    f, t = count_fail(W, ps)
    print(f"w={PR[k-1]:2d}: delta = {f}/{t} = {f/t:.6f}")
