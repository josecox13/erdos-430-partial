"""Exceptions for Erdős problems 430 / 385 up to a bound N.

n >= 5 is *bad* when every composite m < n has m + p(m) <= n (p = least prime
factor); equivalently the sequence of problem 430 for n consists of primes only.

Criterion used (proved in README):
  * if n-1 is composite then m = n-1 shows n is good, so bad n have n-1 prime;
  * n is good iff some prime p with p does not divide n has Q = floor((n-1)/p) >= p
    and every prime factor of Q is >= p (then m = pQ works, and every witness
    m has this form with p = p(m)).

Usage: python search.py N [--brute M]
"""
import sys, time
import numpy as np
from numba import njit, prange

def small_primes(limit):
    s = np.ones(limit + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

@njit(cache=True)
def is_good(n, ps):
    # n-1 is prime here; search a witness prime p
    for j in range(ps.shape[0]):
        p = ps[j]
        Q = (n - 1) // p
        if Q < p:
            return False
        if n % p == 0:
            continue
        ok = True
        for i in range(j):
            if Q % ps[i] == 0:
                ok = False
                break
        if ok:
            return True
    raise ValueError("prime table too short")

@njit(parallel=True, cache=True)
def scan(lo, seg, nseg, ps, out, cnt):
    # segment k covers [lo + k*seg, lo + (k+1)*seg)
    for k in prange(nseg):
        a = lo + k * seg
        b = a + seg
        sieve = np.ones(seg, dtype=np.bool_)
        for j in range(ps.shape[0]):
            p = ps[j]
            if p * p >= b:
                break
            start = max(p * p, ((a + p - 1) // p) * p)
            for x in range(start - a, seg, p):
                sieve[x] = False
        c = 0
        for x in range(seg):
            P = a + x
            if P < 4 or not sieve[x]:
                continue
            if not is_good(P + 1, ps):
                if c < out.shape[1]:
                    out[k, c] = P + 1
                c += 1
        cnt[k] = c

def brute(M):
    # direct definition, independent of the criterion
    lpf = np.zeros(M + 1, dtype=np.int64)
    for i in range(2, M + 1):
        if lpf[i] == 0:
            lpf[i::i][lpf[i::i] == 0] = i
    bad, F = [], 0
    for n in range(5, M + 1):
        m = n - 1
        if lpf[m] != m:
            F = max(F, m + lpf[m])
        if F <= n:
            bad.append(n)
    return bad

if __name__ == "__main__":
    N = int(float(sys.argv[1]))
    ps = small_primes(int(N ** 0.5) + 10)
    if "--brute" in sys.argv:
        M = int(float(sys.argv[sys.argv.index("--brute") + 1]))
        b = brute(M)
        print("brute up to", M, ":", len(b), "bad, last", b[-1])
    seg = 1 << 22
    nseg = (N + seg - 1) // seg
    out = np.zeros((nseg, 256), dtype=np.int64)
    cnt = np.zeros(nseg, dtype=np.int64)
    t = time.time()
    scan(0, seg, nseg, ps, out, cnt)
    assert cnt.max() <= 256
    bad = sorted(int(v) for k in range(nseg) for v in out[k, :cnt[k]] if v <= N)
    print(f"N={N}: {len(bad)} bad n, largest {bad[-1] if bad else None}, {time.time()-t:.1f}s")
    print(bad)
    if "--brute" in sys.argv:
        assert [v for v in bad if v <= M] == b, "criterion disagrees with brute force"
        print("criterion agrees with brute force up to", M)
