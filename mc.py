"""Monte Carlo estimate (NOT rigorous) of delta(w) for larger w."""
import random, sys
from sympy import primerange
random.seed(1)
for w in [23, 50, 100, 200, 400, 1000]:
    ps = list(primerange(2, w + 1)); W = 1
    for p in ps: W *= p
    fail = 0; T = 20000
    for _ in range(T):
        while True:
            P = random.randrange(W, 2 * W)
            if all(P % p for p in ps): break
        good = False
        for j, p in enumerate(ps):
            if (P + 1) % p == 0: continue
            Q = P // p
            if all(Q % q for q in ps[:j]):
                good = True; break
        fail += not good
    print(f"w={w}: delta ~ {fail/T:.4f}  (+- {2*(fail*(T-fail)/T)**0.5/T:.4f})")
