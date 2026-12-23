# Erdős problem 430: computation and a density bound

José Bernabeu Navarrete · Partial result · AI roles at the end

## Problem

Fix n and set a_1=n−1. For k≥2 let a_k be the greatest integer in
(1,a_{k−1}) all of whose prime factors exceed n−a_k, for as long as one
exists. Is it true that, for all large n, not every a_k is prime?

The terms a_k are exactly the elements of S(n)={1<m<n : p(m)>n−m}, in
decreasing order, where p(m) is the least prime factor of m. Call n
*bad* if S(n) consists of primes only. Problem 430 asks whether only
finitely many n are bad. This is the first question of problem 385:
n is bad exactly when F(n)≤n, with F(n)=max over composite m<n of
m+p(m) (OEIS A322292, A322293).

## Criterion

**Lemma.** Let n≥5.
1. If n−1 is composite, then n is good, since m=n−1 lies in S(n).
2. n is good if and only if some prime p with p∤n has Q=⌊(n−1)/p⌋≥p
   and every prime factor of Q is ≥p.

*Proof.* Let m∈S(n) be composite and p=p(m). Then m is a multiple of p
in (n−p, n−1]. That interval contains at most one multiple of p, namely
p⌊(n−1)/p⌋, and that multiple exceeds n−p exactly when p∤n. Write m=pQ.
Since p(m)=p, every prime factor of Q is ≥p, and Q≥p because m is
composite. The converse is the same computation read backwards. □

## Computation

`search.py N` runs a segmented sieve of primes P≤N and tests n=P+1 with
the criterion (numba, 16 threads). The flag `--brute M` also applies
the definition directly, through F(n), up to M and checks that both
lists agree. The runs:

- up to 2·10^6 the criterion and brute force agree: 100 bad n;
- up to 10^9: 100 bad n, the largest 267680 (17 s);
- up to 10^11: still exactly 100 bad n, the largest 267680 (1832 s).

So every bad n ≤ 10^11 is ≤ 267680, extending the published range
(10^8, OEIS b-file of A322293) by a factor 1000.

The OEIS b-file of A322293 has 100 terms (annotated "all terms ≤ 10^8"); our
list also has 100 terms and agrees with the 59 terms shown on the OEIS page
(up to 1064). The b-file itself was not downloaded.

## Density among shifted primes

By the lemma every bad n has the form P+1 with P prime. Fix w. For
P>w², whether some prime p≤w is a witness depends only on P mod w#,
because ⌊P/p⌋ mod ℓ depends only on P mod pℓ. Let δ(w) be the
proportion of reduced classes mod w# with no witness p≤w. Primes are
equidistributed over reduced classes mod w#, so

    limsup_{x→∞} #{bad n≤x} / π(x) ≤ δ(w).

`density.py` computes δ(w) exactly by enumerating every reduced class:

| w | δ(w) |
|---|---|
| 11 | 301/480 = 0.6271 |
| 13 | 3004/5760 = 0.5215 |
| 17 | 39755/92160 = 0.4314 |
| 19 | 596145/1658880 = 0.3594 |
| 23 | 10950645/36495360 = 0.3001 |

**Theorem.** At most 30.01% of shifted primes are bad, in upper
relative density.

Monte Carlo (`mc.py`, 20000 samples, not rigorous) gives
δ(50)≈0.108, δ(100)≈0.022, δ(200)≈0.0013 and δ(400)≈0. This suggests
δ(w)→0, that is, relative density zero. The natural proof uses Lévy's
conditional Borel–Cantelli. Given P mod (p−1)#, the residue r=P mod p is
uniform on [1,p−1], and p is a witness exactly when r≤p−2 and P−r has
no prime factor below p. A Gallagher-type second moment for rough
numbers in random windows would then finish the argument. That second
moment is not carried out here.

## Context and limits

Tao (blog, 19 Aug 2024, "Erdős problem 385, the parity problem, and
Siegel zeroes") explains why a complete answer appears to need a
breakthrough on the parity problem. The results here are a computation
and a positive-proportion statement only. They do not claim the full
problem.

## AI use

Claude (Claude Code, Opus) found the criterion, wrote all scripts and
ran them. No independent human verification.
