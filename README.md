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

## Prior work and what is new here

*Added 23 December 2026 after the
[review of submission r8pb3y](https://erdosproblemaday.com/submission/r8pb3y).*
The density theorems below are **not new**, and stronger results were
already available:

- A. Gafni and T. Tao, *Rough numbers between consecutive primes*,
  [arXiv:2508.06463](https://arxiv.org/abs/2508.06463) (2025). All but
  O(X/log²X) of the prime gaps near X contain an m with p(m) at least the
  length of the gap. If the gap ends at P=n−1, such an m gives m+p(m)>n,
  except possibly when m is the first integer of the gap and p(m) equals
  its length. That m is even (for P>3), so the gap is a twin-prime gap,
  and there are O(X/log²X) of those. So the number of bad n in [X,2X] is
  O(X/log²X). This implies both the 30.01% bound and the
  relative-density-zero theorem, with a better rate.
- Meng Tong, *Erdős problems #385 and #463 for almost all integers*,
  [hexagon:2611.01517v2](https://hexagonmath.org/2611.01517v2), 1 December
  2026. For every κ,A>0, F(n)−n>(1−(log n)^{−κ})√n for all but
  O(N(log N)^{−A}) integers n≤N. This is much stronger than Theorems B, B′
  and C.
- A. K. Malek, *Erdős Problems #385 and #430: the size of F(n)−n for
  almost all n*, [hexagon:2612.00213](https://hexagonmath.org/2612.00213),
  2 December 2026. For every fixed ε>0, F(n)≥n+(1−ε)√n for almost all n,
  with a Lean 4 verification. According to the review, Malek also reports
  computations beyond 10^11.

What remains here is an independent confirmation of the list of bad n up
to 10^11, together with elementary, self-contained proofs of weaker
density statements. We have not refereed the preprints above.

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

So every bad n ≤ 10^11 is ≤ 267680. The OEIS b-file of A322293 covers
10^8. Larger ranges have been reported elsewhere (see "Prior work"), so
this is an independent confirmation, not a record.

The OEIS b-file of A322293 has 100 terms (annotated "all terms ≤ 10^8"); our
list also has 100 terms. The reviewer of r8pb3y compared the two and found
them equal term by term. The reviewer also reproduced the list up to 2·10^8
and the table of δ(w) below with independent code. The range up to 10^11
was not rerun.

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
δ(50)≈0.108, δ(100)≈0.022, δ(200)≈0.0013 and δ(400)≈0. The next
theorem proves that δ(w)→0.

## Relative density zero

**Theorem.** δ(w)→0 as w→∞. Hence #{bad n≤x}=o(π(x)): almost every
n with n−1 prime is good.

Since δ is nonincreasing, it suffices to show δ(2y)→0 as y→∞. Let P
be uniform over the reduced classes mod w# with w≥2y, and take P>w²,
which changes nothing because only the class matters. Put z=(log y)²,
let B be the set of primes in (y,2y], and r_p=P mod p for p∈B.

*Step 1 (a free witness).* Let A be the set of r∈[1,y] such that P−r
has no prime factor ≤y. Then A depends only on P mod y#. Suppose some
p∈B has r_p∈A, and let p* be the least such p, with r=r_p*. Then p*
is a witness. First, r≤y<p*−1, so p*∤P+1. Next, Q=⌊P/p*⌋=(P−r)/p*.
A prime ℓ≤y does not divide Q, because r∈A. A prime ℓ∈B with ℓ<p*
divides Q exactly when r_ℓ=r, since both lie in [1,ℓ−1]. That cannot
happen, because r_ℓ∉A by the minimality of p* while r∈A.

*Step 2 (conditioning).* Given P mod y#, the r_p for p∈B are
independent and uniform on [1,p−1] by the Chinese remainder theorem.
Therefore

    P(no witness ≤2y) ≤ E[∏_{p∈B}(1−|A|/(p−1))] ≤ E[exp(−c|A|/log y)],

with c=(log 2)/2, using Σ_{p∈B}1/(p−1)≥c/log y for large y (Mertens).

*Step 3 (|A| is large with high probability).* Let R_0 be the set of
r∈[1,y] such that r≢P mod ℓ for every prime ℓ≤z. This is one excluded
class for each such prime. The fundamental lemma of sieve theory
(level √y, with s=log y/(4 log log y)→∞) gives
|R_0|≥½ y ∏_{ℓ≤z}(1−1/ℓ) for every choice of classes. Given P mod z#,
the residues s_ℓ=P mod ℓ for ℓ∈(z,y] are independent and uniform on
[1,ℓ−1], and |A|=Σ_{r∈R_0} I_r with I_r=∏_{z<ℓ≤y}1[s_ℓ≢r mod ℓ]. So

    μ := E|A| ≥ |R_0| ∏_{z<ℓ≤y}(1−1/(ℓ−1)) ≫ y/log y.

For r≠r' in R_0 with d=r−r', a factor-by-factor comparison gives

    E[I_r I_r'] ≤ E[I_r] E[I_r'] ∏_{ℓ | d, ℓ>z} (ℓ−1)/(ℓ−2).

Since |d|<y, at most log y/log z primes ℓ>z divide d. The product is
therefore at most exp(log y/((z−2)log z)) ≤ 1+η with
η≤2/(log y·log log y). It follows that Var|A| ≤ μ+ημ², and by
Chebyshev P(|A|<μ/2) ≤ 4/μ+4η.

*Conclusion.* We get δ(2y) ≤ 4/μ+4η+exp(−cμ/(2 log y)) →0, because
μ≫y/log y. □

Remark. Siegel–Walfisz applies with a modulus (2y)#≤(log x)^A, so
one can take y≍log log x. This gives a quantitative bound of the form
#{bad n≤x}≪π(x)/log log log x, which is not optimized here.

## Problem 385, second question: F(n)−n→∞ almost everywhere

Problem 385 also asks whether F(n)−n→∞. A witness p for n (as in the
lemma) with r=(n−1) mod p gives m=p⌊(n−1)/p⌋ and

    F(n)−n ≥ m+p−n = p−1−r.

**Theorem B.** For large x, all n≤x except
O(x/(log log x·log log log x)) of them satisfy F(n)≥n+(1/6)log x−1.
In particular F(n)−n→∞ along a set of density 1. For every fixed K,
the n with n−1 prime and F(n)≤n+K also have relative density 0 among
shifted primes.

*Proof.* Repeat the proof above with N=n−1 in place of P, with N
uniform over all residues mod (2y)#, and with A replaced by
A'={r∈[1,y/2] : N−r has no prime factor ≤y}. The least p*∈B with
N mod p*∈A' is a witness as before, and its margin is
p*−1−r ≥ y/2−1. In Step 3 the residues s_ℓ are uniform on
[0,ℓ−1]. The same estimates hold, with ℓ/(ℓ−1) in place of
(ℓ−1)/(ℓ−2). Hence the n with no such witness have density
ε(y) ≪ 1/(log y·log log y) in each period mod (2y)#. Their count up to
x is at most xε(y)+(2y)#+O(y²). Choose y=(log x)/3, so that
(2y)#=e^{θ(2y)}≤x^{0.68} by Rosser–Schoenfeld (θ(t)<1.01624t). The
shifted-prime statement follows from Dirichlet with y fixed. □

**Theorem B′ (sharper exceptional set).** For large x, all n≤x except
O(x(log log x)²/log x) of them satisfy F(n)≥n+(1/6)log x−1.

*Proof.* Use a direct second moment over N=n−1 uniform mod M=(2y)#,
instead of taking the least witness. Count the events E_{p,r}: p a
prime in (y,2y], 1≤r≤p/2, N≡r (mod p), and N−r has no prime factor
ℓ<p. For N≥4y², each event is a witness (p∤n because r≠p−1) with
margin p−1−r ≥ y/2−1. By CRT the moments are exact:
P(E_{p,r})=V(p)/p, where V(p)=∏_{ℓ<p}(1−1/ℓ). Events with the same p
are disjoint. For p<p',
P(E∩E')=(V(p)V(p')/(pp'))·𝔖_p(r−r')·[p∤r−r']/(1−1/p), where
𝔖_p(d)=∏_{ℓ<p,ℓ|d} ℓ/(ℓ−1)·∏_{ℓ<p,ℓ∤d}(1−1/(ℓ−1)²). Expand 𝔖_p in
Ramanujan sums. For each fixed r, the number of r' ≡ r (mod e) is
within 1 of the expected count, which gives
Σ_{r,r'}𝔖_p(r−r') = (#pairs)+O(y log y). Hence
E Z² ≤ EZ+(1+O(log y/y))(EZ)², with EZ≫y/log²y, and so
P(Z=0)≪log²y/y. Conclude as in Theorem B with y=(log x)/3. The
details are written out for the mirror problem 463 in
[erdos-463-partial](https://github.com/josecox13/erdos-463-partial)
(Theorem 2 and its lemma), where the same events appear with u=−r. □

**Theorem C (larger margins, proof sketch).** There is an absolute
constant c>0 such that, for every s≥10 and every x≥x_0(s),

    #{n≤x : F(n)−n < x^{1/(10s)}} ≪ (e^{−cs}+o(1))·x.

Consequently, for any ψ(n)→∞, F(n)−n ≥ n^{1/ψ(n)} for almost all n.

*Sketch.* Put y=x^{1/(10s)} and N=n−1. Let Z(N) be the number of pairs
(p,r) such that p is a prime in (y,2y], 1≤r≤y/2, N≡r mod p and N−r has
no prime factor <p. Every such pair is a witness with margin ≥y/2−1.
Bound P(Z=0)≤Var Z/(EZ)² over n≤x.

- First moment. For fixed (p,r), sieve the N≤x in the class r mod p by
  the primes <p, excluding p, with the one-dimensional fundamental
  lemma at level x^{1/2}. The sifting parameter is ≥5s, which gives
  EZ=(1+O(e^{−cs}))Σ_{p,r}V(p)/p ≍ y/log²y, where V(p)=∏_{ℓ<p}(1−1/ℓ).
- Second moment. Pairs with the same p and r≠r' are incompatible.
  For p≠p', the two-dimensional fundamental lemma applied to
  (N−r)(N−r') in a class mod pp' gives main terms
  (V(p)V(p')/(pp'))·𝔖(r−r') with relative error O(e^{−cs}). Here
  𝔖(d)=∏_{ℓ|d}ℓ/(ℓ−1)·∏_{ℓ∤d}(1−1/(ℓ−1)²), over ℓ<min(p,p') with
  ℓ≠p,p', and the remaining primes in [min,max) give the plain factor.
  The pairs with r=r' contribute O(EZ/log y).
- Singular series. Expand 𝔖 with Ramanujan sums,
  𝔖(d)=Σ_{q|P(2y)} (μ(q)²/φ(q)²) c_q(d), because each local factor
  is 1+c_ℓ(d)/(ℓ−1)². Since c_q(d)=Σ_{e|(q,d)}μ(q/e)e, the sum over
  pairs Σ_{r,r'≤h} c_q(r−r') is O(hσ(q)) for q>1, with h=y/2. So the
  average of 𝔖 over the pairs is 1+O(h^{−1}Σ_q σ(q)/φ(q)²)
  =1+O(log y/y), as in Gallagher's lemma.
- Hence Var Z ≤ EZ + (EZ)²·O(e^{−cs}+log y/y), and so
  P(Z=0) ≪ e^{−cs}+o(1). □

These are textbook tools: Friedlander–Iwaniec, *Opera de Cribro*,
Thm 6.9 / Cor. 6.10 for the fundamental lemma; Gallagher (1976) for the
singular-series average. Every constant is effective, but the details
are not written out here. Theorem B is the fully explicit,
self-contained version with margin log n.

Numerically (`margin.py`): every n in [10^7,10^8) has F(n)−n ≥ 0.433√n.
The minimum is at n=10702487, and the median of (F(n)−n)/√n is 0.879.
This is consistent with the Erdős–Eggleton–Selfridge expectation
F(n)≥n+(1−o(1))√n. Theorem B is far weaker: log n instead of √n.

## Context and limits

Tao (blog, 19 Aug 2024, "Erdős problem 385, the parity problem, and
Siegel zeroes") explains why a complete answer appears to need a
breakthrough on the parity problem. The results here are a computation, a
positive-proportion statement and a relative-density-zero theorem, the last
two superseded by the work cited under "Prior work". They do not claim the
full problem.

## AI use

Claude (Claude Code, Opus) found the criterion, wrote all scripts and
ran them. No independent human verification.
