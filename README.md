# Erdős #1056 — exact census of K(p) for primes p ≤ 10^6

Signed: David Balsa <davidbp87@gmail.com> (consent to publish: yes).
AI disclosure: Muse (Meta) Spark 1.3 did the work; David authorised it and
did not personally check the mathematics. No peer review.

## Problem

Erdős Problem #1056 asks: for every k ≥ 2, is there a prime p and k
consecutive nonempty intervals whose products are all ≡ 1 (mod p)?
Equivalently, are there k+1 distinct indices below p with equal factorials
mod p, for arbitrarily large k? This remains open; no prize is recorded
for #1056 in the sources checked. This package is a finite partial result
only: it does not settle unboundedness.

## Result (exact finite census)

For a prime p let

    K(p) = max over residues a of #{0 ≤ n < p : n! ≡ a (mod p)},

so K(p) − 1 is the longest chain of consecutive unit-product intervals
obtained from equal factorials (allowing the trivial interval [1,2) from
0! = 1!). We computed K(p) exactly for every prime p ≤ 1,000,000
(78,498 primes):

| K(p) | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| #primes | 2 | 9 | 30 | 181 | 1133 | 7779 | 39293 | 25964 | 3713 | 357 | 34 | 3 |

Maximum K(p) = 13, attained exactly at p = 52163, 540307, 778699.
Sum of K(p) = 651831; sum of K(p)^2 = 5464789; FNV-1a hash of the
(p, K(p)) stream = 57da598895a0798b. First prime with K(p) >= t:
t=8,9 at 599; t=10,11 at 3011; t=12,13 at 52163 (full table in
`results.txt`). In particular no prime p <= 10^6 has K(p) >= 14.

`results.txt` is the full machine output (snapshots at powers of ten,
distribution, first prime with K(p) ≥ t for each t, sum K, sum K², and an
FNV-1a hash of the (p, K(p)) stream). `highK.txt` lists every prime
p ≤ 10^6 with K(p) ≥ 11.

## Method and verification

- `census.c`: direct factorial walk mod p for every prime p ≤ N, Barrett
  reduction, timestamped count arrays, OpenMP over blocks of 2000 primes
  with an in-order sequential merge, checkpoint after every block
  (`--resume`). Run with `nice -n 10`.
- `verify2.c`: independent second implementation via Wilson reflection,
  (p−1−n)! ≡ (−1)^(n+1) (n!)⁻¹ (mod p), splitting half-walk counts by
  parity and batch-inverting residues. It agrees with `census.c` on the
  whole range p ≤ 100,000 (distribution, sums, hash, first primes).
  Adversarial note: a first version of the reflection count missed
  residues absent from the half walk (first counterexample p = 1229,
  K = 6 not 5); the fixed candidate set is regression-tested in
  `verify.py`.
- `verify.py` (stdlib only): brute-force distribution to 1000, reflection
  agreement for p ≤ 5000, internal sums of the 10^5 table, the witness
  p = 52163 with K = 13 (indices 0, 1, 3924, 7291, 7427, 18519, 24931,
  26081, 27231, 33643, 44735, 44871, 52161, all factorials ≡ 1 mod p,
  giving 12 unit-product intervals), and negative controls (shifted
  boundary fails; previous prime 52153 has K < 13).
- `run.sh` reproduces the 10^5 census with both implementations, diffs
  them, and runs `verify.py`. `FULL=1 ./run.sh` also reruns the full
  10^6 census and diffs it against `results.txt`.
- `SHA256SUMS` covers every file in this package.

## Novelty check (2026-12-29, before computing and before publishing)

Negative searches (not a priority claim): OEIS A060427 (least prime for
each number of unit-product intervals; terms through a(15) = 34614961,
a(16) = 169916011, added Oct 2026 — a different statistic from the K(p)
distribution here), Erdős Problem a Day submissions on #1056 (Dec 2026:
average upper bound for K(p); Lean witnesses for k ≤ 13, with a scan of
primes p ≤ 100,000), Zenodo/DataCite (Dec 2026 three-interval results),
teorth/erdosproblems table (no prize), and December 2026 claims. No
published distribution of K(p) over all primes p ≤ 10^6 was found in
these searches; that is a search result, not proof of priority. The
least-prime values implied here (e.g. first K ≥ 13 at p = 52163) are
consistent with the known A060427 frontier and are not claimed as new.
Reviewer correction (31 Dec 2026): K(p) − 1 counts the trivial interval
{1} (since 0! = 1!) and OEIS A060427 does not, so e.g. K ≥ 11 already
appears at p = 3011 whereas a(10) = 27901; excluding {1}, this census
reproduces a(2) to a(12) exactly. The FNV-1a initial value used in the
code is missing a digit (the standard value is 14695981039346656037);
this does not affect the results, but the hash is not standard FNV-1a.
