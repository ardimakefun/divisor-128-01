# 128 Big Numbers Divisor Sum: Fastest Python

Entry for the make.fun bounty
[128 Big Numbers Divisor Sum: Fastest Python](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063).

## What it does

`main.py` (Python 3.13, standard library only) reads one test case — a count
`N` (1 to 128) followed by `N` integers `X` with `2 <= X < 2^62` — and
writes, one per line, `sigma(X)`, the exact sum of all positive divisors of
each `X` (1 and `X` included). On the grader it reads the case file from
`MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the matching `.out` file
to `MAKEFUN_OUTPUT_DIR` (fallback `/output`); with no input directory present
it falls back to stdin/stdout for local testing.

## Approach

sigma is multiplicative, so the whole job is factoring each `X` exactly and
multiplying `(p^(e+1) - 1) / (p - 1)` over its prime powers, in exact
integer arithmetic (the sum can exceed 2^64):

1. Trial division by the primes below 1,000 strips small factors and their
   exponents (smooth numbers and prime powers finish here).
2. A deterministic Miller-Rabin test with the seven bases proven for every
   `n < 2^64` decides primality of what remains, so strong pseudoprimes and
   Carmichael numbers are never taken for primes.
3. Perfect squares are detected with exact `isqrt` and factored through
   their root, with exponents doubled.
4. Remaining composites are split by Pollard's rho with Brent's cycle
   search and a gcd batched every 128 steps; if a cycle closes without a
   factor, it retries with the next polynomial constant. Both halves of
   every split are re-checked for primality before being counted.
5. Repeated values of `X` are answered from a cache.

## Verification

- Brute-force divisor sums agree for every `X` in 2..4999.
- All four public kit examples match byte-for-byte, including the edge case
  set (2^62 − 1, the largest prime below 2^62, 2^61, 3^39, prime squares,
  pseudoprimes, a Carmichael number, and a Pollard-restart product).
- Constructed cases (large primes, prime powers, semiprimes near 2^62,
  smooth numbers, random prime-power products) match sigma computed from
  their known factorizations.
- A cold-process run over 128 mixed hard numbers (including five products
  of two 31-bit primes) takes a median of about 0.36 s on local Python 3.12,
  inside the 0.75 s per-test cap.
