# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/qingwaUU/crack-128-factorer-1151/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/qingwaUU/crack-128-factorer-1151/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

Factors up to 128 integers (each between 2 and 2^62 - 1) into primes,
as fast as pure Python 3.13 (standard library only) allows.

## How it runs

`main.py` reads the single `<id>.in` file in `/input` — first line
`N`, then `N` integers, one per line — and writes `/output/<id>.out`
with one line per input number: its prime factors in non-decreasing
order, with multiplicity, separated by single spaces. It is run as
`python3 -P -s main.py` with stdin closed and prints nothing.

## Algorithm

Most numbers in a batch are prime or carry a small factor, so the
cheap paths are made as cheap as possible and Pollard's rho only
sees the genuinely hard composites:

1. **Primorial gcd stripping.** One `gcd` against the product of the
   primes up to 47 (a C-speed call) reveals whether a number has
   any small factor; only then are those primes extracted, with
   multiplicity. Smooth numbers and prime powers of small primes
   finish here.
2. **Perfect-square split.** An `isqrt` check splits squares of
   large primes instantly, before any primality test is paid
   for them.
3. **Deterministic Miller-Rabin.** Primality of the remainder is
   decided exactly: bases (2, 7, 61) below 4,759,123,141, bases
   (2, 3, 5, 7, 11) below 2,152,302,898,747, and the 7-base set
   [2, 325, 9375, 28178, 450775, 9780504, 1795265022] above that,
   which is proven exact for all n < 2^64. Strong pseudoprimes and
   Carmichael numbers cannot slip through.
4. **Brent's Pollard rho, with a Pollard p-1 interrupt.**
   Remaining composites are split with Brent's cycle search, gcd
   batched every 128 steps, the advance loop unrolled by 4,
   deterministic polynomials x^2 + c for c = 1, 2, 3, ... (same
   input, same bytes out), single-step backtracking when a batch
   gcd collapses to n, and a fresh polynomial on failure. If rho
   has not split a large composite after its r = 512 block — so
   the smallest factor is probably big — a Pollard p-1 stage
   interrupts it: one C-speed modular exponentiation with
   exponent lcm(1..1500) splits the number whenever some prime
   factor p has 1500-smooth p - 1, about a sixth of random
   31-bit-factor semiprimes in local measurement, for roughly
   0.45 ms instead of ~13 ms of Python rho walking. A larger
   bound or a second stage cost more in exponentiation time
   than they saved, and an earlier stage was paid by medium
   composites that rho finishes on its own. If the stage finds
   nothing, rho resumes with its state intact.

Duplicate inputs are factored once and cached. Imports are kept to
`os` plus `math.gcd`/`math.isqrt` so interpreter startup — part of
the timed budget — stays minimal, and all input parsing is a single
`map(int, data.split())` over the raw bytes.

## Sample

Input (`/input/sample.in`):

```
3
360
999999937
1000000016000000063
```

Output (`/output/sample.out`):

```
2 2 2 3 3 5
999999937
1000000007 1000000009
```

## License

MIT — see [LICENSE](LICENSE).
