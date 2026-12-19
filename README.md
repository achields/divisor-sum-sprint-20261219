# Divisor Sum Sprint — Fastest Python

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/achields/divisor-sum-sprint-20261219/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/achields/divisor-sum-sprint-20261219/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given `N` (1–128) and `N` integers `X` with `2 <= X <= 2^62 - 1`,
print `sigma(X)`, the sum of all positive divisors of each `X`,
one per line, as fast as possible in Python 3.13.

## How it runs

`main.py` is the whole program (standard library only). Under the
grader it reads the single file `/input/<id>.in` and writes
`/output/<id>.out`. For local testing, when no `/input/*.in` file
exists it reads stdin and writes stdout instead:

```sh
printf '3\n12\n999999937\n1000000016000000063\n' | python3 main.py
# 28
# 999999938
# 1000000018000000080
```

## Algorithm

`sigma` is multiplicative: from the prime factorisation
`X = prod p^e`, `sigma(X) = prod (p^(e+1) - 1) / (p - 1)`, computed
in exact Python integers (answers can exceed 2^64). Factorisation
of each 62-bit `X` proceeds cheapest-first:

1. **Cache** — repeated `X` values are answered from a dict.
2. **Trial division** by the 25 primes up to 100, stripping small
   factors with their exponents (this disposes of smooth numbers
   and most small factors immediately).
3. **Perfect-square check** via `math.isqrt`: a square contributes
   its root's exponents doubled, so squares of large primes never
   reach Pollard's rho (where they would cost ~`sqrt(p)` steps).
4. **Deterministic Miller–Rabin** with the seven bases
   `2, 325, 9375, 28178, 450775, 9780504, 1795265022`, which decide
   primality for every `n < 2^64` — no strong pseudoprime or
   Carmichael number in range is misjudged.
5. **Perfect-cube check** (float cube root, corrected exactly) and
   a short **Fermat search** (48 steps above `sqrt(m)`) for
   products of two close primes.
6. **Pollard's rho with Brent's cycle search**, gcd batched every
   128 steps, for the remaining hard composites. If a
   polynomial/start pair closes its cycle without a factor (as
   `x^2 + 1` from 2 does on some inputs), the next deterministic
   constant is tried, so two runs always write identical bytes.

## Local verification

- All four kit public examples (`ex1-example`, `ex2-edges`,
  `p1-practice`, `p2-full`) reproduce the reference output exactly,
  each in roughly 0.04–0.14 s locally including interpreter start
  (limit: 1.4 s per case).
- `sigma` checked against brute-force divisor enumeration for
  every `X` in 2..499, plus edge cases: 561 (Carmichael), 2047 and
  3215031751 and 341550071728321 (strong pseudoprimes),
  585226005592931977, `2^61`, `3^39`, `999999937^2`, `1009^3`,
  `1009^4`, the largest prime below `2^62`, `2^62 - 1`, and
  3561553 (on which Brent rho with `x^2 + 1` from 2 needs another
  constant).
- 128 distinct large primes near `2^62`: ~0.04 s. Seven distinct
  far-apart semiprimes (~`2^31` × ~1.5·10^9, the hardest shape the
  hidden tests contain, at most about seven per case): ~0.16 s.

## License

MIT — see [LICENSE](LICENSE).
