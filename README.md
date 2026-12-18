# Divisor Sum Sprint: Fastest Python

![competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/waz5211/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/waz5211/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)

Entry for the make.fun competition
[Divisor Sum Sprint: Fastest Python](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` (Python 3.13, standard library only) reads the single
`/input/<id>.in` file — a count `N` followed by `N` integers
`X` with `2 <= X <= 2^62 - 1` — and writes `/output/<id>.out` with
one line per `X`: the exact sum of all positive divisors of `X`.

## Approach

Sigma is multiplicative, so the work is factoring each `X` fast:

- Deterministic Miller-Rabin for `< 2^64` (the known 7-base set) runs
  first, so prime inputs finish immediately and composites usually
  fall to the first witness base.
- Small prime factors are stripped by trial division.
- The remaining hard composite is split with Brent's variant of
  Pollard's rho, using batched gcd (one gcd per block of steps) and
  polynomial constants from a splitmix64 stream seeded by the number,
  so runs are deterministic. A perfect-square shortcut handles prime
  squares without rho iterations.
- Sigma is assembled from the factorisation as
  `prod (p^(e+1) - 1) / (p - 1)`, and repeated inputs are cached.

Run it the way the grader does:

```sh
python3 -P -s main.py
```

(with `/input/<id>.in` present; without it, the program falls back to
reading stdin and writing stdout for local testing.)
