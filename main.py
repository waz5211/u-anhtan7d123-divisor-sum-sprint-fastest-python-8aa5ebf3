"""Divisor-sum sprint: sigma(X) for X < 2^62, exact and fast.

Strategy per number: deterministic Miller-Rabin for < 2^64 first
(primes finish immediately), strip small prime factors, then Brent's
variant of Pollard's rho with batched gcd for the hard composite
remainder, with a perfect-square shortcut.  Sigma is multiplicative,
so it is assembled from the prime factorisation.
"""

import glob
import math
import os
import sys


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = _small_primes()

# Deterministic Miller-Rabin bases for n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n, seed):
    """Return a nontrivial factor of composite n (Brent + batched gcd).

    Polynomial constants come from a splitmix64 stream seeded by n, so
    runs are deterministic without importing random.
    """
    if n % 2 == 0:
        return 2
    gcd = math.gcd
    state = seed
    while True:
        state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        y = (z ^ (z >> 31)) % n
        state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        c = (z ^ (z >> 31)) % n or 1
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > m:
                    steps = m
                for _ in range(steps):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue  # unlucky polynomial; retry with fresh constants
        return g


def _factor(n, out, seed):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = math.isqrt(n)
    if r * r == n:
        _factor(r, out, seed)
        _factor(r, out, seed ^ 0xA0761D6478BD642F)
        return
    d = _brent(n, seed)
    _factor(d, out, seed)
    _factor(n // d, out, seed ^ 0xE7037ED1A0B428DB)


def sigma(n):
    # Miller-Rabin first: primes (common in the tests) finish here, and
    # composites usually fall to the first witness base, so this is
    # cheaper than trial-dividing everything up front.
    if is_prime(n):
        return n + 1
    factors = {}
    rest = n
    for p in SMALL:
        if p * p > rest:
            break
        if rest % p == 0:
            e = 0
            while rest % p == 0:
                rest //= p
                e += 1
            factors[p] = e
            if rest == 1:
                break
    if rest > 1:
        _factor(rest, factors, n ^ 0x9E3779B97F4A7C15)
    result = 1
    for p, e in factors.items():
        # 1 + p + ... + p**e
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(values):
    cache = {}
    lines = []
    for v in values:
        ans = cache.get(v)
        if ans is None:
            ans = cache[v] = sigma(v)
        lines.append(str(ans))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    inputs = sorted(glob.glob(os.path.join(in_dir, "*.in")))
    if inputs:
        src = inputs[0]
        with open(src, "rb") as fh:
            data = fh.read().split()
        values = [int(tok) for tok in data[1:]]
        out = solve(values)
        os.makedirs(out_dir, exist_ok=True)
        name = os.path.basename(src)[:-3] + ".out"
        with open(os.path.join(out_dir, name), "w") as fh:
            fh.write(out)
    else:
        # Local-testing fallback only; the grader always provides /input.
        data = sys.stdin.buffer.read().split()
        if not data:
            return
        values = [int(tok) for tok in data[1:]]
        sys.stdout.write(solve(values))


if __name__ == "__main__":
    main()
