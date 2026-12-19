"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Reads /input/<id>.in and writes /output/<id>.out when the grader's
input file is present; otherwise falls back to stdin/stdout so the
program can be tested locally.

Method: trial division by the primes up to 100, a deterministic
Miller-Rabin test for 64-bit integers (the seven bases
2, 325, 9375, 28178, 450775, 9780504, 1795265022 decide every
n < 2^64), exact integer square/cube-root checks so prime squares
and cubes do not go through Pollard's rho, a short Fermat search
for products of two close primes, and Pollard's rho with Brent's
cycle search (gcd batched every 128 steps) for what is left.
Repeated inputs are answered from a cache.  Everything is seeded
deterministically from the input itself, so two runs on the same
case write identical bytes.
"""

import os
import sys
from math import gcd, isqrt

SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
    61, 67, 71, 73, 79, 83, 89, 97,
)
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for odd n > 2, n < 2^64."""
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


def pollard_brent(n):
    """Return a nontrivial factor of composite odd n.

    Brent's variant of Pollard's rho; the gcd is taken once per
    batch of 128 steps.  If a polynomial/start pair closes its
    cycle without exposing a factor (this happens for x^2 + 1
    from 2 on some inputs), the next deterministic pair is tried.
    """
    for c in (1, 2, 3, 5, 7, 11, 13, 17):
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
            if r > 1 << 24:  # far past any 62-bit expectation; retry
                g = n
                break
        if g == n:
            # Backtrack one step at a time through the last batch.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    raise ArithmeticError("pollard_brent failed to split %d" % n)


def sigma(x, cache):
    """Sum of all positive divisors of x."""
    got = cache.get(x)
    if got is not None:
        return got
    n = x
    fac = {}
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n > 1:
        # Stack of (value, exponent multiplier).  The multiplier
        # lets a perfect square contribute its root's exponents
        # doubled without factoring the root twice.
        stack = [(n, 1)]
        while stack:
            m, mult = stack.pop()
            if m == 1:
                continue
            root = isqrt(m)
            if root * root == m:
                stack.append((root, mult * 2))
                continue
            if is_prime(m):
                fac[m] = fac.get(m, 0) + mult
                continue
            # Perfect cube (prime cubes are the costly case for
            # rho: the factor is ~m^(1/3), so rho needs ~m^(1/6)
            # steps).  A float cube root lands within a step or
            # two of the true root at this size; correct exactly.
            r = round(m ** (1.0 / 3.0))
            while (r + 1) ** 3 <= m:
                r += 1
            while r ** 3 > m:
                r -= 1
            if r > 1 and r * r * r == m:
                stack.append((r, mult * 3))
                continue
            # Fermat: if m = p*q with p, q close, a = (p+q)/2 is
            # only a few steps above sqrt(m) and a^2 - m is the
            # square ((q-p)/2)^2.  48 steps cost microseconds and
            # can save a full rho run on near-square semiprimes.
            d = 0
            a = root
            b2 = root * root - m
            for _ in range(48):
                a += 1
                b2 += 2 * a - 1
                b = isqrt(b2)
                if b * b == b2 and a - b > 1:
                    d = a - b
                    break
            if not d:
                d = pollard_brent(m)
            stack.append((d, mult))
            stack.append((m // d, mult))
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[x] = total
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    xs = nums[1:1 + count]
    cache = {}
    out = [str(sigma(x, cache)) for x in xs]
    return ("\n".join(out) + "\n").encode()


def main():
    in_path = None
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        in_path = "/input/" + sorted(names)[0]
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
        result = solve(data)
        stem = os.path.basename(in_path)[:-3]
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
