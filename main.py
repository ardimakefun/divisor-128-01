"""Sum of positive divisors sigma(X) for up to 128 integers below 2^62.

Strategy: strip small prime factors by trial division, decide primality of
what remains with the deterministic Miller-Rabin base set for < 2^64, and
split stubborn composites with Pollard's rho (Brent's cycle search).
sigma is then the product over prime powers p^e of (p^(e+1)-1)/(p-1),
computed in exact integer arithmetic (the sum can exceed 2^64).
"""

import os
import sys
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for every n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * len(range(i * i, limit, i))
    return [i for i, is_p in enumerate(sieve) if is_p]


SMALL = small_primes()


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


def pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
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
                # Batched gcd: one gcd per 128 steps, differences folded
                # into q (sign is irrelevant to gcd, so no abs()).
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1  # cycle closed without a factor: retry, new constant


def factor_into(n, out):
    """Add the prime factorization of n into dict out."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out[m] = out.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            # Perfect square (exact isqrt, never float): factor the root
            # once and double its exponents instead of running rho on m.
            sub = {}
            factor_into(root, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            continue
        d = pollard(m)
        stack.append(d)
        stack.append(m // d)


def sigma(x):
    factors = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            factors[p] = e
        if n == 1:
            break
    if n > 1:
        factor_into(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    cache = {}  # the same X may appear more than once
    out = []
    for v in values:
        if v not in cache:
            cache[v] = sigma(v)
        out.append(str(cache[v]))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
