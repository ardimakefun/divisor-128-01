# Divisor-sum solver for the 128 Big Numbers bounty: derivative of the
# Divisor Sum Sprint solver built in the same session (same sigma core,
# /input-file entry point). Primorial-gcd small-factor strip, deterministic
# Miller-Rabin, Pollard p-1 stage 1, Pollard-Brent batch-8 gcd.
import os
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64 (covers the brief's < 2^62).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL = _primes_upto(10000)
# Primorial chunk tree: ~2048-bit chunks split into ~256-bit sub-chunks.
# One gcd per chunk strips every prime factor in its range; only hit
# branches are descended into, so smooth numbers never reach Pollard.
_CHUNKS = []
_chunk = 1
_subs = []
_sub = 1
_sub_primes = []
for _p in _SMALL:
    _chunk *= _p
    _sub *= _p
    _sub_primes.append(_p)
    if _sub.bit_length() > 256:
        _subs.append((_sub, tuple(_sub_primes)))
        _sub = 1
        _sub_primes = []
    if _chunk.bit_length() > 2048:
        if _sub_primes:
            _subs.append((_sub, tuple(_sub_primes)))
            _sub = 1
            _sub_primes = []
        _CHUNKS.append((_chunk, tuple(_subs)))
        _chunk = 1
        _subs = []
if _sub_primes:
    _subs.append((_sub, tuple(_sub_primes)))
if _subs:
    _CHUNKS.append((_chunk, tuple(_subs)))
del _chunk, _subs, _sub, _sub_primes, _p

# Pollard p-1 stage-1 exponent lcm(1..500), applied via C-speed pow().
_PM1_EXP = 1
for _p in _SMALL:
    if _p > 500:
        break
    _q = _p
    while _q * _p <= 500:
        _q *= _p
    _PM1_EXP *= _q
del _p, _q


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _brent(n):
    """One nontrivial factor of composite n via Pollard-Brent, batch-8 gcd."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r >> 3):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 7):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                done = 0
                while done + 8 <= lim:
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    g = gcd(d % n, n)
                    done += 8
                    if g != 1:
                        break
                while g == 1 and done < lim:
                    y = (y * y + c) % n
                    g = gcd(x - y, n)
                    done += 1
                k += lim
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _collect(n, fac):
    """Add prime factors of n (with multiplicity) into dict fac."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        _collect(r, fac)
        _collect(r, fac)
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + 1
        return
    d = 1
    if n > 1 << 40:
        d = gcd(pow(2, _PM1_EXP, n) - 1, n)
        if d == n:
            d = gcd(pow(3, _PM1_EXP, n) - 1, n)
    if d <= 1 or d >= n:
        d = _brent(n)
    _collect(d, fac)
    _collect(n // d, fac)


def sigma(n):
    if n == 1:
        return 1
    fac = {}
    m = n
    for chunk, subs in _CHUNKS:
        if m == 1:
            break
        if gcd(m, chunk) == 1:
            continue
        for sub, primes in subs:
            if gcd(m, sub) == 1:
                continue
            for p in primes:
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    fac[p] = e
                    if m == 1:
                        break
            if m == 1:
                break
    if m > 1:
        _collect(m, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        import sys

        data = sys.stdin.buffer.read()
        name = None
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for n in nums[1 : 1 + nums[0]] if nums else []:
        v = cache.get(n)
        if v is None:
            v = str(sigma(n))
            cache[n] = v
        lines.append(v)
    text = "\n".join(lines)
    if text:
        text += "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        import sys

        sys.stdout.write(text)


if __name__ == "__main__":
    main()
