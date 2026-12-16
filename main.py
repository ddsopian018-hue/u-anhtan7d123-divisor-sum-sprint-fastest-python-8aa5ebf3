"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Technique, tuned for CPU time:
  * Small factors are stripped with one primorial gcd: gcd(X, P mod X)
    where P is the product of the primes below 5000, then the distinct
    small primes are located by gcd against eight chunk primorials --
    far cheaper than trial-dividing every X by 669 primes.
  * The remainder (no prime factor below 5000) is checked for being a
    perfect square or cube first, so prime powers factor through their
    root instead of Pollard rho.
  * Primality is exact: Miller-Rabin with bases (2, 7, 61) below 2^32
    and Sinclair's seven bases below 2^64, so strong pseudoprimes and
    Carmichael numbers are still caught.
  * Hard remainders split with Pollard's rho in Brent's form: gcd
    batched every 128 steps, the inner loop hand-unrolled eight steps
    at a time with the difference product reduced once per group.
    The polynomial constant is derived from n (so the planted
    x^2+1-from-2 failure cases do not apply), with the next constant
    tried whenever a cycle closes without a factor.
Sigma is assembled multiplicatively from the factorisation in exact
Python integers (answers can pass 2^64), with a cache for repeated X.
"""

import os
from math import gcd, isqrt, prod

# Primes below 5000, sieved once at start-up, grouped into eight chunks
# whose primorials locate small factors by gcd.
_LIMIT = 5000
_sieve = bytearray(b"\x01") * _LIMIT
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 71):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
_PRIMES = [i for i in range(_LIMIT) if _sieve[i]]
del _sieve, _i
_CHUNKS = []
_per = (len(_PRIMES) + 7) // 8
for _i in range(0, len(_PRIMES), _per):
    _group = _PRIMES[_i : _i + _per]
    _CHUNKS.append((_group, prod(_group)))
del _i, _per, _group
_PRIMORIAL = prod(chunk for _, chunk in _CHUNKS)
_LIMIT_SQ = _LIMIT * _LIMIT

# Deterministic Miller-Rabin bases: (2, 7, 61) decide every n < 2^32;
# Sinclair's seven bases decide every n < 2^64.
_MR_SMALL = (2, 7, 61)
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n, _pow=pow):
    """Exact primality; n has no prime factor below 5000."""
    bases = _MR_SMALL if n < 4294967296 else _MR_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        x = _pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n (no factor below 5000).

    Brent cycle search, gcd batched every 128 steps, inner loop
    unrolled by eight with one modular reduction of the accumulated
    difference product per group.  A polynomial whose cycle closes
    without splitting n, or that runs implausibly long, is abandoned
    for the next constant.
    """
    c = 1 + (n % 1000003)
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= 1 << 21:
            x = y
            i = r
            while i >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 4
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                m = 128 if r - k > 128 else r - k
                i = m
                while i >= 8:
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
                    q = (q * d) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                    i -= 1
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            steps = 0
            while g == 1 and steps < 100000:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1  # this polynomial closed without a factor; try another


def factor_into(n, mult, out):
    """Add the prime factorisation of n to dict out, exponents scaled
    by mult.  Invariant: n has no prime factor below 5000, so a
    leftover below 5000^2 must itself be prime."""
    if n == 1:
        return
    if n < _LIMIT_SQ:
        out[n] = out.get(n, 0) + mult
        return
    root = isqrt(n)
    if root * root == n:
        factor_into(root, mult * 2, out)
        return
    guess = round(n ** (1 / 3))
    for cand in (guess - 1, guess, guess + 1):
        if cand > 1 and cand * cand * cand == n:
            factor_into(cand, mult * 3, out)
            return
    if is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    d = pollard_brent(n)
    factor_into(d, mult, out)
    factor_into(n // d, mult, out)


def sigma(x):
    """Sum of all positive divisors of x."""
    factors = {}
    rest = x
    if rest < _LIMIT:
        # Tiny X: plain trial division beats the primorial mod.
        for p in _PRIMES:
            if p * p > rest:
                break
            if rest % p == 0:
                exponent = 0
                while rest % p == 0:
                    rest //= p
                    exponent += 1
                factors[p] = exponent
                if rest == 1:
                    break
        if rest > 1:
            factors[rest] = 1
        result = 1
        for p, exponent in factors.items():
            result *= p + 1 if exponent == 1 else (p ** (exponent + 1) - 1) // (p - 1)
        return result
    g = gcd(rest, _PRIMORIAL % rest)
    if g > 1:
        # g is the product of the distinct primes below 5000 dividing
        # x; locate them chunk by chunk and divide out full powers.
        for group, chunk in _CHUNKS:
            if g == 1:
                break
            if gcd(g, chunk) == 1:
                continue
            for p in group:
                if p * p > g:
                    break
                if g % p == 0:
                    exponent = 0
                    while rest % p == 0:
                        rest //= p
                        exponent += 1
                    factors[p] = exponent
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
        if g > 1:
            # What remains of g is a single prime below 5000.
            exponent = 0
            while rest % g == 0:
                rest //= g
                exponent += 1
            factors[g] = exponent
    if rest > 1:
        factor_into(rest, 1, factors)
    result = 1
    for p, exponent in factors.items():
        if exponent == 1:
            result *= p + 1
        else:
            result *= (p ** (exponent + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    cache = {}
    lines = []
    for token in data[1:]:
        x = int(token)
        value = cache.get(x)
        if value is None:
            value = sigma(x)
            cache[x] = value
        lines.append(str(value))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
