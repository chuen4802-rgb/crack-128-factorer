"""Fastest factorer for batches of up to 128 integers below 2^62.

Strategy, tuned for the known mix (a few hard semiprimes, many primes,
smooth numbers, small-times-large products and prime powers):

* one batch gcd against the primorial of the primes below 1000 decides
  whether any small factor exists, instead of 168 separate trial
  divisions; the prime list is only walked when the gcd says a factor
  is really there;
* deterministic Miller-Rabin: size-tiered small bases below 3e12 and
  the seven bases known to decide every integer below 2^64 above it,
  so planted strong pseudoprimes and Carmichael numbers are caught;
* exact square and cube checks (isqrt / adjusted float cube root)
  before any rho work, which removes prime powers instantly;
* Pollard rho with Brent's cycle search and a product-accumulated
  gcd every BATCH steps, deterministic polynomial sequence, so two
  runs write identical bytes;
* duplicate inputs are answered from a cache.
"""

import os
from math import gcd, isqrt, prod

BATCH = 32
TRIAL = 1000
PM1_AT_R = 2048
PM1_B = 2000


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


PRIMES = _primes_upto(TRIAL)
PRIMORIAL = prod(PRIMES)
_CACHE = {}


def _is_prime(n):
    """Deterministic for n < 2^64; n is coprime to the primes < 1000."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 3000000000:
        bases = (2, 3, 5, 7)
    elif n < 1000000000000:
        bases = (2, 3, 5, 7, 11)
    elif n < 3000000000000:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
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


def _rho(n, c=1):
    """Brent's rho: a nontrivial factor of composite n.

    The gcd product is accumulated four steps at a time before
    reducing modulo n, which measurably beats reducing every step.
    Once the block size reaches PM1_AT_R the number has resisted a
    few thousand rho steps, so one Pollard p-1 attempt (C-speed
    pow) is interleaved; if it fails, rho resumes the same sequence
    with no progress lost.
    """
    batch = BATCH
    while True:
        y = 2
        r = 32
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= 1 << 22:
            if r == PM1_AT_R:
                d = _pm1(n)
                if d is not None:
                    return d
            x = y
            for _ in range(r // 4):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = batch if batch < r - k else r - k
                for _ in range(lim // 4):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim % 4):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == 1:
            c += 1
            continue
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


_PM1_EXPONENT = None


def _pm1(n):
    """Pollard p-1 with B = PM1_B; a factor of n or None.

    The exponent is lcm(1..PM1_B), built once on first use from the
    prime powers up to PM1_B.  pow() does the exponentiation in
    C, so this costs far less than the rho run it often replaces on
    hard semiprimes, while easy numbers never reach it (rho splits
    them before the block size grows to the threshold).
    """
    global _PM1_EXPONENT
    if _PM1_EXPONENT is None:
        parts = []
        for p in _primes_upto(PM1_B):
            q = p
            while q * p <= PM1_B:
                q *= p
            parts.append(q)
        while len(parts) > 1:
            parts = [parts[i] * (parts[i + 1] if i + 1 < len(parts) else 1)
                     for i in range(0, len(parts), 2)]
        _PM1_EXPONENT = parts[0]
    g = gcd(pow(2, _PM1_EXPONENT, n) - 1, n)
    return g if 1 < g < n else None


def _factor(n):
    hit = _CACHE.get(n)
    if hit is not None:
        return hit
    out = []
    m = n
    if gcd(m, PRIMORIAL) > 1:
        for p in PRIMES:
            if m % p == 0:
                while m % p == 0:
                    out.append(p)
                    m //= p
                if m == 1:
                    break
    stack = [m] if m > 1 else []
    while stack:
        m = stack.pop()
        if m < 1000000:
            # No prime factor below 1000 survives, and 1009^2 > 10^6.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        r = round(m ** (1.0 / 3.0))
        while (r + 1) * (r + 1) * (r + 1) <= m:
            r += 1
        while r * r * r > m:
            r -= 1
        if r * r * r == m:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    result = tuple(out)
    _CACHE[n] = result
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    lines = []
    for n in nums[1:1 + nums[0]]:
        lines.append(" ".join(map(str, _factor(n))))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        os.write(1, solve(os.read(0, 1 << 20)).encode())
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        answer = solve(fh.read())
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(answer)


if __name__ == "__main__":
    main()
