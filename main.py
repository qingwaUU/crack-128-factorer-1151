"""Fastest-Python factorer for up to 128 integers below 2**62.

Pipeline per number (duplicates are cached):
  1. One gcd against the primorial of the primes <= 47 strips every
     small factor at C speed; only when that gcd is nontrivial do we
     walk the small primes to extract them with multiplicity.
  2. A perfect-square check (isqrt) splits prime squares instantly,
     before any primality test is paid for them.
  3. Deterministic Miller-Rabin decides primality of what remains:
     bases (2, 7, 61) below 4,759,123,141, bases (2, 3, 5, 7, 11)
     below 2,152,302,898,747, and the known 7-base set
     [2, 325, 9375, 28178, 450775, 9780504, 1795265022] above that,
     which is exact for every n < 2**64 -- so strong pseudoprimes
     and Carmichael numbers are still classified correctly.
  4. Anything else composite goes to Brent's variant of Pollard's
     rho with batched gcd (batch 128), the advance loop unrolled
     by 4, deterministic polynomial retries (c = 1, 2, 3, ...) and
     backtracking when a batch gcd collapses to n itself.  Once
     rho's r = 512 block has passed without a split -- so the
     smallest factor is probably large -- a Pollard p-1 stage
     interrupts it: one C-speed ``pow`` with exponent lcm(1..1500)
     splits n whenever some prime factor p has 1500-smooth p - 1.
     Measured on random semiprimes with 31-bit factors, that stage
     splits about a sixth of them for ~0.45 ms of C exponentiation
     instead of ~13 ms of Python rho walking; a larger bound or a
     second stage cost more in ``pow`` time than they saved, and
     an earlier stage was paid by medium composites that rho
     finishes on its own.  Rho resumes with its state intact if
     the stage finds nothing.  The stage runs only for n >= 2**40,
     where rho still has real work ahead of it.

Only ``os`` and two ``math`` functions are imported, keeping startup
minimal.  Input is the single ``<id>.in`` file in /input; the answer
goes to /output/<id>.out, one line of space-separated prime factors
(non-decreasing, with multiplicity) per input number.
"""

import os
from math import gcd, isqrt

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
_PRIMORIAL = 614889782588491410  # product of the primes <= 47
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_PM1_EXP = None  # lcm(1..1500), built lazily on first p-1 stage


def _is_prime(n):
    """Exact primality for n < 2**64.

    Caller guarantees n > 47 and gcd(n, primorial) == 1, so no small
    prime divides n and Miller-Rabin can start immediately.
    """
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pm1_factor(n):
    """Pollard p-1 stage: a factor of n, or None.

    Splits n if some prime factor p has 1500-smooth p - 1, using a
    single built-in modular exponentiation (all C) with exponent
    lcm(1..1500).  Base 3 is tried only if base 2 collapses the
    gcd to n itself (every factor's p - 1 smooth at once).
    """
    global _PM1_EXP
    if _PM1_EXP is None:
        bound = 1500
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 39):
            if sieve[i]:
                sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        parts = []
        for p in range(2, bound + 1):
            if sieve[p]:
                q = p
                while q * p <= bound:
                    q *= p
                parts.append(q)
        while len(parts) > 1:
            parts = [
                parts[i] * parts[i + 1] if i + 1 < len(parts)
                else parts[i]
                for i in range(0, len(parts), 2)
            ]
        _PM1_EXP = parts[0]
    g = gcd(pow(2, _PM1_EXP, n) - 1, n)
    if g == n:
        g = gcd(pow(3, _PM1_EXP, n) - 1, n)
    return g if 1 < g < n else None


def _split(n):
    """Return a nontrivial factor of composite n (Brent's rho).

    Deterministic: polynomials x**2 + c for c = 1, 2, 3, ... with a
    fixed start, batched gcd every 128 steps, the advance loop
    unrolled by 4, single-step backtracking if a batch gcd returns
    n, and a fresh polynomial whenever one fails or runs
    implausibly long.  After the r = 512 block, one Pollard p-1
    stage is attempted (only for n >= 2**40, where rho still has
    real work ahead of it) before rho resumes with its state
    intact.
    """
    c = 1
    pm1_tried = n.bit_length() <= 40
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r // 4):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r % 4):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
            if r > 512 and not pm1_tried:
                pm1_tried = True
                d = _pm1_factor(n)
                if d is not None:
                    return d
            if r > 1 << 21:
                break
        if g == n:
            # The colliding factor(s) are inside the last batch:
            # replay it one step at a time to isolate one factor.
            g = 1
            steps = 0
            while g == 1 and steps < 100000:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1


def _factor(n, cache):
    """Sorted prime factors of n, with multiplicity (cached)."""
    hit = cache.get(n)
    if hit is not None:
        return hit
    original = n
    out = []
    if gcd(n, _PRIMORIAL) > 1:
        for p in _SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n == 1:
        pass
    elif n <= 47:
        # n is prime here: a composite <= 47 would have had a prime
        # factor <= sqrt(n) <= 7, which stripping above removed.
        out.append(n)
        n = 1
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        d = _split(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    cache[original] = out
    return out


def main(inp_dir="/input", out_dir="/output"):
    name = None
    for entry in os.listdir(inp_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(inp_dir)[0]
    with open(os.path.join(inp_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    count = nums[0]
    cache = {}
    lines = [
        " ".join(map(str, _factor(x, cache))) for x in nums[1:1 + count]
    ]
    os.makedirs(out_dir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        if lines:
            fh.write("\n".join(lines))
            fh.write("\n")


if __name__ == "__main__":
    main()
