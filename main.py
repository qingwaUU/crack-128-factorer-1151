"""Fastest-Python factorer for up to 128 integers below 2**62.

Pipeline per number (duplicates are cached):
  1. One gcd against the primorial of the primes <= 509 strips
     every small and medium factor at C speed.  The gcd itself
     is squarefree with all prime factors in that list, so it is
     factored by trial division only up to its own square root
     (usually it is 1, a single prime, or a product of two), and
     each prime found is extracted from the number with
     multiplicity.  Numbers whose smallest factor is at most
     509 therefore never pay for a primality test or a rho walk
     on that factor.
  2. A perfect-square check (isqrt) splits prime squares
     instantly, before any primality test is paid for them.
  3. Primality of what remains: deterministic Miller-Rabin
     tiers below 2,152,302,898,747, and above that a
     Baillie-PSW test -- a strong Miller-Rabin round base 2
     followed by a strong Lucas test with Selfridge parameters
     (D = 5, -7, 9, -11, ... the first with Jacobi(D, n) = -1).
     Baillie-PSW has no counterexample below 2**64 (verified
     exhaustively), so it is exact on this domain, and it is
     cheaper than the seven Sinclair Miller-Rabin bases it
     replaces: a composite almost always dies on the base-2
     round, while a prime pays one C ``pow`` plus a 62-step
     Lucas chain instead of seven ``pow`` calls.  The Jacobi
     symbol for the small Selfridge D values is computed by
     quadratic reciprocity down to a tiny modulus, and the
     common D = 5 case (Q = -1) tracks Q**k as a sign.
  4. Anything else composite goes to Brent's variant of
     Pollard's rho with batched gcd (batch 128), the advance
     loop and the batch loop both unrolled by 4, deterministic
     polynomial retries (c = 1, 2, 3, ...) and backtracking
     when a batch gcd collapses to n itself.  Once rho's
     r = 512 block has passed without a split -- so the
     smallest factor is probably large -- a Pollard p-1 stage
     interrupts it: one C-speed ``pow`` with exponent
     lcm(1..1500) splits n whenever some prime factor p has
     1500-smooth p - 1.  Measured on random semiprimes with
     31-bit factors, that stage splits about a sixth of them
     for ~0.45 ms of C exponentiation instead of ~13 ms of
     Python rho walking; a larger bound or a second stage cost
     more in ``pow`` time than they saved, and an earlier stage
     was paid by medium composites that rho finishes on its
     own.  Rho resumes with its state intact if the stage
     finds nothing.  The stage runs only for n >= 2**40, where
     rho still has real work ahead of it.

Only ``os`` and two ``math`` functions are imported, keeping
startup minimal.  Input is the single ``<id>.in`` file in
/input; the answer goes to /output/<id>.out, one line of
space-separated prime factors (non-decreasing, with
multiplicity) per input number.
"""

import os
from math import gcd, isqrt

_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
    59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
    127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181,
    191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251,
    257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317,
    331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397,
    401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509,
)
# Product of the primes <= 509 (703 bits).
_PRIMORIAL = (
    31964081287196888554640742530273949712805599189441373009521636182430667982828077742788853029807931798207106885718293402541861369758591699412090677759187666930105491469725350718941073722934985042092154205321144030
)
_PM1_EXP = None  # lcm(1..1500), built lazily on first p-1 stage


def _jacobi_small(d, n):
    """Jacobi symbol (d / n) for odd n and small odd d.

    Quadratic reciprocity reduces it to a Jacobi symbol with the
    tiny modulus |d|, which the generic loop then finishes on
    small integers.  Returns 0 when gcd(d, n) > 1.
    """
    if d == 5:
        r = n % 5
        if r == 0:
            return 0
        return 1 if r == 1 or r == 4 else -1
    a = -d if d < 0 else d
    # (d / n) = sign * (n / a), sign from (-1 / n) when d < 0 and
    # from reciprocity when both a and n are 3 mod 4.
    sign = 1
    if d < 0 and n & 3 == 3:
        sign = -sign
    if a & 3 == 3 and n & 3 == 3:
        sign = -sign
    # Jacobi (n / a) on small ints.
    x = n % a
    y = a
    t = 1
    while x:
        while x & 1 == 0:
            x >>= 1
            r = y & 7
            if r == 3 or r == 5:
                t = -t
        x, y = y, x
        if x & 3 == 3 and y & 3 == 3:
            t = -t
        x %= y
    return sign * t if y == 1 else 0


def _is_prime(n):
    """Exact primality for n < 2**64.

    Caller guarantees n > 509, gcd(n, primorial) == 1 (so no
    prime <= 509 divides n), and n is not a perfect square.
    Below 2,152,302,898,747 deterministic Miller-Rabin tiers
    are cheapest; above it, Baillie-PSW (strong Miller-Rabin
    base 2, then strong Lucas with Selfridge parameters),
    which has no counterexample below 2**64.
    """
    if n < 2152302898747:
        bases = (2, 7, 61) if n < 4759123141 else (2, 3, 5, 7, 11)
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
    # Strong Miller-Rabin, base 2.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    # Selfridge parameters: D = 5, -7, 9, -11, 13, -15, ...
    # first with Jacobi(D, n) = -1; P = 1, Q = (1 - D) / 4.
    big_d = 5
    while True:
        j = _jacobi_small(big_d, n)
        if j == -1:
            break
        if j == 0:
            return False  # a prime factor of D divides n, and |D| < n
        big_d = -(big_d + 2) if big_d > 0 else -(big_d - 2)
    q = (1 - big_d) // 4
    # Strong Lucas test: n + 1 = dd * 2**ss with dd odd; compute
    # U_dd, V_dd by the binary Lucas chain (P = 1).
    dd = n + 1
    ss = (dd & -dd).bit_length() - 1
    dd >>= ss
    u = 1
    v = 1
    if q == -1:
        # Q**k is just a sign; track it instead of multiplying.
        qk = -1
        for bit in bin(dd)[3:]:
            u = u * v % n
            v = (v * v - 2 * qk) % n
            qk = 1
            if bit == "1":
                t = u + v
                if t & 1:
                    t += n
                w = big_d * u + v
                if w & 1:
                    w += n
                u = t // 2
                if u >= n:
                    u -= n
                v = (w // 2) % n
                qk = -qk
        if u == 0 or v == 0:
            return True
        # First doubling uses Q**dd = -1 (dd odd); after it the
        # index is even, so Q**k = 1 for every later doubling.
        for _ in range(ss - 1):
            v = (v * v - 2 * qk) % n
            if v == 0:
                return True
            qk = 1
        return False
    qk = q % n
    for bit in bin(dd)[3:]:
        u = u * v % n
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if bit == "1":
            t = u + v
            if t & 1:
                t += n
            w = big_d * u + v
            if w & 1:
                w += n
            u = t // 2
            if u >= n:
                u -= n
            v = (w // 2) % n
            qk = qk * q % n
    if u == 0 or v == 0:
        return True
    for _ in range(ss - 1):
        v = (v * v - 2 * qk) % n
        if v == 0:
            return True
        qk = qk * qk % n
    return False


def _pm1_factor(n):
    """Pollard p-1 stage: a factor of n, or None.

    Splits n if some prime factor p has 1500-smooth p - 1, using
    a single built-in modular exponentiation (all C) with
    exponent lcm(1..1500).  Base 3 is tried only if base 2
    collapses the gcd to n itself (every factor's p - 1 smooth
    at once).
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

    Deterministic: polynomials x**2 + c for c = 1, 2, 3, ... with
    a fixed start, batched gcd every 128 steps, the advance loop
    and the batch loop both unrolled by 4, single-step
    backtracking if a batch gcd returns n, and a fresh polynomial
    whenever one fails or runs implausibly long.  After the
    r = 512 block, one Pollard p-1 stage is attempted (only for
    n >= 2**40, where rho still has real work ahead of it)
    before rho resumes with its state intact.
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
                for _ in range(lim // 4):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim % 4):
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
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # Factor the gcd itself: it is squarefree and every prime
        # factor is in _SMALL, so trial division up to sqrt(g)
        # finds them all (a leftover > 1 is prime).  Extract each
        # from n with multiplicity.
        while g > 1:
            p = g
            for cand in _SMALL:
                if cand * cand > g:
                    break
                if g % cand == 0:
                    p = cand
                    break
            while n % p == 0:
                out.append(p)
                n //= p
            g //= p
            if n == 1:
                break
    # Any prime factor of the remaining n exceeds 509 (a smaller
    # one would have divided the gcd and been extracted), so
    # n == 1 or n > 509 here.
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
