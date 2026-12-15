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
     loop unrolled by 4 and the batch loop unrolled by 8,
     deterministic polynomial retries (c = 1, 2, 3, ...) and
     backtracking when a batch gcd collapses to n itself.
     Inside a batch group of 8 steps the gcd accumulator q
     is multiplied by each (x - y) difference without being
     reduced mod n -- it grows to at most about 8 * 62 bits
     -- and is reduced once per group, so the batch loop
     pays one modular reduction per 8 steps for q instead
     of one per step, on top of the polynomial step itself.
     That removes roughly a fifth of the rho walk's cost,
     which is where hard and medium composites spend their
     time; the gcd taken at each batch boundary is exactly
     the same value as with per-step reduction.  Once rho's
     r = 256 block has passed without a split -- so the
     smallest factor is probably large -- a two-stage Pollard
     p-1 interrupts it (only for n >= 2**40, where rho still
     has real work ahead of it).  Stage 1 is one C-speed
     ``pow`` with exponent lcm(1..1000), embedded as a source
     literal so no sieve or product tree is built inside the
     timed run; it splits n whenever some prime factor p has
     1000-smooth p - 1.  If stage 1 finds nothing and n is
     large (n >= 2**56, where rho's remaining walk is long),
     stage 2 walks the primes q in (1000, 40000]: with
     a = 2**lcm(1..1000) mod n from stage 1, it maintains
     a**q by multiplying by precomputed a**gap powers (the
     gaps between consecutive primes in the interval, at most
     72, are embedded as bytes literals) and accumulates the
     product of (a**q - 1), reducing it mod n only every
     fourth term (it stays under about 4 * 62 bits between
     reductions), taking a gcd every 128 terms and replaying
     a chunk term by term if its gcd collapses to n.  That splits n whenever some p - 1 is
     1000-smooth times one prime in (1000, 40000] -- the
     commonest way a hard semiprime's p - 1 fails stage 1 --
     for about two modular multiplications per prime in the
     interval instead of the ~13 ms rho walk it replaces.
     Below 2**56 the walk is skipped: medium composites are
     finished by rho sooner than the walk would pay for
     itself.  Rho resumes with its state intact if both
     stages find nothing.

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
# lcm(1..1000), the Pollard p-1 stage-1 exponent, as a literal:
# building it at runtime (sieve + product tree) costs ~170 us
# inside every timed run that reaches the stage.
_PM1_EXP = (
    7128865274665093053166384155714272920668358861885893040452001991154324087581111499476444151913871586911717817019575256512980264067621009251465871004305131072686268143200196609974862745937188343705015434452523739745298963145674982128236956232823794011068809262317708861979540791247754558049326475737829923352751796735248042463638051137034331214781746850878453485678021888075373249921995672056932029099390891687487672697950931603520000
)
# Gaps between consecutive primes from 1009 to 39989 (the last
# prime <= 40000): 4034 gaps, each at most 72, one byte each,
# in two literals (to 29989, then the extension to 39989).
# Stage 2 walks a**q across these primes by multiplying by
# a**gap, so the prime list itself is never needed.  The
# wider stage-2 bound catches more of the p - 1 values that
# are 1000-smooth times one prime in (30000, 40000], at the
# cost of about 960 extra walk steps when it misses.
_S2_GAPS = bytes.fromhex(
    "0406020a02060a020a020612040204060608060616020a080a0606080c04060602060c0a1202040602060402040c02062206"
    "0608120a0e04020406080402060c0a02040204060c0c080c060406080408040e040602040602060a140604021804020a0c02"
    "0a08060606120604020c0a0c08100e06040204020a0c0606120210021606080604020408060a020a0e0a060c0204020a0c02"
    "10020604020a08121804060810020408100204080606040c021606020604060e0604020604060c06060e04060c0806041a12"
    "0a0804060206160c021008040c0e0a020408060604020406080402060a020a08040e0a0c02060402100e040608060412080a"
    "0606080a0c0e040606021c020a08040e04080c060c0406140a02101a04020c06040c06080408160204020c1c020606060406"
    "020c040c020a02100210061410080402040216080c060a02040602060a020c0a020a0e060406080606100c02040e0604080a"
    "0806061606020a0e040612020a0e04020a0e0408120406020406020c0414160c02040606020616020610060c02060c100204"
    "060e040212180a06020a020a020a06020a020a06081e0a020a08060a12060c0c02120604060612020a0e0604020418020c06"
    "1008060612100204060206060a060c0c1202060412081804020406020c040e1e0a060c0e060a0c02040608060a02040e0606"
    "0406020a02100c081204060c020606061c060e04080a080c12040204180c06021006060e0a0e041e060606080604020c0604"
    "0206160602041202040c0206041a060604080a20100206040204020a0e0604080a06140402061e04080a060608060c040602"
    "060406020a02100614040c0e1c06140412080604060e06060a020a0c080a020a080c0a18020408060408120a060602060a0c"
    "020a06060608060a06020606060a08180616021204080a1e081204020a0602060412080c121006020c060a020a02060a0e04"
    "180210020a020a1404020408100606020c100804061e020a02060406060806040c06080c040e0c0a18060c06021608120a06"
    "0e0402060a080604061e0e0a020c0a0210021218120610120602120406020a080a0606080406020a020c040606020c040e12"
    "0406140408060408040e06040e0c04021e041806060c0c0e0604020412060c0806040c020c1e100206160e060a0c06020408"
    "0a0606180e0604080c120a020a0204061406040e0402040e060c180a06080a021e0406020c040e06220c08060a0204140a08"
    "10020a0e04020c06100608040804060806060c0604060608120414040c020a06020a0c020414061e0604080a0c06021c0206"
    "0402100c02060a08180c061206040e06040c08060c04060c060c02101404020a1208040e04020616060e06060a06020a0204"
    "0216020406060c060e0a0c060804240e0c060406020c060c10020a0816020c06040612020c06040c08060c04060c06020c0c"
    "040e061006020a08120622021c021606020a0c020604081606020a08040608040c120c14040606080402100c020a080a0204"
    "060e0c16081c0204140402040e0a0c020c10021c0816080406060e04080c060604140412020c0604060e120a080a20060a06"
    "0602061006020c061c020a08100608060a18140a020a020c04061404020c120a020a020414101a040806040c06080c0c0604"
    "081602100e0a060c0c0e060414040c06020606100816021c08060414040c181404080a0210020c0c220204060c0606080604"
    "02061804140a06060e040606020c060a020a0614041a04020616021804060204061806080402220608100c020a020a060804"
    "080c16060e041a04020c0a0804080c040e0610060804060608060a0c020606100806060c0a020612040606060c1208060a08"
    "12040e06120a080a0c02060c0c2404060804060204120c060806060412020402180406060e1e0604060c0614040804080606"
    "041e020a0c080a0818060c040e0406021c0e10020c0604140a060606080a0c0e0a0e100e0a0e061006080610140a02060402"
    "040c020a02061606020412080a0816020a120e04020412020406080a021e041e020a02120412060e0a020414240604060e04"
    "140a0e1606021e0c0a1202040e061612020c0604080408060a020c120a0e100e040606020604021c021c060204060e040c0e"
    "100e0406080604060606080408040e100806040c0810020a0804061a060a0804060c0e1e040e16080c0406080a060e0a0602"
    "0a0c0c0e0606120a060812040602060a020a0806060a02120a020c0406080a0c0e0c04080a060614040e100e0a080a0c0212"
    "060c0a0c0204020c060408042c040204020a0c06060e04060606080624120406020c060606040e160c02120a061a18040204"
    "02040e04060608100c022a0402041806060212040e061c120e060a0c02060c1e060406060e0402180406061a0a1206080606"
    "1e040c0c02100206040c120206041a0c060c0418180c06020c1c0804060c0212060406061410020606120a06020408060618"
    "1006080a060e16081006020c040216081222020612040606080a0812060402040810020c0c06120406060602060c0a140c12"
    "04060210020a0e041e020a0c02180610080a020c16060210140a020c0c120a0c06020a02060a12020c06040602181c020402"
    "0a02100c0816020604020a06140c0a080c060606041202040c12020c060402100c0c0e040812040c0e060604080604140c0a"
    "0e040210020c1e04061814180a080c0a0c060c0c0608100e06040624140a1e0c0204021c0c0e0616080412060e1204060206"
    "22120210061202180402060c060c0a0806100c080a0e28060206040c0e040204020408060a0606020606060c06180a020a06"
    "0c06060e06063414060a020a080a0c0c0206040e10080c0616020a080616021606080a0c0c020a060c02040e0a020612040c"
    "08120c06060406060e04020c0c040612120c02100c08120a1a040608060604020a1404060804140a0222020418020c0c0a06"
    "020c1e060c100c0216120c0e0a020c0c040204060c0210120228081006080a020412080a080c041202120a02040204081c02"
    "06160c060e1204060806060a080402120a06141608061e04020412061e0204080604060c0e220e06040206040e0402061c02"
    "0406080a020a020a02041e020c0c0a120c0e0a020c060a060e0c040e0412020a0804080a0c1212080612100e06060a0e0406"
    "020c0c0406060c0210020c06040e0604020c120424120c0c02040204080c04240612020c0a060c18080606100c02120a140a"
    "020612040228060210020408120a0c06020a0804060c020a120806041404062406020a0618060e100612020a140a08060406"
    "020a020c040204080a060c120e0c10080610080402061218120a0c02040e0a060606120c021c120e100c0e180c1606020a08"
    "0402040e0c0604060e0402041e0602060a021e16020406080606100c0c06080402180c04060806060a02060c1c0e06040c08"
    "060c04060e060c0a0606080606040204080c040e120a02100614060a08041e240c08160c02060c1006060212041a0408120a"
    "080a060e041416120c081c0c060608060c18100e040e0c060a0c14060408120c120a0204140a0e0406020a1812020414100e"
    "0a0e06040614060a06020c061e0a0806040608280204020c120406080a061212020c10080604060602340e0414100204060c"
    "02060c0c06040e0a06060e0a0e1008060c0408160602121606021206100e0a060c02060408120c1002040e04080c0c1e1008"
    "040206160c080a0606060e06120a0c020a02041a040c080412080a0e100606080a0608060c0a140a08040c1a12040c12061e"
    "060806160c02040606020a020406060206161206120c080c060a0c0210020a020a12061404020616060612060e0c10020606"
    "040e0c04021210240c060e1c020c060c060402101e0818061e0a021204060c081602061612020a020a1e021c060e10061410"
    "0206042004020406020c0406060c020604060806041404200a081002160204060806100e0412080414060c0c060a020a020c"
    "1c0c1202120a080a30020406080a020a1e0224060a060212040608100e10060e04140406020a0c02060c0606040c0206040c"
    "0608040206120a06080c061602060c12040e060414061008040816080c0606100c121e08040204061a040e18160602060a06"
    "0e06060c0a06020c0a0c0812120a060810060608101404020a020a0c0608060a140a121a04061e020408060c0c1204081606"
    "020c2206120c06021c0e100e040e0c04060602240406140c1806"
)
_S2_GAPS += bytes.fromhex(
    "160210120c0c120206060604060e040216080c060a06080c120c060a02160e06060412061416020c1804121202160204"
    "0c080c0a0e04021210260606060c0a060c080604060e1e060a081606080c0a020a02060a020a0c12140604081606061e"
    "060e060c0c060a020a1e02100804020612040206041a0408060a0204060804061e0c0206060414160804020448080408"
    "1602040e0a020414060a1206141006080604140c160204020c0a12021606121e020a0e0a081032060a080a0c06120216"
    "060204060806060a12021602100e0a06020c0a14040e0604240204060c02040e0c060406020604140a020a060c02180c"
    "0c0606041802041802060406081006020a0c0e0622060e0604021e160804060804021c0206041a12160206100602100c"
    "020c0406060e0a06080c0412020a081006061e020a12020a0804080c1828020c0a060c020c04020406120e0c06040e1e"
    "04080a08060a1208040e1006080406020a020c0402040608040620180a08120a02060a020412060c0210021606060812"
    "04120c08060414061e160c020612043e04020c060a020c0c1c02040e16060206060a0e04020a06080a0e0a06020c1612"
    "080a120c020c040c020a02061206062206020c040612120210060608060a12080a080a0204121a0c160204021606060e"
    "1006140a0c02122a041802060a0c02060a0804060c0c0804060c1e140618060a0c020a140606040c0e0a120c08060c04"
    "0e0a020c1e10020c06040204061a04120204060e360634021006060c1a0402061606020c0c060a12020c0c0a120c0608"
    "060a0608040204141806060a0e0a0216060e0a1a0412080c0c0a0c0608100608060616020a140a062c12060a0204060e"
    "041a04020c0a0804080c040c081608060a12060608060c0408120a0c060c02060402100c0c0e0a0e060a0c020c060406"
    "020c041a0612060a0602120a08041a0a140610140c0a080a021006140a14041e0204081002120402060a120c0e120610"
    "140604080604060c080a020c060402060a02100c0e0a0608061c0206121e2202100c02121006080a080a080a2c060604"
    "140402040e1c0806100e1e061e040e0a06060804120c0602160c08060c040e0406020412140610261002040602282a0e"
    "040602180a0602120a0c0210020610060804020a06080a021210080c120c060c0a0606120c0e04020a14060c06101a04"
    "120204200a08060406060e06120402120a080a080a020406020a2a080c04061202100804020a0e0c0a1404080a260406"
    "020a140a0c060c1a0c04081c08040818060a0806100c080a0c081606020a02060a06060806040e1c081012080406"
)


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
    """Two-stage Pollard p-1: a factor of n, or None.

    Stage 1 splits n if some prime factor p has 1000-smooth
    p - 1, using a single built-in modular exponentiation
    (all C) with exponent lcm(1..1000).  Base 3 is tried
    only if base 2 collapses the gcd to n itself (every
    factor's p - 1 smooth at once); that path skips stage 2.
    Stage 2 runs only for n >= 2**56: with a = 2**lcm(1..1000)
    mod n from stage 1, it walks the primes q in (1000, 40000]
    maintaining a**q by gap multiplications against
    precomputed a**gap powers, accumulating the product of
    (a**q - 1) with the reduction mod n deferred to every
    fourth term, and taking a gcd every 128 terms (a chunk
    whose gcd collapses to n is replayed term by term to
    isolate one factor).  It splits n if some p - 1 is
    1000-smooth times one prime in that interval.
    """
    a = pow(2, _PM1_EXP, n)
    g = gcd(a - 1, n)
    if g == n:
        g = gcd(pow(3, _PM1_EXP, n) - 1, n)
        return g if 1 < g < n else None
    if 1 < g < n:
        return g
    if n.bit_length() < 56:
        return None
    # a**e for every even e up to the largest gap (72), built
    # from a**2 by repeated multiplication.
    a2 = a * a % n
    apow = [1] * 73
    apow[2] = a2
    for e in range(4, 74, 2):
        apow[e] = apow[e - 2] * a2 % n
    # First stage-2 prime is 1009; each gap then steps a**q to
    # the next prime (4035 primes in all, the last is 39989).
    # prod accumulates (a**q - 1) over the current chunk of
    # 128 terms, the first-prime term included in chunk one.
    aq = pow(a, 1009, n)
    prod = aq - 1
    terms = 1
    chunk_start_aq = None  # None marks the first chunk
    chunk_start_idx = 0
    gaps = _S2_GAPS
    last = len(gaps) - 1
    for idx, gap in enumerate(gaps):
        aq = aq * apow[gap] % n
        prod *= aq - 1
        terms += 1
        if terms & 3 == 0:
            prod %= n
        if terms == 128 or idx == last:
            g = gcd(prod % n, n)
            if 1 < g < n:
                return g
            if g == n:
                # Both factors hide in this chunk: replay it
                # one term at a time to isolate one of them.
                if chunk_start_aq is None:
                    aq2 = pow(a, 1009, n)
                    g = gcd(aq2 - 1, n)
                    if 1 < g < n:
                        return g
                    start = 0
                else:
                    aq2 = chunk_start_aq
                    start = chunk_start_idx
                for j in range(start, idx + 1):
                    aq2 = aq2 * apow[gaps[j]] % n
                    g = gcd(aq2 - 1, n)
                    if 1 < g < n:
                        return g
                return None
            prod = 1
            terms = 0
            chunk_start_aq = aq
            chunk_start_idx = idx + 1
    return None


def _split(n):
    """Return a nontrivial factor of composite n (Brent's rho).

    Deterministic: polynomials x**2 + c for c = 1, 2, 3, ... with
    a fixed start, batched gcd every 128 steps, the advance loop
    unrolled by 4 and the batch loop unrolled by 8 with the gcd
    accumulator q reduced mod n only once per group of 8 steps
    (q stays under about 8 * 62 bits inside a group, and the
    batch-boundary gcd is unchanged), single-step backtracking
    if a batch gcd returns n, and a fresh polynomial whenever
    one fails or runs implausibly long.  After the
    r = 256 block, the two-stage Pollard p-1 is attempted
    (only for n >= 2**40, where rho still has real work ahead
    of it; its stage 2 further requires n >= 2**56) before rho
    resumes with its state intact.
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
                for _ in range(lim // 8):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim % 8):
                    y = (y * y + c) % n
                    q *= x - y
                q %= n
                g = gcd(q, n)
                k += 128
            r <<= 1
            if r > 256 and not pm1_tried:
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
