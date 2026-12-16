# Crack 128 Big Numbers: Fastest Python Factorer
#
# Rationale / design notes (original):
# - Shape of the workload: at most 128 integers below 2^62 in 0.75 s,
#   Python start included.  Most numbers in a test are easy (primes,
#   smooth numbers, small factors); only a handful are products of two
#   large primes.  So the pipeline is ordered cheapest-first and every
#   stage only hands the genuinely hard leftovers to the next one.
# - Stage 1, trial division by the primes below 1000 (sieved once at
#   import): strips small factors from smooth / repeated-factor inputs
#   in a few modular reductions, and the p*p > n break proves primality
#   outright for any leftover under 10^6, so those never pay for a
#   primality test.  Going further (say primes below 8192) costs more
#   on the many large primes than it saves on the few composites.
# - Stage 2, deterministic Miller-Rabin: the hidden tests deliberately
#   include strong pseudoprimes and Carmichael numbers, so a handful of
#   small prime bases is not enough.  Below 4.76e9 the classic small
#   base sets are proven; above that the seven bases
#   2, 325, 9375, 28178, 450775, 9780504, 1795265022 are proven to
#   decide every integer below 2^64, which covers the whole input
#   range.  pow(a, d, n) is C-implemented, so this is the cheapest
#   exact primality proof available.
# - Stage 3, Pollard rho with Brent's cycle search and a gcd batched
#   every 128 steps: expected O(p^1/2) modular multiplications for the
#   smallest prime factor p, with the batching turning 128 gcds into
#   one.  A perfect-square check (math.isqrt, exact integer arithmetic,
#   never float) runs first because prime squares are a named test
#   kind and rho is at its slowest exactly there.  If a polynomial
#   x^2 + c collapses (gcd comes back as n even after backtracking),
#   we restart with the next c instead of looping forever -- some
#   inputs are chosen to break x^2 + 1 from 2 specifically.
# - Boundary handling: X can repeat, so results are cached by value;
#   factors are collected unsorted (rho finds them in arbitrary order)
#   and sorted once at the end, each repeated by multiplicity; the
#   input id is taken from the single file in /input and the answer is
#   written to the matching /output/<id>.out, one line per X.
import os
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


SMALL_PRIMES = _primes_below(1000)

# Proven deterministic Miller-Rabin base sets (see header notes).
_MR_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
_MR_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64 (n odd, not divisible by small primes
    is the common case here, but small n are handled too)."""
    if n < 2:
        return False
    for p in _MR_SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = _MR_64
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """Return a nontrivial factor of composite odd n (Brent's rho)."""
    c = 1
    while True:
        y = 2
        m = 128
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
            r <<= 1
            if r > (1 << 22):  # polynomial is going nowhere; restart
                g = n
                break
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            steps = 0
            while g == 1 and steps < (1 << 20):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1  # collapsed polynomial: try the next constant


def _factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if is_prime(n):
            out.append(n)
            continue
        r = isqrt(n)
        if r * r == n:
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(n)
        stack.append(d)
        stack.append(n // d)


def factorize(x):
    """Sorted prime factors of x with multiplicity, as a line of text."""
    out = []
    n = x
    # Trial division first: cheap, and settles small leftovers exactly.
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            break
    else:
        # Ran through every prime below 1000 without the p*p break:
        # n is 1, prime, or a product of primes >= 1000.
        pass
    if n > 1:
        if n < 1000000 or is_prime(n):
            # n < 10^6 here means the p*p break fired, so n is prime;
            # larger leftovers still need the exact test before rho.
            out.append(n)
        else:
            _factor_into(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    # Deterministic by construction: rho restarts walk c = 1, 2, 3, ...
    # with a fixed start, never a random draw, so the two grading runs
    # write identical bytes.  Guard the (contractually impossible)
    # empty /input instead of crashing with an index error.
    names = os.listdir("/input")
    if not names:
        return
    name = names[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data))
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1 : 1 + count]:
        line = cache.get(x)
        if line is None:
            line = factorize(x)
            cache[x] = line
        lines.append(line)
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", stem + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
