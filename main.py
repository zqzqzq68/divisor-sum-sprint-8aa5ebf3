"""Sum of divisors for up to 128 integers below 2^62, as fast as possible.

Strategy per number: strip prime factors up to 100 in one gcd against their
product (skipping the trial loop entirely when there are none), then split
what remains with a deterministic Miller-Rabin test for 64-bit integers, a
perfect-square shortcut, and Pollard's rho with Brent's cycle search and
batched gcds.  Sigma is multiplicative, so it is the product over prime
powers p^e of (p^(e+1) - 1) / (p - 1).
"""

import os
from math import gcd, isqrt, prod

# Primes up to 100 and their product.  gcd(n, PRIMORIAL) reveals exactly
# which of these primes divide n (each once), so the extraction loop can
# stop as soon as every revealed prime has been divided out.
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = prod(SMALL)

# Testing these seven bases is a deterministic primality proof below 2^64.
# Base 2 goes first: it alone exposes almost every composite, so the other
# bases are paid for only by primes and rare strong pseudoprimes.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_cache = {}


def is_prime(n):
    """Deterministic for n < 2^64; caller guarantees no factor <= 100.

    Below the two thresholds fewer bases already decide primality
    (2, 3, 5, 7 below 3,215,031,751; plus 11 below 2,152,302,898,747),
    which saves modular exponentiations on the many mid-sized prime
    factors Pollard's rho hands back.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = BASES
    for a in bases:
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


def rho(n):
    """Return a nontrivial factor of composite n (Brent's rho).

    Differences are accumulated four at a time before reducing mod n, and
    a gcd is taken only every 128 steps.  If a batch gcd comes back as n
    itself, the batch is replayed one step at a time; if even that yields
    n (the cycle closed without exposing a factor, which happens for some
    inputs with x^2 + 1 from 2), retry with the next polynomial constant.
    Everything is deterministic, so repeated runs agree byte for byte.
    """
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim // 4):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim % 4):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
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


def collect(n, fac, mult):
    """Add the factorisation of n into fac, exponents scaled by mult.

    Invariant: every prime factor of n exceeds 100 (small factors were
    stripped before, and divisors / square roots of such an n keep the
    property), so is_prime never sees a small input.
    """
    if n == 1:
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + mult
        return
    root = isqrt(n)
    if root * root == n:
        # Squares of large primes would otherwise cost a full rho run.
        collect(root, fac, mult * 2)
        return
    # Cubes of primes near 10^6 are the next most expensive prime power
    # for rho; a float cube root lands within one of the true root at
    # this size, and the exact check below makes the shortcut safe.
    root = round(n ** (1 / 3))
    for cand in (root - 1, root, root + 1):
        if cand > 1 and cand * cand * cand == n:
            collect(cand, fac, mult * 3)
            return
    d = rho(n)
    collect(d, fac, mult)
    collect(n // d, fac, mult)


def sigma(value):
    cached = _cache.get(value)
    if cached is not None:
        return cached
    n = value
    fac = {}
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                g //= p
                if g == 1 or n == 1:
                    break
    if n > 1:
        collect(n, fac, 1)
    answer = 1
    for p, e in fac.items():
        answer *= (p ** (e + 1) - 1) // (p - 1)
    _cache[value] = answer
    return answer


def main():
    in_dir = os.getenv("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.getenv("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # Local use only: the grader always mounts one .in file.
        import sys
        data = sys.stdin.buffer.read().split()
        count = int(data[0]) if data else 0
        lines = [str(sigma(int(tok))) for tok in data[1:1 + count]]
        sys.stdout.write("\n".join(lines) + ("\n" if lines else ""))
        return
    with open(os.path.join(in_dir, name), "rb") as handle:
        data = handle.read().split()
    count = int(data[0])
    lines = [str(sigma(int(tok))) for tok in data[1:1 + count]]
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
