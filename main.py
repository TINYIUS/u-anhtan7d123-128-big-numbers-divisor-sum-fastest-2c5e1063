"""Sum of all positive divisors for up to 128 integers below 2^62.

Each number is factored first: small primes are stripped with a primorial
gcd, primality is decided by a deterministic Miller-Rabin test, perfect
squares are split with an integer square root, and whatever composite
remains goes to Pollard's rho in Brent's form with batched gcds and a
fresh constant whenever a cycle closes without a factor. The divisor
sum then follows from the factorization as prod (p^(e+1) - 1) / (p - 1),
kept in exact integers throughout.
"""

import os
from math import gcd, isqrt


def sieve(limit):
    """All primes below limit, by a plain Eratosthenes sieve."""
    flags = bytearray(b"\x01") * limit
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            step = i
            start = i * i
            flags[start:limit:step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i in range(limit) if flags[i]]


SMALL = sieve(1000)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p


def is_prime(n):
    """Deterministic Miller-Rabin for n below 2^64.

    The base sets are the published ones proven for each range; the
    seven-base set decides every n below 2^64, so strong pseudoprimes
    and Carmichael numbers are still caught.
    """
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13, 17)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def splitmix64(state):
    """One step of splitmix64: deterministic seeds for Pollard's rho."""
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9 & 0xFFFFFFFFFFFFFFFF
    z = (z ^ (z >> 27)) * 0x94D049BB133111EB & 0xFFFFFFFFFFFFFFFF
    return state, z ^ (z >> 31)


def rho(n):
    """A nontrivial factor of composite n, by Brent's Pollard rho.

    Differences are multiplied together and one gcd is taken every 128
    steps. If a cycle closes on the whole of n, the walk restarts with
    the next constant from the seeded generator, so numbers on which
    x^2 + 1 from 2 fails are still split.
    """
    if n % 2 == 0:
        return 2
    state = n ^ 0x2545F4914F6CDD1D
    while True:
        state, seed = splitmix64(state)
        y = seed % n
        c = 1 + (seed >> 20) % (n - 3)
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = min(128, r - k)
                for _ in range(take):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += take
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # The cycle closed without a factor: try another constant.


def factor_into(n, counts):
    """Add the prime factorization of n into the dict counts."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            counts[m] = counts.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            # A square: factor the root once and double its exponents,
            # unless the root is itself composite and cheaper to split.
            sub = {}
            factor_into(root, sub)
            for p, e in sub.items():
                counts[p] = counts.get(p, 0) + 2 * e
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def sigma(x):
    """Sum of all positive divisors of x, 1 and x included."""
    counts = {}
    n = x
    # Strip every prime below 1000 in one primorial gcd, then divide
    # each of them out fully to get its exponent.
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                counts[p] = e
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    if n > 1:
        factor_into(n, counts)
    total = 1
    for p, e in counts.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data[1:]]
    cache = {}
    lines = []
    for x in numbers:
        ans = cache.get(x)
        if ans is None:
            ans = str(sigma(x))
            cache[x] = ans
        lines.append(ans)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
