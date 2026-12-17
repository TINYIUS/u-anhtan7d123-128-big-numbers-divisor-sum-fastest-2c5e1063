import os
from math import gcd, isqrt

# Primes below 1000 and their product, for one-gcd small-factor stripping.
flags = bytearray(b"\1") * 1000
for i in range(2, 32):
    if flags[i]:
        flags[i * i:1000:i] = b"\0" * len(flags[i * i:1000:i])
SMALL = [i for i in range(2, 1000) if flags[i]]
PRIMORIAL = 1
for p in SMALL:
    PRIMORIAL *= p

def is_prime(n):
    # Deterministic Miller-Rabin: this base set decides n < 2^64.
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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

def rho(n):
    # Brent's Pollard rho, seeded from n; new constant on a closed cycle.
    if n % 2 == 0:
        return 2
    seed = n ^ 0x2545F4914F6CDD1D
    while True:
        seed = (seed * 6364136223846793005 + 1) % (1 << 64)
        y = seed % n
        c = 1 + (seed >> 20) % (n - 3)
        g = r = q = 1
        x = ys = y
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
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g

def factor_into(n, counts):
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
            sub = {}
            factor_into(root, sub)
            for p, e in sub.items():
                counts[p] = counts.get(p, 0) + 2 * e
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)

def sigma(x):
    counts = {}
    n = x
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
    data = open(os.path.join(in_dir, name), "rb").read().split()
    cache, lines = {}, []
    for tok in data[1:]:
        x = int(tok)
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    out = os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out")
    open(out, "w").write("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()
