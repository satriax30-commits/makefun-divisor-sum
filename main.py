# Sum of divisors sigma(X) for up to 128 integers, 2 <= X < 2**62.
# Trial division by small primes, deterministic Miller-Rabin (7 bases
# that decide every n < 2**64), Pollard rho with Brent's cycle search
# and restarts over several constants, sigma from the factorisation.
# Standard library only; deterministic (no randomness at all).
import os
import sys
from math import gcd


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, v in enumerate(bs) if v]


_SMALL = _sieve(1000)
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d >>= 1
        s += 1
    for a in _MR_BASES:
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


def _rho_once(n, c):
    # Brent's rho with f(y) = y*y + c, gcd every 128 steps.
    # Returns a non-trivial factor, or n if the cycle closed with none.
    y = 2
    m = 128
    g = 1
    r = 1
    q = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(m if m < r - k else r - k):
                y = (y * y + c) % n
                q = q * (x - y if x >= y else y - x) % n
            g = gcd(q, n)
            k += m
        r <<= 1
        if r > 1 << 24:  # safety valve; caller restarts with another c
            return n
    if g == n:
        # Backtrack one step at a time from the saved point, with a
        # step cap: if no factor shows up, give up and return n so the
        # caller restarts with the next constant instead of looping
        # forever.
        g = 1
        steps = 0
        while g == 1 and steps < 1 << 20:
            ys = (ys * ys + c) % n
            g = gcd(x - ys if x >= ys else ys - x, n)
            steps += 1
        if g == 1:
            return n
    return g


def _rho(n):
    # Several constants: some composites close the x^2+1 cycle from 2
    # without a factor (e.g. 2789*1277), so never trust a single c.
    for c in (1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        d = _rho_once(n, c)
        if 1 < d < n:
            return d
    # Last resort: different starts with c = 1.
    for y0 in (3, 5, 7, 11, 13):
        y = y0
        x = y0
        for _ in range(1 << 20):
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            x = (x * x + 1) % n
            d = gcd(x - y if x >= y else y - x, n)
            if d > 1:
                if d < n:
                    return d
                break
    raise ValueError("rho failed on %d" % n)


def _factorize(n):
    fac = {}
    for p in _SMALL:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                return fac
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            fac[m] = fac.get(m, 0) + 1
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    return fac


def _sigma(n):
    fac = _factorize(n)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as f:
                data = f.read()
            stem = name[:-3]
            break
    if data is None:
        # Local testing only: the grader closes stdin and mounts /input.
        data = sys.stdin.buffer.read()
        stem = None
    nums = data.split()
    n = int(nums[0])
    xs = [int(v) for v in nums[1:1 + n]]
    cache = {}
    out = []
    for x in xs:
        s = cache.get(x)
        if s is None:
            s = _sigma(x)
            cache[x] = s
        out.append(str(s))
    text = "\n".join(out) + "\n"
    if stem is not None:
        try:
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, stem + ".out"), "w") as f:
                f.write(text)
        except OSError:
            sys.stdout.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
