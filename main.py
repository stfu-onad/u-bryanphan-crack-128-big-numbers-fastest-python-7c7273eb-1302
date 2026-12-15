from os import environ, listdir
from os.path import join
from math import gcd, isqrt

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)
# Deterministic Miller-Rabin base sets (proven ranges noted).
BASES_SMALL = (2, 3, 5, 7, 11)              # n < 2,152,302,898,747
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # n < 2^64


def is_prime(n):
    bases = BASES_SMALL if n < 2152302898747 else BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def rho(n, c=1):
    """Pollard-Brent on one number; deterministic polynomials x^2 + c."""
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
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
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
            if g == n:
                c += 1
                continue
        return g


def batch_split(ms):
    """Split many composites at once: one Brent walk modulo their product.

    The walk modulo M = prod(ms) is componentwise the same walk modulo each
    m, so a factor of any m divides the accumulated product of differences.
    Returns (solved, unresolved): solved maps m to a proper divisor.
    """
    pending = list(dict.fromkeys(ms))
    solved = {}
    big = 1
    for m in pending:
        big *= m
    y = 2
    r = 1
    q = 1
    while pending and r <= 131072:
        x = y
        for _ in range(r):
            y = (y * y + 1) % big
        k = 0
        while k < r and pending:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            for _ in range(lim):
                y = (y * y + 1) % big
                q = q * (x - y) % big
            k += 128
            g = gcd(q, big)
            if g == 1:
                continue
            still = []
            for m in pending:
                gi = gcd(g, m)
                if gi == 1:
                    still.append(m)
                elif gi < m:
                    solved[m] = gi
                else:
                    # Both factors hit in this batch: replay it for m alone.
                    xi = x % m
                    yi = ys % m
                    found = 0
                    for _ in range(lim):
                        yi = (yi * yi + 1) % m
                        gg = gcd(abs(xi - yi), m)
                        if gg > 1:
                            if gg < m:
                                found = gg
                            break
                    if found:
                        solved[m] = found
                    else:
                        still.append(m)
            removed = [m for m in pending if m in solved]
            pending = still
            if not pending:
                break
            if not removed:
                return solved, pending
            for m in removed:
                big //= m
            y %= big
            x %= big
            q = 1
        r <<= 1
    return solved, pending


def factor_all(xs):
    outs = []
    tasks = []
    for idx, n in enumerate(xs):
        out = []
        for p in PRIMES:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
        outs.append(out)
        if n > 1:
            tasks.append((idx, n))
    while tasks:
        nxt = []
        comp = []
        for idx, m in tasks:
            r = isqrt(m)
            if r * r == m:
                nxt.append((idx, r))
                nxt.append((idx, r))
            elif m < 1018081 or is_prime(m):
                # After trial division to 997, a composite is >= 1009^2.
                outs[idx].append(m)
            else:
                comp.append((idx, m))
        if comp:
            if len(comp) >= 12:
                solved, _unresolved = batch_split([m for _i, m in comp])
            else:
                solved = {}
            for idx, m in comp:
                d = solved.get(m)
                if d is None:
                    d = rho(m, 2 if solved else 1)
                nxt.append((idx, d))
                nxt.append((idx, m // d))
        tasks = nxt
    lines = []
    for out in outs:
        out.sort()
        lines.append(" ".join(map(str, out)))
    return lines


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = listdir(in_dir)[0]
    with open(join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    xs = nums[1:1 + nums[0]]
    # Factor each distinct value once, in first-seen order.
    uniq = list(dict.fromkeys(xs))
    by_value = dict(zip(uniq, factor_all(uniq)))
    lines = [by_value[x] for x in xs]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")


main()
