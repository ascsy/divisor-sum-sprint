import os
from math import gcd, isqrt

# Odd primes below 1000 (sieve at import; tiny).
def _primes():
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(3, 1000) if sieve[i]]

PRIMES = _primes()
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin base sets by size.
_BASES_SMALL = (2, 7, 61)                       # n < 2^32
_BASES_MID = (2, 3, 5, 7, 11)                  # n < 2,152,302,898,747
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # n < 2^64


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = _BASES_SMALL
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_BIG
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


def _rho_single(n, c):
    """Brent Pollard rho for one composite n; returns a nontrivial factor or None."""
    y = 2
    r = 1
    m = 128
    while r <= 1 << 22:
        x = y
        done = 0
        while done < r:
            step = m if r - done > m else r - done
            ys = y
            q = 1
            for _ in range(step):
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = gcd(q, n)
            if g > 1:
                if g == n:
                    # Replay the batch to isolate the colliding step.
                    y = ys
                    for _ in range(step):
                        y = (y * y + c) % n
                        g = gcd(abs(x - y), n)
                        if g > 1:
                            break
                return g if 1 < g < n else None
            done += step
        r <<= 1
    return None


def _split_packed(items):
    """Split every composite in items [(key, n, mult)] with one packed Brent rho.

    The polynomial iterates modulo the product of all remaining moduli, so a
    single Python loop advances every component at once (CRT packing).
    Returns list of (key, factor, mult) pieces; each piece still needs
    classification (prime / square / composite).
    """
    pieces = []
    # Group largest-first, capping the packed modulus size so each packed
    # iteration stays cheap; hard components share one loop within a group.
    ordered = sorted(items, key=lambda t: t[1], reverse=True)
    groups = []
    group = []
    bits = 0
    for item in ordered:
        b = item[1].bit_length()
        if group and (bits + b > 256 or len(group) >= 8):
            groups.append(group)
            group = []
            bits = 0
        group.append(item)
        bits += b
    if group:
        groups.append(group)

    for group in groups:
        remaining = list(group)
        c = 1
        modulus = 1
        for _, n, _ in remaining:
            modulus *= n
        y = 2 % modulus
        x = y
        r = 1
        done = 0
        steps = 0
        while remaining:
            if len(remaining) == 1:
                key, n, mult = remaining[0]
                d = None
                cc = c
                while d is None:
                    d = _rho_single(n, cc)
                    cc += 1
                pieces.append((key, d, mult))
                pieces.append((key, n // d, mult))
                break
            if done >= r:
                x = y
                r <<= 1
                done = 0
                if r > 1 << 21 or steps > 3000000:
                    # This polynomial is not delivering; restart packed
                    # with the next constant.
                    c += 1
                    y = 2 % modulus
                    x = y
                    r = 1
                    done = 0
                    steps = 0
                continue
            step = 256 if r - done > 256 else r - done
            ys = y
            q = 1
            for _ in range(step):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            steps += step
            done += step
            g = gcd(q, modulus)
            if g == 1:
                continue
            keep = []
            split_any = False
            for key, n, mult in remaining:
                gi = gcd(g, n)
                if gi == 1:
                    keep.append((key, n, mult))
                elif gi < n:
                    pieces.append((key, gi, mult))
                    pieces.append((key, n // gi, mult))
                    split_any = True
                else:
                    # Both factors collided in this batch (or the sequence
                    # cycled mod n): replay this batch for this component
                    # alone to isolate a factor.
                    yi = ys % n
                    xi = x % n
                    found = None
                    for _ in range(step):
                        yi = (yi * yi + c) % n
                        gg = gcd(xi - yi, n)
                        if gg > 1:
                            found = gg
                            break
                    if found is not None and found < n:
                        pieces.append((key, found, mult))
                        pieces.append((key, n // found, mult))
                        split_any = True
                    else:
                        keep.append((key, n, mult))
            remaining = keep
            if not remaining:
                break
            modulus = 1
            for _, n, _ in remaining:
                modulus *= n
            if split_any:
                # Repack survivors, keeping the sequence position and the
                # Brent block schedule (reduced modulo the new product).
                y %= modulus
                x %= modulus
            else:
                # g > 1 but nothing split: bad polynomial for the
                # survivors; restart with the next constant.
                c += 1
                y = 2 % modulus
                x = y
                r = 1
                done = 0
                steps = 0
    return pieces


def sigma_all(values):
    """sigma(x) for each x in values (list of ints >= 2)."""
    factors = [dict() for _ in values]  # per index: prime -> exponent
    queue = []  # (index, n, mult) pieces needing classification

    for idx, x in enumerate(values):
        n = x
        e = (n & -n).bit_length() - 1
        if e:
            factors[idx][2] = e
            n >>= e
        if n > 1:
            g = gcd(n, PRIMORIAL)
            if g > 1:
                for p in PRIMES:
                    if g % p == 0:
                        cnt = 0
                        while n % p == 0:
                            n //= p
                            cnt += 1
                        factors[idx][p] = cnt
                        while g % p == 0:
                            g //= p
                        if g == 1:
                            break
            if n > 1:
                queue.append((idx, n, 1))

    while queue:
        to_split = []
        next_queue = []
        for idx, n, mult in queue:
            if n == 1:
                continue
            if is_prime(n):
                f = factors[idx]
                f[n] = f.get(n, 0) + mult
                continue
            root = isqrt(n)
            if root * root == n:
                next_queue.append((idx, root, mult * 2))
            else:
                to_split.append((idx, n, mult))
        if to_split:
            next_queue.extend(_split_packed(to_split))
        queue = next_queue

    out = []
    for f in factors:
        s = 1
        for p, e in f.items():
            s *= (pow(p, e + 1) - 1) // (p - 1)
        out.append(s)
    return out


def main():
    if os.path.isdir("/input"):
        name = os.listdir("/input")[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        stem = name[:-3] if name.endswith(".in") else name
        out_path = os.path.join("/output", stem + ".out")
    else:
        import sys
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    count = nums[0]
    values = nums[1:1 + count]
    # Deduplicate repeated values.
    uniq = list(dict.fromkeys(values))
    sig = dict(zip(uniq, sigma_all(uniq)))
    text = "\n".join(str(sig[v]) for v in values) + "\n"
    if out_path is None:
        import sys
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
