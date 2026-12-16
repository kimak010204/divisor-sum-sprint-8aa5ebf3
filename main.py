import os
from math import gcd, isqrt, cbrt

# Primes below 1000 and their product (primorial). One C-implemented gcd
# against the primorial replaces a Python trial-division loop.
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
          67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
          139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
          211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
          281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
          367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
          443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
          523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
          613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
          691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
          787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
          877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
          971, 977, 983, 991, 997)
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
# lcm(1..1000): Pollard p-1 stage-1 exponent. pow() runs in C, so this
# catches hard cofactors whose prime factor p has 1000-smooth p-1 for
# about the cost of a few hundred rho steps.
LCM1000 = 0x3bfd01c99d32f9bf2d7478a137ab39c4e570e9600c1a386143cf5bee514292077e2ca340a92232423c5b7b0e2427b3516a021b0ab4a017e1e72506c07f1cff615d0c48c8de5c25f386cbe1e2813d21eafe9f512ebb987a0b6b33bcfb7c0eb473afd46cebed88592f41b76b8621cacb3f191e5f4c38a974fb911d791d690befc93f8efa7bfbffe5f01a2df53aedb7c4e15e8ae3dcd429d22eb375917a5fe24244405b0a514d0da596270aa98ec86085e894c17a00
# lcm(1..5000): second p-1 stage, only for the largest survivors, where
# rho is expected to cost tens of milliseconds and an extra smooth-p-1
# hit is worth far more than this pow.
LCM5000 = 0x5c849d3f7b1301f3e296b1bb6a844d60f114eee385099da9af2d61e32d75c44a920d599cdc08aad7a1481607f536e2ab1014f359f5199795da3274e43417f5b4c1984d9103f3d09a67cc314cfab8a1e75638abf100798891aa51e5fe72ee6ed5edb88c342a4bf95c71664c03b3fcdca6f420f08e17d1faa77c86a0ee4f07e04beb764ccf291e4bc12f750fc16f2c3b61697548e3747c415ed48288eea44518360daa8728baaf1d83137e2f65aa395cd85d8297e10cfdaea779b900717f420277b23874b6beb69d5d505ff66674237b5f9915d9cc3af0f2b442adad1cd3eb6a9e6168b505308634ce72f7b45fc2ca72735ac6a4ef800a267df69f0b3c4320cfc4587114f2f5883d63727ab6710cd0316c16ceef4f95a13647c64f0415ef49c285b6186334ba8e93ea60006e3acf340a7ad63fdc0dfb47a8e85ccfb5995e96cdc74337e71196d3fd2b684a97db6a9ea4c400259b3c8a4e8e2fd673487755e71671f861a806c610a9bce94aa01cbc474823d0466bf54dd3d65a98015e56365c90358c3900dde06b61f6d4a44d3b50805f2be8b43baa4106388415e2da65ff9efab77c44e0ef6abec7cefcba297e46128c0247c0497c6152b8ac300293693d1e9a10b0491362eb4e4b88a031aff1c7d20d31e600186d99760d4d918fd754a93db2a465bbb52a3f9dd4c3d3a73e4279845ac34e11e45472abb868c80f14191a9ab4cde8b828ecb53659e300db665887fa40675d5ec26907bd56b9261efaf43b31a19e279eb57b03a9e8f4b328f1ca697554b0d38dc8c7125265e28ffbdff7c5f12653dc30a1ab8da7933590a19b916a4a5d7617cb200aad1785d338b15de6dc4c58a776545ced8162da674760dcdda408c08b8d0a2a54ffff2c2da6701165763849d39ea4b9c38d119fe876896e04646977dc45921f8606f69ae957b6e431b04953b93c802c1937cb514e3cd3670e7ba4fa2ed700edf413359846cb59bee237b1abbbf8fd6b190a840f3b9ee1d3f1ccf8a2facfe9e1e0774e02425a85d39b85b42ad6d5100e9fd8da3f3f79973e1e5a2c542a863f23f15428da17d92cf4bb5826e7859f7e4780c7c221b645ed522428c914ad5c94888d856b8dc6c0bc95aa8cf07cff16a0720458bec5d40ec93d2af8b480f02e9c30e7a2eca80f54d46d863bbcf64e2097391f8950528a43cbf93520a5ae9a0a9aa6bf0640b1db147f5414f13e30120f6a18a5fc7ccfeded6e95301d31e500ef5ad5cf66f4fb70548ccac5537a7b2474ea38bf000
GROUP = 6
P1_STAGE2 = True
PROBE_R = 1024
BATCH = 64

prime_cache = {}
split_cache = {}


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (Sinclair's 7 bases)."""
    r = prime_cache.get(n)
    if r is not None:
        return r
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    res = True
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
            res = False
            break
    prime_cache[n] = res
    return res


def strip_small(n, mult, fac):
    """Remove prime factors below 1000 from n, recording them in fac."""
    g = gcd(n, PRIMORIAL)
    if g == 1:
        return n
    for p in PRIMES:
        if p * p > g:
            if g > 1:
                # g is prime (its smaller factors were already removed).
                e = 0
                while True:
                    q, rem = divmod(n, g)
                    if rem:
                        break
                    n = q
                    e += 1
                fac[g] = fac.get(g, 0) + e * mult
            return n
        if g % p == 0:
            e = 0
            while True:
                q, rem = divmod(n, p)
                if rem:
                    break
                n = q
                e += 1
            fac[p] = fac.get(p, 0) + e * mult
            g //= p
            if g == 1:
                return n
    return n


def scalar_rho(n):
    """Pollard-Brent for one composite n; returns a nontrivial factor."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > BATCH:
                    lim = BATCH
                for _ in range(lim >> 2):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        if g > 1:
            return g
        c += 1


def packed_rho(ns, r_max=1 << 21, state=None):
    """CRT-packed Pollard-Brent: run rho for several composites at once.

    All lanes share y0=2 and polynomial x^2+1, so iterating modulo
    M = prod(ns) advances every lane simultaneously (the residue of y
    modulo each n_i is exactly that lane's iterate). One packed step
    costs far less than one scalar step per lane. Returns a list with a
    nontrivial factor per lane, or None for a lane whose polynomial
    failed (caller retries it scalar with another constant).
    """
    # Lanes still running: (index into ns, modulus). When a lane finishes
    # it is dropped and M shrinks to the product of the remaining moduli;
    # y % M and x % M keep the right residue in every remaining lane
    # because each remaining modulus divides the new M. This avoids
    # paying full-width packed steps for lanes that finished early,
    # which matters when lanes have very different factor sizes.
    if state is None:
        lanes = list(enumerate(ns))
        M = 1
        for n in ns:
            M *= n
        found = [None] * len(ns)
        y = 2
        r = 1
    else:
        lanes, M, y, r, found = state
    while lanes and r <= r_max:
        x = y
        for _ in range(r >> 2):
            y = (y * y + 1) % M
            y = (y * y + 1) % M
            y = (y * y + 1) % M
            y = (y * y + 1) % M
        for _ in range(r & 3):
            y = (y * y + 1) % M
        k = 0
        while k < r and lanes:
            ys = y
            q = 1
            lim = r - k
            if lim > BATCH:
                lim = BATCH
            for _ in range(lim >> 2):
                y = (y * y + 1) % M
                q = q * (x - y) % M
                y = (y * y + 1) % M
                q = q * (x - y) % M
                y = (y * y + 1) % M
                q = q * (x - y) % M
                y = (y * y + 1) % M
                q = q * (x - y) % M
            for _ in range(lim & 3):
                y = (y * y + 1) % M
                q = q * (x - y) % M
            if gcd(q, M) > 1:
                still = []
                for i, n in lanes:
                    g = gcd(q, n)
                    if g == 1:
                        still.append((i, n))
                    elif g < n:
                        found[i] = g
                    else:
                        # Both factors landed in this batch: replay it
                        # scalar for this lane to isolate one factor.
                        yy = ys % n
                        xx = x % n
                        gg = 1
                        for _ in range(lim):
                            yy = (yy * yy + 1) % n
                            gg = gcd(xx - yy, n)
                            if gg > 1:
                                break
                        found[i] = gg if 1 < gg < n else -1
                if len(still) < len(lanes):
                    lanes = still
                    if lanes:
                        M = 1
                        for _, n in lanes:
                            M *= n
                        y %= M
                        x %= M
            k += lim
        r <<= 1
    # found[i]: a factor, -1 for a failed lane, or None if unfinished.
    # The state lets the caller resume after a bounded probe (used to
    # weed out small-factor lanes before the pricier p-1 stage 2).
    return found, (lanes, M, y, r, found)


def solve(nums):
    facs = {}
    stack = []
    for x in nums:
        if x not in facs:
            fac = {}
            facs[x] = fac
            stack.append((x, 1, fac))
    hard = []

    def process_stack():
        while stack:
            n, mult, fac = stack.pop()
            n = strip_small(n, mult, fac)
            if n == 1:
                continue
            s = isqrt(n)
            if s * s == n:
                stack.append((s, mult * 2, fac))
                continue
            if is_prime(n):
                fac[n] = fac.get(n, 0) + mult
                continue
            c = int(cbrt(n))
            done = False
            for cand in (c - 1, c, c + 1, c + 2):
                if cand > 1 and cand * cand * cand == n:
                    stack.append((cand, mult * 3, fac))
                    done = True
                    break
            if not done:
                hard.append((n, mult, fac))

    process_stack()
    while hard:
        # Pollard p-1 stage 1 (C-speed pow) on large hard cofactors.
        rest = []
        for n, mult, fac in hard:
            if n in split_cache:
                g = split_cache[n]
                stack.append((g, mult, fac))
                stack.append((n // g, mult, fac))
            elif n > 1 << 42:
                g = gcd(pow(2, LCM1000, n) - 1, n)
                if 1 < g < n:
                    split_cache[n] = g
                    stack.append((g, mult, fac))
                    stack.append((n // g, mult, fac))
                else:
                    rest.append((n, mult, fac))
            else:
                rest.append((n, mult, fac))
        hard = []
        process_stack()
        if not rest:
            continue
        # Packed rho in groups of three, largest first; scalar for a
        # leftover singleton or a lane whose polynomial failed.
        rest.sort(key=lambda t: -t[0])
        i = 0
        while i < len(rest):
            group = rest[i:i + GROUP]
            i += GROUP
            if len(group) == 1:
                n, mult, fac = group[0]
                g = 1
                if P1_STAGE2 and n > 1 << 56:
                    g = gcd(pow(2, LCM5000, n) - 1, n)
                if not 1 < g < n:
                    g = scalar_rho(n)
                split_cache[n] = g
                stack.append((g, mult, fac))
                stack.append((n // g, mult, fac))
            else:
                # Bounded packed probe first: lanes with a small factor
                # finish here cheaply. Only survivors (genuinely hard
                # lanes) pay for the p-1 stage-2 pow, then the packed
                # rho resumes from its saved state.
                factors, state = packed_rho([t[0] for t in group], PROBE_R)
                lanes, M, y, r, found = state
                if lanes and P1_STAGE2:
                    still = []
                    for idx, n in lanes:
                        g = 1
                        if n > 1 << 56:
                            g = gcd(pow(2, LCM5000, n) - 1, n)
                        if 1 < g < n:
                            found[idx] = g
                        else:
                            still.append((idx, n))
                    if len(still) < len(lanes):
                        lanes = still
                        if lanes:
                            M = 1
                            for _, n in lanes:
                                M *= n
                            y %= M
                        state = (lanes, M, y, r, found)
                if lanes:
                    factors, state = packed_rho(None, 1 << 21, state)
                for (n, mult, fac), g in zip(group, factors):
                    if g is None or g < 1:
                        g = scalar_rho(n)
                    split_cache[n] = g
                    stack.append((g, mult, fac))
                    stack.append((n // g, mult, fac))
        process_stack()

    out = []
    for x in nums:
        ans = 1
        for p, e in facs[x].items():
            ans *= (p ** (e + 1) - 1) // (p - 1)
        out.append(str(ans))
    return out


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for f in os.listdir(indir):
        if f.endswith(".in"):
            name = f
            break
    with open(os.path.join(indir, name), "rb") as fh:
        data = fh.read().split()
    n = int(data[0])
    nums = list(map(int, data[1:1 + n]))
    lines = solve(nums)
    with open(os.path.join(outdir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
