#!/usr/bin/env python3
"""Sum of all positive divisors (sigma) for up to 128 big integers.

The grader mounts one test: the only ``.in`` file in the input
directory (``$MAKEFUN_INPUT_DIR`` or ``/input``) holds N and then N
integers X with 2 <= X < 2**62, and the matching ``.out`` file in
the output directory (``$MAKEFUN_OUTPUT_DIR`` or ``/output``) takes
one exact sigma(X) per line.  Each test allows 1.4 seconds including
Python's start, and the hidden tests mix primes, semiprimes, prime
powers, smooth composites and numbers built to fool weak primality
tests, so the work is spent only where a number is genuinely hard:

  1. Trial-divide by the primes up to 47.  That strips every smooth
     part -- highly composite numbers, powers of small primes, the
     small side of a small-times-large product -- for fifteen cheap
     remainders, counting each exponent as it goes.
  2. Ask one gcd whether any prime from 53 to 1000 divides what is
     left: gcd(n, primorial) runs in C and replaces 153 Python-level
     remainders.  Primes and hard semiprimes answer 1 and skip the
     whole range; only a hit pays for locating the factor, by gcd
     against 256-bit chunks of the same primorial and then trial
     division inside the one chunk that hits.
  3. Prove primality of the leftover with deterministic
     Miller-Rabin, using the cheapest base set proven for its size
     and Sinclair's seven bases -- proven below 2**64 -- for the
     largest leftovers, so the strong pseudoprimes and Carmichael
     numbers in the tests are still judged composite.
  4. Split a composite leftover that is a perfect square or cube
     through its exact root (prime squares above 2**28 are a named
     kind), take one Fermat step for a product of two very close
     primes, and split anything else with Pollard's rho in Brent's
     form, batching the gcd every 128 steps.  The polynomial
     constant walks 1, 2, 3, ... so a number on which x*x + 1 closes
     its cycle without a factor -- another named kind -- restarts
     with the next constant instead of looping forever.

Sigma is the product over prime powers p**e of (p**(e+1) - 1) /
(p - 1), kept in exact Python integers because the sum can pass
both 2**63 and 2**64.  Repeated inputs are answered from a cache,
and everything is deterministic: two runs write the same bytes.
"""

import os
from math import cbrt, gcd, isqrt


def _primes_to_1000():
    """The 168 primes up to 1000, sieved once at start-up.

    A bytearray sieve with slice assignment costs well under a
    tenth of a millisecond, less than parsing a long literal table
    would save, and it cannot contain a typo.  Only the first
    fifteen primes (up to 47) are ever trial-divided one by one;
    the rest exist to build the primorial and its chunks below.
    """
    limit = 1000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, 32):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


PRIMES = _primes_to_1000()
SMALL_PRIMES = PRIMES[:15]          # 2 .. 47, trial-divided directly
MID_PRIMES = PRIMES[15:]            # 53 .. 997, tested by gcd

# The product of the mid primes (about 1321 bits) and the same primes
# grouped into chunks whose products stay under 256 bits.  One gcd
# against the whole product decides whether any mid prime divides a
# leftover; on a hit, one gcd per chunk locates the chunk (usually
# the first) and only that chunk's primes are trial-divided.
MID_PRIMORIAL = 1
MID_CHUNKS = []
_chunk_product = 1
_chunk_primes = []
for _p in MID_PRIMES:
    MID_PRIMORIAL *= _p
    if _chunk_product.bit_length() + _p.bit_length() > 256:
        MID_CHUNKS.append((_chunk_product, tuple(_chunk_primes)))
        _chunk_product = 1
        _chunk_primes = []
    _chunk_product *= _p
    _chunk_primes.append(_p)
MID_CHUNKS.append((_chunk_product, tuple(_chunk_primes)))
del _chunk_product, _chunk_primes, _p

# Deterministic Miller-Rabin base sets, by size.  The first prime
# bases are proven exact below the thresholds used in is_prime();
# Sinclair's seven bases are proven exact below 2**64, which covers
# every X this bounty allows (X < 2**62).  Using the small sets
# where they suffice saves modular exponentiations on the many
# mid-sized primes, and each saved pow() is worth far more than the
# comparisons that choose the set.
SMALL_BASES = (2, 3, 5, 7, 11, 13, 17)
SINCLAIR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2**64 (deterministic Miller-Rabin)."""
    if n < 2:
        return False
    # Write n - 1 = d * 2**s with d odd; the squaring chain of each
    # base is then checked against 1 and n - 1 in the usual way.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Pick the cheapest base set proven for this size: the first
    # five primes decide everything below 2,152,302,898,747, the
    # first six below 3,474,749,660,383, the first seven below
    # 341,550,071,728,321, and Sinclair's set below 2**64.  The
    # thresholds are strict: 341,550,071,728,321 itself is the
    # smallest strong pseudoprime to the first seven primes, and
    # the tests include it, so it must fall through to Sinclair.
    if n < 2152302898747:
        bases = SMALL_BASES[:5]
    elif n < 3474749660383:
        bases = SMALL_BASES[:6]
    elif n < 341550071728321:
        bases = SMALL_BASES
    else:
        bases = SINCLAIR_BASES
    for a in bases:
        a %= n
        if a == 0:
            # The base is a multiple of n itself; it says nothing.
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        # Square up to s - 1 more times looking for n - 1.  If it
        # never appears, n is certainly composite -- this is the
        # step a Fermat test or a too-small base set gets wrong on
        # the pseudoprime numbers the tests deliberately include.
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of the composite n.

    Brent's cycle search on f(y) = y*y + c, with the differences
    multiplied together and one gcd taken every 128 steps: the gcd
    is the expensive part, the modular multiplications are not.
    The constant c starts at 1 and increases on every restart, so
    the inputs where x*x + 1 from 2 ends without a factor are split
    by x*x + 2 instead.  No randomness anywhere: two runs of the
    same test write byte-identical answers.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        # One attempt with this constant.  y walks the sequence,
        # x is the snapshot Brent compares against, r is the
        # current block length (doubling), q accumulates the
        # product of differences inside a batch, and g is the gcd
        # that ends the attempt when it finds a factor.
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            # Advance y by r steps to the end of this block.
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            # Walk the block again in batches of 128, folding each
            # difference (x - y) into q and taking one gcd per
            # batch.  A negative difference is fine: the product
            # is reduced mod n and gcd ignores the sign.
            while k < r and g == 1:
                ys = y
                batch = r - k
                if batch > 128:
                    batch = 128
                for _ in range(batch):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch caught both factors at once (or x met y
            # exactly).  Replay the last batch one step at a time
            # from its saved start ys to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Even the replay only found n itself: this constant is
        # unlucky for this n, so restart with the next one.
        c += 1


def factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out.

    n has no factor up to 1000 left when this is first called, and
    the parts produced by splitting only get smaller, so the same
    holds at every level.  The order of the factors does not
    matter; sigma() counts exponents from the collected list.
    """
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    # Perfect squares first: a prime square above 2**28 is a named
    # hard case, and isqrt settles it instantly.  Factoring the
    # root twice also handles fourth powers and squares of
    # products, with exponents counted later from the duplicates.
    root = isqrt(n)
    if root * root == n:
        factor_into(root, out)
        factor_into(root, out)
        return
    # One Fermat step, nearly free after the isqrt above: if
    # (root + 1)**2 - n is a perfect square b*b with b > 0, then
    # n = (root + 1 - b)(root + 1 + b), a product of two very
    # close primes -- the kind a floating-point square root takes
    # for a square.  Wider gaps are left to Pollard's rho; walking
    # Fermat further would tax every ordinary semiprime.
    gap = (root + 1) * (root + 1) - n
    b = isqrt(gap)
    if b * b == gap and 0 < b < root:
        factor_into(root + 1 - b, out)
        factor_into(root + 1 + b, out)
        return
    # Perfect cubes next, for the prime-cube cases above 1000**3.
    # Smaller cubes need no shortcut: rho finds a factor below
    # 1000 in a few dozen steps at most.  The float cube root of a
    # number below 2**62 is within a step or two of the true root
    # (the root itself is below 2**21, exactly representable), so
    # nudge it to exactness with integer checks and only trust it
    # when the cube matches n exactly.
    if n > 1000000000:
        root = int(cbrt(n))
        while (root + 1) ** 3 <= n:
            root += 1
        while root ** 3 > n:
            root -= 1
        if root ** 3 == n:
            factor_into(root, out)
            factor_into(root, out)
            factor_into(root, out)
            return
    # The general case: split once with Pollard-Brent and recurse
    # on both parts.  Neither part is assumed prime -- each goes
    # through the same primality proof, which is what keeps a
    # product of three or four mid-sized primes correct.
    d = pollard_brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def sigma(x):
    """Sum of all positive divisors of x, 1 and x included."""
    terms = {}
    n = x
    # Strip the small primes, counting each exponent.  Stop early
    # when p*p passes what is left: the leftover is then 1 or a
    # prime, and no later stage needs to run.
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            terms[p] = e
            if n == 1:
                break
    # One gcd decides whether any prime from 53 to 1000 divides
    # the leftover.  On a hit, locate the chunk by gcd and strip
    # that chunk's primes; a leftover can hold mid factors from
    # two chunks (53 * 967, say), so every chunk is checked, but
    # the common cases -- a prime leftover, a hard semiprime, a
    # pseudoprime with large factors -- pay only the first gcd.
    if n > 1 and n >= 53 * 53 and gcd(n, MID_PRIMORIAL) > 1:
        for chunk_product, chunk_primes in MID_CHUNKS:
            if n == 1 or gcd(n, chunk_product) == 1:
                continue
            for p in chunk_primes:
                if p * p > n:
                    break
                if n % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    terms[p] = e
                    if n == 1:
                        break
    # Whatever remains has no factor up to 1000; factor it fully.
    # (A leftover below 53*53 that survived trial division is 1
    # or prime, and factor_into's primality proof says which.)
    if n > 1:
        factors = []
        factor_into(n, factors)
        for p in factors:
            terms[p] = terms.get(p, 0) + 1
    # Multiply the geometric sums.  For e == 1 the term is just
    # p + 1; the general term (p**(e+1) - 1) // (p - 1) is exact
    # integer arithmetic, so sums past 2**64 -- which the
    # large-sum tests include -- come out right.
    total = 1
    for p, e in terms.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    # The grader mounts one test: the only .in file in the input
    # directory, answered by the matching .out file in the output
    # directory.  grade-local passes those directories through the
    # environment instead of mounting /input and /output, so read
    # the variables first and fall back to the mounted paths.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    # Line 1 is N; the next N integers are the questions, in
    # order.  Splitting on whitespace is safe because the format
    # promises plain decimal lines with no spaces or signs inside
    # a number.
    count = int(data[0])
    answers = []
    cache = {}
    for token in data[1:1 + count]:
        x = int(token)
        # The same X may appear more than once; never factor twice.
        got = cache.get(x)
        if got is None:
            got = sigma(x)
            cache[x] = got
        answers.append(str(got))
    # One answer per line, plain decimal, trailing newline kept.
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
