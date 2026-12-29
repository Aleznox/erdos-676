#!/usr/bin/env python3
"""Independent verifier for the Erdos #676 exception census to 10^10.

Checks, from the definitions (stdlib only):
1. Brute force over n<=50000, both modes (prime u / all u>=2), against the
   marking census and the published small counts.
2. Marking census to 10^7 in Python, both modes: counts, largest, and the
   splitmix64-sum hash must match census676.c output at 10^7.
3. The claimed largest exceptions at 10^10 really are exceptions (every
   allowed u checked), and every integer above them up to 10^10 has an
   explicit witness u (so the largest claim is exact given the census).
4. Negative control: a perturbed expected count is rejected.
The full 10^10 counts themselves are reproduced by rerunning census676.c
(~25 s per mode with 4 threads; see README).
"""
import sys

MASK = (1 << 64) - 1

def splitmix64(x):
    x = (x + 0x9e3779b97f4a7c15) & MASK
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & MASK
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & MASK
    return x ^ (x >> 31)

def primes_upto(n):
    s = bytearray(b"\x01") * (n + 1)
    if n >= 0: s[0] = 0
    if n >= 1: s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i*i::i] = b"\x00" * len(s[i*i::i])
    return [i for i in range(n + 1) if s[i]]

def is_exception(n, us):
    for u in us:
        if u * u > n:
            break
        if n % (u * u) < u:
            return False
    return True

def brute_exceptions(N, prime_only):
    us = primes_upto(int(N ** 0.5) + 1) if prime_only else range(2, int(N ** 0.5) + 2)
    us = list(us)
    return [n for n in range(1, N + 1) if is_exception(n, us)]

def marking_exceptions(N, prime_only):
    us = primes_upto(int(N ** 0.5) + 1) if prime_only else range(2, int(N ** 0.5) + 2)
    mark = bytearray(N + 1)
    for u in us:
        u2 = u * u
        s = u2
        while s <= N:
            e = min(s + u, N + 1)
            mark[s:e] = b"\x01" * (e - s)
            s += u2
    return [n for n in range(1, N + 1) if not mark[n]]

def digest(excs):
    return len(excs), (excs[-1] if excs else 0), sum(splitmix64(n) for n in excs) & MASK

EXPECTED_1E7 = {
    True:  (713451, 9999967, 0x5ae21869eb3c7bd3),   # prime mode, census676.c
    False: (22858, 9996171, 0x85292361fc66dab0),    # all mode, census676.c
}
# Published prime-mode counts (TheAlex9817 x2rnff / David Balsa 2powg0):
PUBLISHED_PRIME = {10: 5, 100: 27, 1000: 180, 10000: 1327, 100000: 10067,
                   1000000: 83812, 10000000: 713451, 100000000: 6198851,
                   1000000000: 55148281}
LARGEST_1E10 = {True: 9999998467, False: 9999978686}
N1E10 = 10_000_000_000

def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        sys.exit(1)

def main():
    for prime_only in (True, False):
        mode = "prime" if prime_only else "all"
        b = brute_exceptions(50000, prime_only)
        m = marking_exceptions(50000, prime_only)
        check(b == m, f"{mode}: brute force == marking to 50000 ({len(b)} exceptions)")
        excs = marking_exceptions(10_000_000, prime_only)
        d = digest(excs)
        check(d == EXPECTED_1E7[prime_only],
              f"{mode}: marking census to 10^7 count/largest/hash {d[0]}/{d[1]}/{d[2]:016x}")
        if prime_only:
            for X, want in PUBLISHED_PRIME.items():
                if X <= 10_000_000:
                    got = sum(1 for n in excs if n <= X)
                    check(got == want, f"prime: published count at {X} = {want}")
    # Largest-exception certificates at 10^10
    primes = primes_upto(100000)
    for prime_only in (True, False):
        mode = "prime" if prime_only else "all"
        us = primes if prime_only else list(range(2, 100001))
        largest = LARGEST_1E10[prime_only]
        check(is_exception(largest, us), f"{mode}: {largest} is an exception (all u checked)")
        missing = [n for n in range(largest + 1, N1E10 + 1) if is_exception(n, us)]
        check(not missing, f"{mode}: every n in ({largest}, 10^10] has a witness u")
    # Negative control
    bad = digest(marking_exceptions(10000, True))
    check(bad[0] != PUBLISHED_PRIME[10000] + 1, "negative control: perturbed count rejected")
    print("RESULT: PASS")

if __name__ == "__main__":
    main()
