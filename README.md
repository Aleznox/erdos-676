# Erdős #676 — exception census to 10^10 (prime and unrestricted variants)

Exact finite census. This does not solve Erdős problem #676 in either
variant; it extends the published finite data tenfold.

## Definitions

An integer `n >= 1` is an *exception* if it has no representation
`n = a*u^2 + b` with `a >= 1` and `0 <= b < u`, where either

- **prime mode:** `u` ranges over primes (the original #676 question), or
- **all mode:** `u` ranges over all integers `u >= 2` (the
  Selfridge–Wagstaff variant, still open).

Equivalently, `n` is an exception iff `n mod u^2 >= u` for every allowed
`u` with `u^2 <= n`.

## Results (exact, exhaustive)

Prime mode — exceptions `n <= X`:

| X | exceptions |
|---|---|
| 10^7 | 713,451 |
| 10^8 | 6,198,851 |
| 2·10^8 | 11,961,436 |
| 5·10^8 | 28,531,806 |
| 10^9 | 55,148,281 |
| 2·10^9 | 106,680,092 |
| 5·10^9 | 255,723,644 |
| **10^10** | **495,732,129** |

Largest prime-mode exception `<= 10^10`: **9,999,998,467**.
Hash (sum of splitmix64(n) over exceptions, mod 2^64): `84c0ecbdccf65d7d`.

All mode (Selfridge–Wagstaff) — exceptions `n <= X`:

| X | exceptions |
|---|---|
| 10^7 | 22,858 |
| 10^8 | 108,953 |
| 2·10^8 | 174,999 |
| 5·10^8 | 325,516 |
| 10^9 | 523,745 |
| 2·10^9 | 843,723 |
| 5·10^9 | 1,584,704 |
| **10^10** | **2,557,252** |

Largest all-mode exception `<= 10^10`: **9,999,978,686**.
Hash: `dee7d41d76ca84ea`.

Rows up to 10^9 in prime mode reproduce the published census exactly
(see Credit); the new data are the rows above 10^9 in both modes and the
all-mode table itself at this range.

## Method and reproduction

`census676.c` marks, segment by segment, the representable intervals
`[a*u^2, a*u^2+u-1]` (`a >= 1`) for every allowed `u`, and counts the
unmarked `n >= 1`. Deterministic; OpenMP over segments.

```sh
gcc -O3 -march=native -fopenmp -o census676 census676.c -lm
OMP_NUM_THREADS=4 ./census676 prime 10000000000   # ~23 s on 4 cores
OMP_NUM_THREADS=4 ./census676 all   10000000000   # ~29 s on 4 cores
python3 verify676.py                              # ~7 s, stdlib only
```

Cross-checks performed: a second full run of both modes with a different
segment size (3,333,333 instead of 10,000,000) gives identical counts,
largest exceptions and hashes (`census-crosscheck-seg3333333.log`).
`verify676.py` independently checks brute force vs marking to 50,000,
a Python marking census to 10^7 against the C program (count, largest,
hash), the published prime-mode counts, that the claimed largest
exceptions at 10^10 are exceptions with every `u` checked, that every
integer above them up to 10^10 has an explicit witness `u`, and a
negative control.

## Credit / prior work

- Prime-mode census to 10^9 (55,148,281 exceptions, largest 999,999,998):
  TheAlex9817 (erdosproblemaday submission x2rnff, VERIFIED 2026-12-25)
  and David Balsa (submission 2powg0, VERIFIED 2026-12-25,
  repo davidbp87-droid/erdos-676-exceptions-census-1e9). Reproduced here
  exactly as a control; not claimed as new.
- The prime-mode question itself was answered negatively (infinitely many
  exceptions) by Will Howe, Grant Huffman, Jensen Kohlmeyer and Liam
  Kruer; independent check submission 225jdt (VERIFIED 2026-12-24).
  This census is finite data about that exceptional set.
- All-mode (unrestricted) variant: Selfridge and Wagstaff's preliminary
  search, as recorded on the problem page; computations to 10^9 and
  selected larger intervals were announced by Rafik Zeraoulia (proof
  claim on erdosproblems.com, 2026-07-25). The all-mode counts here are
  computed independently and extend the exhaustive range to 10^10.
- OEIS A390181 lists prime-mode exceptions.

## Scope

Finite census only. No claim about infinitude in the all-mode variant,
no asymptotic statement, and no claim of priority over the work credited
above.

AI assistance: Muse (Meta) wrote the code and this text under Aleznox's
direction; Aleznox did not personally check the mathematics. No peer
review.
