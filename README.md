# No Small Odd Cycles in the A351871 Recurrence

**Juan Oliver** · December 2026 · work in progress (v0.2)

Exhaustive computational search for periodic orbits made only of odd numbers
in the recurrence of [OEIS A351871](https://oeis.org/A351871), the object of
Robert Gerbicz's conjecture.

## Result

> **There is no cycle of the A351871 recurrence consisting entirely of odd
> positive integers whose minimum term is at most 10001 and whose maximum term
> is less than 2^96 (≈ 7.9·10^28).**

This is a finite, machine-checked statement, not a proof of the conjecture.
It says nothing about odd cycles with a larger minimum or with a term of 2^96
or more, nor about the mixed-parity half of the conjecture.

| | |
|---|---|
| odd minima covered | every odd m ≤ 10001 (m < 9 is impossible, see below) |
| height cap | 2^96 |
| seeds checked | 16,799,825,858 |
| seeds whose orbit fell below m | 1,037,075,567 |
| seeds whose orbit passed 2^96 | 15,762,750,291 |
| cycle candidates | **0** |
| orbits unresolved after 100,000 steps | **0** |
| highest orbit that came back below its m | 51 bits |

## The recurrence and the conjecture

For a pair (x, y) let g = gcd(x, y) and

    next(x, y) = (y, g + (x + y)/g).

A351871 starts from (1, 2). Gerbicz conjectured that if both starting values
are odd the sequence tends to infinity, and that otherwise it always reaches a
cycle. An all-odd cycle would disprove the first half. If x and y are odd then
g is odd, (x + y)/g is even and the next term is odd again, so an orbit that
starts odd stays odd.

## Why the search is complete

**Lemma (seeds).** Let an odd cycle have minimum term m, and let x, y be the two
terms just before m. Then g = gcd(x, y) ≥ 3 and there are odd, coprime r, s with
x = g·r, y = g·s, m = g + r + s, g·r ≥ m and g·s ≥ m.

*Proof.* If g = 1 then m = x + y + 1 > x, which contradicts minimality. So g > 1,
and g is odd because x is. Write x = g·r and y = g·s with gcd(r, s) = 1. Then
m = g + r + s, r and s are odd because x and y are, and x, y ≥ m because m is the
minimum. ∎

**Corollary.** m ≥ 9. Adding g·r ≥ m and g·s ≥ m gives g(m − g) ≥ 2m, so
m ≥ g²/(g − 2), which is at least 25/3 for odd g ≥ 3.

For each odd m the program lists every such seed (x, y), all finitely many, and
follows its orbit until one of the following happens:

* a term falls below m. The seed cannot lie on a cycle with minimum m;
* a term reaches 2^96. Any cycle through it has a term ≥ 2^96;
* the orbit returns to the seed. This would be reported as `CYCLE CANDIDATE`;
* 100,000 steps pass with none of the above. This would be reported as
  `STEP_LIMIT` and checked by hand.

A true cycle with minimum m and maximum below 2^96 passes through one of its
seeds and never leaves [m, 2^96). It would therefore show up as a cycle candidate
or a step limit, whatever its period. Neither happened anywhere in the range.

Arithmetic is exact: unsigned 128-bit integers, with values kept below 2^97.

## Validation

* **Independent implementations.** The 64-bit C program `src/anchor62.c`
  reproduces the counts of the original Python program `src/gerbicz_hunter.py`
  on m ≤ 113 (18,508 seeds, 5,329 returns). `src/anchor128.c` with a 2^62 cap
  reproduces `src/anchor62.c` on m ≤ 301 (409,516 seeds, 102,467 returns).
* **Different machines.** Four blocks of the main run, picked at random, were
  re-run on a second machine (Linux, gcc 13.3). All four reproduce the seed,
  return and escape counts exactly. See `validation/`, and run
  `scripts/summarize.py` to recheck them.
* Blocks from the high range (m ≈ 6000–10001) are still to be cross-checked.

## Reproduce

Requires a C compiler with `unsigned __int128` (gcc or clang; on Windows,
MSYS2 UCRT64 was used).

    gcc -O3 -march=native -o anchor128 src/anchor128.c
    ./anchor128 15 301 100000 62     # quick check: seeds=409516 returned_below=102467
    ./anchor128 803 3789 100000 96 > a128_803_3789.txt

Arguments: first and last minimum m, step limit, height cap in bits (at most
125). The cost grows roughly like m³, so split long ranges and run them in
parallel. The `PROGRESS` lines, written every 25 values of m, let an
interrupted run be resumed. `python3 scripts/summarize.py` checks that the
files in `results/96bit/` cover a contiguous range with no gaps and that every
run is clean.

The main run (m = 15 … 10001) took about 70 hours of computing on one Windows
laptop with 8 logical processors, with up to 8 ranges running in parallel
(m = 8003 … 10001 alone: about 34 hours, 8 ranges in parallel).
The range m ≤ 13 (2 seeds) was run on the
validation machine.

`sha256(src/anchor128.c) = 69e0568761b2206d180f1c88830be51e1f3658eada4cca0f0fb1099b90142276`

## Observations (empirical, not proved)

* The share of seeds whose orbit comes back below m falls as m grows, from
  about 19 % for m ≤ 801 to about 5 % near m = 10000.
* Returning orbits rarely climb high. The record is 51 bits. Its peak
  2189621909888475 is reached from seeds of both m = 3153 and m = 4885, so
  these seeds join the same orbit.
* On random odd seeds the logarithm of the terms grows by about 0.28 per step
  on average. This drift is what makes odd cycles look unlikely, but it is not
  an argument that excludes them.

## Repository layout

    src/anchor128.c            main search program (128-bit)
    src/anchor62.c             earlier 64-bit version (cap 2^62)
    src/gerbicz_hunter.py      original Python search (reference implementation)
    results/96bit/             raw output of the main run, one file per range
    results/legacy-62bit/      earlier run, m ≤ 4001 with cap 2^62
    results/legacy-python/     earlier Python run, m ≤ 501 with cap 2^512
    validation/                re-runs on a second machine
    scripts/summarize.py       coverage, totals and validation check

## Related work

* [OEIS A351871](https://oeis.org/A351871): Augusto Santi's sequence, with
  Robert Gerbicz's conjecture and the known mixed-parity cycles.
* T. Adamczewski, [arXiv:2608.11941](https://arxiv.org/abs/2608.11941),
  Appendix A, disproves a conjecture on the related sequence
  [A355898](https://oeis.org/A355898) using Fibonacci periodicity modulo a prime.
* A. Standrik, Lean formalisations of unit-gcd runs on odd orbits:
  [a351871-gaps-lean](https://github.com/astandrik/a351871-gaps-lean) and
  [a351871-five-lengths-lean](https://github.com/astandrik/a351871-five-lengths-lean),
  with notes by mrkombat and ckpxgfnksd-max on Left to Solve cited there.
* [Left to Solve: OEIS A351871](https://lefttosolve.com/p/oeis-a351871) and the
  Lean reductions in [lefttosolve2/open-math-agents](https://github.com/lefttosolve2/open-math-agents)
  (open pull requests, December 2026). These include a contraction lemma for
  nonunit steps, the fact that the maximum of an odd cycle has at least two
  distinct prime factors, a height bound in terms of the period, and
  reductions on the number of nonunit gcds per period.

As of 22 December 2026 we found no published computational bound on odd
cycles comparable to this one. Please open an issue if you know of one.

## Second search: gcd words (`wordsearch`)

Write the gcds of one period of a cycle as a word, e.g. `1,1,1,7,1,1,3`.
Each step is an affine map, so a word fixes the cycle as the fixed point of
the product of its maps: at most one candidate per word (singular words are
treated exactly). `src/wordsearch.c` (GMP) enumerates words up to rotation,
solves for the candidate and replays the real recurrence to confirm it.
Unlike the anchor bound, a result here holds **whatever the size of the terms**.

Validation (`validation/validation_wordsearch.txt`): from their words it
recovers all 8 known mixed cycles (periods 3, 3, 9, 12, 29, 155, 802, 2901),
and a blind enumeration rediscovers the period-3 and period-9 cycles.

Results so far (all with 0 cycles and 0 singular lines):

| Non-unit gcds per period | Unit runs | Gcds | Words checked | Files |
|---|---|---|---|---|
| 1 | <= 2000 | odd, <= 100001 | 100,050,000 | `results/wordsearch/ws_J1_K2000_G100001.txt` |
| 2 | <= 500 | odd, <= 3001 | 282,376,500,750 | `results/wordsearch/J2_K500_G3001/` |
| 3 | <= 80 | odd, <= 201 | 177,147,005,400 | `results/wordsearch/J3_K80_G201/` |

The 2-gcd run was interrupted by a power loss and resumed per part
(`resume_from` argument); its word total equals N(N+1)/2 with N = 501*1500,
so every word was checked exactly once. Likewise the 3-gcd total equals
(N^3 + 2N)/3 with N = 81*100, the number of 3-block necklaces.

## Planned

* Cross-check blocks from the high range.
* Optional: formalise the seed lemma in Lean.

## License

Code (`src/`, `scripts/`): [MIT](LICENSE). Results, validation data and this
text: [CC BY 4.0](LICENSE-DATA). Please cite as *Juan Oliver, "No Small Odd
Cycles in the A351871 Recurrence", 2026,
https://github.com/Gausz/a351871-odd-cycle-search*.

## Authorship

Juan Oliver. The code and this text were written with the help of AI
assistants (Claude). Every result above comes from running the code in
this repository.
