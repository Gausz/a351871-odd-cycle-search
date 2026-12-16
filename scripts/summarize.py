#!/usr/bin/env python3
"""Summarize the anchor128 output files and check that they cover every odd
minimum m in a contiguous range with no gaps or overlaps.

usage: python3 scripts/summarize.py [results/96bit]

Also checks every validation/val_*.txt re-run against the block of PROGRESS
lines it was taken from in the main results.
"""
import glob
import os
import re
import sys

SUMMARY = re.compile(
    r"^m=\[(\d+),(\d+)\] capbits=(\d+) seeds=(\d+) returned_below=(\d+) "
    r"escaped_cap=(\d+) step_limit=(\d+) cycle_candidates=(\d+)", re.M)
PROGRESS = re.compile(r"PROGRESS m=(\d+) seeds=(\d+) returned=(\d+) escaped=(\d+)")
PEAK = re.compile(r"peak_bits=(\d+)")


def load(folder):
    runs = []
    for path in sorted(glob.glob(os.path.join(folder, "*.txt"))):
        text = open(path, encoding="utf-8").read()
        m = SUMMARY.search(text)
        if not m:
            print(f"UNFINISHED (no summary line): {path}")
            continue
        a, b, cap, seeds, ret, esc, sl, cc = map(int, m.groups())
        if a % 2 == 0:
            a += 1
        peaks = [int(x) for x in PEAK.findall(text)]
        clean = "RESULT: no odd cycle" in text and sl == 0 and cc == 0
        runs.append(dict(path=path, a=a, b=b, cap=cap, seeds=seeds, ret=ret,
                         esc=esc, sl=sl, cc=cc, peak=max(peaks or [0]),
                         clean=clean, text=text))
    runs.sort(key=lambda r: r["a"])
    return runs


def main():
    folder = sys.argv[1] if len(sys.argv) > 1 else "results/96bit"
    runs = load(folder)
    ok = True
    prev = None
    print(f"{'range':>15} {'cap':>4} {'seeds':>15} {'returned':>13} "
          f"{'escaped':>15} {'peak':>4}  status")
    for r in runs:
        if prev is not None and r["a"] != prev + 2:
            print(f"  GAP or OVERLAP between {prev} and {r['a']}")
            ok = False
        prev = r["b"] if r["b"] % 2 else r["b"] - 1
        status = "clean" if r["clean"] else "NOT CLEAN"
        ok &= r["clean"]
        print(f"{r['a']:>7}-{r['b']:<7} {r['cap']:>4} {r['seeds']:>15,} "
              f"{r['ret']:>13,} {r['esc']:>15,} {r['peak']:>4}  {status}")
    caps = {r["cap"] for r in runs}
    print(f"\ntotal seeds          {sum(r['seeds'] for r in runs):,}")
    print(f"returned below m     {sum(r['ret'] for r in runs):,}")
    print(f"escaped above cap    {sum(r['esc'] for r in runs):,}")
    print(f"step_limit / cycles  {sum(r['sl'] for r in runs)} / "
          f"{sum(r['cc'] for r in runs)}")
    print(f"highest return       {max(r['peak'] for r in runs)} bits")
    if ok and runs and len(caps) == 1:
        print(f"\nCOVERED: every odd minimum m in [{runs[0]['a']},{prev}], "
              f"cap 2^{caps.pop()}, all runs clean")
    else:
        print("\nNOT a clean contiguous cover")

    # validation re-runs
    vals = sorted(glob.glob("validation/val_*.txt"))
    if vals:
        print("\nvalidation re-runs:")
    for path in vals:
        m = SUMMARY.search(open(path, encoding="utf-8").read())
        a, b = int(m.group(1)), int(m.group(2))
        got = tuple(map(int, (m.group(4), m.group(5), m.group(6))))
        want = None
        for r in runs:
            if r["a"] <= a and b <= r["b"]:
                pts = [(r["a"] - 2, 0, 0, 0)] + [
                    tuple(map(int, x)) for x in PROGRESS.findall(r["text"])]
                for p0, p1 in zip(pts, pts[1:]):
                    if p0[0] + 2 == a and p1[0] == b:
                        want = (p1[1] - p0[1], p1[2] - p0[2], p1[3] - p0[3])
        verdict = "MATCH" if got == want else f"MISMATCH (expected {want})"
        print(f"  m={a}-{b}: seeds={got[0]:,} returned={got[1]:,} "
              f"escaped={got[2]:,}  {verdict}")


if __name__ == "__main__":
    main()
