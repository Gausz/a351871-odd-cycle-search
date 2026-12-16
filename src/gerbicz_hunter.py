"""A351871: search for odd cycles, anchored at their minimum term.
Python 3.10+; no third-party packages. Bounds make this exploratory, not a proof.
"""
import argparse
import json
from math import gcd
from pathlib import Path
from time import perf_counter


def step(x, y):
    g = gcd(x, y)
    return y, g + (x + y) // g


def predecessors(m):
    # Any odd cycle with minimum m has consecutive terms (g*r,g*s,m).
    # g,r,s are positive odd, r+s=m-g, gcd(r,s)=1, and both inputs >=m.
    for g in range(3, m - 1, 2):
        low = (m + g - 1) // g
        low += (low % 2 == 0)
        total = m - g
        for r in range(low, total - low + 1, 2):
            s = total - r
            if gcd(r, s) == 1:
                yield g*r, g*s


def trace(x, y, minimum, steps, bits):
    seen = {}
    path = []
    for _ in range(steps + 1):
        if min(x, y) < minimum:
            return 'below_minimum', None
        if max(x.bit_length(), y.bit_length()) > bits:
            return 'bit_limit', None
        state = (x, y)
        if state in seen:
            return 'cycle', path[seen[state]:]
        seen[state] = len(path)
        path.append(state)
        x, y = step(x, y)
    return 'step_limit', None


def verify_cycle(cycle):
    # Recheck the equations directly, without calling the search transition.
    if not cycle:
        return False
    for (x, y), (a, b) in zip(cycle, cycle[1:] + cycle[:1]):
        d = gcd(x, y)
        if min(x, y) < 1 or x % 2 != 1 or y % 2 != 1:
            return False
        if a != y or (b - d)*d != x + y:
            return False
    return True


def self_test():
    assert step(1, 2) == (2, 4)
    assert step(52, 378) == (378, 217)
    assert trace(27, 32, 1, 10, 64) == ('cycle', [(27,32),(32,60),(60,27)])
    assert not verify_cycle([(27,32),(32,60),(60,27)])
    for m in range(1, 40, 2):
        # Every eligible predecessor is <= m*m (since g+r+s=m).
        expected = set()
        for g in range(1, m, 2):
            for r in range(1, m, 2):
                s = m-g-r
                if s > 0 and s % 2 and gcd(r,s)==1 and min(g*r,g*s)>=m:
                    expected.add((g*r,g*s))
        actual = set(predecessors(m))
        assert expected == actual
        assert all(step(x,y)==(y,m) for x,y in actual)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--min-m', type=int, default=15)
    p.add_argument('--max-m', type=int, default=101)
    p.add_argument('--steps', type=int, default=1000)
    p.add_argument('--bits', type=int, default=256)
    p.add_argument('--report-every', type=int, default=50)
    p.add_argument('--output', type=Path, default=Path('gerbicz_results.json'))
    args = p.parse_args()
    if not (1 <= args.min_m <= args.max_m and min(args.steps,args.bits,args.report_every)>0):
        p.error('invalid bounds')
    self_test()
    counts = dict(below_minimum=0, bit_limit=0, step_limit=0, cycle=0)
    start = perf_counter()
    first = args.min_m + (args.min_m % 2 == 0)
    last_completed = None
    witness = None
    def save():
        data = dict(min_m=args.min_m,max_m=args.max_m,steps=args.steps,bits=args.bits,
                    last_completed=last_completed,counts=counts,elapsed_seconds=round(perf_counter()-start,3),
                    witness=witness)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        tmp = args.output.with_name(args.output.name + '.tmp')
        tmp.write_text(json.dumps(data,indent=2),encoding='utf-8')
        tmp.replace(args.output)
    try:
        for i,m in enumerate(range(first,args.max_m+1,2),1):
            for x,y in predecessors(m):
                status,cycle = trace(x,y,m,args.steps,args.bits)
                counts[status] += 1
                if cycle is not None:
                    if not verify_cycle(cycle):
                        raise RuntimeError('invalid witness')
                    witness = dict(anchor=m,seed=[x,y],period=len(cycle),states=cycle)
                    save()
                    print('COUNTEREXAMPLE CANDIDATE:', witness,flush=True)
                    return
            last_completed = m
            if i % args.report_every == 0:
                save()
                print(f'm={m} {counts} elapsed={perf_counter()-start:.1f}s',flush=True)
    except KeyboardInterrupt:
        print('Interrupted; resume from last completed anchor + 2. Counts include partial anchor.')
    finally:
        save()
    print(f'last_completed={last_completed} {counts} elapsed={perf_counter()-start:.2f}s')
    print('No witness found. Limits are not a proof of absence.')

if __name__ == '__main__':
    main()
