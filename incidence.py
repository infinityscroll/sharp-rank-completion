"""Check the survivor records from either enumeration using integer arithmetic.

The bound here uses only the number of values at two points and the maximum
intersection of two forbidden sets. It does not use the weights in direct.cpp.
"""
from collections import Counter, defaultdict
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import json
import sys


def act(m, x):
    v = 0
    for shift in (0, 4, 8, 12):
        if x & 1:
            v ^= (m >> shift) & 15
        x >>= 1
    return v


def transpose(m):
    return sum(((m >> (i*4+j)) & 1) << (j*4+i) for i in range(4) for j in range(4))


def ranks():
    # Number of distinct images. Rank is the base-two logarithm.
    return bytes(len({act(m, x) for x in range(16)}).bit_length()-1 for m in range(65536))


def cover(data):
    # Fix an input x and split by its value. Within each fiber any second
    # independent input must have distinct values. Minimize independently.
    values = [[act(m,x) for m in data] for x in range(16)]
    cap = len(data)
    for x in range(1,16):
        groups = defaultdict(list)
        for i,im in enumerate(values[x]):
            groups[im].append(i)
        choices = [z for z in range(1,16) if z<(x^z)]
        cap = min(cap, sum(min(len({values[z][i] for i in g}) for z in choices)
                           for g in groups.values()))
    return cap


def check(roots, candidates):
    table = ranks()
    R = {}
    for line in roots.splitlines():
        k, _, _, _, *r = map(int,line.split())
        assert len(set(r))==len(r)==16 and max(r)<4096 and min(r)==0
        R[k] = r

    @lru_cache(None)
    def ambient(k,l):
        a = R[k][:]
        a.pop(l)
        return [x for x in range(4096,65536) if all(table[x^y]>=3 for y in a)]

    capacities, intersections, sizes, costs = Counter(), Counter(), Counter(), Counter()
    seen = set()
    smallest = 256
    extensions = set()
    slopes = Counter()
    for line in candidates.splitlines():
        k, l, d, b0, *b = map(int, line.split())
        assert line not in seen
        seen.add(line)
        assert k in R and 0<=l<16 and 1<=d<16
        assert len(b)==15 and b==sorted(b) and all(m>>12==d for m in b+[b0])
        assert k==36 and l==0
        slopes[d]+=1
        if d==1:
            for shear in range(8):
                w=sum(1<<(4*i) for i in range(3) if shear>>i&1)
                extensions.add(tuple(sorted(x^w for x in b+[b0])))
        a0 = R[k][l]
        protected = R[k]+[b0]+b
        assert all(table[w^y]>=3 for w,y in combinations(protected,2))
        rest = [w for w in ambient(k,l) if w>>12!=d and all(table[w^y]>=3 for y in b)]
        # Span of the two protected fibers need not be the full code.
        full = protected + [m for m in rest if min(table[m^a0],table[m^b0])>=3]
        M = set(full)
        assert len(full)==len(M)==256
        assert all(w^y in M for w,y in combinations(full,2))
        assert all(table[w]>=3 for w in M if w)
        Q = sorted(set(rest)-M)
        sizes[len(Q)] += 1
        bound = min(cover(Q),cover([transpose(m) for m in Q]))
        capacities[bound] += 1
        assert bound<=50
        conflicts = {v:sum(1<<i for i,w in enumerate(full) if table[v^w]<3) for v in Q}
        for m in conflicts.values():
            assert m.bit_count() in (29,35)
            costs[m.bit_count()] += 1
        for x,y in combinations(Q,2):
            if table[x^y]<3:
                continue
            left, right = conflicts[x], conflicts[y]
            c = (left&right).bit_count()
            intersections[c] += 1
            assert c<=9
            smallest = min(smallest, (left|right).bit_count())
    # If e>=2, retain just 29 conflicts per outsider. Cauchy-Schwarz gives
    # a union of at least (29e)^2/(29e+9e(e-1)). Compare to e+39 exactly.
    for e in range(2,51):
        assert (29*e)**2 > (39+e)*(29*e+9*e*(e-1))
    assert len(seen)==240
    assert len(extensions)==8 and list(sorted(slopes.values()))==[16]*15
    return dict(second_fibers_at_one=len(extensions),survivors=len(seen), min_union=smallest, capacities=capacities,
                intersections=intersections, outsiders=sizes, conflicts=costs)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    here = Path(__file__).resolve().parent
    print(json.dumps(check((here/'roots.txt').read_text(),Path(sys.argv[1]).read_text()),
                     sort_keys=True,indent=2))
