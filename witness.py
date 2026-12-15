"""Construct a maximal 228-word code and check all elementary statements."""
from pathlib import Path
from itertools import combinations
import json
import random
import sys
import repair


def mul(a,b):
    acc=0
    for _ in range(4):
        if b&1:
            acc ^= a
        b >>= 1
        a = 2*a ^ (19 if a&8 else 0)
    return acc


def encode(a,b):
    return sum((mul(a,x)^mul(b,mul(x,x)))<<(4*i)
               for i,x in enumerate((1,2,4,8)))


def main(path):
    full={encode(a,b) for a in range(16) for b in range(16)}
    g=1
    # Use explicit rows and spans for a second rank calculation.
    r=[]
    for x in range(65536):
        S={0}
        for j in range(4):
            row=(x>>(4*j))&15
            S |= {s^row for s in S}
        r.append(len(S).bit_length()-1)
    assert len(full)==256 and all(r[x^y]>=3 for x,y in combinations(full,2))
    delete={x for x in full if r[x^g]<3}
    assert len(delete)==29 and g not in full
    C=sorted((full-delete)|{g})
    assert len(C)==228 and all(r[x^y]>=3 for x,y in combinations(C,2))
    # Every outside matrix has a conflict. Count the minimum directly.
    n=0
    for m in set(range(65536))-set(C):
        assert any(r[m^c]<3 for c in C)
        n+=1
    assert n==65308
    result=repair.repair(C)
    assert result.remove==g and set(result.add)==delete
    assert not result.ordinary_erasures and result.forced_neighbors==29
    text=json.dumps(C)+'\n'
    if path.exists():
        assert path.read_text()==text
    else:
        path.write_text(text)
    rng=random.Random(271828)
    for i in range(60):
        off=rng.randrange(65536)
        # Invertible transposition and row and column additions.
        def convert(m):
            m^=(m&15)<<8
            m^=(m&0x1111)<<3
            if i&1:
                m=sum(((m>>(4*j+k))&1)<<(4*k+j) for k in range(4) for j in range(4))
            return m^off
        U={convert(m) for m in full}
        inputs=list(map(convert,C)) if i<30 else sorted(U)
        if i<30:
            inputs.remove(convert(g))
        rng.shuffle(inputs)
        inputs=inputs[i%4 if i<30 else i-30:]
        if i<30:
            inputs.insert(rng.randrange(len(inputs)+1),convert(g))
        answer=repair.repair(inputs)
        assert answer.remove==(convert(g) if i<30 else None)
        assert (set(inputs)-{answer.remove})|set(answer.add)==U
        assert len(answer.ordinary_erasures)==(i%4 if i<30 else i-30)
    invalid=[C[:-1]+[C[0]],C[:-1]+[C[0]^1],C[:224],C[:-1]+[65536],C[:-1]+[True]]
    for X in invalid:
        try:
            repair.repair(X)
        except ValueError:
            continue
        raise AssertionError("invalid example accepted")
    print("boundary",len(C),"outside",n,"inserted",g,"deleted",len(delete),
          "transformed",60,"rejected",len(invalid))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    main(Path(sys.argv[1]))
