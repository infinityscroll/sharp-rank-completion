"""Exact completion or single-word correction for 225..256 binary 4x4 words.

Only the Python standard library is required. Bit 4*i+j is entry (i,j).
The input must be a set with minimum pairwise rank distance at least three.
The decoder checks this promise and the distance and size of its output.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
import argparse
import json


@dataclass(frozen=True)
class Repair:
    add: tuple[int, ...]
    remove: int | None
    ordinary_erasures: tuple[int, ...]
    forced_neighbors: int
    rank_tests: int


def rank(w: int) -> int:
    """Gaussian elimination of four rows, stored low row first."""
    pivots = [0] * 4
    r = 0
    while w:
        v, w = w & 15, w >> 4
        while v:
            i = v.bit_length()-1
            if not pivots[i]:
                pivots[i] = v
                r += 1
                break
            v ^= pivots[i]
    return r


def basis(words: list[int]) -> tuple[list[int], int]:
    """Basis and union of supports of all fundamental dependencies."""
    p = {}
    chosen = []
    used = 0
    for x in words:
        y = (1 << 16) | x
        support = 0
        while y:
            i = y.bit_length()-1
            if i not in p:
                if len(chosen) == 10:
                    raise ValueError("augmented span has dimension above ten")
                p[i] = y, support ^ (1 << len(chosen))
                chosen.append(x)
                break
            z, tag = p[i]
            y ^= z
            support ^= tag
        if not y:
            used |= support
    return chosen, used


def repair(raw) -> Repair:
    """Return the unique nearby full code as differences from the input."""
    words = list(raw)
    if not 225 <= len(words) <= 256:
        raise ValueError('expected 225 through 256 matrices')
    if any(type(x) is not int or not 0 <= x < 65536 for x in words):
        raise ValueError('expected unsigned 16-bit integers')
    old = set(words)
    if len(old) != len(words):
        raise ValueError('input is not a set')
    chosen, used = basis(words)
    remove = None
    if len(chosen) == 10:
        exceptional = 1023 ^ used
        if exceptional.bit_count() != 1:
            raise ValueError('no unique exceptional word')
        remove = chosen.pop(exceptional.bit_length()-1)
    if len(chosen) != 9:
        raise ValueError('expected an affine basis of nine words')
    origin = chosen[0]
    direction = [0]
    for x in chosen[1:]:
        v = origin ^ x
        direction += [y ^ v for y in direction]
    if any(rank(x) < 3 for x in direction[1:]):
        raise ValueError('span fails the distance requirement')
    full = {origin ^ x for x in direction}
    if len(full) != 256 or old-full != (set() if remove is None else {remove}):
        raise ValueError('failed to recover an affine completion')
    forced = set()
    tests = 255
    if remove is not None:
        forced = {x for x in full if rank(x ^ remove) < 3}
        tests += 256
        if old & forced:
            raise ValueError('rank conflict with exceptional word')
        if len(forced) != 29:
            raise ValueError('unexpected boundary count')
    return Repair(tuple(sorted(full-old)), remove, tuple(sorted(full-old-forced)),
                  len(forced), tests)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('input',type=Path,help='JSON array of integers')
    cli.add_argument('--full',action='store_true',help='print the corrected 256 words')
    args = cli.parse_args()
    values = json.loads(args.input.read_text())
    if not isinstance(values,list):
        cli.error('input must be a JSON array')
    try:
        result = repair(values)
    except ValueError as problem:
        cli.error(str(problem))
    if args.full:
        print(json.dumps(sorted((set(values)-{result.remove}) | set(result.add))))
    else:
        print(json.dumps(asdict(result),indent=2))
