# The sharp completion threshold for binary 4 × 4 codes of rank distance three

Research draft, 15 December 2026. [Read the seven-page paper](output/pdf/sharp-completion.pdf). The code includes the finite proof, two decoders and a small example. The problem concerns **recovering a whole set of matrices**. It does not claim a new method for decoding channel errors in a single received word.

## Result to check

Let C be any set of binary 4 × 4 matrices with the difference of any two distinct members of rank at least three. It need not be closed under addition.

* The maximum size is 256. At sizes 229 through 256, the set is contained in exactly one such 256-word set M.
* At 228 the failures are exactly the sets obtained by taking an outside matrix g at rank distance one from M, deleting its 29 neighbors in M at distance below three, and inserting g. These sets admit no other word.
* Down to size 225 there is exactly one M containing all but at most one of the received words. In the case with an outsider there are up to three further ordinary erasures.

The [problem posed by Sascha Kurz in §12](https://arxiv.org/pdf/2112.11763v5#page=109) concerned 253 words. [Talia's November 2026 preprint](https://projectdiderot.com/papers/3db1d01c-d47c-4292-bd62-4c3a9803a8fb) already answered that case. We claim no priority for it. The finite proof in this repository targets the exact threshold and boundary classification. It recovers the earlier [37 small types](https://arxiv.org/pdf/1606.07655v2#page=20) and the [full-code classification](https://arxiv.org/pdf/1711.06624v4#page=8).

## Quick check

Python 3.10 or newer with its standard library suffices for the decoder and example. Run in this directory with assertions enabled.

```sh
python3 -B witness.py example228.json
python3 -B repair.py example228.json
python3 -B repair.py example228.json --full
```

Bit 4i+j of a nonnegative integer is the entry in row i and column j, starting at zero. The supplied example is a JSON array of 228 integers. The first command directly verifies maximality by checking all 65,308 omitted matrices. The second should remove 1, restore 29 words, and find no unrelated erasure. The third prints the recovered 256 words. The Python API is `repair.repair(words)`. The header-only C++17 API is `rank_repair::repair(data, n)` in `repair.hpp`. Each validates its input and recovered set.

The decoder performs elimination after appending a coordinate equal to one. If the resulting dimension is ten, the unique exceptional word lies in every basis and appears in no dependency of a nonbasis word on that basis. Removing it leaves the affine eight-space to reconstruct. The decoder checks its 255 nonzero directions. When an outsider exists it also checks all 256 outsider distances. No reference table or saved codebook is needed.

## Reproduce the complete finite proof

A C++17 compiler with GCC or Clang integer bit intrinsics, Python 3.10 or newer, and a POSIX shell are sufficient. No third-party solver or network access is involved. Run with assertions enabled.

```sh
sh replay.sh
```

An instrumented run is also supported.

```sh
sh replay.sh -O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
```

The script builds in a temporary directory, regenerates the tables, and fails on any discrepancy. It should finish with `All checks passed`. See the [run summary](example-run.txt). The PDF is already built. To regenerate it separately, use Python with ReportLab and the DejaVu font family, set the DEJAVU directory if necessary, and run `python3 -B paper.py`.

### What each check proves

1. `classify.cpp` enumerates the normalized 3 × 4 full fibers by exact cover. `catalogue.cpp` independently counts the section containing zero and the standard embedding, verifies inequivalence of the 37 listed representatives, and checks the orbit mass. Both counts give 1,511,424. In `roots.txt` a record gives index, affine dimension, stabilizer order, number of distinct triple-normalized sets in that orbit, and sixteen words. The indexing is local to this calculation.
2. `direct.cpp` chooses fifteen projected words at a time and solves binary lifting equations. `paired.cpp` guesses the uniquely missing projected word, constructs a cover of multiplicity two, then tries the allowed lifts using finite domains. The programs compare the entire distribution `histogram.txt` and all 240 normalized records in `survivors.txt`. Each survivor gives the first type, zero-based omitted index, last row of the second fiber, its missing word, and its fifteen actual words. The two programs use the same quotient coordinates only when exporting these records.
3. `incidence.py` constructs the full code for every survivor. It bounds codes of outside words and counts intersections of forbidden sets. Its output `incidence.json` also gives the number of complete second fibers when the last row is one. The second-moment inequality in §6 then rules out two or more outsiders. A separate integer weighting test in `direct.cpp` checks the main threshold.
4. `single.cpp` handles the extra cases at 225 and 226 where there is only one fiber with at least fifteen members. At sizes 227 and up the two-fiber calculation alone suffices.
5. `witness.py` constructs the 228-word example and checks every possible extension. `challenge.cpp` tests all 57,600 one-word exchanges in one Gabidulin code, each with zero through three additional erasures in specified positions. It also checks clean erasures for every count from zero through 31, starting at each position in cyclic order. These are decoder tests. The theorem relies on the exhaustive reductions above.

For a compact mathematical audit, check the two normalizations, the completeness of the lifting search and the implication from the incidence inequalities in §6. The finite proof is computational. No proof-assistant certification or third-party verification is claimed.

## Contributions

Jitendra Prajapati directed the project and supplied the prior research context through [his work on Ferrers diagram codes](https://arxiv.org/abs/2608.08478v2). OpenAI Codex proposed this particular extension, developed the proof and implementations, ran the checks, and prepared the draft. The two software implementations are internal cross-checks. Independent mathematical review and novelty assessment remain open.
