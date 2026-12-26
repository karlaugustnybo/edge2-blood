# edge2-blood

ED2 and EDGE2 scores on phylogenetic trees, for many draws of extinction risk. Written in
[Blood](https://github.com/anomalyco/blood), with a C interface and a small Python wrapper.

The ED2 of a tip is the sum, over the branches above it (its own included, the crown stem not), of the
branch's length times the product of the extinction risks of the other tips below that branch. EDGE2 is
that times the tip's own risk. Time is linear in the size of the tree. Nothing is divided by a risk, so a
risk of 0 needs no special case.

```python
import numpy as np
import edge2  # python/edge2.py

tree = edge2.Tree("((A:1,B:1):2,C:3);")
ed2, scores = tree.score(np.array([[0.2, 0.4, 0.6]]))  # one row per draw, one column per tree.names
# ed2    [[1.8, 1.4, 3.0]]
# scores [[0.36, 0.56, 1.8]]
```

`tree.score(risks, threads=4)` shares the draws between threads and gives the same bits.

This is an experiment. It has not been validated for published conservation scores.

## Download

[Releases](https://github.com/karlaugustnybo/edge2-blood/releases) have the built library for macOS arm64, Linux x86-64 and Linux
arm64, with the C header and the Python wrapper, which finds the library by itself. macOS blocks libraries that a browser
downloaded; `xattr -dr com.apple.quarantine <folder>` lets this one through.

## Build and test

Needs Blood 0.0.24 (the version in `workspace.blood`), on Linux also Clang 16 or later and lld, and for the
wrapper Python 3.11 or later with NumPy.

```sh
blood check && blood test && blood lint
blood build edge2 --emit cdylib --lto full --emit-header include/edge2.h -o bin/libedge2.dylib  # .so on Linux
uv run --no-project --with numpy python python/check.py   # against slow, separate Python
uv run --no-project --with numpy python python/bench.py
```

The wrapper looks for the library in `$EDGE2_LIBRARY`, beside itself, and in `bin/`.

On x86-64 Blood builds for processors with AVX2 (`x86-64-v3`, from about 2013) unless `BLOOD_CPU` says otherwise.

| platform | status |
|---|---|
| macOS arm64 | built and tested on every push |
| Linux arm64 | built and tested on every push |
| Linux x86-64 | built and tested on every push, for AVX2; without AVX2, `python/check.py` passed once under emulation |
| Windows, Intel Mac | not supported |

## What it reads

One rooted Newick tree. Every branch needs a length that is finite and not negative. Refused, with the
byte where it went wrong: quoted labels, comments and white space inside the tree, tips without a name,
repeated names, a root with a length other than 0, fewer than two tips, more than 256 MB of text.
Internal labels are allowed and ignored, and polytomies and nodes with one child are fine.

## C interface

See [include/edge2.h](include/edge2.h). `edge2_parse` reads the text into flat arrays, `edge2_plan` checks
them and lays out the work once, and `edge2_score` scores a draws x tips matrix. The caller owns every
array. Each call answers 0 or the number of a problem. A fault inside the library also answers 0, so read
`blood_last_trap_code()` after each call.

## Agreement

`python/check.py` compares with a separate Python reader and with the definition worked out in exact
fractions: 600 random trees, with errors below one rounding per node on the way, and 40,000 damaged
trees, where both must read the same tree or refuse with the same problem at the same byte. It also
compares a digest of the scores of one fixed tree, which has been the same on all three platforms.

`python/compare_ark.py` is optional. It compares with the calculators of
[ARK-IV](https://github.com/karlaugustnybo/Ark-IV), and is not needed for anything else.

## Speed

**425x faster than ARK-IV's scoring engine on average**, over six cases on one thread (geometric mean; the median is 609x).

| Tree | Draws | ARK-IV | edge2-blood | Speedup |
|---|---:|---:|---:|---:|
| 1,000 tips | 1,000 | 2.22 ms | 0.0019 ms | **1,169x** |
| 10,000 tips | 100 | 22.8 ms | 0.021 ms | **1,090x** |
| 10,000 tips | 1 | 22.2 ms | 0.039 ms | **570x** |
| 20 tips | 1 | 0.11 ms | 0.0030 ms | **37x** |

Time per draw, on an Apple M1, for a tree that is already read. ARK-IV's engine is written in Python; it also checks the tree and
builds a pandas table for every draw, which is part of its time. Reading a tree of 10,000 tips takes edge2-blood 1.1 ms.

[BENCHMARKS.md](BENCHMARKS.md) has every case, reading, and threads.

## Licence

[0BSD](LICENSE).
