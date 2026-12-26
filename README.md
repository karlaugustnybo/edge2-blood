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

## Build and test

Needs Blood 0.0.23 (the version in `workspace.blood`), on Linux also Clang 16 or later and lld, and for the
wrapper Python 3.11 or later with NumPy.

```sh
blood check && blood test && blood lint
blood build edge2 --emit cdylib --lto thin --emit-header include/edge2.h -o bin/libedge2.dylib  # .so on Linux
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

`python/compare_ark.py` is optional. It compares with the calculators of ARK-IV, a project that is not
public, and is not needed for anything else.

## Speed

Milliseconds on an Apple M1 (macOS, Python 3.13, NumPy 2.5.5), best run, called from Python. "Read" takes
the text to a `Tree`; scoring is per draw. The first version is the straightforward one this replaced.

| tree | draws | read, first | read | score, first | score | score, 4 threads |
|---|---|---|---|---|---|---|
| 20 tips | 1 | 0.026 | 0.008 | 0.0039 | 0.0030 | - |
| 1,000 tips | 1 | 0.701 | 0.092 | 0.0300 | 0.0065 | - |
| 1,000 tips | 1,000 | 0.751 | 0.093 | 0.0063 | 0.0019 | 0.0009 |
| 10,000 tips | 1 | 6.893 | 1.054 | 0.2762 | 0.0390 | - |
| 10,000 tips | 100 | 6.760 | 1.050 | 0.0559 | 0.0187 | 0.0125 |
| 10,000 tips, polytomies | 100 | 6.013 | 0.694 | 0.0378 | 0.0226 | 0.0129 |

- For 20 tips nearly all the time is the call from Python.
- Eight draws are scored side by side. What is left is arithmetic: about 24 instructions for each tip and
  draw, of which the processor runs 3.9 per cycle. Threads gain less on large trees, where they share the
  cache and the memory.
- Of the 1.05 ms to read 10,000 tips, about 0.6 is parsing, 0.2 laying out the work, and 0.24 Python
  making the strings of the names.

### Against ARK-IV

ARK-IV's two calculators are written in Python. Milliseconds per draw, on one thread, for trees that are already read:

| tree | draws | independent check | engine | edge2 | times as fast as the check | as the engine |
|---|---|---|---|---|---|---|
| 20 tips | 1 | 0.39 | 0.11 | 0.0030 | 129 | 37 |
| 1,000 tips | 1 | 19.78 | 2.23 | 0.0065 | 3,042 | 342 |
| 1,000 tips | 1,000 | 20.25 | 2.22 | 0.0019 | 10,657 | 1,169 |
| 10,000 tips | 1 | 234.60 | 22.25 | 0.0390 | 6,015 | 570 |
| 10,000 tips | 100 | 227.22 | 22.79 | 0.0209 | 10,872 | 1,090 |
| 10,000 tips, polytomies | 100 | 106.45 | 15.47 | 0.0239 | 4,454 | 647 |

Both calculators take one draw at a time, check the tree on every call and answer a pandas table, which is part of their
time. The check is written to be plainly right, not fast: it lists the tips below every branch.

Measured on 26 December 2026 with `python/compare_ark.py --bench`. No comparison with a public library has been made.

## Licence

[0BSD](LICENSE).
