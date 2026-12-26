# Benchmarks

## Against ARK-IV

| average speedup over six cases | geometric mean | median | lowest | highest |
|---|---|---|---|---|
| against the engine | **425x** | 609x | 37x | 1,168x |
| against the independent check | 3,272x | 5,235x | 130x | 10,872x |

The averages are worked out from the rounded times below, so an end of a range can differ a little from its row.

ARK-IV's two calculators are written in Python. Milliseconds per draw, on one thread, for trees that are already read:

| tree | draws | independent check | engine | edge2 | speedup over the check | over the engine |
|---|---|---|---|---|---|---|
| 20 tips | 1 | 0.39 | 0.11 | 0.0030 | 129x | 37x |
| 1,000 tips | 1 | 19.78 | 2.23 | 0.0065 | 3,042x | 342x |
| 1,000 tips | 1,000 | 20.25 | 2.22 | 0.0019 | 10,657x | 1,169x |
| 10,000 tips | 1 | 234.60 | 22.25 | 0.0390 | 6,015x | 570x |
| 10,000 tips | 100 | 227.22 | 22.79 | 0.0209 | 10,872x | 1,090x |
| 10,000 tips, polytomies | 100 | 106.45 | 15.47 | 0.0239 | 4,454x | 647x |

Both calculators take one draw at a time, check the tree on every call and answer a pandas table, which is part of their
time. The check is written to be plainly right, not fast: it lists the tips below every branch.

Measured on 26 December 2026 with `python/compare_ark.py --bench`. No comparison with a public library has been made.

## Reading and scoring

Milliseconds on an Apple M1 (macOS, Python 3.13, NumPy 2.5.5), best run, called from Python. "Read" takes
the text to a `Tree`; scoring is per draw.

| tree | draws | read | score | score, 4 threads |
|---|---|---|---|---|
| 20 tips | 1 | 0.008 | 0.0030 | - |
| 1,000 tips | 1 | 0.092 | 0.0065 | - |
| 1,000 tips | 1,000 | 0.093 | 0.0019 | 0.0009 |
| 10,000 tips | 1 | 1.054 | 0.0390 | - |
| 10,000 tips | 100 | 1.050 | 0.0187 | 0.0125 |
| 10,000 tips, polytomies | 100 | 0.694 | 0.0226 | 0.0129 |

- For 20 tips nearly all the time is the call from Python.
- Eight draws are scored side by side. What is left is arithmetic: about 24 instructions for each tip and
  draw, of which the processor runs 3.9 per cycle. Threads gain less on large trees, where they share the
  cache and the memory.
- Of the 1.05 ms to read 10,000 tips, about 0.6 is parsing, 0.2 laying out the work, and 0.24 Python
  making the strings of the names.
