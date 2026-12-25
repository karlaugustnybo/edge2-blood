"""Time the edge2 library: the best of several runs, in milliseconds."""

from __future__ import annotations

import argparse
import random
import time

import numpy as np

import edge2
from check import random_newick, random_risks

CASES = (
    ("20 tips", 20, 2, 1), ("1,000 tips", 1_000, 2, 1), ("1,000 tips", 1_000, 2, 1_000),
    ("10,000 tips", 10_000, 2, 1), ("10,000 tips", 10_000, 2, 100), ("10,000 tips, polytomies", 10_000, 50, 100),
)


def best_ms(function, budget_s: float = 0.5) -> float:
    best, end = float("inf"), time.perf_counter() + budget_s
    while time.perf_counter() < end:
        start = time.perf_counter()
        function()
        best = min(best, time.perf_counter() - start)
    return best * 1e3


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4, help="for the last column")
    threads = parser.parse_args().threads
    print(f"{'tree':<26}{'draws':>6}{'read':>9}{'score, per draw':>17}{f'{threads} threads':>12}")
    for label, tips, children_max, draws in CASES:
        text = random_newick(random.Random(1), tips, children_max).encode()
        tree = edge2.Tree(text)
        risks = random_risks(np.random.default_rng(1), draws, tips, zeros=False)
        read = best_ms(lambda: edge2.Tree(text))
        one, many = (best_ms(lambda: tree.score(risks, threads=count)) / draws for count in (1, threads))
        # One draw is never shared out.
        print(f"{label:<26}{draws:>6}{read:>9.3f}{one:>17.4f}" + (f"{many:>12.4f}" if draws > 1 else f"{'-':>12}"))
