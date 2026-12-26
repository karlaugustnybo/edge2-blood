"""Optional: compare the library with ARK-IV's own calculators, or time both (--bench).

This needs a checkout of ARK-IV (https://github.com/karlaugustnybo/Ark-IV) and its Python environment:
    PYTHONPATH=<checkout> <checkout>/.venv/bin/python python/compare_ark.py
Nothing else in this repository depends on it.
"""

from __future__ import annotations

import argparse
import random

import numpy as np
import pandas as pd
from ark_pipeline.edge_benchmark import agreement, benchmark_newick, fixed_engine_scores, independent_branch_scores
from ete4 import Tree as EteTree

import edge2
from bench import CASES, best_ms
from check import random_newick, random_risks


def ete_tree(newick: str) -> EteTree:
    tree = EteTree(newick, parser=1)
    tree.dist = 0
    return tree


def compare(trees: int, seed: int) -> None:
    rng, generator = random.Random(seed), np.random.default_rng(seed)
    worst, comparisons = 0.0, 0
    for case in range(trees):
        tips = rng.choice((2, 3, 5, 17, 60, 150))
        reference = ete_tree(random_newick(rng, tips, rng.choice((2, 2, 4, tips))))
        tree = edge2.Tree(benchmark_newick(reference))
        risks = random_risks(generator, 3, tips, zeros=case % 2 == 0)
        ed2, scores = tree.score(risks)
        for draw, row in enumerate(risks):
            by_name = dict(zip(tree.names, row.tolist(), strict=True))
            ours = pd.DataFrame({"species": tree.names, "ed2_myr": ed2[draw], "edge2_myr": scores[draw]})
            # ARK-IV's engine divides by the risks, so it cannot take a zero.
            for calculate in (independent_branch_scores, fixed_engine_scores)[: 2 if row.min() > 0 else 1]:
                summary = agreement(calculate(reference, by_name), ours)[1]  # Its tolerance: 1e-10.
                assert summary["passed"], (case, calculate.__name__, summary)
                worst = max(worst, summary["ed2_max_absolute_error_myr"], summary["edge2_max_absolute_error_myr"])
                comparisons += 1
    print(f"{trees} trees agree in {comparisons} comparisons; largest absolute error {worst:.1e}")


def benchmark() -> None:
    print(f"ms per draw{'':<15}{'draws':>6}{'ARK independent':>17}{'ARK engine':>12}{'edge2':>9}")
    for label, tips, children_max, draws in CASES:
        text = random_newick(random.Random(1), tips, children_max)
        reference, tree = ete_tree(text), edge2.Tree(text)
        risks = random_risks(np.random.default_rng(1), draws, tips, zeros=False)
        by_name = dict(zip(tree.names, risks[0].tolist(), strict=True))
        times = (
            best_ms(lambda: independent_branch_scores(reference, by_name)),
            best_ms(lambda: fixed_engine_scores(reference, by_name)),
            best_ms(lambda: tree.score(risks)) / draws,
        )
        print(f"{label:<26}{draws:>6}{times[0]:>17.4f}{times[1]:>12.4f}{times[2]:>9.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=int, default=300)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--bench", action="store_true")
    options = parser.parse_args()
    if options.bench:
        benchmark()
    else:
        compare(options.trees, options.seed)
