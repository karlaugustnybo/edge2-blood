"""Check the edge2 library against slow, separate Python: an exact scorer and a plain Newick reader.

Every tree and risk is random and made here. The run stops at the first difference.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import random
import re
from fractions import Fraction

import numpy as np

import edge2

LABEL = re.compile(r"[^\x00-\x20()\[\],:;'\"\x7f]*")
NUMBER = re.compile(r"[0-9+\-.eE]*")

DIGEST = "5ac82d1c141139c827d8e145fa33eff68d796930d8ec4600fc9472f22c8537c0"


class Bad(Exception):
    """The reader's refusal, in the library's words."""

    def __init__(self, problem: str, offset: int):
        super().__init__(f"{problem} at byte {offset}")


def read(text: str) -> tuple[list[int], list[float], dict[int, str]]:
    """The parent and length of each node and the names of the tips, or `Bad`. ASCII only."""
    parents: list[int] = []
    lengths: list[float] = []
    names: dict[int, str] = {}
    stack: list[int] = []
    at, total, wants_subtree = 0, 0.0, True

    def label(start: int) -> int:
        end = LABEL.match(text, start).end()
        if end < len(text) and text[end] not in "(),:;":
            raise Bad("unsupported label", end)
        return end

    while True:
        if at == len(text):
            raise Bad("unexpected end", at)
        if wants_subtree:
            parents.append(stack[-1] if stack else -1)
            lengths.append(0.0)
            node = len(parents) - 1
            if text[at] == "(":
                stack.append(node)
                at += 1
                continue
            end = label(at)
            if end == at:
                raise Bad("empty tip name", at)
            names[node], at, wants_subtree = text[at:end], end, False
        elif text[at] == "," and stack:
            at, wants_subtree = at + 1, True
            continue
        elif text[at] == ")" and stack:
            node, at = stack.pop(), label(at + 1)
        elif text[at] == ";" and not stack:
            break
        else:
            raise Bad("unexpected byte", at)
        if at == len(text) or text[at] != ":":
            if node:
                raise Bad("missing length", at)
            continue
        end = NUMBER.match(text, at + 1).end()
        try:
            length = float(text[at + 1 : end])
        except ValueError:
            raise Bad("bad length", at + 1) from None
        if not 0 <= length < math.inf:
            raise Bad("bad length", at + 1)
        if node == 0 and length:
            raise Bad("crown stem", at + 1)
        total += length
        if math.isinf(total):
            raise Bad("bad length", at)
        lengths[node], at = length, end
    rest = re.match(r"[ \t\r\n]*", text[at + 1 :]).end() + at + 1
    if rest < len(text):
        raise Bad("trailing text", rest)
    if len(names) < 2:
        raise Bad("too few tips", at)
    seen: set[str] = set()
    start = 0
    for name in names.values():
        # Names come in the order of the text, each after a bracket or a comma.
        start = next(m.start(1) for m in re.finditer(r"[(,]([^(),:;]+)", text[start:]) if m[1] == name) + start
        if name in seen:
            raise Bad("duplicate tip", start)
        seen.add(name)
    return parents, lengths, names


def exact_scores(parents: list[int], lengths: list[float], tips: list[int], risks: list[float]) -> list[Fraction]:
    """ED2 by its definition, branch by branch, in exact fractions."""
    below: list[list[int]] = [[] for _ in parents]
    for place, tip in enumerate(tips):
        node = tip
        while node >= 0:
            below[node].append(place)
            node = parents[node]
    scores = [Fraction(0) for _ in tips]
    for node in range(1, len(parents)):
        for tip in below[node]:
            others = Fraction(1)
            for other in below[node]:
                if other != tip:
                    others *= Fraction(risks[other])
            scores[tip] += Fraction(lengths[node]) * others
    return scores


def random_newick(rng: random.Random, tips: int, children_max: int, labels: bool = False) -> str:
    """Join random clades until one is left; children_max == tips allows a star."""
    def length() -> str:
        return "0" if rng.random() < 0.05 else format(rng.expovariate(0.1), ".17g")

    clades = [f"sp_{i}_x{i}" for i in range(tips)]
    rng.shuffle(clades)
    while len(clades) > 1:
        count = min(len(clades), rng.randint(2, children_max))
        picked = [clades.pop(rng.randrange(len(clades))) for _ in range(count)]
        label = f"clade{rng.randrange(10**6)}" if labels and rng.random() < 0.5 else ""
        clade = "(" + ",".join(f"{c}:{length()}" for c in picked) + ")" + label
        if labels and rng.random() < 0.1:
            clade = f"({clade}:{length()})"  # A node with one child.
        clades.append(clade)
    return clades[0] + ":0;"


def random_risks(rng: np.random.Generator, draws: int, tips: int, zeros: bool) -> np.ndarray:
    risks = 1.0 - rng.random((draws, tips))  # In (0, 1].
    risks[rng.random(risks.shape) < 0.05] = 1.0
    if zeros:
        risks[rng.random(risks.shape) < 0.15] = 0.0
    return risks


def check_scores(trees: int, seed: int) -> None:
    rng, generator = random.Random(seed), np.random.default_rng(seed)
    worst = 0.0
    for case in range(trees):
        tips = rng.choice((2, 3, 5, 9, 17, 40))
        text = random_newick(rng, tips, rng.choice((2, 2, 4, tips)), labels=case % 2 == 0)
        parents, lengths, names = read(text)
        tree = edge2.Tree(text)
        assert tree.names == list(names.values()), text
        assert tree.tip_nodes.tolist() == list(names), text
        assert tree.parents.tolist() == [2**32 - 1, *parents[1:]], text
        assert tree.lengths.tolist() == lengths, text
        draws = rng.choice((1, 2, 7, 8, 9, 17))
        risks = random_risks(generator, draws, tips, zeros=case % 3 == 0)
        ed2, scores = tree.score(risks)
        assert (scores == ed2 * risks).all(), text
        shared = tree.score(risks, threads=2)
        assert (shared[0] == ed2).all() and (shared[1] == scores).all(), text
        for draw in {0, draws - 1}:
            alone = tree.score(risks[draw])
            assert (alone[0] == ed2[draw]).all() and (alone[1] == scores[draw]).all(), text
            exact = exact_scores(parents, lengths, list(names), risks[draw].tolist())
            for got, want in zip(ed2[draw].tolist(), exact, strict=True):
                # No sum here cancels, so the error is relative: two roundings for each node on the way.
                error = abs(Fraction(got) - want)
                assert error <= want * len(parents) * Fraction(2) ** -52, (text, got, float(want))
                worst = max(worst, float(error))
        tip = rng.randrange(tips)
        changed = risks.copy()
        changed[:, tip] = generator.random(draws)
        assert (tree.score(changed)[0][:, tip] == ed2[:, tip]).all(), f"its own risk changed the ED2 of a tip: {text}"
    print(f"scores: {trees} trees agree with exact fractions; largest error {worst:.1e}")


def check_digest() -> None:
    """The bits of the scores of one fixed tree, which every platform must give."""
    rng = random.Random(7)
    clades = [f"t{i}" for i in range(2_000)]
    while len(clades) > 1:
        # Plain arithmetic on random(), as logarithms differ between platforms in the last bit.
        picked = [clades.pop(rng.randrange(len(clades))) for _ in range(min(len(clades), rng.choice((2, 2, 2, 5))))]
        clades.append("(" + ",".join(f"{clade}:{20 * rng.random()!r}" for clade in picked) + ")")
    tree = edge2.Tree(clades[0] + ";")
    ed2, scores = tree.score(np.random.default_rng(7).random((21, 2_000)))
    digest = hashlib.sha256(ed2.astype("<f8").tobytes() + scores.astype("<f8").tobytes()).hexdigest()
    assert digest == DIGEST, f"the scores have other bits than on the other platforms: {digest}"
    print("digest: the same bits as on the other platforms")


def check_mutants(mutants: int, seed: int) -> None:
    """Damage valid trees. Library and reader must give the same tree or the same refusal."""
    rng = random.Random(seed)
    alphabet = "(),:;'[] ABsp0123456789.-+eE\n\t\"\x7f"
    refused: dict[str, int] = {}
    for _ in range(mutants):
        text = list(random_newick(rng, rng.randint(2, 8), 4, labels=True))
        for _ in range(rng.randint(1, 3)):
            at = rng.randrange(len(text))
            choice = rng.randrange(4)
            if choice == 0:
                del text[at]
            elif choice == 1:
                text.insert(at, rng.choice(alphabet))
            elif choice == 2:
                text[at] = rng.choice(alphabet)
            else:
                other = rng.randrange(len(text))
                text[at:at] = text[other : other + rng.randint(1, 30)]
        damaged = "".join(text)
        try:
            expected: object = read(damaged)
        except Bad as problem:
            expected = str(problem)
        try:
            tree = edge2.Tree(damaged)
            got: object = ([-1, *tree.parents.tolist()[1:]], tree.lengths.tolist(), dict(zip(tree.tip_nodes.tolist(), tree.names, strict=True)))
        except edge2.Refused as problem:
            got = str(problem)
            kind = got.partition(" at byte")[0]
            refused[kind] = refused.get(kind, 0) + 1
        assert got == expected, f"{damaged!r}: library {got}, reader {expected}"
    print(f"mutants: {mutants}, of which {mutants - sum(refused.values())} read alike; refused alike: {refused}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=int, default=600)
    parser.add_argument("--mutants", type=int, default=40_000)
    parser.add_argument("--seed", type=int, default=1)
    options = parser.parse_args()
    check_scores(options.trees, options.seed)
    check_digest()
    check_mutants(options.mutants, options.seed)
