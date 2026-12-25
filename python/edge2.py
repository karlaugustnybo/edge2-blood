"""ED2 and EDGE2 scores from the edge2 library, on NumPy arrays."""

from __future__ import annotations

import ctypes
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

PARSE_PROBLEMS = (
    "ok", "too large", "unexpected end", "unexpected byte", "unsupported label", "empty tip name",
    "missing length", "bad length", "crown stem", "too few tips", "duplicate tip", "trailing text",
)
SCORE_PROBLEMS = ("ok", "bad shape", "bad topology", "bad length", "bad risk")


class Refused(ValueError):
    """The library refused the tree or the risks; the message says why."""


def load() -> ctypes.CDLL:
    """Load $EDGE2_LIBRARY, or else the library beside this file or in the repository's bin."""
    names = {"darwin": "libedge2.dylib", "linux": "libedge2.so"}
    if sys.platform not in names:
        raise ImportError(f"edge2 has no library for {sys.platform}; it supports macOS and Linux")
    here = Path(__file__).resolve().parent
    paths = [here / names[sys.platform], here.parent / "bin" / names[sys.platform]]
    if "EDGE2_LIBRARY" in os.environ:
        paths = [Path(os.environ["EDGE2_LIBRARY"])]
    path = next((path for path in paths if path.exists()), None)
    if path is None:
        raise ImportError(f"edge2 library not found; build it first (looked for {', '.join(map(str, paths))})")
    library = ctypes.CDLL(str(path))
    for function, arrays in ((library.edge2_parse, 6), (library.edge2_plan, 5), (library.edge2_score, 4)):
        # Every argument is an array: its address and its number of items.
        function.argtypes = [ctypes.c_void_p, ctypes.c_size_t] * arrays
        function.restype = ctypes.c_uint32
    library.blood_last_trap_msg.restype = ctypes.c_char_p
    return library


LIBRARY = load()


def check(answer: int, problems: tuple[str, ...], offset: str = "") -> None:
    if answer:
        raise Refused(problems[answer] + offset)
    # A fault inside the library answers 0 as well.
    if code := LIBRARY.blood_last_trap_code():
        raise RuntimeError(f"edge2 failed ({code}): {LIBRARY.blood_last_trap_msg()}")


class Tree:
    """A rooted tree with branch lengths, read once from Newick and scored any number of times."""

    def __init__(self, newick: bytes | str):
        text = newick.encode() if isinstance(newick, str) else bytes(newick)
        size = len(text) // 4 + 1
        # One block for everything, as making an array and finding its address both take a while.
        block = np.empty(6 * size + 4 + len(text) // 8 + 1)
        start = block.ctypes.data
        plan, lengths, counts = start, start + 8 * (3 * size + 1), start + 8 * (4 * size + 1)
        parents, tip_nodes = counts + 24, counts + 24 + 4 * size
        names = counts + 24 + 8 * size
        found = block[4 * size + 1 : 4 * size + 4].view(np.uint64)
        answer = LIBRARY.edge2_parse(
            text, len(text), parents, size, lengths, size, tip_nodes, size, names, len(text), counts, 3
        )
        check(answer, PARSE_PROBLEMS, f" at byte {found[0]}" if answer else "")
        nodes, tips, name_bytes = found.tolist()
        integers = block[4 * size + 4 :].view(np.uint32)
        # Copies, so that a small tree does not hold on to the whole block.
        self.lengths = block[3 * size + 1 :][:nodes].copy()
        self.parents = integers[:nodes].copy()
        self.tip_nodes = integers[size : size + tips].copy()
        self.names = ctypes.string_at(names, name_bytes - 1).decode().split("\n")
        answer = LIBRARY.edge2_plan(parents, nodes, lengths, nodes, tip_nodes, tips, plan, 3 * nodes + 1, counts, 1)
        check(answer, SCORE_PROBLEMS)
        self._plan = block[: int(found[0])].copy()
        self._plan_address, self._plan_size = self._plan.ctypes.data, self._plan.size

    def score(self, risks: np.ndarray, threads: int = 1) -> tuple[np.ndarray, np.ndarray]:
        """ED2 and EDGE2 for each draw (row) of extinction risks, one column per name.

        With more than one thread the draws are shared out; the scores are the same to the last bit.
        """
        risks = np.ascontiguousarray(risks, np.float64)
        if risks.shape[-1:] != (len(self.names),):
            raise Refused(f"expected one risk for each of the {len(self.names)} tips, got shape {risks.shape}")
        scores = np.empty((2, *risks.shape))
        size, source, target = risks.size, risks.ctypes.data, scores.ctypes.data
        tips = len(self.names)
        draws = size // tips
        threads = min(threads, -(-draws // 8))
        if threads <= 1:
            self._score(source, target, target + 8 * size, size)
        else:
            # The library takes eight draws at a time.
            cuts = [tips * min(draws, -(-draws // 8) * part // threads * 8) for part in range(threads + 1)]
            with ThreadPoolExecutor(threads) as pool:
                list(pool.map(
                    lambda a, b: self._score(source + 8 * a, target + 8 * a, target + 8 * (size + a), b - a),
                    cuts, cuts[1:],
                ))
        return scores[0], scores[1]

    def _score(self, risks: int, ed2: int, edge2: int, size: int) -> None:
        check(LIBRARY.edge2_score(self._plan_address, self._plan_size, risks, size, ed2, size, edge2, size), SCORE_PROBLEMS)
