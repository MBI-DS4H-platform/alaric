"""Sort and deduplicate pose pairs in bounded runs on scratch disk."""

from collections.abc import Iterable
from itertools import chain
from pathlib import Path

import numpy as np


PAIR_CHUNK_ROWS = 262_144
_PAIR_KEY = np.dtype([("first", np.int64), ("second", np.int64)])


def _unique_sorted(rows: np.ndarray) -> np.ndarray:
    keep = np.empty(len(rows), dtype=bool)
    keep[:1] = True
    keep[1:] = (rows[1:, 0] != rows[:-1, 0]) | (rows[1:, 1] != rows[:-1, 1])
    return rows[keep]


def _sort_run(rows: np.ndarray) -> np.ndarray:
    rows = rows[np.lexsort((rows[:, 1], rows[:, 0]))]
    return _unique_sorted(rows)


def _merge_runs(left_path: Path, right_path: Path, dest: Path) -> None:
    with left_path.open("rb") as left, right_path.open("rb") as right, dest.open("wb") as out:
        left_rows = np.fromfile(left, dtype=_PAIR_KEY, count=PAIR_CHUNK_ROWS)
        right_rows = np.fromfile(right, dtype=_PAIR_KEY, count=PAIR_CHUNK_ROWS)
        while len(left_rows) and len(right_rows):
            # Consume both prefixes through the same key so duplicates cannot
            # cross a write boundary. At least one buffer is consumed each time.
            if left_rows[-1].tolist() <= right_rows[-1].tolist():
                i = len(left_rows)
                j = right_rows.searchsorted(left_rows[-1], side="right")
            else:
                i = left_rows.searchsorted(right_rows[-1], side="right")
                j = len(right_rows)
            if i and j:
                rows = np.concatenate((left_rows[:i], right_rows[:j])).view(np.int64).reshape(-1, 2)
                _sort_run(rows).tofile(out)
            else:
                left_rows[:i].tofile(out)
                right_rows[:j].tofile(out)
            left_rows = left_rows[i:]
            right_rows = right_rows[j:]
            if not len(left_rows):
                left_rows = np.fromfile(left, dtype=_PAIR_KEY, count=PAIR_CHUNK_ROWS)
            if not len(right_rows):
                right_rows = np.fromfile(right, dtype=_PAIR_KEY, count=PAIR_CHUNK_ROWS)

        # Only one input has rows remaining.
        left_rows.tofile(out)
        right_rows.tofile(out)
        for handle in (left, right):
            while len(rows := np.fromfile(handle, dtype=_PAIR_KEY, count=PAIR_CHUNK_ROWS)):
                rows.tofile(out)


def sorted_unique_pairs(chunks: Iterable[np.ndarray], scratch: Path) -> np.ndarray:
    """Return pairs in lexicographic order, backed by scratch for multi-run input."""
    chunks = iter(chunks)
    empty = np.empty((0, 2), dtype=np.int64)
    first = next(chunks, empty)
    second = next(chunks, None)
    if second is None:
        return _sort_run(first)

    scratch.mkdir()
    runs = []
    for index, chunk in enumerate(chain((first, second), chunks)):
        if len(chunk):
            run = scratch / f"0-{index}"
            _sort_run(chunk).tofile(run)
            runs.append(run)

    level = 1
    while len(runs) > 1:
        merged = []
        for index, (left, right) in enumerate(zip(runs[::2], runs[1::2])):
            dest = scratch / f"{level}-{index}"
            _merge_runs(left, right, dest)
            left.unlink()
            right.unlink()
            merged.append(dest)
        if len(runs) % 2:
            merged.append(runs[-1])
        runs = merged
        level += 1

    if not runs:
        return empty
    return np.memmap(runs[0], dtype=np.int64, mode="r").reshape(-1, 2)
