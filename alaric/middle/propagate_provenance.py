"""Propagate grow provenance through a representative's local pool lineage.

``alaric-propagate-provenance`` has two modes.

Graph mode takes a JSON file produced by :mod:`alaric.middle.pool_graph`, a
representative pool name, and ``local`` or ``remote``.  It validates the
representative (printing the available representatives when it is absent), then
walks that pool upstream through filter and identity/merge provenance until it
reaches a grow pool.  A merge forks the walk and *every* arm is followed: a
representative that reconnects two grow routes -- ``frag9-reconnect`` joins a
forward route carrying fragment 8 provenance with a backward one carrying
fragment 10 -- yields one propagated file per route.  ``--branch PARENT``
optionally restricts the walk to particular merge arms.  Local result dirs are
``../CACHE/results/<sigil>``; remote dirs are ``$ALARIC_REMOTE_RESULT_DIR/<sigil>``.
Local graph mode runs the second mode immediately.  Remote graph mode writes
``propagate-provenance-<representative>.sh``, one command per arm, and uploads
it beside the remote project deployment scripts.

Mode 2 accepts an ordered ``--pool-dirs`` lineage -- the representative first and
the grow pool last -- plus the ``--source-fragment`` that lineage grows from.
The fragment has to be passed in because result dirs are named by sigil and
record no fragment of their own.  Every non-final directory must provide a filter
``provenance.npy`` (or ``.zst``) or an identity map.  The final directory must
provide grow ``provenance.npy``.  For an identity result, the next directory's
sigil identifies input 1 or input 2 in ``identity-filter.json``, hence chooses
``map-1.npy`` or ``map-2.npy`` without needing logical pool names.

Output lands in the representative's dir, keyed by source fragment: a
filter-only lineage writes dense ``prop-frag<X>-provenance.npy.zst``, a lineage
containing any map writes relational ``prop-frag<X>-map.npy.zst``.  The key is
what makes a reconnected representative usable: ``alaric-chain`` composes one
route per link, and such a representative has one link per source fragment.

The output is a derived convenience array, deliberately excluded from result
sidecar checksums. ``prop-frag<X>-map`` uses ``(grow_source, representative_pose)``
columns, preserving a merge's one-to-many provenance rather than discarding it.
Large routes use temporary scratch space (typically ``$TMPDIR``) for compressed
provenance vectors and merge sort runs.
"""

from __future__ import annotations

import argparse
import json
import mmap
import os
import shlex
import subprocess
import tempfile
from collections.abc import Iterator
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from ..npy_io import (
    NpyWriter,
    find_npy,
    is_compressed,
    iter_npy_chunks,
    open_npy_mmap,
    read_npy_header,
)
from ..poses import PoseReader
from ._provenance_sort import PAIR_CHUNK_ROWS, sorted_unique_pairs
from .errors import MiddleError
from .deploy import remote_project_dir


PROVENANCE = "provenance.npy"
# Superseded by the fragment-keyed names below; removed on rewrite so a stale
# copy cannot be mistaken for one of the routes a reconnected pool now carries.
LEGACY_PROP_NAMES = ("prop-provenance.npy", "prop-pair.npy")


def prop_provenance_name(source_fragment: int) -> str:
    """Dense propagated provenance: row = representative pose, value = grow source."""
    return f"prop-frag{int(source_fragment)}-provenance.npy"


def prop_map_name(source_fragment: int) -> str:
    """Relational propagated provenance: columns ``(grow_source, representative_pose)``."""
    return f"prop-frag{int(source_fragment)}-map.npy"


class PropagationError(MiddleError):
    """Invalid provenance propagation request or on-disk lineage."""


def _integer_vector(stack: ExitStack, path: Path, *, label: str) -> np.ndarray:
    found = find_npy(path)
    if found is None:
        raise PropagationError(f"missing {label}: {path} (or its .zst form)")
    shape, dtype = read_npy_header(found)
    if len(shape) != 1 or dtype.kind not in "iu":
        raise PropagationError(f"{found}: {label} must be a one-dimensional integer array")
    values = stack.enter_context(open_npy_mmap(found))
    if is_compressed(found) and Path(values.filename).stat().st_size > values.offset + values.nbytes:
        raise ValueError(f"trailing data after compressed .npy array: {found}")
    # Unsigned types narrower than int64 always fit the nonnegative index range.
    if dtype.kind == "i" or dtype.itemsize == 8:
        for start in range(0, len(values), PAIR_CHUNK_ROWS):
            batch = values[start : start + PAIR_CHUNK_ROWS].astype(np.int64, copy=False)
            if np.any(batch < 0):
                raise PropagationError(f"{path.parent}: {label} contains negative indices")
            _discard_mapped_pages(values)
    return values


def _discard_mapped_pages(array: np.ndarray) -> None:
    # Keep one-pass mmap reads from accumulating resident pages. The backing
    # file remains in the OS cache and can be reclaimed under memory pressure.
    if (
        isinstance(array, np.memmap)
        and array.nbytes > 64 * 1024**2
        and hasattr(mmap, "MADV_DONTNEED")
    ):
        array._mmap.madvise(mmap.MADV_DONTNEED)


def _map_name(pool_dir: Path, next_dir: Path) -> str:
    """Resolve an identity output's map from the following input pool sigil."""
    manifest_path = pool_dir / "identity-filter.json"
    if not manifest_path.is_file():
        raise PropagationError(f"{pool_dir}: merge provenance requires identity-filter.json")
    try:
        manifest = json.loads(manifest_path.read_text())
    except json.JSONDecodeError as exc:
        raise PropagationError(f"{manifest_path}: invalid JSON") from exc
    next_sigil = next_dir.name
    matches = [
        index
        for index in (1, 2)
        if Path(str(manifest.get(f"pose_dir_{index}", ""))).name == next_sigil
    ]
    if matches == [1]:
        return "map-1.npy"
    if matches == [2]:
        return "map-2.npy"
    # A dedup has the same input directory twice; its two maps are redundant.
    if matches == [1, 2]:
        return "map-1.npy"
    raise PropagationError(
        f"{pool_dir}: next pool directory {next_sigil!r} is neither input recorded "
        "by identity-filter.json"
    )


def _map_relation(pool_dir: Path, next_dir: Path, scratch: Path) -> tuple[str, np.ndarray]:
    """Index the map by (child, parent) without holding the map in memory."""
    name = _map_name(pool_dir, next_dir)
    found = find_npy(pool_dir / name)
    if found is None:
        raise PropagationError(f"{pool_dir}: missing merge provenance {name} (or its .zst form)")
    shape, dtype = read_npy_header(found)
    if len(shape) != 2 or shape[1] != 2 or dtype.kind not in "iu":
        raise PropagationError(f"{found}: {name} must be an integer array with shape (N, 2)")

    def child_first() -> Iterator[np.ndarray]:
        for rows in iter_npy_chunks(found, rows=PAIR_CHUNK_ROWS):
            pairs = np.ascontiguousarray(rows[:, ::-1], dtype=np.int64)
            if np.any(pairs < 0):
                raise PropagationError(f"{found}: {name} contains negative pose indices")
            yield pairs

    return name, sorted_unique_pairs(child_first(), scratch)


def _select(
    chunks: Iterator[tuple[np.ndarray, np.ndarray]], selector: np.ndarray, label: str
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    for representatives, ids in chunks:
        invalid = (ids < 0) | (ids >= len(selector))
        if np.any(invalid):
            bad = int(ids[np.argmax(invalid)])
            raise PropagationError(f"{label} has no row for pose {bad}")
        mapped = selector[ids].astype(np.int64, copy=False)
        _discard_mapped_pages(selector)
        yield representatives, mapped


def _expand(
    chunks: Iterator[tuple[np.ndarray, np.ndarray]], pairs: np.ndarray, label: str
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    children = pairs[:, 0]
    for representatives, ids in chunks:
        starts = children.searchsorted(ids, side="left")
        stops = children.searchsorted(ids, side="right")
        counts = stops - starts
        if np.any(counts == 0):
            missing = int(ids[np.argmin(counts)])
            raise PropagationError(f"{label} has no parent mapping for pose {missing}")
        if np.all(counts == 1):
            parents = pairs[starts, 1]
            _discard_mapped_pages(pairs)
            yield representatives, parents
            continue
        ends = counts.cumsum()
        for start in range(0, int(ends[-1]), PAIR_CHUNK_ROWS):
            expanded = np.arange(start, min(start + PAIR_CHUNK_ROWS, ends[-1]))
            positions = ends.searchsorted(expanded, side="right")
            rows = stops[positions] + expanded - ends[positions]
            parents = pairs[rows, 1]
            _discard_mapped_pages(pairs)
            yield representatives[positions], parents


def _representative_chunks(nposes: int) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    for start in range(0, nposes, PAIR_CHUNK_ROWS):
        ids = np.arange(start, min(start + PAIR_CHUNK_ROWS, nposes), dtype=np.int64)
        yield ids, ids


def _remove_alternates(path: Path) -> None:
    path.unlink(missing_ok=True)
    path.with_name(path.name + ".zst").unlink(missing_ok=True)


def propagate(pool_dirs: list[str | Path], source_fragment: int) -> Path:
    """Compose a resolved lineage and write its first pool's propagated provenance."""
    dirs = [Path(path) for path in pool_dirs]
    if not dirs:
        raise PropagationError("--pool-dirs requires at least a grow pool")
    for path in dirs:
        if not path.is_dir():
            raise PropagationError(f"pool directory does not exist: {path}")

    try:
        nposes = PoseReader.get_nposes(dirs[0])
    except Exception as exc:
        raise PropagationError(f"{dirs[0]}: cannot determine representative pose count") from exc
    with ExitStack() as stack:
        chunks = _representative_chunks(nposes)
        scratch = None
        for index, pool_dir in enumerate(dirs[:-1]):
            dense = find_npy(pool_dir / PROVENANCE)
            has_maps = any(find_npy(pool_dir / f"map-{n}.npy") for n in (1, 2))
            if dense is not None and has_maps:
                raise PropagationError(f"{pool_dir}: contains both filter and merge provenance")
            if dense is not None:
                selector = _integer_vector(
                    stack, pool_dir / PROVENANCE, label="filter provenance"
                )
                chunks = _select(chunks, selector, f"{pool_dir}: filter provenance")
            elif has_maps:
                if scratch is None:
                    scratch = Path(
                        stack.enter_context(tempfile.TemporaryDirectory(prefix="alaric-provenance-"))
                    )
                name, pairs = _map_relation(pool_dir, dirs[index + 1], scratch / f"map-{index}")
                chunks = _expand(chunks, pairs, f"{pool_dir}: {name}")
            else:
                raise PropagationError(
                    f"{pool_dir}: expected filter provenance.npy or merge map-*.npy"
                )

        grow = _integer_vector(stack, dirs[-1] / PROVENANCE, label="grow provenance")
        chunks = _select(chunks, grow, f"{dirs[-1]}: grow provenance")
        if scratch is not None:
            logical_output = dirs[0] / prop_map_name(source_fragment)
            alternate = dirs[0] / prop_provenance_name(source_fragment)
            # The output must be sorted by (grow source, representative).
            output = sorted_unique_pairs(
                (np.column_stack((ids, reps)) for reps, ids in chunks), scratch / "output"
            )
            with NpyWriter(logical_output, dtype=np.uint64, shape=output.shape) as writer:
                for start in range(0, len(output), PAIR_CHUNK_ROWS):
                    writer.write(output[start : start + PAIR_CHUNK_ROWS].view(np.uint64))
                    _discard_mapped_pages(output)
            written = writer.path
        else:
            logical_output = dirs[0] / prop_provenance_name(source_fragment)
            alternate = dirs[0] / prop_map_name(source_fragment)
            with NpyWriter(logical_output, dtype=np.uint32, shape=(nposes,)) as writer:
                for _, ids in chunks:
                    writer.write(ids)
            written = writer.path

    # Only this fragment's two forms are alternates of each other: another
    # fragment's file describes another route through the same pool and must survive.
    _remove_alternates(alternate)
    logical_output.unlink(missing_ok=True)
    for name in LEGACY_PROP_NAMES:
        _remove_alternates(dirs[0] / name)
    return written


def _representatives(data: dict) -> list[str]:
    return [str(value) for _fragment, value in sorted(data.get("representatives", {}).items(), key=lambda x: int(x[0]))]


def _lineages(data: dict, representative: str, branches: list[str]) -> list[tuple[list[str], int]]:
    """Enumerate every representative-to-grow lineage, keyed by source fragment.

    A merge does not have to be resolved to a single arm: both are walked, and each
    one that reaches a grow pool contributes its own propagated file.  That is what a
    reconnect pool needs -- one arm reaches back to the forward route's fragment, the
    other to the backward route's.  An arm that ends in a source pool (an anchor has
    no provenance of its own) carries no grow provenance and is simply dropped, so a
    representative merging a grown pool with an anchored one still resolves.
    """
    pools = data.get("pools", {})
    lineages: list[tuple[list[str], int]] = []
    used: set[str] = set()
    queue: list[list[str]] = [[representative]]
    while queue:
        path = queue.pop(0)
        current = path[-1]
        node = pools.get(current)
        if not isinstance(node, dict):
            raise PropagationError(f"graph has no pool entry for {current!r}")
        parents = [p for p in node.get("parents", []) if p.get("array")]
        kind = node.get("kind")
        if kind == "grow":
            grow = [p for p in parents if p.get("edge") == "grow"]
            if not grow:
                raise PropagationError(f"{current}: grow pool has no grow provenance edge")
            source = str(grow[0]["pool"])
            fragment = pools.get(source, {}).get("fragment")
            if fragment is None:
                raise PropagationError(
                    f"{current}: graph records no fragment for grow source {source!r}"
                )
            lineages.append((path, int(fragment)))
            continue
        if kind in {"merge", "dedup"}:
            # A dedup lists the same input twice; its two maps are redundant.
            options = list(
                dict.fromkeys(
                    str(p["pool"]) for p in parents if p.get("edge") in {"merge", "dedup"}
                )
            )
            selected = [name for name in options if name in branches]
            if selected:
                used.update(selected)
                options = selected
        else:
            options = list(
                dict.fromkeys(str(p["pool"]) for p in parents if not p.get("cross_fragment"))
            )
            if len(options) > 1:
                raise PropagationError(
                    f"{current}: expected exactly one same-fragment provenance parent, got: "
                    + ", ".join(options)
                )
        for name in options:
            if name in path:
                raise PropagationError(f"provenance lineage contains a cycle at {name!r}")
            queue.append(path + [name])
    unused = set(branches) - used
    if unused:
        raise PropagationError(
            "--branch does not select a merge upstream: " + ", ".join(sorted(unused))
        )
    lineages.sort(key=lambda item: item[1])
    for fragment in {f for _path, f in lineages}:
        clashing = [path for path, f in lineages if f == fragment]
        if len(clashing) > 1:
            raise PropagationError(
                f"{representative}: {len(clashing)} lineages carry fragment {fragment} "
                "provenance and would write the same file; separate them with --branch: "
                + "; ".join(" <- ".join(path) for path in clashing)
            )
    return lineages


def _result_dirs(data: dict, lineage: list[str], deployer: str) -> list[Path]:
    pools = data["pools"]
    if deployer == "local":
        base = Path("../CACHE/results")
    else:
        remote = os.environ.get("ALARIC_REMOTE_RESULT_DIR")
        if not remote:
            raise PropagationError("ALARIC_REMOTE_RESULT_DIR is required for remote propagation")
        base = Path(remote)
    result = []
    for pool in lineage:
        sigil = pools[pool].get("sigil")
        if not sigil:
            raise PropagationError(f"{pool}: graph has no sigil")
        result.append(base / str(sigil))
    return result


def _write_remote_script(representative: str, plans: list[tuple[list[Path], int]]) -> Path:
    host = os.environ.get("ALARIC_REMOTE_HOST")
    deploy_root = os.environ.get("ALARIC_REMOTE_DEPLOYMENT_DIR")
    if not host or not deploy_root:
        raise PropagationError(
            "ALARIC_REMOTE_HOST and ALARIC_REMOTE_DEPLOYMENT_DIR are required for remote propagation"
        )
    try:
        destination = remote_project_dir(deploy_root)
    except MiddleError as exc:
        raise PropagationError(str(exc)) from None
    script = Path.cwd() / f"propagate-provenance-{representative}.sh"
    # One command per lineage: a reconnected representative propagates each of its
    # grow routes into its own file, and both are needed to chain through it.
    commands = [
        "alaric-propagate-provenance --source-fragment "
        + str(fragment)
        + " --pool-dirs "
        + " ".join(shlex.quote(str(path)) for path in dirs)
        for dirs, fragment in plans
    ]
    script.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + "\n".join(commands) + "\n")
    os.chmod(script, 0o755)
    subprocess.run(["ssh", host, "mkdir", "-p", destination], check=True)
    subprocess.run(["scp", str(script), f"{host}:{destination}/"], check=True)
    return script


def graph_mode(graph_path: str | Path, representative: str | None, deployer: str | None, branches: list[str]) -> list[Path] | None:
    data = json.loads(Path(graph_path).read_text())
    representatives = _representatives(data)
    if representative not in representatives:
        print("Representatives:")
        for pool in representatives:
            print(pool)
        return None
    if deployer not in {"local", "remote"}:
        raise PropagationError("deployer must be local or remote")
    lineages = _lineages(data, representative, branches)
    if not lineages:
        # A representative that only ever *sources* grow actions (the first
        # fragment of a route, or a purely anchored pool) has nothing upstream to
        # propagate.  alaric-chain never asks it for a propagated route either.
        print(f"{representative}: no grow lineage upstream; nothing to propagate")
        return []
    plans = [
        (_result_dirs(data, lineage, deployer), fragment) for lineage, fragment in lineages
    ]
    if deployer == "local":
        return [propagate(dirs, fragment) for dirs, fragment in plans]
    return [_write_remote_script(representative, plans)]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="alaric-propagate-provenance", description=__doc__)
    parser.add_argument("pool_graph", nargs="?", help="JSON generated by alaric-pool-graph")
    parser.add_argument("representative", nargs="?", help="Representative pool in the graph")
    parser.add_argument("deployer", nargs="?", choices=("local", "remote"))
    parser.add_argument("--pool-dirs", nargs="+", metavar="DIR", help="Resolved representative-to-grow lineage")
    parser.add_argument("--source-fragment", type=int, metavar="N", help="With --pool-dirs: fragment the grow pool grows from")
    parser.add_argument("--branch", action="append", default=[], metavar="PARENT_POOL", help="Graph mode: restrict the walk to this merge parent (repeatable)")
    args = parser.parse_args(argv)
    try:
        if args.pool_dirs:
            if args.pool_graph or args.representative or args.deployer or args.branch:
                parser.error("--pool-dirs cannot be combined with graph-mode arguments or --branch")
            if args.source_fragment is None:
                parser.error("--pool-dirs requires --source-fragment: a result dir is named by "
                             "sigil and records no fragment of its own")
            print(propagate(args.pool_dirs, args.source_fragment))
        else:
            if not args.pool_graph:
                parser.error("provide a pool graph or --pool-dirs")
            if args.source_fragment is not None:
                parser.error("--source-fragment applies to --pool-dirs; graph mode reads it from the graph")
            for path in graph_mode(args.pool_graph, args.representative, args.deployer, args.branch) or []:
                print(path)
    except PropagationError as exc:
        parser.exit(2, f"error: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
