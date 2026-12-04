from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "alaric"))

from poses import pack_pool, write_arc_file  # noqa: E402

import sys as _sys
_sys.path.insert(0, str(ROOT / "alaric"))
from npy_io import save_npy  # noqa: E402
from poses import PoseReader, select_pose_indices  # noqa: E402

from alaric.middle.chain import (  # noqa: E402
    CHAINS_FILE,
    CHAINS_METADATA_FILE,
    DEFAULT_MAX_CHAIN_ROWS,
    MAX_CHAIN_ROWS,
    ChainError,
    ChainGraph,
    _identities,
    _max_chains_millions,
    _write_unique_pose_dir,
    build_and_write_chains,
    build_chains,
    count_chains,
    main as chain_main,
    resolve_selection,
    write_chain_outputs,
)
from alaric.middle.chain_focus import focus_chains  # noqa: E402


# -- fixture helpers ------------------------------------------------------


def _write_pose_dir(path: Path, poses: list[tuple[int, int, tuple[int, int, int]]]) -> None:
    """Write one organized poses-1.arc; global pose index == list order."""
    path.mkdir(parents=True, exist_ok=True)
    confs = np.array([p[0] for p in poses], dtype=np.uint16)
    rots = np.array([p[1] for p in poses], dtype=np.uint16)
    trans = np.array([p[2] for p in poses], dtype=np.int32)
    packed = pack_pool(confs, rots, trans, bucket_size=16, sort_offsets=False)
    assert len(packed) == 1, "test poses must fit one bucket"
    M, O, C, P = packed[0]
    write_arc_file(path / "poses-1.arc", M, O, C, P, bucket_size=16)


def _prov(path: Path, values: list[int]) -> None:
    np.save(path / "provenance.npy", np.array(values, dtype=np.uint32))


def _map(path: Path, name: str, pairs: list[tuple[int, int]]) -> None:
    np.save(path / name, np.array(pairs, dtype=np.uint64).reshape(-1, 2))


def _compress_arrays(root: Path) -> list[Path]:
    """Rewrite every provenance/map array in a fixture as .npy.zst.

    Mirrors what the pose-producing actions now write; the graph JSON keeps naming the
    uncompressed form, so this exercises the reader's name resolution.
    """
    written = []
    for path in sorted(root.rglob("*.npy")):
        written.append(save_npy(path, np.load(path)))
        path.unlink()
    return written


def _dense_step(pool: str, to: str) -> dict:
    return {"pool": pool, "array": "provenance.npy", "orientation": "row=this,value=parent", "to": to}


def _map_step(pool: str, array: str, to: str) -> dict:
    return {"pool": pool, "array": array, "orientation": "cols=(parent,this)", "to": to}


def _write_json(root: Path, reps: dict[int, str], pools: dict[str, int], links: list[dict]) -> Path:
    data = {
        "project": str(root),
        "representatives": {str(k): v for k, v in reps.items()},
        "skipped_fragments": {},
        "pools": {name: {"fragment": frag, "result_dir": name} for name, frag in pools.items()},
        "links": links,
    }
    path = root / "graph.json"
    path.write_text(json.dumps(data))
    return path


def _graph(root: Path) -> ChainGraph:
    data = json.loads((root / "graph.json").read_text())
    return ChainGraph(data, root)


# -- direct grow chain: prune dead ends, unique < kept --------------------


def _basic_project(root: Path) -> None:
    # frag1: A0,A1,A2 ; frag2: B0,B1,B2 (grown, prov->A) ; frag3: C0,C1,C2 (C1==C2)
    _write_pose_dir(root / "r1", [(0, 0, (0, 0, 0)), (0, 0, (1, 0, 0)), (0, 0, (2, 0, 0))])
    _write_pose_dir(root / "r2", [(0, 0, (0, 1, 0)), (0, 0, (1, 1, 0)), (0, 0, (2, 1, 0))])
    _write_pose_dir(root / "r3", [(0, 0, (0, 2, 0)), (0, 0, (1, 2, 0)), (0, 0, (1, 2, 0))])
    _prov(root / "r2", [0, 0, 2])  # B0<-A0, B1<-A0, B2<-A2  (A1 has no child)
    _prov(root / "r3", [1, 2, 2])  # C0<-B1, C1<-B2, C2<-B2  (B0 has no child)
    _write_json(
        root,
        {1: "r1", 2: "r2", 3: "r3"},
        {"r1": 1, "r2": 2, "r3": 3},
        [
            {"source_fragment": 1, "source_rep": "r1", "target_fragment": 2, "target_rep": "r2",
             "join_pool": "r1", "target_to_join": [_dense_step("r2", "r1")], "source_to_join": []},
            {"source_fragment": 2, "source_rep": "r2", "target_fragment": 3, "target_rep": "r3",
             "join_pool": "r2", "target_to_join": [_dense_step("r3", "r2")], "source_to_join": []},
        ],
    )


def test_basic_count(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, None))
    assert res.order == ["r1", "r2", "r3"]
    assert res.kept == [2, 2, 2]      # A1 and B0 are dead ends, pruned; C1/C2 dedup
    assert res.unique == [2, 2, 2]
    assert res.total_chains == 2      # A0-B1-C0, A2-B2-C1/C2


def test_cli_refreshes_saved_pool_graph_as_results_appear(tmp_path, capsys):
    _basic_project(tmp_path)
    graph_path = tmp_path / "graph.json"
    data = json.loads(graph_path.read_text())
    project_root = tmp_path / "run"
    results = project_root / "CACHE" / "results"
    results.mkdir(parents=True)
    for name, pool in data["pools"].items():
        sigil = f"{name}-sigil"
        pool.update(sigil=sigil, result_dir=f"CACHE/results/{sigil}", materialized=False)
    for name in ("r1", "r3"):
        data["pools"][name].update(sigil=None, result_dir=None)
        (project_root / name).mkdir()
        (project_root / name / "sigil.txt").write_text(f"{name}-sigil\n")
    graph_path.write_text(json.dumps(data))

    (tmp_path / "r1").rename(results / "r1-sigil")
    (tmp_path / "r2").rename(results / "r2-sigil")

    args = [str(graph_path), "--project-root", str(project_root)]
    assert chain_main([*args, "--count", "--target", "r1", "r2"]) == 0
    assert "total chains: 3" in capsys.readouterr().out
    data["pools"]["r1"].update(
        sigil="r1-sigil", result_dir="CACHE/results/r1-sigil", materialized=True
    )
    data["pools"]["r2"]["materialized"] = True
    assert json.loads(graph_path.read_text()) == data

    (tmp_path / "r3").rename(results / "r3-sigil")
    output_dir = tmp_path / "out"
    assert chain_main([*args, "-o", str(output_dir)]) == 0
    assert (output_dir / CHAINS_FILE).read_text() == "r1\tr2\tr3\n1\t1\t1\n2\t2\t2\n"
    data["pools"]["r3"].update(
        sigil="r3-sigil", result_dir="CACHE/results/r3-sigil", materialized=True
    )
    assert json.loads(graph_path.read_text()) == data

    last_modified = graph_path.stat().st_mtime_ns
    assert chain_main([*args, "--count"]) == 0
    assert graph_path.stat().st_mtime_ns == last_modified


@pytest.mark.parametrize("materialized", [False, True])
def test_cli_refuses_a_pool_graph_whose_sigil_changed(tmp_path, capsys, materialized):
    """An action edited after the graph was made must not be served its old result."""
    _basic_project(tmp_path)
    graph_path = tmp_path / "graph.json"
    data = json.loads(graph_path.read_text())
    project_root = tmp_path / "run"
    results = project_root / "CACHE" / "results"
    results.mkdir(parents=True)
    for name, pool in data["pools"].items():
        sigil = f"{name}-sigil"
        pool.update(sigil=sigil, result_dir=f"CACHE/results/{sigil}", materialized=materialized)
        # The old results are all still in the cache.
        (tmp_path / name).rename(results / sigil)
        (project_root / name).mkdir()
        (project_root / name / "sigil.txt").write_text(f"{sigil}\n")
    (project_root / "r2" / "sigil.txt").write_text("r2-edited\n")
    graph_path.write_text(json.dumps(data))
    before = graph_path.read_text()

    with pytest.raises(SystemExit) as exc:
        chain_main([str(graph_path), "--project-root", str(project_root), "--count"])
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "r2: sigil.txt is r2-edited, but the pool graph has r2-sigil" in err
    assert "make a new graph" in err
    assert graph_path.read_text() == before


def _read_ids(pose_dir: Path) -> list[tuple[int, int, int, int, int]]:
    n = PoseReader.get_nposes(pose_dir)
    ch = select_pose_indices(pose_dir, np.arange(n))
    return [
        (int(c), int(r), int(t[0]), int(t[1]), int(t[2]))
        for c, r, t in zip(ch.conformers, ch.rotamers, ch.translations_grid)
    ]


def test_build_basic(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    sel = resolve_selection(g, None, None)
    cnt = count_chains(g, sel)
    out = tmp_path / "out"
    layers, table = build_chains(g, sel, out)

    assert layers.order == ["r1", "r2", "r3"]
    # one pose dir per fragment, each holding exactly the unique kept poses
    for pool, uniq in zip(layers.order, cnt.unique):
        assert PoseReader.get_nposes(out / pool) == uniq

    # the table is every chain as 1-based indices into those pose dirs
    assert table.shape == (cnt.total_chains, 3)
    assert int(table.min()) >= 1
    for j, pool in enumerate(layers.order):
        assert int(table[:, j].max()) <= PoseReader.get_nposes(out / pool)
    assert sorted(table.tolist()) == sorted([[1, 1, 1], [2, 2, 2]])

    # indices resolve to the right physical poses
    assert _read_ids(out / "r1") == [(0, 0, 0, 0, 0), (0, 0, 2, 0, 0)]  # A0, A2
    assert _read_ids(out / "r2") == [(0, 0, 1, 1, 0), (0, 0, 2, 1, 0)]  # B1, B2
    assert _read_ids(out / "r3") == [(0, 0, 0, 2, 0), (0, 0, 1, 2, 0)]  # C0, C1(=C2)


def test_build_writes_chains_file_and_metadata(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    sel = resolve_selection(g, None, None)
    out = tmp_path / "out"
    layers, table = build_chains(g, sel, out)
    metadata = write_chain_outputs(
        g, layers, table, out, graph_json=tmp_path / "graph.json"
    )

    # the index table is the pool header plus one row per chain
    lines = (out / CHAINS_FILE).read_text().splitlines()
    assert lines[0].split("\t") == layers.order
    written = np.loadtxt(out / CHAINS_FILE, dtype=np.int64, skiprows=1, ndmin=2)
    assert written.tolist() == table.tolist()

    assert json.loads((out / CHAINS_METADATA_FILE).read_text()) == metadata
    assert metadata["nchains"] == len(table)
    assert metadata["chains_file"] == CHAINS_FILE
    assert metadata["graph"] == str(tmp_path / "graph.json")
    assert [c["pool"] for c in metadata["columns"]] == layers.order
    assert [c["fragment"] for c in metadata["columns"]] == [1, 2, 3]
    assert [c["nposes"] for c in metadata["columns"]] == [
        PoseReader.get_nposes(out / pool) for pool in layers.order
    ]
    # the fixture project has no DATA/, so these stay unresolved rather than failing
    assert [c["sequence"] for c in metadata["columns"]] == [None, None, None]
    assert metadata["exclude"] is None


def test_streaming_build_writes_the_same_chain_table(tmp_path, monkeypatch):
    """The CLI path must not need an in-memory (nchains, nfragments) array."""
    _basic_project(tmp_path)
    graph = _graph(tmp_path)
    selected = resolve_selection(graph, None, None)
    _layers, expected = build_chains(graph, selected, tmp_path / "expected")

    # Guard the implementation detail that used to allocate every complete path.
    monkeypatch.setattr(
        "alaric.middle.chain._enumerate_paths",
        lambda _layers: pytest.fail("streaming build enumerated a full path table"),
    )
    layers, metadata = build_and_write_chains(
        graph, selected, tmp_path / "streamed", graph_json=tmp_path / "graph.json"
    )

    written = np.loadtxt(
        tmp_path / "streamed" / CHAINS_FILE, dtype=np.int64, skiprows=1, ndmin=2
    )
    assert written.tolist() == expected.tolist()
    assert metadata["nchains"] == len(expected)
    assert json.loads((tmp_path / "streamed" / CHAINS_METADATA_FILE).read_text()) == metadata
    assert layers.order == ["r1", "r2", "r3"]


def test_streaming_build_rejects_tables_above_the_row_limit(tmp_path):
    _basic_project(tmp_path)
    graph = _graph(tmp_path)
    selected = resolve_selection(graph, None, None)

    with pytest.raises(ChainError, match="more than 1 rows"):
        build_and_write_chains(graph, selected, tmp_path / "too-many", max_chain_rows=1)
    assert not (tmp_path / "too-many").exists()
    assert DEFAULT_MAX_CHAIN_ROWS == 100_000_000


def test_max_chains_is_measured_in_millions_and_has_a_hard_cap():
    assert _max_chains_millions("0.5") == 500_000
    assert _max_chains_millions("1000") == MAX_CHAIN_ROWS
    with pytest.raises(argparse.ArgumentTypeError, match="must not exceed"):
        _max_chains_millions("1000.001")


def test_build_matches_count(tmp_path):
    # multi-step composition (through the filter intermediate) round-trips
    _filter_step_project(tmp_path)
    g = _graph(tmp_path)
    sel = resolve_selection(g, None, None)
    cnt = count_chains(g, sel)
    layers, table = build_chains(g, sel, tmp_path / "out")
    assert len(table) == cnt.total_chains
    for pool, uniq in zip(layers.order, cnt.unique):
        assert PoseReader.get_nposes(tmp_path / "out" / pool) == uniq


def test_written_pose_indices_follow_numeric_identity_order(tmp_path):
    """Packing reorders buckets; returned 1-based indices must still be exact."""
    source = tmp_path / "source"
    source.mkdir()
    poses = [
        (1, 0, (32, 0, 0)),
        (2, 0, (0, 0, 0)),
        (256, 0, (0, 0, 0)),
        (3, 0, (48, 0, 0)),
    ]
    packed = pack_pool(
        np.array([p[0] for p in poses], dtype=np.uint16),
        np.array([p[1] for p in poses], dtype=np.uint16),
        np.array([p[2] for p in poses], dtype=np.int32),
        bucket_size=16,
        sort_offsets=False,
    )
    for number, (M, O, C, P) in enumerate(packed, start=1):
        write_arc_file(source / f"poses-{number}.arc", M, O, C, P, bucket_size=16)

    class Graph:
        def _result_dir(self, _pool):
            return source

    source_ids = np.arange(PoseReader.get_nposes(source), dtype=np.int64)
    one_based = _write_unique_pose_dir(Graph(), "pool", source_ids, tmp_path / "out")
    source_rows = _identities(select_pose_indices(source, source_ids))
    written_rows = _identities(
        select_pose_indices(tmp_path / "out", one_based - 1)
    )
    assert np.array_equal(written_rows, source_rows)


def test_select_subset_two_layers(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, ["r1", "r2"], None))
    assert res.order == ["r1", "r2"]
    # over only frag1-2: A0->{B0,B1}, A2->B2 ; A1 dead. all of A0,A2,B0,B1,B2 on a chain
    assert res.kept == [2, 3]
    assert res.total_chains == 3


def test_exclude_endpoint(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, ["r3"]))
    assert res.order == ["r1", "r2"]
    assert res.total_chains == 3


def test_cli_combines_repeated_excludes(tmp_path, capsys):
    _basic_project(tmp_path)
    args = [str(tmp_path / "graph.json"), "--count"]

    assert chain_main([*args, "--exclude", "r3", "--exclude", "r2"]) == 0
    assert "total chains: 3" in capsys.readouterr().out


def _branching_project(root: Path) -> Path:
    pools = {f"r{fragment}": fragment for fragment in range(1, 5)}
    for (pool, fragment), size in zip(pools.items(), (3, 4, 3, 4)):
        _write_pose_dir(root / pool, [(0, 0, (i, fragment, 0)) for i in range(size)])
    _prov(root / "r2", [1, 0, 0, 2])
    _map(root / "r3", "map-1.npy", [(0, 0), (1, 1), (1, 2), (2, 0), (2, 2)])
    _prov(root / "r4", [0, 2, 1, 0])
    return _write_json(
        root,
        {fragment: pool for pool, fragment in pools.items()},
        pools,
        [
            {"source_fragment": i, "source_rep": f"r{i}",
             "target_fragment": i + 1, "target_rep": f"r{i + 1}",
             "join_pool": f"r{i}", "target_to_join": [step], "source_to_join": []}
            for i, step in enumerate([
                _dense_step("r2", "r1"),
                _map_step("r3", "map-1.npy", "r2"),
                _dense_step("r4", "r3"),
            ], start=1)
        ],
    )


@pytest.mark.parametrize("drop_args, kept, count", [
    (["--drop", "r2", "--drop", "r3"], ["r1", "r4"], 6),
    (["--drop", "r1", "r2"], ["r3", "r4"], 4),
    (["--drop", "r3", "r4"], ["r1", "r2"], 3),
    (["--drop", "r1", "r2", "r4"], ["r3"], 3),
])
def test_cli_drop_matches_focusing_complete_chains(tmp_path, capsys, drop_args, kept, count):
    graph_path = _branching_project(tmp_path)
    full_dir = tmp_path / "full"
    focused_dir = tmp_path / "focused"
    drop_dir = tmp_path / "dropped"
    assert chain_main([str(graph_path), "-o", str(full_dir)]) == 0
    assert "total chains: 7\n" in capsys.readouterr().out
    focused = focus_chains(full_dir, kept, focused_dir, write_provenance=False)

    assert chain_main([str(graph_path), "--count", *drop_args]) == 0
    assert f"total chains: {count}\n" in capsys.readouterr().out
    assert chain_main([
        str(graph_path), "-o", str(drop_dir), *drop_args, "--max-chains", f"0.{count:06d}",
    ]) == 0
    assert (drop_dir / CHAINS_FILE).read_bytes() == (focused_dir / CHAINS_FILE).read_bytes()
    assert json.loads((drop_dir / CHAINS_METADATA_FILE).read_text()) == focused
    for pool in ("r1", "r2", "r3", "r4"):
        assert (drop_dir / pool / "poses-1.arc").read_bytes() == (
            full_dir / pool / "poses-1.arc"
        ).read_bytes()


@pytest.mark.parametrize("args, error", [
    (["--drop", "missing"], "missing not in selected representatives"),
    (["--exclude", "r3", "--drop", "r3"], "r3 not in selected representatives"),
    (["--drop", "r1", "r2", "r3"], "must leave at least one representative"),
])
def test_cli_drop_requires_a_subset_of_selected_pools(tmp_path, capsys, args, error):
    _basic_project(tmp_path)
    with pytest.raises(SystemExit) as exc:
        chain_main([str(tmp_path / "graph.json"), "--count", *args])
    assert exc.value.code == 2
    assert error in capsys.readouterr().err


def test_exclude_middle_breaks_chain(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    with pytest.raises(ChainError, match="not adjacent in the chain"):
        count_chains(g, resolve_selection(g, None, ["r2"]))


def test_selection_validation_lists_representatives(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    with pytest.raises(ChainError, match="r1, r2, r3"):
        resolve_selection(g, ["nope"], None)


# -- multi-step composition through a filter ------------------------------


def _filter_step_project(root: Path) -> None:
    # r2 (filter) <- g2 (grow) <- r1 ; g2 is a non-representative intermediate
    _write_pose_dir(root / "r1", [(0, 0, (0, 0, 0)), (0, 0, (1, 0, 0)), (0, 0, (2, 0, 0))])
    _write_pose_dir(root / "g2", [(0, 0, (0, 1, 0)), (0, 0, (1, 1, 0)),
                                  (0, 0, (2, 1, 0)), (0, 0, (3, 1, 0))])
    _write_pose_dir(root / "r2", [(0, 0, (0, 1, 0)), (0, 0, (3, 1, 0))])  # filter keeps G0,G3
    _prov(root / "g2", [0, 1, 1, 2])   # G0<-A0, G1<-A1, G2<-A1, G3<-A2
    _prov(root / "r2", [0, 3])         # r2_0<-G0, r2_1<-G3
    _write_json(
        root,
        {1: "r1", 2: "r2"},
        {"r1": 1, "g2": 2, "r2": 2},
        [{"source_fragment": 1, "source_rep": "r1", "target_fragment": 2, "target_rep": "r2",
          "join_pool": "r1",
          "target_to_join": [_dense_step("r2", "g2"), _dense_step("g2", "r1")],
          "source_to_join": []}],
    )


def test_filter_step_composition(tmp_path):
    _filter_step_project(tmp_path)
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, None))
    # r2_0 -> G0 -> A0 ; r2_1 -> G3 -> A2 ; A1 has no surviving child
    assert res.kept == [2, 2]          # A0,A2 kept (A1 pruned)
    assert res.total_chains == 2


def test_intermediate_poses_obsoleted_but_provenance_kept(tmp_path):
    # The crux: g2's *poses* are gone but its provenance array survives.
    # Chain building must still work -- intermediates need provenance, not poses.
    _filter_step_project(tmp_path)
    (tmp_path / "g2" / "poses-1.arc").unlink()
    assert list((tmp_path / "g2").glob("provenance.npy"))  # provenance retained
    g = _graph(tmp_path)
    assert not g.is_materialized("g2")
    res = count_chains(g, resolve_selection(g, None, None))
    assert res.kept == [2, 2]
    assert res.total_chains == 2


def test_intermediate_fully_gone_gives_up(tmp_path):
    _filter_step_project(tmp_path)
    shutil.rmtree(tmp_path / "g2")  # neither materialized nor any provenance
    g = _graph(tmp_path)
    with pytest.raises(ChainError, match="neither materialized nor has filter provenance"):
        count_chains(g, resolve_selection(g, None, None))


def test_unmaterialized_representative_errors(tmp_path):
    _filter_step_project(tmp_path)
    (tmp_path / "r2" / "poses-1.arc").unlink()  # representative has no poses
    g = _graph(tmp_path)
    with pytest.raises(ChainError, match="representative 'r2'.*not materialized"):
        count_chains(g, resolve_selection(g, None, None))


# -- compressed provenance / map arrays -----------------------------------


def test_compressed_provenance_composes_identically(tmp_path):
    _filter_step_project(tmp_path)
    plain = count_chains(_graph(tmp_path), resolve_selection(_graph(tmp_path), None, None))

    assert [p.name for p in _compress_arrays(tmp_path)] == [
        "provenance.npy.zst",
        "provenance.npy.zst",
    ]
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, None))
    assert (res.kept, res.total_chains) == (plain.kept, plain.total_chains)


@pytest.mark.parametrize("compressed", [False, True])
def test_chunked_route_matches_full_join(tmp_path, monkeypatch, compressed):
    import alaric.middle.chain as chain

    # Duplicate child keys and duplicate requests must retain their full fan-out,
    # including matches on either side of a chunk boundary.
    pairs = np.array([[8, 3], [1, 2], [7, 3], [4, 9], [6, 2], [5, 3]], dtype=np.uint64)
    ids = np.array([3, 2, 3, 0], dtype=np.int64)
    reps = np.arange(len(ids))
    path = save_npy(tmp_path / "map.npy", pairs, compress=compressed)
    original_chunks = chain.iter_npy_chunks
    sizes = []

    def small_chunks(path):
        for chunk in original_chunks(path, rows=2):
            sizes.append(len(chunk))
            yield chunk

    monkeypatch.setattr(chain, "iter_npy_chunks", small_chunks)
    selected = chain._select_map_rows(path, ids)
    expected = chain._join(pairs[:, 1], pairs[:, 0], ids, reps)
    actual = chain._join(selected[:, 1], selected[:, 0], ids, reps)
    for got, want in zip(actual, expected):
        np.testing.assert_array_equal(got, want)
    assert sizes == [2, 2, 2]

    dense = np.array([9, 5, 4, 8, 2, 1], dtype=np.uint32)
    path = save_npy(tmp_path / "dense.npy", dense, compress=compressed)
    np.testing.assert_array_equal(chain._take_provenance(path, ids), dense[ids])
    assert chain._take_provenance(path, np.empty(0, dtype=np.int64)).size == 0
    assert chain._select_map_rows(path, np.empty(0, dtype=np.int64)).shape == (0, 2)


def test_compressed_provenance_survives_obsoleted_intermediate(tmp_path):
    # The intermediate keeps only its (compressed) provenance -- no poses at all.
    _filter_step_project(tmp_path)
    _compress_arrays(tmp_path)
    (tmp_path / "g2" / "poses-1.arc").unlink()
    g = _graph(tmp_path)
    assert not g.is_materialized("g2")
    res = count_chains(g, resolve_selection(g, None, None))
    assert res.total_chains == 2


def test_propagated_provenance_replaces_intermediate_route(tmp_path):
    _filter_step_project(tmp_path)
    # r2's propagated values are r2 -> g2 -> r1.  Once present, chain building
    # need not load g2's grow provenance at all.  The name carries the fragment the
    # route reads from (r1's), which is how a link picks its own file.
    save_npy(tmp_path / "r2" / "prop-frag1-provenance.npy", np.array([0, 2], dtype=np.uint32))
    (tmp_path / "g2" / "provenance.npy").unlink()
    g = _graph(tmp_path)
    assert count_chains(g, resolve_selection(g, None, None)).total_chains == 2


def test_propagated_pair_replaces_intermediate_route(tmp_path):
    _filter_step_project(tmp_path)
    # Pair orientation is (grow-source pose, representative pose), matching map-*.npy.
    save_npy(
        tmp_path / "r2" / "prop-frag1-map.npy",
        np.array([[0, 0], [2, 1]], dtype=np.uint32),
    )
    (tmp_path / "g2" / "provenance.npy").unlink()
    g = _graph(tmp_path)
    assert count_chains(g, resolve_selection(g, None, None)).total_chains == 2


def test_superseded_unkeyed_propagated_file_is_named_in_the_error(tmp_path):
    _filter_step_project(tmp_path)
    # Exactly the situation the rename creates: the intermediate was obsoleted
    # because a propagated file existed, and that file is under the old name.
    save_npy(tmp_path / "r2" / "prop-pair.npy.zst", np.array([[0, 0], [2, 1]], dtype=np.uint32))
    (tmp_path / "g2" / "provenance.npy").unlink()
    (tmp_path / "g2" / "poses-1.arc").unlink()
    g = _graph(tmp_path)
    with pytest.raises(ChainError, match=r"rename it to prop-frag1-map\.npy\.zst"):
        count_chains(g, resolve_selection(g, None, None))


def test_superseded_file_on_a_multi_route_pool_says_to_recompute(tmp_path):
    _reconnect_project(tmp_path)
    save_npy(tmp_path / "r2" / "prop-pair.npy", np.array([[0, 0]], dtype=np.uint32))
    for pool in ("gfwd", "gbwd"):
        (tmp_path / pool / "provenance.npy").unlink()
    g = _graph(tmp_path)
    with pytest.raises(ChainError, match="only one of this pool's 2 routes"):
        count_chains(g, resolve_selection(g, None, None))


def test_propagated_provenance_for_another_fragment_is_not_used(tmp_path):
    _filter_step_project(tmp_path)
    # Deliberately wrong values under a different fragment's name: the frag1 link
    # must ignore them and fall back to composing g2's arrays.
    save_npy(tmp_path / "r2" / "prop-frag3-provenance.npy", np.array([1, 1], dtype=np.uint32))
    g = _graph(tmp_path)
    assert count_chains(g, resolve_selection(g, None, None)).total_chains == 2


def _reconnect_project(root: Path) -> None:
    """r2 merges a forward route grown from frag1 with a backward one from frag3.

    Modelled on frag9-reconnect: one representative is the target of two links, so
    each link must read the propagated file named for *its* source fragment.
    """
    _write_pose_dir(root / "r1", [(0, 0, (0, 0, 0)), (0, 0, (1, 0, 0))])
    _write_pose_dir(root / "r3", [(0, 0, (0, 2, 0)), (0, 0, (1, 2, 0))])
    _write_pose_dir(root / "r2", [(0, 0, (0, 1, 0)), (0, 0, (1, 1, 0)), (0, 0, (2, 1, 0))])
    (root / "gfwd").mkdir()
    (root / "gbwd").mkdir()
    _prov(root / "gfwd", [0, 0, 1])  # G0,G1 <- A0 ; G2 <- A1
    _prov(root / "gbwd", [0, 1])     # B0 <- C0 ; B1 <- C1
    _map(root / "r2", "map-1.npy", [(0, 0), (1, 1), (2, 2)])  # r2_i <- G_i
    _map(root / "r2", "map-2.npy", [(0, 0), (1, 2)])          # r2_0 <- B0 ; r2_2 <- B1
    _write_json(
        root,
        {1: "r1", 2: "r2", 3: "r3"},
        {"r1": 1, "gfwd": 2, "gbwd": 2, "r2": 2, "r3": 3},
        [
            {"source_fragment": 1, "source_rep": "r1", "target_fragment": 2, "target_rep": "r2",
             "join_pool": "r1",
             "target_to_join": [_map_step("r2", "map-1.npy", "gfwd"), _dense_step("gfwd", "r1")],
             "source_to_join": []},
            {"source_fragment": 3, "source_rep": "r3", "target_fragment": 2, "target_rep": "r2",
             "join_pool": "r3",
             "target_to_join": [_map_step("r2", "map-2.npy", "gbwd"), _dense_step("gbwd", "r3")],
             "source_to_join": []},
        ],
    )


def test_reconnected_representative_reads_one_file_per_route(tmp_path):
    _reconnect_project(tmp_path)
    plain = count_chains(_graph(tmp_path), resolve_selection(_graph(tmp_path), None, None))
    assert plain.total_chains == 2  # A0-r2_0-C0 and A1-r2_2-C1; r2_1 reaches no frag3

    # Both routes propagated at once, which is the whole point for a merge: with a
    # single unkeyed file one of these links would be composed from the other's.
    save_npy(
        tmp_path / "r2" / "prop-frag1-map.npy",
        np.array([[0, 0], [0, 1], [1, 2]], dtype=np.uint32),
    )
    save_npy(
        tmp_path / "r2" / "prop-frag3-map.npy",
        np.array([[0, 0], [1, 2]], dtype=np.uint32),
    )
    for pool in ("gfwd", "gbwd"):
        (tmp_path / pool / "provenance.npy").unlink()
    for name in ("map-1.npy", "map-2.npy"):
        (tmp_path / "r2" / name).unlink()

    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, None))
    assert (res.kept, res.total_chains) == (plain.kept, plain.total_chains)


def test_has_filter_provenance_accepts_compressed_array(tmp_path):
    (tmp_path / "p").mkdir()
    save_npy(tmp_path / "p" / "provenance.npy", np.array([0, 1], dtype=np.uint32))
    graph = ChainGraph(
        {
            "pools": {
                "p": {
                    "fragment": 1,
                    "result_dir": "p",
                    "parents": [
                        {"pool": "q", "array": "provenance.npy", "cross_fragment": False}
                    ],
                }
            },
            "representatives": {"1": "p"},
            "links": [],
        },
        tmp_path,
    )
    assert graph.has_filter_provenance("p")


def test_compressed_build_matches_uncompressed(tmp_path):
    _basic_project(tmp_path)
    g = _graph(tmp_path)
    sel = resolve_selection(g, None, None)
    _layers, expected = build_chains(g, sel, tmp_path / "out-plain")

    _compress_arrays(tmp_path)
    g = _graph(tmp_path)
    _layers, table = build_chains(g, sel, tmp_path / "out-zst")
    assert table.tolist() == expected.tolist()


# -- merge (map array) routing through input1 -----------------------------


def _merge_project(root: Path) -> None:
    _write_pose_dir(root / "rs", [(0, 0, (0, 0, 0)), (0, 0, (1, 0, 0)), (0, 0, (2, 0, 0))])
    _write_pose_dir(root / "gfwd", [(0, 0, (0, 1, 0)), (0, 0, (1, 1, 0)), (0, 0, (2, 1, 0))])
    _write_pose_dir(root / "rt", [(0, 0, (1, 1, 0)), (0, 0, (2, 1, 0))])  # merged poses M0,M1
    _prov(root / "gfwd", [0, 1, 2])    # G0<-S0, G1<-S1, G2<-S2
    # rt = identity-merge(gfwd, anc): M0<-gfwd1, M1<-gfwd2 (only input1 route matters)
    _map(root / "rt", "map-1.npy", [(1, 0), (2, 1)])   # (parent=gfwd, this=rt)
    _map(root / "rt", "map-2.npy", [(0, 0), (1, 1)])   # the anchor route (unused here)
    _write_json(
        root,
        {1: "rs", 2: "rt"},
        {"rs": 1, "gfwd": 2, "rt": 2},
        [{"source_fragment": 1, "source_rep": "rs", "target_fragment": 2, "target_rep": "rt",
          "join_pool": "rs",
          "target_to_join": [_map_step("rt", "map-1.npy", "gfwd"),
                             _dense_step("gfwd", "rs")],
          "source_to_join": []}],
    )


def test_merge_step_composition(tmp_path):
    _merge_project(tmp_path)
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, None))
    # M0->gfwd1->S1 ; M1->gfwd2->S2 ; S0 has no child
    assert res.kept == [2, 2]
    assert res.total_chains == 2


def test_merge_step_composition_with_compressed_maps(tmp_path):
    _merge_project(tmp_path)
    assert sorted(p.name for p in _compress_arrays(tmp_path)) == [
        "map-1.npy.zst",
        "map-2.npy.zst",
        "provenance.npy.zst",
    ]
    g = _graph(tmp_path)
    res = count_chains(g, resolve_selection(g, None, None))
    assert res.kept == [2, 2]
    assert res.total_chains == 2


# -- dedup one-to-many collapses duplicate edges --------------------------


def test_dedup_collapses_parallel_edges_before_counting_chains(tmp_path):
    root = tmp_path
    _write_pose_dir(root / "rs", [(0, 0, (0, 0, 0)), (0, 0, (1, 0, 0)), (0, 0, (2, 0, 0))])
    # gfwd: G0,G1 identical (both grown from S0), G2<-S1, G3<-S2
    _write_pose_dir(root / "gfwd", [(0, 0, (5, 5, 5)), (0, 0, (5, 5, 5)),
                                    (0, 0, (1, 1, 0)), (0, 0, (2, 1, 0))])
    _write_pose_dir(root / "rt", [(0, 0, (5, 5, 5)), (0, 0, (1, 1, 0)), (0, 0, (2, 1, 0))])
    _prov(root / "gfwd", [0, 0, 1, 2])  # G0,G1<-S0 ; G2<-S1 ; G3<-S2
    # dedup: M0<-{G0,G1}, M1<-G2, M2<-G3  (map columns parent=gfwd, this=rt)
    _map(root / "rt", "map-1.npy", [(0, 0), (1, 0), (2, 1), (3, 2)])
    _map(root / "rt", "map-2.npy", [(0, 0), (1, 0), (2, 1), (3, 2)])
    _write_json(
        root,
        {1: "rs", 2: "rt"},
        {"rs": 1, "gfwd": 2, "rt": 2},
        [{"source_fragment": 1, "source_rep": "rs", "target_fragment": 2, "target_rep": "rt",
          "join_pool": "rs",
          "target_to_join": [_map_step("rt", "map-1.npy", "gfwd"),
                             _dense_step("gfwd", "rs")],
          "source_to_join": []}],
    )
    g = _graph(root)
    res = count_chains(g, resolve_selection(g, None, None))
    # Deduplicating the pose pool before path enumeration also merges the two
    # identical (S0, M0) edges, so there are three physical chains.
    assert res.kept == [3, 3]
    assert res.total_chains == 3
