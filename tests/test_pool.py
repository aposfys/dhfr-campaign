"""The candidate pool: the draw must not depend on how the catalogue is read.

``generate_pool`` streams structures out of SQLite in batches instead of loading the whole
catalogue into memory. That is an optimisation, so the thing worth testing is that it is
*only* an optimisation: the same ids, the same seed, the same pool.
"""

from __future__ import annotations

import random
import sqlite3

import pytest

from dhfrcamp.campaign import fetch_structures, load_catalogue_ids
from dhfrcamp.decoys import compute_properties, generate_pool

# A handful of parseable structures, plus one that RDKit must reject.
STRUCTURES = [
    "CC(=O)Oc1ccccc1C(=O)O",
    "c1ccc2[nH]ccc2c1",
    "NC(=O)c1cccnc1",
    "COc1ccc(CCN)cc1OC",
    "CCCCCCCCCCCCCCCC(=O)O",
    "C1CC",  # unparseable: ring bond 1 is never closed
    "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
    "OC(=O)c1ccccc1O",
]


@pytest.fixture
def catalogue(tmp_path):
    """A small SQLite catalogue shaped like the one tools/build_catalog.py writes."""
    path = tmp_path / "catalog.sqlite"
    connection = sqlite3.connect(path)
    connection.execute("CREATE TABLE molecule (id INTEGER PRIMARY KEY, smiles TEXT NOT NULL)")
    connection.executemany(
        "INSERT INTO molecule VALUES (?, ?)",
        ((i + 1, STRUCTURES[i % len(STRUCTURES)]) for i in range(400)),
    )
    connection.commit()
    connection.close()
    return path


def _in_memory_draw(pairs, exclude=(), *, size, seed):
    """The pre-optimisation draw: whole catalogue in memory, then shuffle."""
    rng = random.Random(seed)
    excluded = set(exclude)
    candidates = [(key, smiles) for key, smiles in pairs if key not in excluded]
    rng.shuffle(candidates)
    pool, structures = {}, {}
    for key, smiles in candidates:
        if len(pool) >= size:
            break
        try:
            pool[key] = compute_properties(smiles)
        except ValueError:
            continue
        structures[key] = smiles
    return pool, structures


@pytest.mark.parametrize("batch_size", [1, 7, 128, 10_000])
def test_streamed_draw_equals_the_in_memory_draw(catalogue, batch_size):
    """Batching is invisible: any batch size gives the pool the old code gave."""
    ids = load_catalogue_ids(catalogue)
    pairs = [(key, smiles) for key, smiles in fetch_structures(catalogue, ids).items()]
    pairs.sort(key=lambda row: int(row[0].removeprefix("CHEMBL")))

    expected_props, expected_smiles = _in_memory_draw(pairs, size=120, seed=0)
    pool, structures = generate_pool(
        ids,
        lambda batch: fetch_structures(catalogue, batch),
        size=120,
        seed=0,
        batch_size=batch_size,
    )

    assert list(pool) == list(expected_props)
    assert structures == expected_smiles
    assert pool == expected_props


def test_excluded_ids_never_enter_the_pool(catalogue):
    """A known binder in the decoy pool is a false positive scored against the method."""
    ids = load_catalogue_ids(catalogue)
    barred = set(ids[:200])
    pool, _ = generate_pool(
        ids, lambda batch: fetch_structures(catalogue, batch), exclude=barred, size=50, seed=0
    )
    assert pool
    assert not barred & set(pool)


def test_unparseable_structures_are_skipped_not_counted(catalogue):
    """``size`` counts molecules with properties, not ids consumed."""
    ids = load_catalogue_ids(catalogue)
    pool, structures = generate_pool(
        ids, lambda batch: fetch_structures(catalogue, batch), size=90, seed=1
    )
    assert len(pool) == 90
    assert set(pool) == set(structures)
    assert "C1CC" in STRUCTURES, "the fixture must contain a structure RDKit rejects"
    assert "C1CC" not in structures.values()


def test_ids_the_catalogue_cannot_resolve_are_dropped(catalogue):
    """A stale id yields nothing rather than a KeyError mid-draw."""
    ids = [*load_catalogue_ids(catalogue), "CHEMBL999999", "not-an-id"]
    pool, _ = generate_pool(
        ids, lambda batch: fetch_structures(catalogue, batch), size=400, seed=0
    )
    assert "CHEMBL999999" not in pool
    assert "not-an-id" not in pool


def test_load_catalogue_ids_keeps_catalogue_order(catalogue):
    ids = load_catalogue_ids(catalogue, limit=5)
    assert ids == ["CHEMBL1", "CHEMBL2", "CHEMBL3", "CHEMBL4", "CHEMBL5"]


def test_fetch_structures_spans_more_ids_than_sqlite_takes_parameters(catalogue):
    """The batch is chunked under SQLite's bound-parameter ceiling."""
    ids = load_catalogue_ids(catalogue)
    assert len(ids) == 400
    resolved = fetch_structures(catalogue, ids * 3)
    assert len(resolved) == 400
