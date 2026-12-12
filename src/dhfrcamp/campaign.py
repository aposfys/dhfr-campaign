"""The campaign: the same screen scored against two different denominators.

One method, one set of actives, two decoy sets -- property-matched and unmatched. Nothing
varies except the denominator, so any difference in enrichment is attributable to the
decoys and to nothing else. That is the entire experiment.
"""

from __future__ import annotations

import json
import random
import sqlite3
import time
import urllib.parse
import urllib.request
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from functools import partial
from pathlib import Path

from dhfrcamp.decoys import (
    MATCHED_PROPERTIES,
    compute_properties,
    generate_pool,
    match_decoys,
    sample_unmatched,
)
from dhfrcamp.evaluate import (
    bedroc,
    enrichment_factor,
    max_enrichment_factor,
    property_separability,
)
from dhfrcamp.screen import fingerprints, similarity_screen

CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"

#: Human dihydrofolate reductase.
DHFR_TARGET = "CHEMBL202"

#: pChEMBL at or above which a compound counts as an active. 6.0 is 1 uM, the usual line.
ACTIVE_THRESHOLD = 6.0


@dataclass
class Arm:
    """One decoy set and what the screen scored against it."""

    name: str
    n_actives: int
    n_decoys: int
    ef_1pct: float
    ef_1pct_ceiling: float
    ef_5pct: float
    bedroc_20: float
    property_auc: float


def fetch_actives(out_path: Path, *, target: str = DHFR_TARGET) -> list[dict]:
    """Every ChEMBL compound with a recorded potency against human DHFR."""
    if out_path.exists():
        return json.loads(out_path.read_text())
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict] = []
    query = {
        "target_chembl_id": target,
        "pchembl_value__isnull": "false",
        "limit": "1000",
    }
    url = f"{CHEMBL_API}/activity.json?{urllib.parse.urlencode(query)}"
    while url:
        with urllib.request.urlopen(url, timeout=180) as response:
            payload = json.loads(response.read().decode("utf-8"))
        rows.extend(payload["activities"])
        nxt = payload["page_meta"].get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else ""

    out_path.write_text(json.dumps(rows, indent=1))
    return rows


#: SQLite's default bound-parameter ceiling is 999 on older builds. Stay under it.
_SQL_PARAMETER_LIMIT = 900


def load_catalogue_ids(catalog_db: Path, *, limit: int = 0) -> list[str]:
    """Every id in the ChEMBL structure catalogue, in catalogue order, without structures.

    The structures are left in the database and fetched by ``fetch_structures`` as the draw
    consumes them. Loading `(id, smiles)` pairs for all of ChEMBL instead cost 574 MB of
    resident memory for a 2.8M-row catalogue, measured, which is also the opposite of what
    ``tools/build_catalog.py`` says the SQLite catalogue is for.
    """
    connection = sqlite3.connect(f"file:{catalog_db}?mode=ro", uri=True)
    try:
        sql = "SELECT id FROM molecule"
        if limit:
            sql += f" LIMIT {int(limit)}"
        return [f"CHEMBL{row[0]}" for row in connection.execute(sql)]
    finally:
        connection.close()


def fetch_structures(catalog_db: Path, ids: Sequence[str]) -> dict[str, str]:
    """SMILES for a batch of catalogue ids. Ids the catalogue does not hold are omitted."""
    numeric: list[int] = []
    for key in ids:
        try:
            numeric.append(int(key.removeprefix("CHEMBL")))
        except ValueError:
            continue

    connection = sqlite3.connect(f"file:{catalog_db}?mode=ro", uri=True)
    try:
        out: dict[str, str] = {}
        for start in range(0, len(numeric), _SQL_PARAMETER_LIMIT):
            chunk = numeric[start : start + _SQL_PARAMETER_LIMIT]
            placeholders = ",".join("?" * len(chunk))
            rows = connection.execute(
                f"SELECT id, smiles FROM molecule WHERE id IN ({placeholders})", chunk
            )
            for row in rows:
                out[f"CHEMBL{row[0]}"] = row[1]
        return out
    finally:
        connection.close()


def run(
    catalog_db: Path,
    results_dir: Path,
    *,
    data_dir: Path = Path("data"),
    pool_size: int = 60_000,
    decoys_per_active: int = 50,
    max_actives: int = 150,
    seed: int = 0,
) -> dict:
    """Run both arms and write ``findings.json``.

    Every default here is the value the committed run used, and the value ``cli.py``
    passes. They disagreed -- 150,000 and 200 against the CLI's 60,000 and 150 -- so
    calling ``run()`` directly, as a notebook or a test would, silently ran a different
    experiment from the one ``findings.json`` and the README describe. The two sets of
    defaults are checked against each other in ``tests/test_cli.py``.

    The activity cache lands in ``data_dir``, which is the directory ``--data-dir`` names.
    It used to be derived from ``results_dir.parent`` instead, so ``--data-dir`` was
    accepted and silently ignored by every subcommand except ``prepare``, and
    ``--results-dir /tmp/run`` wrote the cache to ``/tmp/data``.
    """
    started = time.time()
    results_dir.mkdir(parents=True, exist_ok=True)

    # ---- actives ------------------------------------------------------------------
    raw = fetch_actives(data_dir / "dhfr_activities.json")
    actives_smiles: dict[str, str] = {}
    any_dhfr_activity: set[str] = set()
    for row in raw:
        molecule_id = row.get("molecule_chembl_id")
        smiles = row.get("canonical_smiles")
        pchembl = row.get("pchembl_value")
        if not molecule_id or not smiles:
            continue
        # Anything with *any* recorded DHFR potency is barred from the decoy pool, not
        # only the compounds strong enough to count as actives here.
        any_dhfr_activity.add(molecule_id)
        if pchembl is not None and float(pchembl) >= ACTIVE_THRESHOLD:
            actives_smiles.setdefault(molecule_id, smiles)

    # Recorded so a reader can see that the actives are a seeded sample of the
    # compounds that qualify, not every compound that qualifies.
    n_qualifying = len(actives_smiles)

    rng = random.Random(seed)
    active_ids = sorted(actives_smiles)
    rng.shuffle(active_ids)
    active_ids = active_ids[:max_actives]
    actives_smiles = {key: actives_smiles[key] for key in active_ids}
    print(
        f"actives: {len(active_ids)} at pChEMBL >= {ACTIVE_THRESHOLD} "
        f"({len(any_dhfr_activity)} compounds barred from the pool)",
        flush=True,
    )

    active_props = {}
    for key, smiles in list(actives_smiles.items()):
        try:
            active_props[key] = compute_properties(smiles)
        except ValueError:
            actives_smiles.pop(key)
    active_ids = sorted(active_props)

    # ---- candidate pool -----------------------------------------------------------
    catalogue_ids = load_catalogue_ids(catalog_db)
    print(f"catalogue: {len(catalogue_ids):,} structures", flush=True)
    pool_props, pool_smiles = generate_pool(
        catalogue_ids,
        partial(fetch_structures, catalog_db),
        exclude=any_dhfr_activity,
        size=pool_size,
        seed=seed,
    )
    print(f"pool: {len(pool_props):,} candidates with properties", flush=True)

    # ---- the two decoy sets -------------------------------------------------------
    assigned, match_report = match_decoys(
        active_props, pool_props, n_per_active=decoys_per_active
    )
    matched_ids = sorted({key for decoys in assigned.values() for key in decoys})
    # Drawn from the whole pool, with nothing excluded. Excluding the matched decoys would
    # remove exactly the compounds that sit nearest the actives in property space, which is
    # the part of the pool an unmatched draw is entitled to hit, and the gap between the two
    # arms would be inflated by construction. The arms may therefore share decoys; they are
    # two separate screens against the same actives, not a partition of one decoy set.
    unmatched_ids = sample_unmatched(pool_props, n=len(matched_ids), seed=seed)
    print(
        f"decoys: {len(matched_ids):,} property-matched, {len(unmatched_ids):,} unmatched",
        flush=True,
    )

    # ---- one screen, two denominators ---------------------------------------------
    structures = dict(actives_smiles)
    for key in matched_ids + unmatched_ids:
        structures[key] = pool_smiles[key]
    prints = fingerprints(structures)

    arms = []
    for name, decoy_ids in (("property_matched", matched_ids), ("unmatched", unmatched_ids)):
        ranking = similarity_screen(active_ids, decoy_ids, prints)
        arm = Arm(
            name=name,
            n_actives=sum(ranking.labels),
            n_decoys=len(ranking) - sum(ranking.labels),
            ef_1pct=enrichment_factor(ranking.labels, 0.01),
            ef_1pct_ceiling=max_enrichment_factor(ranking.labels, 0.01),
            ef_5pct=enrichment_factor(ranking.labels, 0.05),
            bedroc_20=bedroc(ranking.labels, 20.0),
            # The direct measurement: can properties alone tell these apart?
            property_auc=property_separability(
                [active_props[key] for key in active_ids],
                [pool_props[key] for key in decoy_ids],
                properties=MATCHED_PROPERTIES,
                seed=seed,
            ),
        )
        arms.append(arm)
        print(
            f"  {name:<17} EF1% {arm.ef_1pct:6.2f} of {arm.ef_1pct_ceiling:.2f} max  "
            f"BEDROC {arm.bedroc_20:.3f}  property-only AUC {arm.property_auc:.3f}",
            flush=True,
        )

    findings = {
        "configuration": {
            "target": DHFR_TARGET,
            "active_threshold_pchembl": ACTIVE_THRESHOLD,
            "actives_qualifying": n_qualifying,
            "actives_barred_from_pool": len(any_dhfr_activity),
            "max_actives": max_actives,
            "decoys_per_active": decoys_per_active,
            "pool_size": len(pool_props),
            "seed": seed,
            "run_date_utc": time.strftime("%Y-%m-%d", time.gmtime(started)),
            "screen": "ligand-based max-Tanimoto to actives, leave-one-out (ECFP4/2048)",
            "screen_not_run": (
                "Boltz-2 co-folding with an affinity head: needs a GPU this repository "
                "has not had access to. No structure-based numbers are reported."
            ),
        },
        "match_report": {
            **asdict(match_report),
            "complete": match_report.complete,
        },
        "arms": [asdict(arm) for arm in arms],
        "elapsed_seconds": round(time.time() - started, 1),
    }
    (results_dir / "findings.json").write_text(json.dumps(findings, indent=1))
    return findings
