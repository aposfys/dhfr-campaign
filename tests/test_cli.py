"""The CLI surface. These exist because every defect here shipped: implemented
subcommands were refused with a GPU message, and a missing catalogue surfaced as a raw
sqlite3 traceback."""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pytest

from dhfrcamp.campaign import run
from dhfrcamp.cli import GPU_GATED, build_parser, main

FINDINGS = Path(__file__).resolve().parents[1] / "results" / "findings.json"

#: ``run()`` keyword -> the argparse destination that feeds it.
SHARED_DEFAULTS = {
    "data_dir": "data_dir",
    "pool_size": "pool_size",
    "decoys_per_active": "per_active",
    "max_actives": "max_actives",
    "seed": "seed",
}


def test_every_subcommand_is_routed():
    """A subcommand that parses but falls through to 'unknown command' is a dead entry."""
    parser = build_parser()
    actions = [a for a in parser._actions if hasattr(a, "choices") and a.choices]
    names = set(actions[0].choices)
    assert names == {"prepare", "decoys", "screen", "generate", "campaign", "evaluate"}


@pytest.mark.parametrize("command", sorted(GPU_GATED))
def test_gpu_gated_commands_say_why_and_point_somewhere(command):
    with pytest.raises(SystemExit) as excinfo:
        main([command])
    message = str(excinfo.value)
    assert "GPU" in message
    assert "campaign" in message


@pytest.mark.parametrize("command", ["decoys", "evaluate"])
def test_cpu_commands_are_not_refused_as_gpu_work(command):
    """decoys and evaluate are implemented and CPU-only; they used to be refused."""
    assert command not in GPU_GATED


def test_missing_catalogue_names_the_command_that_builds_it(tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        main(
            [
                "--results-dir",
                str(tmp_path),
                "campaign",
                "--catalog",
                str(tmp_path / "nope.sqlite"),
            ]
        )
    message = str(excinfo.value)
    assert "catalogue not found" in message
    assert "build_catalog.py" in message


def test_evaluate_without_findings_says_what_to_run(tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        main(["--results-dir", str(tmp_path), "evaluate"])
    assert "campaign" in str(excinfo.value)


@pytest.mark.parametrize("command", ["campaign", "decoys"])
def test_data_dir_reaches_the_run(monkeypatch, tmp_path, command):
    """``--data-dir`` was accepted and ignored by everything except ``prepare``.

    The activity cache was placed next to ``--results-dir`` instead, so
    ``--results-dir /tmp/run`` wrote it to ``/tmp/data`` and ``--data-dir`` did nothing.
    """
    import dhfrcamp.campaign as campaign

    catalog = tmp_path / "catalog.sqlite"
    catalog.write_bytes(b"")  # existence is all _require_catalog checks
    seen: dict[str, object] = {}

    def fake_run(catalog_db, results_dir, **kwargs):
        seen["catalog_db"] = catalog_db
        seen["results_dir"] = results_dir
        seen.update(kwargs)
        return {
            "match_report": {
                "n_decoys": 0,
                "n_actives": 0,
                "unmatched_actives": [],
                "max_abs_difference": {},
            }
        }

    monkeypatch.setattr(campaign, "run", fake_run)
    main(
        [
            "--data-dir",
            str(tmp_path / "mydata"),
            "--results-dir",
            str(tmp_path / "myresults"),
            command,
            "--catalog",
            str(catalog),
        ]
    )
    assert seen["data_dir"] == tmp_path / "mydata"
    assert seen["results_dir"] == tmp_path / "myresults"


@pytest.mark.parametrize("command", ["campaign", "decoys"])
@pytest.mark.parametrize("keyword,destination", sorted(SHARED_DEFAULTS.items()))
def test_cli_defaults_match_the_run_signature(command, keyword, destination):
    """One experiment, one set of defaults.

    ``run()`` defaulted to a 150,000 pool and 200 actives while the CLI passed 60,000 and
    150, so calling ``run()`` directly -- from a notebook, or a test -- quietly ran a
    different experiment from the one ``findings.json`` and the README describe.
    """
    args = build_parser().parse_args([command])
    assert getattr(args, destination) == inspect.signature(run).parameters[keyword].default


def test_the_defaults_are_the_ones_the_committed_run_used():
    """And that one set of defaults is the committed run's, not an arbitrary pair."""
    configuration = json.loads(FINDINGS.read_text())["configuration"]
    defaults = inspect.signature(run).parameters
    assert configuration["pool_size"] == defaults["pool_size"].default
    assert configuration["max_actives"] == defaults["max_actives"].default
    assert configuration["decoys_per_active"] == defaults["decoys_per_active"].default
    assert configuration["seed"] == defaults["seed"].default
