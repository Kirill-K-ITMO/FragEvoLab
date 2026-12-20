import csv
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

from src.docking.affinity import AffinityCalculator
from src.docking.vina import AutoDockVina
from src.evolution import cli, series


@pytest.mark.parametrize("options, expected", [
    ({}, [42]),
    ({"seed": 12, "replicates": 3}, [12, 13, 14]),
    ({"seeds": [81]}, [81]),
    ({"seed": 11, "seeds": [8, 2]}, [8, 2]),
    ({"replicates": 2, "seeds": [3, 5]}, [3, 5]),
])
def test_series_settings(options, expected):
    settings = {"targets": ["A"], **options}
    config, seeds = series.parse_series(settings)
    assert list(seeds) == expected
    assert config.seed == expected[0]
    assert config.preparation_seed == 42
    assert not {"seeds", "replicates"}.intersection(config.to_dict())
    assert settings == {"targets": ["A"], **options}


@pytest.mark.parametrize("options", [
    {"seeds": []}, {"seeds": None}, {"seeds": "12"}, {"seeds": [True]},
    {"seeds": [1.0]}, {"seeds": [1, 0]}, {"seeds": [1, -3]}, {"seeds": [2**31]},
    {"seeds": [1, 1]}, {"seeds": [1, 2], "replicates": 1}, {"replicates": False},
    {"replicates": 0}, {"replicates": 1.5}, {"seed": 2**31 - 1, "replicates": 2},
])
def test_invalid_series_settings(options):
    with pytest.raises(ValueError):
        series.parse_series({"targets": ["A"], **options})


def test_cli_rejects_series_resume_before_starting_vina(tmp_path, monkeypatch, capsys):
    path = tmp_path / "settings.json"
    path.write_text(json.dumps({"targets": ["A"], "replicates": 2}))
    monkeypatch.setattr(sys, "argv", ["cli", "--config", str(path), "--resume", "checkpoint.json"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2
    assert "Resume one checkpoint" in capsys.readouterr().err


def test_cli_dispatches_replicates_with_shared_input(tmp_path, monkeypatch, capsys):
    from src.core.preflight import Readiness

    path = tmp_path / "settings.json"
    path.write_text(json.dumps({"targets": ["A"], "seeds": [13, 19]}))
    monkeypatch.setattr(sys, "argv", ["cli", "--config", str(path), "--seeds", "input.csv"])
    monkeypatch.setattr("src.core.preflight.check_run", lambda *a, **kw: Readiness())
    docker = SimpleNamespace(get_config=lambda name: "A", parse_config=lambda path: {})
    monkeypatch.setattr(cli, "AutoDockVina", lambda *a, **kw: docker)

    def run(root, initial_csv, actual_docker, calculator, config, seeds):
        assert actual_docker is docker and initial_csv == Path("input.csv")
        assert config.seed == 13 and seeds == [13, 19]
        return {"completed": 2, "failed_runs": 0, "json_report": "summary.json", "csv_report": "summary.csv"}

    monkeypatch.setattr(cli, "run_series", run)
    cli.main()
    assert "summary.csv" in capsys.readouterr().out


def test_series_uses_distinct_vina_seeds_and_caches(project, monkeypatch):
    root, _, ligand = project
    csv_path = root / "input.csv"
    csv_path.write_text("smiles\nCCO\n")
    calls = []

    def fake_vina(command, **kwargs):
        seed = int(command[command.index("--seed") + 1])
        calls.append(seed)
        pose = Path(command[command.index("--out") + 1])
        pose.write_bytes(f"REMARK VINA RESULT: -{seed}.00 0 0\n".encode() + ligand.read_bytes())
        return SimpleNamespace(stdout="", stderr="")

    monkeypatch.setattr("src.docking.vina.subprocess", SimpleNamespace(run=fake_vina))
    monkeypatch.setattr(AutoDockVina, "_check_vina", lambda self: setattr(self, "vina_version", "test"))
    docker = AutoDockVina(root, vina_executable=__file__, seed=99, cpu=1)
    config, seeds = series.parse_series({
        "targets": ["A"], "generations": 0, "min_nitrogen": 0, "seeds": [5, 7]})
    summary = series.run_series(root, csv_path, docker, AffinityCalculator(), config, seeds)
    assert calls == [5, 7]
    assert docker.seed == 99 and config.seed == 5
    assert summary == json.loads(Path(summary["json_report"]).read_text(encoding="utf-8"))
    assert summary["statistics"]["best_fitness"] == {
        "count": 2, "mean": 6, "median": 6, "sample_sd": pytest.approx(2**0.5)}
    assert summary["statistics"]["auc_top10"]["count"] == 0
    with Path(summary["csv_report"]).open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert [row["seed"] for row in rows] == ["5", "7"]
    assert rows[0]["run_id"] != rows[1]["run_id"]
    for row in rows:
        checkpoint = json.loads(Path(row["checkpoint"]).read_text(encoding="utf-8"))
        assert checkpoint["config"]["seed"] == int(row["seed"])
        assert Path(row["html_report"]).is_file()
    rerun = series.run_series(root, csv_path, docker, AffinityCalculator(), config, seeds)
    assert rerun["json_report"] != summary["json_report"]
    assert [row["cache_hits"] for row in rerun["runs"]] == [1, 1]
    assert calls == [5, 7]
    with docker.get_config("A").open("a") as stream:
        stream.write("\nseed=5\n")
    with pytest.raises(ValueError, match="fixed seed"):
        series.run_series(root, csv_path, docker, AffinityCalculator(), config, seeds)


def test_series_preserves_completed_rows_on_error(tmp_path, monkeypatch):
    docker = SimpleNamespace(seed=14, get_config=lambda name: "A", parse_config=lambda path: {})
    config, seeds = series.parse_series({"targets": ["A"], "replicates": 2})

    def run(self, *args, config):
        if config.seed == 43:
            raise RuntimeError("interrupted")
        return dict(run_id="1", stop_reason="no_feasible_candidates", total_dockings=1,
                    cache_hits=0, json_report="a.json", html_report="a.html", checkpoint="c.json",
                    benchmark=dict(evaluations=1, complete_evaluations=0, feasible_evaluations=0,
                                   best_fitness=None, mean_top10=None, auc_top10=None))

    monkeypatch.setattr(series.EvolutionaryGenerator, "run_evolution", run)
    with pytest.raises(RuntimeError, match="interrupted"):
        series.run_series(tmp_path, None, docker, None, config, seeds)
    assert docker.seed == 14
    summary = json.loads(next(tmp_path.rglob("summary.json")).read_text(encoding="utf-8"))
    assert summary["completed"] == 1 and summary["replicates"] == 2
    assert summary["failed_runs"] == 1
    assert summary["statistics"]["best_fitness"]["mean"] is None
