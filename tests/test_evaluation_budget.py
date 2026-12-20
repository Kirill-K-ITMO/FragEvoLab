import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from src.docking.vina import AutoDockVina
from src.evolution.config import EvolutionConfig
from src.evolution.engine import EvolutionaryGenerator
from src.ui.evolution_menu import evolution_menu


@pytest.mark.parametrize("value", [False, True, 0, -1, 1.5, "4"])
def test_invalid_limit(value):
    with pytest.raises(ValueError, match="max_evaluations"):
        EvolutionConfig.from_dict({"targets":["A"], "max_evaluations":value})


@pytest.fixture
def trial(project, monkeypatch):
    root = project[0]
    csv = root / "data/ligands.csv"
    csv.write_text("name,smiles\na,CCN\nb,CCO\nc,CCC\nd,OCC\n")
    monkeypatch.setattr(AutoDockVina, "_check_vina", lambda self: setattr(self, "vina_version", "test"))
    docker = AutoDockVina(root, vina_executable=__file__, seed=42, cpu=1)

    def run(limit, mode="fitness", pause=None, resume=None, sign=-1, fail=False):
        generator = EvolutionaryGenerator(root)
        config = EvolutionConfig.from_dict(dict(
            targets=["A"], population_size=6, parent_count=2, generations=8,
            min_nitrogen=0, elite_fraction=0.4, mutation_fraction=1.0,
            level_probabilities={"atom":1.0, "fragment":0.0},
            adaptive_operators=True, selection_mode=mode, max_evaluations=limit))

        def dock(smiles, docker, calculator, proteins, generation, workers):
            return {f"gen{generation}_mol{i}":{"A":{"affinity":sign * i}}
                    for i in range(1, len(smiles)+1) if not fail}

        monkeypatch.setattr(generator, "_dock_generation", dock)
        return generator.run_evolution(csv, docker, None, config=config, resume_from=resume,
                                       stop_after_generation=pause)
    return run


def test_seed_budget_and_failed_evaluation(trial):
    report = trial(2, fail=True)
    assert report["stop_reason"] == "evaluation_limit"
    assert report["benchmark"]["seed_statuses"] == {"valid":2, "not_sampled":1, "duplicate":1}
    assert report["benchmark"]["complete_evaluations"] == 0
    assert report["unique_molecules"] == report["benchmark"]["evaluations"] == 2
    assert report["total_generations"] == 1


@pytest.mark.parametrize("mode", ["fitness", "random"])
def test_partial_generation_and_resume(trial, mode):
    full = trial(12, mode)
    assert full["stop_reason"] == "evaluation_limit"
    assert full["generations"][-1]["counts"]["budget_skipped"] > 0
    assert full["unique_molecules"] == full["benchmark"]["evaluations"] == 12
    assert sum(a["status"] == "valid" for a in full["attempts"]) == 12
    assert all(g["timings"]["evaluation_s"] >= 0 for g in full["generations"])
    paused = trial(12, mode, pause=1)
    assert paused["stop_reason"] == "paused"
    resumed = trial(12, mode, resume=paused["checkpoint"])
    assert resumed["benchmark"] == full["benchmark"]
    assert resumed["attempts"] == full["attempts"]
    assert resumed["candidates"] == full["candidates"]
    again = trial(12, mode, resume=resumed["checkpoint"])
    assert again["benchmark"] == resumed["benchmark"]
    assert again["total_generations"] == resumed["total_generations"]
    assert json.loads(Path(again["json_report"]).read_text(encoding="utf-8"))["benchmark"] == full["benchmark"]


def test_random_control_does_not_follow_fitness(trial):
    direct, reverse = trial(17, "random"), trial(17, "random", sign=1)
    assert direct["benchmark"]["best_fitness"] != reverse["benchmark"]["best_fitness"]
    assert [g["molecules"] for g in direct["generations"]] == [g["molecules"] for g in reverse["generations"]]
    assert not direct["config"]["adaptive_fragments"] and not direct["config"]["adaptive_operators"]
    assert all(g["counts"].get("elite", 0) == 0 for g in direct["generations"])


def test_menu_preserves_series_on_import_and_edit(tmp_path):
    path = tmp_path / "example.json"
    path.write_text(json.dumps({"targets":["A"], "max_evaluations":10, "seeds":[13, 51]}))
    answers = iter(["2", str(path), "1", "0", "0"])
    console = SimpleNamespace(input=lambda *a:next(answers), print=lambda *a, **k:None)
    evolution_menu(SimpleNamespace(project_root=tmp_path), console)
    saved = json.loads((tmp_path / "evolution_settings.json").read_text())
    assert saved["seeds"] == [13, 51] and saved["replicates"] == 2
    assert saved["max_evaluations"] == 10
