"""Verify filter placement, provenance and compatibility with the search budget."""
import csv
import json
from pathlib import Path

import pytest

from src.core.preflight import check_run
from src.docking.vina import AutoDockVina
from src.evolution.analysis import add_analysis
from src.evolution.config import EvolutionConfig
from src.evolution.engine import EvolutionaryGenerator
from src.evolution.quality import describe


@pytest.mark.parametrize("name,value", [
    ("max_sa_score", 0.99), ("max_sa_score", 11), ("min_qed", -1), ("min_qed", 1.01),
    ("min_qed", True), ("max_tpsa", float("nan")), ("max_tpsa", -1),
    ("max_hbd", 1.5), ("max_hba", -1), ("max_rotatable_bonds", False), ("exclude_pains", 1),
])
def test_invalid_filters(name, value):
    with pytest.raises(ValueError, match=name):
        EvolutionConfig.from_dict({"targets":["A"], name:value})


@pytest.fixture
def setup_quality(project, monkeypatch):
    root = project[0]
    monkeypatch.setattr(AutoDockVina, "_check_vina", lambda self: setattr(self, "vina_version", "test"))
    docker = AutoDockVina(root, vina_executable=__file__, seed=42, cpu=1)
    config = EvolutionConfig.from_dict(dict(
        targets=["A"], min_nitrogen=0, population_size=2, parent_count=2, generations=2,
        mutation_fraction=1, max_evaluations=3, exclude_pains=True, max_sa_score=2.5,
        min_qed=0.4, max_hbd=2, max_hba=3, max_tpsa=100, max_rotatable_bonds=4))
    inputs = root/"data/ligands.csv"
    inputs.write_text("smiles\nCCO\nCCN\nOc1ccccc1O\nCC\nCCC\nOCC(O)CO\n")
    return root,docker,config,inputs


def test_rejections_before_docking_and_resume(setup_quality, monkeypatch):
    root,docker,config,inputs = setup_quality
    batches = []
    def dock(self, smiles, docker, calculator, proteins, generation, workers):
        batches.append(smiles)
        return {f"gen{generation}_mol{i}":{"A":{"affinity":-i}} for i in range(1,len(smiles)+1)}

    def run(**kwargs):
        products = iter(["Oc1ccccc1O", "CC", "CCC", "CCCO"])
        def mutate(self, parent, generation):
            return next(products), [{"operator":"add_atom", "level":"atom", "status":"product"}]
        monkeypatch.setattr("src.evolution.operators.Operators.mutate", mutate)
        monkeypatch.setattr(EvolutionaryGenerator, "_dock_generation", dock)
        return EvolutionaryGenerator(root).run_evolution(inputs,docker,None,config=config,**kwargs)

    report = run()
    assert batches == [["CCO","CCN"],["CCCO"]]
    assert report["benchmark"]["evaluations"] == 3
    assert report["stop_reason"] == "evaluation_limit"
    assert report["quality"]["rejections"] == {"pains":2, "sa_score":2, "qed":2, "hbd":1}
    assert report["quality"]["eligible_input_size"] == 2
    assert report["quality"]["archive"]["novelty_vs_input"] == pytest.approx(1/3)
    assert report["quality"]["archive"]["distributions"]["qed"]["median"] == describe("CCO")["qed"]
    assert report["diversity"]["archive"]["scaffold_diversity"] is None
    assert all(a["filter"]["value"] == ["catechol_A(92)"] for a in report["attempts"] if a["status"]=="pains")
    assert all(a["filter"]["limit"] == 2.5 for a in report["attempts"] if a["status"]=="sa_score")
    with Path(report["json_report"]).with_name("candidates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 3 and json.loads(rows[-1]["pains_alerts"]) == []
    assert float(rows[-1]["qed"]) == describe("CCCO")["qed"]
    assert rows[-1]["novel_vs_input"] == "True"
    paused = run(stop_after_generation=0)
    resumed = run(resume_from=paused["checkpoint"])
    for key in ("quality","diversity","attempts","benchmark","candidates"):
        assert resumed[key] == report[key]
    config.min_qed = 0.39
    with pytest.raises(ValueError, match="Checkpoint"):
        run(resume_from=paused["checkpoint"])


def test_preflight_blocks_all_rejected_seeds_and_descriptor_failure(setup_quality, monkeypatch):
    root,docker,config,inputs = setup_quality
    config.min_qed = 1
    result = check_run(root, config=config, docker=docker, seeds=inputs, dependencies=False)
    assert not result.ready and any("No valid seeds" in e for e in result.errors)
    def broken(*args):
        raise RuntimeError("descriptor computation failed")
    monkeypatch.setattr("src.evolution.quality.screen", broken)
    result = check_run(root, config=config, docker=docker, seeds=inputs, dependencies=False)
    assert not result.ready and any("descriptor computation failed" in e for e in result.errors)


def test_unsampled_input_counts_as_new_to_g0_but_known_to_library():
    report = {"generations":[{"generation":0, "molecules":["CCO"]},
                             {"generation":1, "molecules":["CCN"]}],
              "candidates":[{"smiles":"CCO"},{"smiles":"CCN"}],"top_molecules":[],
              "attempts":[{"generation":0,"status":"not_sampled","product":"CCN"}]}
    add_analysis(report)
    assert report["diversity"]["archive"]["novelty"] == 0.5
    assert report["quality"]["archive"]["novelty_vs_input"] == 0
    assert report["quality"]["top"]["novelty_vs_input"] is None
    assert report["quality"]["top"]["distributions"] == {}
