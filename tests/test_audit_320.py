"""Regression cases for the independent 3.2.0 audit."""
import csv
import json
import random
from fractions import Fraction
from pathlib import Path

import pytest

from src.core.preflight import check_run
from src.docking.vina import AutoDockVina
from src.evolution import EvolutionConfig, FitnessEvaluator, state
from src.evolution.benchmark import summarize
from src.evolution.engine import EvolutionaryGenerator
from src.evolution.series import _statistics


def test_fitness_against_exact_rational_reference():
    rng = random.Random(320)
    for mode in ("mean", "worst"):
        for _ in range(500):
            scores = {name:rng.randint(-14, 2) for name in "ABCD"}
            a,b,c,d = scores.values()
            w,v = rng.randint(1,9), rng.randint(1,9)
            strength = rng.randint(0,5)
            config = EvolutionConfig.from_dict(dict(
                targets=[dict(name="A", offset=-1, scale=3, weight=w, threshold=-4),
                         dict(name="B", offset=2, scale=7, weight=v)],
                off_targets=[dict(name="C", threshold=-5, weight=2, scale=3),
                             dict(name="D", threshold=-6, weight=3, scale=5)],
                penalty_strength=strength, target_aggregation=mode))
            u1,u2 = Fraction(-1-a,3), Fraction(2-b,7)
            utility = (w*u1+v*u2)/(w+v) if mode == "mean" else min(u1,u2)
            penalty = max(0, Fraction(2*(-5-c),3), Fraction(3*(-6-d),5))
            result = FitnessEvaluator(config).evaluate(scores)
            assert result.complete and result.feasible == (a <= -4)
            assert result.fitness == pytest.approx(float(utility-strength*penalty), rel=1e-14, abs=1e-14)


def test_top10_against_independent_prefix_sort():
    rng = random.Random(320)
    for _ in range(100):
        names = [str(rng.randrange(45)) for _ in range(80)]
        generations, eligible, seen, means = [], [], set(), []
        for index,name in enumerate(names):
            value = rng.randrange(-20,21)
            complete, feasible = rng.random() < .9, rng.random() < .7
            score = dict(fitness=value, complete=complete, feasible=feasible)
            generations.append(dict(generation=index, molecules=[name], results={name:dict(score=score)}))
            if name in seen:
                continue
            seen.add(name)
            if complete and feasible:
                eligible.append(value)
            if len(eligible) >= 10:
                means.append(Fraction(sum(sorted(eligible)[-10:]),10))
        result = summarize(dict(generations=generations))
        assert result["evaluations"] == len(seen)
        assert result["mean_top10"] == float(means[-1])
        assert result["auc_top10"] == pytest.approx(float(sum(means)/len(means)), abs=1e-14, rel=1e-14)


def test_score_numeric_boundaries():
    config = EvolutionConfig.from_dict({"targets":[{"name":"A","weight":1e308},
                                                   {"name":"B","weight":1e308}]})
    evaluator = FitnessEvaluator(config)
    assert evaluator.evaluate({"A":-8,"B":-4}).fitness == 6
    assert not evaluator.evaluate({"A":True,"B":-4}).complete
    config.targets[0].scale = 1e-320
    with pytest.raises(ValueError, match="Non-finite"):
        evaluator.evaluate({"A":-8,"B":-4})
    for fields in ({"targets":"AB"}, {"targets":["A"],"elite_fraction":False}):
        with pytest.raises(ValueError):
            EvolutionConfig.from_dict(fields)


def test_series_does_not_pool_incompatible_auc_windows():
    rows = [dict(auc_top10=score, evaluations=20, auc_start_evaluation=start,
                 best_fitness=9, mean_top10=8, total_dockings=20, cache_hits=0, elapsed_seconds=1)
            for score, start in [(2,10),(8,15)]]
    assert _statistics(rows)["auc_top10"]["mean"] is None
    rows[1]["auc_start_evaluation"] = 10
    assert _statistics(rows)["auc_top10"]["mean"] == 5
    rows[1]["evaluations"] = 19
    assert _statistics(rows)["auc_top10"]["mean"] is None


@pytest.fixture
def audit(project, monkeypatch):
    root = project[0]
    inputs = root/"data/ligands.csv"
    inputs.write_text("smiles\nCN\nCCN\n")
    monkeypatch.setattr(AutoDockVina, "_check_vina", lambda self: setattr(self, "vina_version", "test"))
    docker = AutoDockVina(root, vina_executable=__file__, seed=42, cpu=1)
    config = EvolutionConfig.from_dict(dict(targets=["A"], population_size=2, parent_count=1,
        elite_fraction=0.5, generations=4, mutation_fraction=1, max_attempts_per_slot=3,
        level_probabilities={"atom":1,"fragment":0}))

    def run(**kwargs):
        generator = EvolutionaryGenerator(root)
        def dock(smiles, docker, calculator, proteins, generation, workers):
            return {f"gen{generation}_mol{i}":{proteins[0]:{"affinity":energy}}
                    for i,energy in enumerate(([-8,-7] if not generation else [None,-9]),1)
                    if energy is not None}
        monkeypatch.setattr(generator, "_dock_generation", dock)
        return generator.run_evolution(inputs, docker, None, config=config, **kwargs)
    return root, config, docker, run


def test_repeated_elite_failure_preserves_parent_and_reward(audit, monkeypatch):
    root, config, docker, run = audit
    def mutate(self, parent, generation):
        return "CCCN", [{"operator":"add_atom","level":"atom","status":"product"}]
    monkeypatch.setattr("src.evolution.operators.Operators.mutate", mutate)
    report = run(stop_after_generation=1)
    assert not report["generations"][1]["results"]["CN"]["score"]["complete"]
    assert report["candidates"][0]["score"]["fitness"] == 8
    assert report["operators"]["add_atom"]["improved"] == 1
    assert report["benchmark"]["operator_statistics"]["add_atom"]["improved"] == 1
    docker.timeout = float(docker.timeout)
    saved = run(resume_from=report["checkpoint"], stop_after_generation=1)
    assert saved["candidates"] == report["candidates"]
    assert saved["benchmark"] == report["benchmark"]


def test_exhausted_checkpoint_is_terminal_and_attempts_match(audit):
    _,config,_,run = audit
    config.mutation_fraction = 0
    result = run()
    assert result["stop_reason"] == "search_exhausted"
    assert result["operators"]["assembly"]["attempted"] == 3
    assert result["benchmark"]["operator_statistics"]["assembly"]["calls"] == 3
    resumed = run(resume_from=result["checkpoint"])
    assert resumed["stop_reason"] == "search_exhausted"
    assert resumed["attempts"] == result["attempts"]
    assert resumed["generations"] == result["generations"]


def test_modified_checkpoint_is_rejected(audit):
    _,_,_,run = audit
    path = Path(run(stop_after_generation=0)["checkpoint"])
    data = json.loads(path.read_bytes())
    data["population"].reverse()
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="checksum"):
        run(resume_from=path)
    data.pop("state_sha256")
    state.save(path, data)
    with pytest.raises(ValueError, match="inconsistent"):
        state.load(path, data["fingerprint"])


def test_conflicting_csv_columns_and_receptor_options(audit):
    root,config,docker,run = audit
    for folder, suffix in (("proteins","pdbqt"),("configs","txt")):
        (root/"data"/folder/f"A.{suffix}").rename(root/"data"/folder/f"fitness.{suffix}")
    config.targets[0].name = "fitness"
    result = run(stop_after_generation=0)
    with Path(result["json_report"]).with_name("candidates.csv").open(newline="") as stream:
        row = next(csv.DictReader(stream))
        assert float(row["fitness"]) == 8 and float(row["energy:fitness"]) == -8
    config.targets[0].name = "Fitness"
    assert not check_run(root, config=config, docker=docker, dependencies=False).ready
    config.targets[0].name = "fitness"
    with docker.get_config("fitness").open("a") as stream:
        stream.write("\nseed=7\n")
    assert not check_run(root, config=config, docker=docker, dependencies=False).ready
