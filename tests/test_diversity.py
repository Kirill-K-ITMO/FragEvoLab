import copy
import itertools
import json
import random

import pytest
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from src.evolution import diversity


def _report(seeds, offspring, top=()):
    return {
        "generations": [{"generation": 0, "molecules": seeds},
                        {"generation": 1, "molecules": offspring}],
        "candidates": [{"smiles": s} for s in dict.fromkeys(seeds + offspring)],
        "top_molecules": [{"smiles": s} for s in top],
        "attempts": [{"generation": 0, "product": "CCCl", "status": "not_sampled"}],
    }


def test_real_g0_and_unique_archive_against_pairwise_reference():
    seeds = ["CCO", "CCN"]
    offspring = ["CCO", "CCCl", "CCCC"]
    report = _report(seeds, offspring, ["CCN", "CCCC"])
    original = copy.deepcopy(report)
    result = diversity.analyze(report)
    assert report == original
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    assert result["generations"][0]["novelty"] == 0
    assert result["generations"][1]["novelty"] == pytest.approx(2/3)
    assert result["archive"]["size"] == 4
    assert result["archive"]["novelty"] == .5
    assert result["top"]["size"] == 2
    assert result["top"]["novelty"] == .5
    assert result["molecules"]["CCCl"]["novel"] is True
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fp = {s: generator.GetFingerprint(Chem.MolFromSmiles(s)) for s in seeds + offspring}
    distances = [1-DataStructs.TanimotoSimilarity(a,b) for a,b in itertools.combinations(fp.values(), 2)]
    assert result["archive"]["internal_diversity"] == pytest.approx(sum(distances)/len(distances))
    similarities = [max(DataStructs.TanimotoSimilarity(fp[s], fp[t]) for t in seeds) for s in offspring]
    assert result["generations"][1]["mean_seed_similarity"] == pytest.approx(sum(similarities)/3)
    assert result["molecules"]["CCCl"]["max_seed_similarity"] == pytest.approx(similarities[1])


def test_acyclic_exclusion_and_achiral_scaffold_denominator():
    report = _report(["c1ccccc1"], ["Cc1ccccc1", "C1CCCCC1", "CCO", "CC"])
    result = diversity.analyze(report)
    assert result["archive"]["cyclic_count"] == 3
    assert result["archive"]["scaffold_count"] == 2
    assert result["archive"]["scaffold_diversity"] == pytest.approx(2/3)
    assert result["molecules"]["Cc1ccccc1"]["scaffold"] == "c1ccccc1"
    assert result["molecules"]["CCO"]["scaffold"] is None


def test_novelty_uses_canonical_stereo_even_if_fingerprints_match():
    report = _report(["C[C@H](O)F", "OCC"], ["C[C@@H](O)F", "CCO", "[CH3:7]CO"])
    result = diversity.analyze(report)
    assert result["archive"]["size"] == 3
    assert result["archive"]["novelty"] == pytest.approx(1/3)
    assert result["molecules"]["CCO"]["novel"] is False
    assert result["molecules"]["C[C@@H](O)F"] == dict(scaffold=None, novel=True, max_seed_similarity=1.0)


def test_undefined_metrics_do_not_invent_zeroes():
    result = diversity.analyze(_report(["CCO"], []))
    assert result["archive"]["size"] == result["archive"]["diversity_sample_size"] == 1
    assert result["archive"]["scaffold_diversity"] is None
    assert result["archive"]["internal_diversity"] is None
    assert result["top"]["size"] == result["top"]["diversity_sample_size"] == 0
    assert result["top"]["novelty"] is result["top"]["mean_seed_similarity"] is None
    missing = diversity.analyze(_report([], ["CCO"]))
    assert missing["archive"]["novelty"] is missing["archive"]["mean_seed_similarity"] is None
    assert missing["molecules"]["CCO"]["novel"] is None


def test_sample_is_deterministic_and_does_not_change_other_metrics(monkeypatch):
    a = ["CCN", "CCC"]
    b = ["C1CCCCC1", "c1ccccc1", "C1CCCC1", "CCCl", "CCO"]
    full = diversity.analyze(_report(a, b))
    monkeypatch.setattr(diversity, "_SAMPLE_LIMIT", 3)
    state = random.getstate()
    result = diversity.analyze(_report(a, b))
    assert result == diversity.analyze(_report(a[::-1], b[::-1]))
    assert random.getstate() == state
    assert result["archive"]["diversity_sample_size"] == 3
    assert result["archive"]["size"] == 7
    assert result["generations"][1]["diversity_sample_size"] == 3
    for metric in ("scaffold_count", "cyclic_count", "scaffold_diversity", "mean_seed_similarity", "novelty"):
        assert result["archive"][metric] == full["archive"][metric]
