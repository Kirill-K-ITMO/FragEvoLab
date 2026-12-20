import json
from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem import QED
from rdkit.Contrib.SA_Score import sascorer

from src.evolution import quality


def settings(**overrides):
    values = dict(max_tpsa=None, max_hbd=None, max_hba=None,
                  max_rotatable_bonds=None, exclude_pains=False,
                  max_sa_score=None, min_qed=None)
    return SimpleNamespace(**{**values, **overrides})


def test_descriptor_reference_values():
    quality.check_available()
    props = quality.describe("CCO")
    assert json.loads(json.dumps(props, allow_nan=False)) == props
    assert props.pop("pains_alerts") == []
    assert props == pytest.approx(dict(mw=46.069, logp=-0.0014, tpsa=20.23, hbd=1, hba=1,
                                       rotatable_bonds=0, fraction_csp3=1, sa_score=1.980257,
                                       qed=0.40680797))
    smiles = "C[C@H](O)C(=O)NCC"
    mol = Chem.MolFromSmiles(smiles)
    assert quality.describe(smiles)["sa_score"] == sascorer.calculateScore(mol)
    assert quality.describe(smiles)["qed"] == QED.qed(mol)


@pytest.mark.parametrize("name", ["tpsa", "hbd", "hba", "rotatable_bonds", "sa_score", "qed"])
def test_threshold_inclusive_and_rechecked_with_new_settings(name):
    smiles = "CCCO"
    value = quality.describe(smiles)[name]
    key = ("min_" if name == "qed" else "max_") + name
    limit = value + 0.01 if name == "qed" else value - 1
    assert quality.screen(smiles, settings(**{key:value})) == ("", {})
    assert quality.screen(smiles, settings(**{key:limit})) == (name, {"value":value, "limit":limit})
    assert quality.screen(smiles, settings()) == ("", {})


def test_multiple_pains_alerts_and_immutable_cache():
    smiles = "Oc1cc(O)c(cc1O)C1=CC(=O)C=CC1=O"
    expected = ["catechol_A(92)", "quinone_A(370)"]
    assert quality.screen(smiles, settings()) == ("", {})
    props = quality.describe(smiles)
    assert props["pains_alerts"] == expected
    props["pains_alerts"].clear()
    props["qed"] = -1
    reason, details = quality.screen(smiles, settings(exclude_pains=True))
    assert reason == "pains" and details == {"limit":0, "value":expected}
    details["value"].clear()
    assert quality.describe(smiles)["pains_alerts"] == expected
    assert quality.describe(smiles)["qed"] > 0
    assert quality.screen("CCO", settings(exclude_pains=True)) == ("", {})


def test_disabled_and_short_circuited_calculations(monkeypatch):
    quality._properties.cache_clear()
    with monkeypatch.context() as context:
        context.setattr(quality, "_properties", lambda _: pytest.fail("unexpected parsing"))
        assert quality.screen("CCO", settings()) == ("", {})
    monkeypatch.setitem(quality._CALCULATORS, "sa_score", lambda _: float("nan"))
    assert quality.screen("CCO", settings(max_hba=0, max_sa_score=5))[0] == "hba"
    with pytest.raises(RuntimeError, match="sa_score"):
        quality.screen("CCO", settings(max_sa_score=5))
    with pytest.raises(RuntimeError, match="sa_score"):
        quality.check_available()


def test_missing_pains_catalog_never_passes(monkeypatch):
    quality._properties.cache_clear()
    def missing():
        raise ImportError("catalog unavailable")
    monkeypatch.setattr(quality, "_catalog", missing)
    with pytest.raises(RuntimeError, match="pains_alerts"):
        quality.screen("CCO", settings(exclude_pains=True))


@pytest.mark.parametrize("smiles", ["", "not-a-smiles"])
def test_invalid_smiles(smiles):
    with pytest.raises(ValueError):
        quality.describe(smiles)
