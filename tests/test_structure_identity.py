from src.core.calculation_cache import molecule_identity
from src.evolution.analysis import add_analysis
from src.evolution.validation import MolecularConstraints


def test_redundant_stereo_and_aliases():
    aliases = ["[CH3:1][C@H](N)[CH3:2]", "[CH3:1][C@@H](N)[CH3:2]", "CC(C)N"]
    constraints = MolecularConstraints()
    assert len({molecule_identity(s) for s in aliases}) == 1
    assert {constraints.validate(s) for s in aliases} == {("CC(C)N", "")}
    report = dict(generations=[dict(generation=0, molecules=aliases[:1]),
                               dict(generation=1, molecules=aliases[1:])],
                  candidates=[dict(smiles=s) for s in aliases], attempts=[], top_molecules=[])
    add_analysis(report)
    assert report["diversity"]["archive"]["size"] == report["quality"]["archive"]["size"] == 1
    assert report["quality"]["archive"]["novelty_vs_input"] == 0
    assert report["quality"]["generations"][1]["size"] == 1


def test_threshold_and_trailing_text():
    constraints = MolecularConstraints(max_mw=59.068)
    assert constraints.validate("CC(N)=O") == constraints.validate("NC(C)=O")
    assert constraints.validate("CCN NCCO") == (None, "invalid_smiles")
