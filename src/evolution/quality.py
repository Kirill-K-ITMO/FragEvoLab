"""RDKit descriptors and optional, inclusive pre-docking limits.

The engine supplies canonical SMILES after its structural validation. Cached
values never contain user thresholds or decisions about a particular run.
"""
import math
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem import Descriptors, QED


@lru_cache(maxsize=1)
def _catalog():
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

    catalog = FilterCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    if not catalog.GetNumEntries():
        raise RuntimeError("Empty RDKit PAINS catalog")
    return catalog


def _sa_score(mol):
    from rdkit.Contrib.SA_Score import sascorer

    return sascorer.calculateScore(mol)


_CALCULATORS = {
    "mw": Descriptors.MolWt,
    "logp": Descriptors.MolLogP,
    "tpsa": Descriptors.TPSA,
    "hbd": Descriptors.NumHDonors,
    "hba": Descriptors.NumHAcceptors,
    "rotatable_bonds": Descriptors.NumRotatableBonds,
    "fraction_csp3": Descriptors.FractionCSP3,
    "sa_score": _sa_score,
    "qed": QED.qed,
}


class _Properties:
    def __init__(self, smiles):
        self.mol = Chem.MolFromSmiles(smiles)
        if self.mol is None or not self.mol.GetNumAtoms():
            raise ValueError(f"Invalid molecule for quality analysis: {smiles!r}")
        self.values = {}

    def get(self, name):
        if name not in self.values:
            try:
                if name == "pains_alerts":
                    matches = _catalog().GetMatches(self.mol)
                    value = tuple(sorted({match.GetDescription() for match in matches}))
                else:
                    value = _CALCULATORS[name](self.mol)
                    if type(value) not in (int, float) or not math.isfinite(value):
                        raise ValueError(f"invalid value {value!r}")
            except Exception as error:
                raise RuntimeError(f"RDKit failed to calculate {name}: {error}") from error
            self.values[name] = value
        return self.values[name]


@lru_cache(maxsize=1024)
def _properties(smiles):
    return _Properties(smiles)


def describe(smiles):
    """Return a fresh JSON-ready record, including PAINS A, B and C alerts."""
    props = _properties(smiles)
    return {**{name: props.get(name) for name in _CALCULATORS},
            "pains_alerts": list(props.get("pains_alerts"))}


def check_available():
    """Load descriptor resources before a run, including the SA fragment data."""
    describe("CCO")


def screen(smiles, config):
    """Return the first violation. Equality passes every numeric threshold."""
    for name in ("tpsa", "hbd", "hba", "rotatable_bonds", "pains", "sa_score", "qed"):
        if name == "pains":
            if config.exclude_pains:
                alerts = _properties(smiles).get("pains_alerts")
                if alerts:
                    return name, {"value": list(alerts), "limit": 0}
            continue
        limit = getattr(config, ("min_" if name == "qed" else "max_") + name)
        if limit is None:
            continue
        value = _properties(smiles).get(name)
        rejected = value < limit if name == "qed" else value > limit
        if rejected:
            return name, {"value": value, "limit": limit}
    return "", {}
