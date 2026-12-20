"""Post-run chemical diversity for the submitted populations, archive and shortlist."""
from hashlib import sha256
from heapq import nsmallest
from math import fsum

from rdkit import Chem, DataStructs
from src.core.structure import parse_structure
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold


_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
_SAMPLE_LIMIT = 512


def _sample(smiles):
    """Choose a bounded, order-independent subset without touching the search RNG."""
    if len(smiles) <= _SAMPLE_LIMIT:
        return sorted(smiles)
    return nsmallest(_SAMPLE_LIMIT, smiles,
                     key=lambda s: (sha256(s.encode("utf-8")).digest(), s))


def _internal_diversity(fingerprints):
    """Average over unordered, distinct pairs. Only one similarity row is materialized."""
    size = len(fingerprints)
    if size < 2:
        return None
    distances = (
        distance
        for i in range(1, size)
        for distance in DataStructs.BulkTanimotoSimilarity(
            fingerprints[i], fingerprints[:i], returnDistance=True)
    )
    return fsum(distances) / (size * (size - 1) // 2)


def analyze(report, *, aliases=None):
    """Measure unique canonical structures. The reference is the actual G0 population.

    Morgan similarity ignores chirality, whereas novelty uses exact isomeric identity.
    Diversity among cyclic structures counts distinct achiral Murcko scaffolds.
    Only pairwise internal diversity is sampled above the size limit.
    """
    generations = report.get("generations", [])
    archive = [c["smiles"] for c in report.get("candidates", [])]
    top = [c["smiles"] for c in report.get("top_molecules", [])]
    initial = next((g["molecules"] for g in generations if g["generation"] == 0), [])
    canonical, fingerprints, properties = {}, {}, {}

    def register(smiles):
        if smiles not in canonical:
            mol = parse_structure(smiles)
            if mol is None or not mol.GetNumAtoms():
                raise ValueError(f"Invalid candidate for diversity analysis: {smiles!r}")
            key = Chem.MolToSmiles(mol, isomericSmiles=True)
            canonical[smiles] = key
            if key not in fingerprints:
                fingerprints[key] = _MORGAN.GetFingerprint(mol)
                scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
                properties[key] = {"scaffold": scaffold or None}
        return canonical[smiles]

    seeds = {register(s) for s in initial}
    seed_fps = [fingerprints[s] for s in sorted(seeds)]

    def summarize(smiles):
        keys = {register(s) for s in smiles}
        size = len(keys)
        sample = _sample(keys)
        scaffolds = set()
        cyclic_count = 0
        for key in keys:
            row = properties[key]
            if row["scaffold"] is not None:
                cyclic_count += 1
                scaffolds.add(row["scaffold"])
            if "novel" not in row:
                row["novel"] = key not in seeds if seeds else None
                if key in seeds:
                    row["max_seed_similarity"] = 1.0
                elif seeds:
                    row["max_seed_similarity"] = max(
                        DataStructs.BulkTanimotoSimilarity(fingerprints[key], seed_fps))
                else:
                    row["max_seed_similarity"] = None
        return {
            "size": size,
            "internal_diversity": _internal_diversity([fingerprints[s] for s in sample]),
            "diversity_sample_size": len(sample),
            "cyclic_count": cyclic_count,
            "scaffold_count": len(scaffolds),
            "scaffold_diversity": len(scaffolds) / cyclic_count if cyclic_count else None,
            "mean_seed_similarity": (fsum(properties[s]["max_seed_similarity"] for s in keys)
                                     / size if size and seeds else None),
            "novelty": len(keys - seeds) / size if size and seeds else None,
        }

    summaries = [{"generation": g["generation"], **summarize(g["molecules"])} for g in generations]
    archive_summary = summarize(archive)
    top_summary = summarize(top)
    if aliases is not None:
        aliases.update(canonical)
    return {
        "generations": summaries,
        "archive": archive_summary,
        "top": top_summary,
        "molecules": {s: properties[key] for s, key in canonical.items()},
    }
