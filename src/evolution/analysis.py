"""Post-run chemical analysis. Never used to rank candidates or choose parents."""
import csv
import json
from collections import Counter
from statistics import quantiles

from rdkit import rdBase

from .diversity import analyze
from .quality import describe
from src.core.structure import canonical_structure


NUMERIC = ("mw", "logp", "tpsa", "hbd", "hba", "rotatable_bonds", "fraction_csp3",
           "sa_score", "qed", "max_seed_similarity")
COLUMNS = (*NUMERIC, "pains_alerts", "scaffold", "novel", "novel_vs_input")


def _summarize(smiles, properties):
    rows = [properties[s] for s in smiles]
    distributions = {}
    for name in NUMERIC:
        values = [row[name] for row in rows if row[name] is not None]
        if not values:
            continue
        quartiles = quantiles(values, n=4, method="inclusive") if len(values) > 1 else values * 3
        distributions[name] = dict(min=min(values), q1=quartiles[0], median=quartiles[1],
                                   q3=quartiles[2], max=max(values))
    return {
        "size": len(rows),
        "pains_flagged": sum(bool(r["pains_alerts"]) for r in rows),
        "novelty_vs_input": sum(r["novel_vs_input"] for r in rows)/len(rows) if rows else None,
        "distributions": distributions,
    }


def add_analysis(report):
    aliases = {}
    diversity = analyze(report, aliases=aliases)

    def keys(smiles):
        return dict.fromkeys(aliases[s] for s in smiles)

    identities = diversity.pop("molecules")
    # G0 may contain a small seeded sample of the valid input library.
    inputs = {aliases.get(a["product"]) or canonical_structure(a["product"]) for a in report["attempts"]
              if a["generation"] == 0 and a["status"] in ("valid", "not_sampled")}
    inputs.update(keys(report["generations"][0]["molecules"]))
    identities = {aliases[s]:row for s,row in identities.items()}
    properties = {s:{**describe(s), **row, "novel_vs_input":s not in inputs}
                  for s,row in identities.items()}
    rejections = Counter(a["status"] for a in report["attempts"] if "filter" in a)
    report["diversity"] = diversity
    report["quality"] = {
        "rdkit_version": rdBase.rdkitVersion,
        "eligible_input_size": len(inputs),
        "molecules": properties,
        "rejections": dict(rejections),
        "generations": [{"generation":g["generation"], **_summarize(keys(g["molecules"]), properties)}
                        for g in report["generations"]],
        "archive": _summarize(keys(c["smiles"] for c in report["candidates"]), properties),
        "top": _summarize(keys(c["smiles"] for c in report["top_molecules"]), properties),
    }


def write_candidates(report, path, proteins):
    metadata = ["smiles", "generation", "origin", "parent", "fitness", "feasible"]
    prefix = "energy:" if set(proteins).intersection(metadata + list(COLUMNS)) else ""
    fields = metadata + [prefix+p for p in proteins] + list(COLUMNS)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        for candidate in report["candidates"]:
            index = report["quality"]["molecules"]
            props = index.get(candidate["smiles"]) or index[canonical_structure(candidate["smiles"])]
            writer.writerow({
                **{k:candidate[k] for k in ("smiles", "generation", "origin", "parent")},
                "fitness":candidate["score"].get("fitness"),
                "feasible":candidate["score"].get("feasible"),
                **{prefix+k:v for k,v in candidate["energies"].items()},
                **props, "pains_alerts":json.dumps(props["pains_alerts"]),
            })
