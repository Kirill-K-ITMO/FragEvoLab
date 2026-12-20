# Chemical quality and structural diversity

The [example](../examples/chemical_quality.json) demonstrates seven independent filters. These illustrative settings are not validated criteria for drug design. Omit a numeric setting or set it to null to disable it. All seven filters are off by default. Reports include descriptors even when the filters are off.

| Setting | Accepted values | Pass condition |
|---|---|---|
| max_tpsa | Number ≥ 0 | RDKit topological polar surface area in Å² ≤ limit |
| max_hbd | Integer ≥ 0 | Hydrogen bond donor count ≤ limit |
| max_hba | Integer ≥ 0 | Hydrogen bond acceptor count ≤ limit |
| max_rotatable_bonds | Integer ≥ 0 | RDKit rotatable bond count ≤ limit |
| exclude_pains | Boolean | When true, no RDKit PAINS A/B/C matches |
| max_sa_score | 1 to 10 | RDKit Contrib SA Score ≤ limit |
| min_qed | 0 to 1 | RDKit QED ≥ limit |

After basic structural and property checks, the first failed condition in this table stops the attempt before preparation and docking. The same rules apply to G0, mutations, assembly and elites. The attempt log records the value or matched alert names and limit. Rejections do not consume the evaluation budget. Repeated proposals can contribute multiple rejections. An unavailable descriptor resource blocks the run. PAINS alerts flag possible interference. SA Score estimates synthetic difficulty. Neither establishes experimental behavior or a synthetic route.

The CSV lists descriptors per submitted structure. PAINS alerts are a JSON array. The JSON report includes distributions and counts for each generation, the archive and the final ranked shortlist. HTML displays medians and inclusive quartiles. The archive includes technical failures. The shortlist requires complete and feasible scores.

Internal diversity averages 1 minus the Tanimoto coefficient over distinct unordered pairs of unique structures using radius-2, 2048-bit Morgan fingerprints without chirality. Above 512 structures, this metric uses the 512 smallest SHA-256 hashes of canonical SMILES. All other statistics use the full group. Scaffold diversity divides distinct achiral Bemis–Murcko scaffolds by the number of cyclic structures. Undefined metrics are null.

Nearest-seed similarity uses the actual G0. Novelty uses exact canonical isomeric identity. The CSV distinguishes novelty relative to selected G0 (novel) and to all eligible inputs including unsampled rows (novel_vs_input). The latter avoids counting an unsampled input as new. Neither measures novelty against an external database.

Use the same code, dependencies, engine and filter settings when resuming. Old checkpoints are available for offline rescoring only.
