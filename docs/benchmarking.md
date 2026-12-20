# Benchmarking in FragEvoLab 3.2.0

Use the menu to import [the example](../examples/benchmark.json) or run these commands from the project root with the Python environment activated and Vina on PATH.

```sh
python main.py --check --config examples/benchmark.json --seeds data/ligands.csv
python -m src.evolution.cli --project . --config examples/benchmark.json --seeds data/ligands.csv --cpu 1 --cpu-budget 1
```

The short example checks the workflow. It uses two runs and at most 12 unique structures per run. It does not reproduce the manuscript experiment.

## What consumes the budget?

`max_evaluations` is a positive integer or null (default, unlimited). Each unique canonical structure submitted for preparation and evaluation against the receptor panel costs one unit, including G0, cache hits, failed preparations and incomplete docking. Rejected proposals and repeated elites cost zero. Count actual Vina calls separately with `total_dockings`. A panel with multiple receptors can cost several Vina calls per evaluation.

If needed, the seeded G0 sample is capped by both the population size and the remaining budget. The generator stops accepting new structures before dispatching work beyond the limit. The final population may be partial. Its unused slots appear as `budget_skipped`, separate from failed slots. The stop reason is `evaluation_limit`. Generation limits or search exhaustion may end a run earlier.

## Controls and replicates

The default `fitness` mode preserves ranked parent selection. In `random` mode eligible candidates are shuffled before similarity filtering. Mandatory target thresholds still apply. Elites and both adaptation mechanisms are disabled. The report records these effective settings. Final ranking still uses fitness. This control retains the original generation operators and chemical constraints.

CLI and menu settings accept `replicates` and an optional list of distinct integer `seeds` in 1..2147483647. When both fields are supplied their lengths must agree. A list alone determines the run count. Without a list, successive seeds start at `seed` (default 42). The command-line `--seeds` option always points to the ligand CSV. Each run changes the evolution and Vina seed together. The separate preparation seed stays fixed. Remove fixed seeds from receptor boxes for series. When G0 is subsampled, changing the run seed can also change the initial population. Use the same seed list across methods.

Runs execute sequentially with independent state and a shared calculation cache. Each gets a directory under `output/evolutionary/<run_id>/`. Series with two or more runs also write `series_<id>/summary.csv` and `summary.json` after each completed run. The JSON includes means, medians, sample standard deviations and counts of defined values. Compare wall time only under comparable cache conditions. To resume, save the individual checkpoint's `config` object as a standalone JSON file and use it with `--resume`. You may extend generations, but the evaluation budget stays fixed. Fingerprint checks prevent resuming a 3.1.4 checkpoint with modified code.

## Reading the results

The JSON report's `benchmark.curve` follows first submission order, including failed evaluations. The archive top ten uses complete, feasible first results only. Re-evaluating an elite updates its current population entry while preserving its original archive score. Mutation rewards compare the child with the parent as selected in the preceding generation. The final list of selected parents may have additional similarity constraints. If a receptor name conflicts with a metadata column in candidates.csv, every receptor column uses an `energy:` prefix.

`mean_top10` and `auc_top10` are null until ten eligible candidates exist. AUC is the arithmetic mean of the running top-ten means from `auc_start_evaluation` through the final evaluation, inclusive, in fitness units. No zero padding or clipping is applied. If defined AUC intervals differ, the summary retains the individual values and reports `different_evaluation_intervals` with null aggregate statistics. Recompute means on a common interval from the saved curves before comparing such runs.

`completed` counts finished runs, including those with no complete evaluations. These are flagged in `failed_runs` and cause a nonzero CLI exit after the reports are written. A run with complete scores that all miss mandatory thresholds is distinct from a technical failure. Match receptor filename case exactly and keep the Vina seed consistent with the evolution seed.

Checkpoint schema 2 checks the saved state using SHA-256. Resume requires the same implementation and environment. Older archives can still be rescored offline. Choose new filenames ending in `.json` for offline rescoring and `.zip` for exports. Existing files are protected.

Generation timing uses elapsed seconds. Evaluation includes preparation and docking. The attempt log separates seed sampling from offspring outcomes. Operator calls count individual steps. A chain contributes at most one attempt per distinct operator, and individual improvement counts require a single-step comparison. For accepted fragment events, the first `source_counts[key]` entries in `fragments.records[key].sources` identify possible sources at generation time. They do not establish a unique parent for assembly.
