# Docking engines in FragEvoLab 3.4.0

The default is AutoDock Vina 1.2.x. QuickVina 2 is an optional external executable. Get the [QuickVina 2.1 Linux build](https://github.com/QVina/qvina/blob/f4bb3b1073a0d50bb2f1fdd14d38594f937602ee/bin/qvina2.1) or follow the [upstream compilation guide](https://qvina.github.io/compilingQvina2.html). No executable is included in the source distribution. The upstream qvina2.1 binary is Linux x86-64 ELF, SHA-256 `bc1f908869181d17b48c9a9b4c2a28cce5264ccf3053e15bce32bb5baf83b43d`. On Windows use a compatible native binary or run the entire application inside Linux. A Linux executable cannot be run directly by the Windows adapter.

## Selection

* Menu 27 sets the ordinary docking engine and saves its executable path. The path keys in app_settings.json are `vina_executable` and `quickvina2_executable`. Both engines can coexist.
* For evolution, select `docking_engine` in the evolution settings editor or set the JSON field to `"vina"` or `"quickvina2"`. Omission keeps Vina. This setting is independent of ordinary docking.
* The command-line override `--engine` takes precedence for that run. Use `--executable` (alias `--vina`) to supply the selected binary. Reuse the same settings, binary and CPU configuration for resume.

Example on Linux with the two receptor files in the distribution and a locally installed QuickVina 2.1 executable

```sh
python -m src.evolution.cli --project . --config examples/chemical_quality.json --seeds data/ligands.csv --engine quickvina2 --executable ./tools/qvina2.1 --cpu 1 --cpu-budget 2
```

The adapter checks the executable's version before computing. Use a build identifying itself as QuickVina 2.x. The legacy qvina02 identifies itself as AutoDock Vina 1.1.2 and is unsupported. QuickVina-W is a different program. No automatic fallback occurs.

Use the six box keys center_x/y/z and size_x/y/z. QuickVina 2 accepts cpu, seed, exhaustiveness, num_modes and energy_range. The adapter omits the Vina-specific scoring flag and rejects Vinardo, max_evals, verbosity, min_rmsd and spacing for QuickVina. Use an evolution seed matching any explicit receptor seed. For series remove all receptor seed overrides.

## Paired check

Use a directory containing one prepared ligand per PDBQT file. The box file for this comparison must contain only the six box coordinates and sizes. Choose a new JSON filename.

```sh
python -m scripts.compare_engines --vina vina --quickvina2 ./tools/qvina2.1 --ligands-dir prepared_panel --receptor data/proteins/JAK1_3EYG.pdbqt --box data/configs/JAK1_3EYG.txt --seed 42 --cpu 1 --exhaustiveness 4 --top-k 10 --output comparison.json
```

Both engines re-evaluate the same input bytes, bypassing cache reads. Timings include wrapper and file I/O. Report failures separately. Spearman correlation uses paired successes with average ranks for ties. Top-k overlap breaks ties by filename and uses the smaller of k and the paired sample size. An overlap of 1 is automatic if k spans the whole paired panel. Correlation is undefined for a constant ranking. A single timing run does not establish a general speed advantage.
