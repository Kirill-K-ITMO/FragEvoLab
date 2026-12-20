"""Compare Vina and QuickVina 2 on prepared PDBQT files in an isolated project.

Timings cover each forced wrapper call, including I/O. Medians use successful
calls. Rankings use only paired successes, with lower affinities ranked first.
"""
import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median
from time import perf_counter

from scipy.stats import spearmanr

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.core.calculation_cache import digest
from src.docking.vina import AutoDockVina


def agreement(vina, quickvina2, k):
    """Compare filename-to-affinity mappings, breaking top-k ties by filename."""
    common = sorted(vina.keys() & quickvina2.keys())
    x = [vina[name] for name in common]
    y = [quickvina2[name] for name in common]
    rho = None
    if len(set(x)) > 1 and len(set(y)) > 1:
        rho = float(spearmanr(x, y).statistic)
    limit = min(k, len(common))
    first = sorted(common, key=vina.get)[:limit]
    second = sorted(common, key=quickvina2.get)[:limit]
    shared = sorted(set(first) & set(second))
    return {
        'common_successes': len(common), 'spearman': rho,
        'top_k': k, 'effective_k': limit, 'vina_top': first, 'quickvina2_top': second,
        'intersection': shared, 'overlap_count': len(shared),
        'overlap_fraction': len(shared) / limit if limit else None,
    }


def measure(engine, ligand, receptor, box, exhaustiveness):
    start = perf_counter()
    try:
        result = engine.run_single_docking(ligand, receptor, box,
                                           exhaustiveness=exhaustiveness, force=True)
        if result is None:
            errors = engine.stats['errors']
            raise RuntimeError(errors[-1][-1] if errors else 'Docking failed')
        score = float(result['affinity'])
        if not math.isfinite(score):
            raise ValueError('Non-finite affinity')
        error = None
    except Exception as exc:
        score, error = None, str(exc) or type(exc).__name__
    return {'affinity': score, 'error': error, 'seconds': perf_counter() - start}


def compare(args, files, root):
    receptor = root / 'receptor.pdbqt'
    box = root / 'box.txt'
    shutil.copyfile(args.receptor, receptor)
    shutil.copyfile(args.box, box)
    engines = {
        name: AutoDockVina(root, engine=name, vina_executable=executable,
                           cpu=args.cpu, cpu_budget=args.cpu, seed=args.seed, timeout=args.timeout)
        for name, executable in [('vina', args.vina), ('quickvina2', args.quickvina2)]
    }
    # Keep engine-specific flags and seed/CPU overrides out of the box file.
    params = engines['vina'].parse_config(box)
    required = {f'{field}_{axis}' for field in ('center', 'size') for axis in 'xyz'}
    if params.keys() != required:
        raise ValueError('Box must contain only center_x/y/z and size_x/y/z')
    for key, value in params.items():
        if not math.isfinite(float(value)) or (key.startswith('size') and float(value) <= 0):
            raise ValueError(f'Invalid box value for {key}')

    inputs = root / 'ligands'
    inputs.mkdir()
    rows = []
    for source in files:
        ligand = inputs / source.name
        shutil.copyfile(source, ligand)
        row = {'ligand': source.name, 'ligand_sha256': digest(ligand.read_bytes())}
        for name, engine in engines.items():
            row[name] = measure(engine, ligand, receptor, box, args.exhaustiveness)
        rows.append(row)

    summaries, scores = {}, {}
    for name, engine in engines.items():
        successful = [row for row in rows if row[name]['error'] is None]
        scores[name] = {row['ligand']: row[name]['affinity'] for row in successful}
        summaries[name] = {
            'executable': str(engine.vina_executable), 'version': engine.vina_version,
            'executable_sha256': engine.engine_sha,
            'cpu': engine.cpu, 'successful': len(successful), 'failed': len(rows) - len(successful),
            'median_seconds': median(row[name]['seconds'] for row in successful) if successful else None,
        }
    return {
        'receptor': str(args.receptor.resolve()), 'ligands_dir': str(args.ligands_dir.resolve()),
        'receptor_sha256': digest(receptor.read_bytes()), 'box_sha256': digest(box.read_bytes()),
        'box': params, 'seed': args.seed, 'requested_cpu': args.cpu,
        'exhaustiveness': args.exhaustiveness, 'timeout_seconds': args.timeout,
        'engines': summaries, 'results': rows,
        'agreement': agreement(scores['vina'], scores['quickvina2'], args.top_k),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--vina', required=True, help='Vina executable path or command')
    parser.add_argument('--quickvina2', required=True, help='QuickVina 2 executable path or command')
    parser.add_argument('--ligands-dir', type=Path, required=True)
    parser.add_argument('--receptor', type=Path, required=True)
    parser.add_argument('--box', type=Path, required=True, help='Only center_x/y/z and size_x/y/z')
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--cpu', type=int, default=1)
    parser.add_argument('--exhaustiveness', type=int, default=8)
    parser.add_argument('--timeout', type=float, default=3600)
    parser.add_argument('--top-k', type=int, default=10, help='Break ties by filename')
    parser.add_argument('--output', type=Path, default=Path('engine_comparison.json'))
    args = parser.parse_args(argv)
    try:
        if args.output.exists() or args.output.is_symlink():
            raise ValueError(f'Refusing to overwrite {args.output}')
        if not args.seed or not -(2**31) <= args.seed < 2**31:
            raise ValueError('Seed must be a nonzero signed 32-bit integer')
        if min(args.cpu, args.exhaustiveness, args.top_k) < 1 or not 0 < args.timeout < math.inf:
            raise ValueError('CPU, exhaustiveness, top-k and timeout must be positive and finite')
        if not args.receptor.is_file() or args.receptor.suffix.lower() != '.pdbqt':
            raise ValueError('An existing PDBQT receptor is required')
        files = sorted((p for p in args.ligands_dir.iterdir()
                        if p.is_file() and p.suffix.lower() == '.pdbqt'
                        and not p.samefile(args.receptor)), key=lambda p: p.name)
        if not files:
            raise ValueError('No ligand PDBQT files found')
        with tempfile.TemporaryDirectory(prefix='fragevolab-compare-') as directory:
            report = compare(args, files, Path(directory))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open('x', encoding='utf-8') as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        parser.error(str(error))
    return int(any(summary['failed'] for summary in report['engines'].values()))


if __name__ == '__main__':
    raise SystemExit(main())
