"""Serial replicates. Each run has its own evolution state and checkpoint."""
import csv
import io
import statistics
import uuid
from dataclasses import replace
from pathlib import Path
from time import perf_counter

from src.core.calculation_cache import atomic_json, atomic_write
from src.evolution.config import EvolutionConfig
from src.evolution.engine import EvolutionaryGenerator


_MAX_SEED = 2_147_483_647
_METRICS = ("evaluations", "best_fitness", "mean_top10", "auc_top10",
            "total_dockings", "cache_hits", "elapsed_seconds", "quality_rejections",
            "archive_internal_diversity", "archive_scaffold_diversity", "archive_novelty_vs_input",
            "archive_median_qed", "archive_median_sa_score", "archive_pains_flagged")


def _validate_seeds(seeds):
    if isinstance(seeds, range):
        if not seeds or min(seeds[0], seeds[-1]) < 1 or max(seeds[0], seeds[-1]) > _MAX_SEED:
            raise ValueError(f"Replicate seeds must be in 1..{_MAX_SEED}")
        return
    if not isinstance(seeds, list) or not seeds:
        raise ValueError("seeds must be a nonempty list")
    if any(type(s) is not int or not 1 <= s <= _MAX_SEED for s in seeds):
        raise ValueError(f"Replicate seeds must be integers in 1..{_MAX_SEED}")
    if len(set(seeds)) != len(seeds):
        raise ValueError("Replicate seeds must be distinct")


def parse_series(values, *, resume=None):
    """Split series settings from the first run's validated checkpoint config."""
    if not isinstance(values, dict):
        raise ValueError("Evolution settings must be a JSON object")
    options = dict(values)
    if "seeds" in options:
        seeds = options.pop("seeds")
        _validate_seeds(seeds)
        default_count = len(seeds)
    else:
        seeds = None
        default_count = 1
    count = options.pop("replicates", default_count)
    if type(count) is not int or count < 1:
        raise ValueError("replicates must be a positive integer")
    if resume is not None and count != 1:
        raise ValueError("Resume one checkpoint at a time using its individual seed and settings")
    config = EvolutionConfig.from_dict(options)
    if seeds is None:
        if config.seed + count - 1 > _MAX_SEED:
            raise ValueError(f"Generated replicate seeds exceed {_MAX_SEED}")
        seeds = range(config.seed, config.seed + count)
    elif len(seeds) != count:
        raise ValueError("replicates must equal the number of seeds")
    return replace(config, seed=seeds[0]), seeds


def validate_series_docking(config, docker, seeds):
    """The Vina adapter gives receptor-specific seeds priority over its own."""
    if len(seeds) > 1:
        for protein in config.proteins:
            path = docker.get_config(protein)
            if path is None:
                raise ValueError(f"Missing configuration for {protein}")
            if "seed" in docker.parse_config(path):
                raise ValueError(f"Remove the fixed seed in {path} before running replicates")


def _statistics(rows):
    summary = {}
    for metric in _METRICS:
        values = [row[metric] for row in rows if row.get(metric) is not None]
        if metric == "auc_top10":
            intervals = {(row["auc_start_evaluation"], row["evaluations"])
                         for row in rows if row[metric] is not None}
            if len(intervals) > 1:
                summary[metric] = dict(count=len(values), mean=None, median=None, sample_sd=None,
                                       reason="different_evaluation_intervals")
                continue
        summary[metric] = {
            "count": len(values),
            "mean": statistics.fmean(values) if values else None,
            "median": statistics.median(values) if values else None,
            "sample_sd": statistics.stdev(values) if len(values) > 1 else None,
        }
    return summary


def _save_summary(directory, rows, requested):
    summary = {
        "replicates": requested,
        "completed": len(rows),
        "failed_runs": sum(row["complete_evaluations"] == 0 for row in rows),
        "runs": rows,
        "statistics": _statistics(rows),
        "json_report": str(directory / "summary.json"),
        "csv_report": str(directory / "summary.csv"),
    }
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    atomic_write(Path(summary["csv_report"]), buffer.getvalue().encode("utf-8"))
    atomic_json(Path(summary["json_report"]), summary)
    return summary


def run_series(project_root, initial_csv, docker, calculator, config, seeds):
    """Run sequentially within the existing CPU budget, retaining only summary rows."""
    _validate_seeds(seeds)
    validate_series_docking(config, docker, seeds)
    directory = Path(project_root).resolve() / "output" / "evolutionary" / f"series_{uuid.uuid4().hex}"
    rows = []
    original_seed = docker.seed
    try:
        for index, seed in enumerate(seeds, 1):
            docker.seed = seed
            start = perf_counter()
            report = EvolutionaryGenerator(project_root).run_evolution(
                initial_csv, docker, calculator, config=replace(config, seed=seed))
            quality = report.get("quality", {})
            archive = quality.get("archive", {})
            distributions = archive.get("distributions", {})
            diversity = report.get("diversity", {}).get("archive", {})
            rows.append({
                "replicate": index, "seed": seed, "elapsed_seconds": perf_counter() - start,
                "docking_engine": config.docking_engine,
                "engine_version": report.get("engine", {}).get("version"),
                "quality_rejections": sum(quality.get("rejections", {}).values()),
                "archive_internal_diversity": diversity.get("internal_diversity"),
                "archive_scaffold_diversity": diversity.get("scaffold_diversity"),
                "archive_novelty_vs_input": archive.get("novelty_vs_input"),
                "archive_median_qed": distributions.get("qed", {}).get("median"),
                "archive_median_sa_score": distributions.get("sa_score", {}).get("median"),
                "archive_pains_flagged": archive.get("pains_flagged"),
                "auc_start_evaluation": report["benchmark"].get("auc_start_evaluation"),
                "complete_evaluations": report["benchmark"]["complete_evaluations"],
                "feasible_evaluations": report["benchmark"]["feasible_evaluations"],
                **{key: report[key] for key in ("run_id", "stop_reason", "total_dockings",
                                                "cache_hits", "json_report", "html_report", "checkpoint")},
                **{key: report["benchmark"][key] for key in
                   ("evaluations", "best_fitness", "mean_top10", "auc_top10")},
            })
            del report
            summary = _save_summary(directory, rows, len(seeds))
    finally:
        docker.seed = original_seed
    return summary
