"""Evolution CLI: python -m src.evolution.cli --help"""
import argparse
import json
from pathlib import Path
from src.evolution.series import parse_series, run_series
from src.evolution.engine import EvolutionaryGenerator
from src.docking.vina import AutoDockVina
from src.docking.affinity import AffinityCalculator

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project",type=Path,default=Path.cwd())
    p.add_argument("--config",type=Path,required=True,
                   help="Evolution JSON, optionally including replicates and a list of integer seeds")
    p.add_argument("--seeds",type=Path,help="Input ligand CSV, shared by every replicate")
    p.add_argument("--resume",type=Path)
    p.add_argument("--engine", choices=("vina", "quickvina2"), help="Override docking_engine in the settings")
    p.add_argument("--vina", "--executable", dest="vina", default=None, help="Selected engine executable")
    p.add_argument("--cpu",type=int,default=None,help="Maximum Vina threads per job")
    p.add_argument("--cpu-budget",type=int,default=None,help="Total Vina thread budget for this application/project")
    p.add_argument("--timeout",type=float,default=3600)
    args = p.parse_args()
    if not args.resume and not args.seeds: p.error("--seeds is required for a new run")
    try:
        settings = json.loads(args.config.read_text(encoding="utf-8-sig"))
        if args.engine:
            settings["docking_engine"] = args.engine
        config, seeds = parse_series(settings, resume=args.resume)
    except (OSError, ValueError, TypeError) as error:
        p.error(str(error))
    try:
        docker = AutoDockVina(args.project,engine=config.docking_engine,vina_executable=args.vina,cpu=args.cpu,cpu_budget=args.cpu_budget,seed=config.seed,timeout=args.timeout)
    except (OSError, ValueError, RuntimeError) as error:
        p.error(str(error))
    from src.core.preflight import check_run, display
    readiness = check_run(args.project, config=config, seeds=args.seeds, resume=args.resume,
                          docker=docker, replicate_seeds=seeds)
    display(readiness)
    if not readiness.ready:
        raise SystemExit(1)
    if len(seeds) > 1:
        report = run_series(args.project, args.seeds, docker, AffinityCalculator(), config, seeds)
        keys = ("completed", "failed_runs", "json_report", "csv_report")
        failed = report["failed_runs"]
    else:
        report = EvolutionaryGenerator(args.project).run_evolution(
            args.seeds, docker, AffinityCalculator(), config=config, resume_from=args.resume)
        keys = ("stop_reason", "json_report", "checkpoint")
        failed = int(report["benchmark"]["complete_evaluations"] == 0)
    print(json.dumps({k:report[k] for k in keys},indent=2))
    if failed:
        p.exit(1, f"{failed} run(s) produced no complete evaluations. Inspect the generation logs.\n")

if __name__ == "__main__": main()
