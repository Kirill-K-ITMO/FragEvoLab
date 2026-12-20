"""Reconstruct run metrics from immutable generation snapshots and attempt logs."""
from collections import Counter
from math import isfinite
from statistics import mean


def _evaluation_curve(generations):
    """Keep the first result for each canonical structure, including failures."""
    seen = set()
    leaders = []
    for generation in generations:
        # Molecules record submission order. JSON keys may be sorted on disk.
        for smiles in generation["molecules"]:
            if smiles in seen:
                continue
            seen.add(smiles)
            score = generation["results"].get(smiles, {}).get("score") or {}
            value = score.get("fitness")
            complete = (score.get("complete") is True
                        and type(value) in (float, int) and isfinite(value))
            feasible = complete and score.get("feasible") is True
            if feasible:
                leaders.append(value)
                leaders.sort(reverse=True)
                del leaders[10:]
            yield {
                "evaluation": len(seen),
                "generation": generation["generation"],
                "smiles": smiles,
                "complete": complete,
                "feasible": feasible,
                "fitness": value if complete else None,
                "best_fitness": leaders[0] if leaders else None,
                "mean_top10": mean(leaders) if len(leaders) == 10 else None,
            }


def _attempt_statistics(attempts):
    """Separate individual operator calls from final outcomes of whole attempts."""
    operators = {}
    statuses, seeds = Counter(), Counter()
    for attempt in attempts:
        status = attempt["status"]
        if attempt["generation"] == 0:
            seeds[status] += 1
            continue
        statuses[status] += 1
        events = attempt.get("events", [])
        involved = set()
        for event in events:
            name = event["operator"]
            if name not in operators:
                operators[name] = {
                    "calls": 0, "products": 0, "attempts": 0, "accepted": 0,
                    "evaluated": 0, "improved": 0, "rejection_reasons": Counter(),
                    "failure_reasons": Counter(),
                }
            stats = operators[name]
            stats["calls"] += 1
            if event["status"] == "product":
                stats["products"] += 1
            else:
                stats["failure_reasons"][event.get("reason") or event["status"]] += 1
            if name not in involved:
                involved.add(name)
                stats["attempts"] += 1
                if status == "valid":
                    stats["accepted"] += 1
                else:
                    stats["rejection_reasons"][status] += 1
            # A chain's reward cannot be attributed to an individual step.
            reward = event.get("chain_reward")
            if len(events) == 1 and status == "valid" and reward is not None:
                stats["evaluated"] += 1
                stats["improved"] += int(reward > 0)
    return {
        "seed_statuses": dict(seeds),
        "attempt_statuses": dict(statuses),
        "rejection_reasons": {k: v for k, v in statuses.items() if k != "valid"},
        "operator_statistics": operators,
    }


def summarize(report):
    """Return a discrete, interval-normalized top-10 AUC in fitness units.

    At each evaluation, use the ten highest finite, complete and feasible first
    scores obtained so far. Average those means from the first full top ten
    through the final evaluation, inclusive. There is no zero padding or clipping.
    Before the tenth eligible molecule both mean_top10 and AUC are undefined.
    """
    curve = list(_evaluation_curve(report["generations"]))
    last = curve[-1] if curve else {}
    start = next((p["evaluation"] for p in curve if p["mean_top10"] is not None), None)
    return {
        "evaluations": len(curve),
        "complete_evaluations": sum(p["complete"] for p in curve),
        "feasible_evaluations": sum(p["feasible"] for p in curve),
        "best_fitness": last.get("best_fitness"),
        "mean_top10": last.get("mean_top10"),
        "auc_top10": mean(p["mean_top10"] for p in curve
                          if p["mean_top10"] is not None) if start is not None else None,
        "auc_start_evaluation": start,
        "curve": curve,
        **_attempt_statistics(report.get("attempts", [])),
    }
