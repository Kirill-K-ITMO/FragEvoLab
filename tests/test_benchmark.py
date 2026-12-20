import json

from math import isclose

from src.evolution.benchmark import summarize


def _result(value, *, complete=True, feasible=True):
    return {"score": {"fitness": value, "complete": complete, "feasible": feasible}}


def test_auc_uses_first_results_in_submission_order_and_retains_negative_scores():
    initial = {str(i): _result(-i) for i in range(1, 11)}
    initial["failed"] = _result(50, complete=False)
    history = [
        {"generation": 0, "molecules": ["failed", *map(str, range(1, 11))],
         "results": initial},
        {"generation": 1, "molecules": ["1", "failed", "infeasible", "new"],
         "results": {"1": _result(100), "failed": _result(99),
                     "infeasible": _result(77, feasible=False), "new": _result(0)}},
    ]
    report = {"generations": history, "candidates": [{"smiles": "1", **_result(100)}]}
    metrics = summarize(json.loads(json.dumps(report, sort_keys=True)))
    assert metrics["evaluations"] == 13
    assert metrics["complete_evaluations"] == 12
    assert metrics["feasible_evaluations"] == 11
    assert metrics["curve"][0]["best_fitness"] is None
    assert metrics["curve"][2]["smiles"] == "2"
    assert metrics["curve"][9]["mean_top10"] is None
    assert metrics["auc_start_evaluation"] == 11
    assert metrics["best_fitness"] == 0
    assert metrics["mean_top10"] == -4.5
    assert isclose(metrics["auc_top10"], (-5.5 - 5.5 - 4.5) / 3)
    assert summarize({"generations": history[:1]})["auc_top10"] == -5.5


def test_missing_invalid_or_ineligible_scores_never_create_a_top_ten():
    values = [None, float("nan"), float("inf"), True, "1"] + [-1] * 9
    results = {str(i): _result(value) for i, value in enumerate(values)}
    metrics = summarize({"generations": [
        {"generation": 0, "molecules": [*results, "missing"], "results": results}
    ]})
    assert metrics["evaluations"] == 15
    assert metrics["complete_evaluations"] == 9
    assert metrics["best_fitness"] == -1
    assert metrics["mean_top10"] is metrics["auc_top10"] is None
    assert metrics["auc_start_evaluation"] is None
    json.dumps(metrics, allow_nan=False)


def test_attempt_statistics_keep_chains_separate_from_individual_operator_rewards():
    step = {"operator": "add_atom", "status": "product", "chain_reward": 1.0}
    failed = {"operator": "remove_atom", "status": "no_product",
              "reason": "no_eligible_site"}
    attempts = [
        {"generation": 0, "status": "duplicate"},
        {"generation": 1, "status": "valid", "events": [step, step]},
        {"generation": 1, "status": "valid", "events": [step]},
        {"generation": 2, "status": "no_product", "events": [step, failed]},
    ]
    metrics = summarize({"generations": [], "attempts": attempts})
    assert metrics["seed_statuses"] == {"duplicate": 1}
    assert metrics["attempt_statuses"] == {"valid": 2, "no_product": 1}
    assert metrics["rejection_reasons"] == {"no_product": 1}
    assert metrics["operator_statistics"]["add_atom"] == {
        "calls": 4, "products": 4, "attempts": 3, "accepted": 2,
        "evaluated": 1, "improved": 1, "failure_reasons": {},
        "rejection_reasons": {"no_product": 1},
    }
    remove = metrics["operator_statistics"]["remove_atom"]
    assert remove["failure_reasons"] == {"no_eligible_site": 1}
    assert remove["products"] == 0
    assert json.loads(json.dumps(metrics, allow_nan=False)) == metrics
