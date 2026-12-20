"""One evaluator for selection and matched parent-child rewards."""
from dataclasses import dataclass, asdict
import math

@dataclass
class Score:
    complete: bool
    feasible: bool
    fitness: float | None = None
    target_utility: float | None = None
    off_penalty: float | None = None
    reason: str = ""

    def to_dict(self): return asdict(self)

class FitnessEvaluator:
    def __init__(self, config):
        self.config = config.validate()

    def evaluate(self, energies):
        c = self.config
        if any(p not in energies or isinstance(energies[p], bool) or not isinstance(energies[p], (int,float)) or not math.isfinite(energies[p]) for p in c.proteins):
            return Score(False, False, reason="incomplete_docking")
        feasible = all(p.threshold is None or energies[p.name] <= p.threshold for p in c.targets)
        terms = [(-(energies[p.name]-p.offset)/p.scale, p.weight) for p in c.targets if p.weight > 0]
        if c.target_aggregation == "worst":
            utility = min(v for v,w in terms)
        else:
            scale = max(w for _,w in terms)
            denominator = math.fsum(w/scale for _,w in terms)
            utility = sum(v*((w/scale)/denominator) for v,w in terms)
        penalty = max((p.weight * max(0.0, (p.threshold-energies[p.name])/p.scale)
                       for p in c.off_targets if p.weight > 0), default=0.0)
        fitness = utility - c.penalty_strength*penalty
        if not all(math.isfinite(x) for x in (utility, penalty, fitness)):
            raise ValueError("Non-finite fitness component. Check receptor scales, offsets and weights.")
        return Score(True, feasible, fitness, utility, penalty,
                     "" if feasible else "target_threshold")

    def improvement(self, parent, child):
        if not parent.complete or not child.complete: return None
        # Feasibility and fitness must agree with selection. Infeasible parents cannot
        # reproduce in the current policy, but this also protects imported comparisons.
        if parent.feasible != child.feasible: return 1.0 if child.feasible else -1.0
        return math.tanh((child.fitness-parent.fitness)/self.config.reward_scale)
