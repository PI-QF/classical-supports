"""Classical causal support decisions and checked marginal-product inequalities."""

from .api import verify
from .decision import DecisionInconclusive, decide, is_compatible, verify_decision
from .enumeration import SupportCatalogue, classify_graph_supports, classify_supports, separation_relations
from .latent_dag import exogenize
from .model import Case
from .probability import evaluate_inequality, named_inequality, noisy_support
from .witness import discover_witness, noise_crossing

__all__ = [
    "Case", "SupportCatalogue", "classify_graph_supports", "classify_supports",
    "separation_relations", "exogenize", "decide", "is_compatible", "DecisionInconclusive",
    "verify_decision", "discover_witness", "evaluate_inequality", "named_inequality",
    "noisy_support", "noise_crossing", "verify",
]
