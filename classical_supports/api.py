"""Dispatch a native decision or witness receipt to its proof checker."""

from .witness.refutation import verify_anchor
from .decision import FORMAT as DECISION, _deadline, verify_decision
from .probability import noisy_support, rational
from .witness.guarantee import verify_guarantee
from .witness.noise import verify_noise_crossing
from .witness.readable import verify_tree
from .witness.receipt import FORMAT as WITNESS


def verify(case, certificate, **replay_limits):
    """Check the physical proof and observable claim independently of discovery."""
    if type(certificate) is not dict:
        return False
    fmt = certificate.get("format")
    if fmt == DECISION:
        return verify_decision(case, certificate, **replay_limits)
    if (fmt != WITNESS or certificate.get("fingerprint") != case.fingerprint
            or certificate.get("status") != "witness" or type(certificate.get("evidence")) is not dict):
        return False
    method, goal = certificate.get("method"), certificate.get("goal")
    if method == "anchor" and goal == "readable":
        return verify_anchor(case, certificate, **replay_limits)
    if replay_limits.keys() - {"time_limit"}:
        raise ValueError("layout and guarantee replay accept only time_limit")
    end = _deadline(replay_limits.get("time_limit"))
    if method == "tree" and goal == "readable":
        return verify_tree(case, certificate, deadline=end)
    if method == "guarantee" and goal == "anchor_guarantee":
        return verify_guarantee(case, certificate, **replay_limits)
    if method == "fractional" and goal in ("target_gap", "white_noise"):
        from .witness.fitting import verify_fractional
        if not verify_fractional(case, certificate, deadline=end):
            return False
        if goal == "target_gap":
            return ("threshold" not in certificate and "fit_noise" not in certificate
                    and rational(certificate["gap"]) > 0)
        try:
            level = rational(certificate["fit_noise"])
            if (str(level) != certificate["fit_noise"] or
                    list(map(str, noisy_support(case, level))) != certificate["target"]):
                return False
        except (KeyError, ValueError, TypeError):
            return False
        report = certificate.get("threshold")
        return (verify_noise_crossing(case, certificate["inequality"], report)
                and report["status"] != "not-violated-at-zero")
    return False
