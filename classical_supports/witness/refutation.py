"""Turn a checked Fraser UNSAT refutation into an observable inequality."""

import json
from collections import defaultdict
from itertools import combinations
from math import factorial
from fractions import Fraction
from time import monotonic

from ..decision import _deadline, decide, verify_decision
from .receipt import FORMAT, envelope


def _pattern(world):
    names = {}
    return tuple(names.setdefault(label, len(names)) for label in world)


def _inequality(required, cuts):
    k = len(required)
    # Under a common permutation of source labels, exactly the equality pattern
    # of the world survives. Distinct placements of the same pattern cost once.
    patterns = defaultdict(set)
    for world, event in cuts:
        pattern = _pattern(world)
        if len(set(pattern)) > 1:  # diagonals already yield their distinct anchors
            patterns[tuple(event)].add(pattern)

    def factor(event):
        return [[i, a] for i, a in enumerate(event)]

    rhs = []
    for event, placements in sorted(patterns.items()):
        cost = sum(Fraction(1, factorial(k - len(set(p)))) for p in placements)
        rhs.append([str(cost), [factor(event)]])
    return {"lhs": [["1", [factor(e) for e in required]]], "rhs": rhs}


def _is_refutation(case, result, replay_limits):
    return (isinstance(result, dict) and result.get("status") == "incompatible"
            and result.get("mode") == "fraser" and "basis" not in result
            and type(result.get("cuts")) is list and verify_decision(case, result, **replay_limits))


def from_refutation(case, decision, **replay_limits):
    """Symmetrize the indexed forbidden occurrences of a full-diagonal refutation."""
    if not _is_refutation(case, decision, replay_limits):
        raise ValueError("expected a replayable Fraser-mode incompatibility proof for the case")
    required = decision.get("required", case.events)
    return envelope(case, "readable", "anchor", evidence={"refutation": decision},
                    inequality=_inequality(required, decision["cuts"]))


def find_refutation_cover(case, *, max_anchors=None, max_queries=256, timeout=None,
                          minimize_cuts=True, **decision_limits):
    """Test ascending anchor sizes; the full allowed support stays fixed at every size."""
    if max_anchors is not None and (type(max_anchors) is not int or max_anchors < 1):
        raise ValueError("max_anchors must be positive")
    if type(max_queries) is not int or max_queries < 1:
        raise ValueError("max_queries must be positive")
    if decision_limits.get("strategy", "lazy") not in ("lazy", "eager"):
        raise ValueError("anchor extraction requires an indexed lazy or eager decision")
    replay_limits = {key: decision_limits[key] for key in
                     ("max_worlds", "max_entries", "max_proof_literals") if key in decision_limits}
    end = _deadline(timeout, "timeout")
    query_count = 0
    inconclusive = 0
    last_reason = None
    def unknown(reason):
        return envelope(case, "readable", "anchor", status="unknown", reason=reason,
                        evidence={"queries": query_count, "inconclusive_queries": inconclusive})

    for k in range(1, min(len(case.events), max_anchors or len(case.events)) + 1):
        for required in combinations(case.events, k):
            if query_count >= max_queries:
                return unknown("anchor query limit")
            remaining = None if end is None else max(0.0, end - monotonic())
            if remaining == 0:
                return unknown("timeout")
            query_count += 1
            result = decide(case, mode="fraser", required=required, timeout=remaining,
                            minimize_cuts=minimize_cuts, **decision_limits)
            if result["status"] == "incompatible":
                cert = from_refutation(case, result, **replay_limits)
                cert["evidence"].update(queries=query_count, inconclusive_queries=inconclusive)
                return cert
            if result["status"] == "unknown":
                inconclusive += 1
                last_reason = result["reason"]
            if result["status"] == "compatible":  # a full support model
                return unknown("support has a verified classical model")
    return unknown(last_reason or "no obstruction among the tested anchors")


def verify_anchor(case, cert, **replay_limits):
    if (type(cert) is not dict or cert.get("format") != FORMAT
            or cert.get("goal") != "readable" or cert.get("method") != "anchor"
            or cert.get("status") != "witness" or cert.get("fingerprint") != case.fingerprint
            or type(cert.get("evidence")) is not dict):
        return False
    decision = cert["evidence"].get("refutation")
    if not _is_refutation(case, decision, replay_limits):
        return False
    # Canonical JSON equality distinguishes Boolean and integral indices.
    expected = _inequality(decision.get("required", case.events), decision["cuts"])
    try:
        return json.dumps(expected, sort_keys=True) == json.dumps(cert.get("inequality"), sort_keys=True)
    except (TypeError, ValueError, RecursionError):
        return False
