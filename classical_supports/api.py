"""Stable dispatch for replaying decision and probability witnesses."""

from .anchors import verify_anchor_cover
from .covers import verify_cover
from .decision import FORMAT, verify_decision
from .weighted import verify_weighted_cover
from .orbits import verify_orbit_cover


def verify(case, certificate):
    """Return True only for evidence accepted by the appropriate proof checker."""
    if type(certificate) is not dict:
        return False
    if certificate.get("format") == FORMAT and "kind" not in certificate:
        return verify_decision(case, certificate)
    kind = certificate.get("kind")
    if type(kind) is not str or "format" in certificate:
        return False
    check = {"branch-cover": verify_cover, "anchor-cover": verify_anchor_cover,
             "orbit-cover": verify_orbit_cover, "weighted-anchors": verify_weighted_cover}.get(kind)
    return bool(check and check(case, certificate))
