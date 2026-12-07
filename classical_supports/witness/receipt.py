"""Canonical header shared by every support-derived probability witness."""

FORMAT = "classical-supports/witness-v1"


def envelope(case, goal, method, *, status="witness", **fields):
    return {"format": FORMAT, "fingerprint": case.fingerprint, "goal": goal,
            "method": method, "status": status, **fields}
