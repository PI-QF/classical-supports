"""Command-line entry points. All results and proof artifacts are JSON."""

import argparse
import json
from math import prod
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

from . import (Case, decide, discover_anchor_cover, discover_cover,
               evaluate_inequality, named_inequality, noisy_support, verify)
from .decision import DecisionInconclusive, is_compatible
from .enumeration import EnumerationLimit, SupportCatalogue, classify_supports
from .probability import distribution


def _read(path):
    return sys.stdin.read() if str(path) == "-" else Path(path).read_text(encoding="utf-8")


def _json(path):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key {key!r}")
            result[key] = value
        return result

    def invalid(value):
        raise ValueError(f"invalid JSON constant {value!r}")
    return json.loads(_read(path), object_pairs_hook=unique, parse_constant=invalid)


def _write(result, path):
    text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if path is None or str(path) == "-":
        sys.stdout.write(text)
        return
    dest = Path(path)
    with NamedTemporaryFile("w", dir=dest.parent, encoding="utf-8", delete=False) as fp:
        temp = Path(fp.name)
        try:
            fp.write(text)
            fp.close()
            temp.replace(dest)
        finally:
            temp.unlink(missing_ok=True)


def _target_opts(command, required=False):
    group = command.add_mutually_exclusive_group(required=required)
    group.add_argument("--noise", metavar="FRACTION", help="mix uniform support with uniform noise")
    group.add_argument("--target", metavar="JSON", help="dense array of exact masses in declared order")


def _target(case, args):
    if args.noise is None and args.target is None:
        return None
    limit = getattr(args, "max_outcomes", None)
    if limit is None:
        limit = 65_536 if args.command == "cover" else 1_000_000
    if prod(case.cards) > limit:
        raise ValueError("dense target exceeds the configured outcome limit")
    return (distribution(case, _json(args.target)) if args.target is not None
            else noisy_support(case, args.noise))


def _options(args, names):
    return {n: getattr(args, n) for n in names.split() if getattr(args, n, None) is not None}


def parser():
    result = argparse.ArgumentParser(prog="classical-supports")
    commands = result.add_subparsers(dest="command", required=True)
    subs = {}
    for name, help_text in [
        ("decide", "realize the support or prove incompatibility"),
        ("catalogue", "list infeasible supports of a fixed size on this graph"),
        ("anchors", "derive an inequality directly from a Fraser refutation"),
        ("weighted", "optimize weights for fixed full-event anchors"),
        ("cover", "discover a projected antecedent and a readable branch proof"),
        ("verify", "independently replay a JSON certificate"),
        ("evaluate", "replay an inequality and evaluate its gap at an observed distribution"),
        ("explain", "print a verified inequality and any case-split tree with named outcomes")]:
        cmd = commands.add_parser(name, help=help_text)
        cmd.add_argument("case", help="graph and support in case JSON format")
        cmd.add_argument("-o", "--output", help="output JSON file (default stdout)")
        subs[name] = cmd
    for name in ("decide", "anchors"):
        for flag in ("max-worlds", "max-entries", "max-iterations", "max-cuts", "max-proof-literals"):
            subs[name].add_argument("--" + flag, type=int)
        subs[name].add_argument("--timeout", type=float, metavar="SECONDS")
    catalogue = subs["catalogue"]
    sizes = catalogue.add_mutually_exclusive_group(required=True)
    sizes.add_argument("--events", type=int, help="number of events per support")
    sizes.add_argument("--up-to", type=int, help="search all nonempty sizes up to this number")
    sizes.add_argument("--all-sizes", action="store_true", help="search every nonempty support size")
    catalogue.add_argument("--symmetry", choices=["none", "outcomes", "graph"], default="graph")
    catalogue.add_argument("--beyond", choices=["dsep", "esep"])
    for flag in ("max-candidates", "max-worlds", "max-entries", "max-iterations",
                 "max-separation-checks", "max-permutations", "max-events-per-support"):
        catalogue.add_argument("--" + flag, type=int)
    catalogue.add_argument("--timeout", type=float, help="seconds per Boolean decision")
    subs["decide"].add_argument("--mode", choices=["district", "fraser"], default="district")
    subs["decide"].add_argument("--strategy", choices=["lazy", "eager", "blockers"], default="lazy")
    subs["decide"].add_argument("--minimize-cuts", action="store_true")
    subs["decide"].add_argument("--storage", choices=["auto", "dense", "sparse"])
    subs["decide"].add_argument("--scan-backend", choices=["auto", "python", "numba"])
    subs["decide"].add_argument("--batch-size", type=int)
    subs["cover"].add_argument("--search", choices=["first", "best"])
    for flag in ("max-tables", "max-worlds", "max-entries", "max-rows", "max-matrix-entries", "max-clauses", "max-iterations", "max-proof-literals"):
        subs["weighted"].add_argument("--" + flag, type=int)
    subs["weighted"].add_argument("--backend", choices=["auto", "enumerate", "sat"])
    subs["weighted"].add_argument("--time-limit", type=float)
    subs["anchors"].add_argument("--max-anchors", type=int)
    subs["anchors"].add_argument("--max-queries", type=int)
    for flag in ("max-roots", "max-anchors", "max-root-literals", "max-layouts",
                 "max-layout-sites", "max-assignments", "max-worlds", "max-candidates",
                 "max-cylinder", "max-states", "max-outcomes", "max-proposals", "max-interpretations"):
        subs["cover"].add_argument("--" + flag, type=int)
    subs["evaluate"].add_argument("--max-outcomes", type=int, help="maximum length of a dense target")
    subs["decide"].add_argument("--fast", action="store_true", help="return the verdict without producing a certificate")
    for name in ("verify", "explain", "evaluate"):
        subs[name].add_argument("certificate")
    for name in ("cover", "evaluate"):
        _target_opts(subs[name], required=(name == "evaluate"))
    return result


def _describe(case, cert):
    result = {"inequality": named_inequality(case, cert["inequality"])}
    if cert.get("kind") != "branch-cover":
        return result
    from ._cover_ir import Layout
    layout = Layout(case)

    def name(site):
        node, labels = site
        return {"variable": case.variables[node],
                "draws": {case.sources[s]: i for s, i in zip(layout.ancestors[node], labels)}}

    def literals(row):
        return [dict(name((v, labels)), outcome=a)
                for v, labels, a in row["event"]]

    def trace(node):
        if "covered" in node:
            return {"conclusion": node["covered"]}
        if "conflict" in node:
            return {"inconsistent_responses": [name(site) for site in node["conflict"]]}
        site = node["site"]
        return {"split": name(site), "branches": [
            {"outcome": outcome, "proof": trace(child)} for outcome, child in enumerate(node["children"])]}
    result.update(antecedent=literals(cert["antecedent"]),
                  conclusions=[literals(row) for row in cert["conclusions"]], tree=trace(cert["proof"]))
    return result


def _catalogue(case, args):
    volume = prod(case.cards)
    end = volume if args.all_sizes else (args.up_to if args.up_to is not None else args.events)
    start = args.events if args.events is not None else 1
    if not 1 <= start <= end <= volume:
        raise ValueError("support sizes must be between one and the number of joint outcomes")
    options = _options(args, "symmetry beyond max_candidates max_worlds max_entries max_iterations "
                             "max_permutations max_separation_checks max_events_per_support timeout")
    result = {"status": "complete", "order": list(case.variables), "cardinalities": list(case.cards),
              "sizes": [start, end], "symmetry": args.symmetry, "beyond": args.beyond,
              "infeasible": [], "unresolved": []}
    try:
        for size in range(start, end + 1):
            decoder = None
            for number, status, reason in classify_supports(case, size, **options):
                if status == "compatible":
                    continue
                if decoder is None:
                    decoder = SupportCatalogue(case.cards, size)
                row = {"size": size, "id": str(number),
                       "events": [decoder.event(label) for label in decoder.labels(number)], "reason": reason}
                if status == "unknown":
                    result["status"] = "unknown"
                    result["unresolved"].append(row)
                else:
                    result["infeasible"].append(row)
    except EnumerationLimit as exc:
        result.update(status="unknown", reason=str(exc))
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        case = Case.from_json(_read(args.case))
        if args.command == "decide":
            opts = _options(args, "mode strategy storage scan_backend batch_size minimize_cuts max_worlds max_entries max_iterations max_cuts max_proof_literals timeout")
            if args.fast:
                if opts.pop("minimize_cuts", False) or "max_proof_literals" in opts:
                    raise ValueError("--fast is incompatible with proof options")
                try:
                    compatible = is_compatible(case, **opts)
                    result = {"status": "compatible" if compatible else "incompatible"}
                except DecisionInconclusive as error:
                    result = {"status": "unknown", "reason": error.reason}
            else:
                result = decide(case, **opts)
        elif args.command == "catalogue":
            result = _catalogue(case, args)
        elif args.command == "anchors":
            opts = _options(args, "max_anchors max_queries max_worlds max_entries max_iterations max_cuts max_proof_literals timeout")
            result = discover_anchor_cover(case, **opts)
        elif args.command == "weighted":
            from .weighted import discover_weighted_cover
            opts = _options(args, "backend max_tables max_worlds max_entries max_rows max_matrix_entries "
                                  "max_clauses max_iterations max_proof_literals time_limit")
            result = discover_weighted_cover(case, **opts)
        elif args.command == "cover":
            opts = _options(args, "search max_proposals max_interpretations max_anchors max_root_literals max_roots max_layout_sites max_worlds max_layouts "
                            "max_assignments max_cylinder max_candidates max_states max_outcomes")
            result = discover_cover(case, target=_target(case, args), **opts)
        else:
            cert = _json(args.certificate)
            if not verify(case, cert):
                _write({"verified": False}, args.output)
                return 1
            if args.command == "verify":
                result = {"verified": True, "status": cert["status"]}
            elif "inequality" not in cert or cert["status"] not in ("witness", "certified"):
                raise ValueError("a verified witness inequality is required")
            elif args.command == "explain":
                result = _describe(case, cert)
            else:
                lhs, rhs, gap = evaluate_inequality(case, cert["inequality"], _target(case, args))
                result = {"lhs": str(lhs), "rhs": str(rhs), "gap": str(gap), "violated": gap > 0}
        _write(result, args.output)
        return 3 if result.get("status") == "unknown" else 0
    except (ValueError, OSError, ImportError) as error:
        print(f"classical-supports: {error}", file=sys.stderr)
        return 2
