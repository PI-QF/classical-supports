"""Run isolated end-to-end support decisions and checked certificate replays."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from itertools import product
import json
from os import environ
from pathlib import Path
import platform
import resource
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Timer
from time import perf_counter
from typing import Callable

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from classical_supports.model import Case


PINS = {
    "c": "ae1fb0300d7ecd8c8f47f6295cbe00e136bb653a",
    "mdag": "361c9f900542a40f33d78ec4175ab203c6059b5b",
    "qpc": "f5c0103aaa1abe99e190d2518c0b5ad1f810535b",
}
LOCAL = ("fraser-lazy", "fraser-eager", "district-lazy", "district-eager")
BACKENDS = (*LOCAL, "district-blockers", *PINS)
C_FLAGS = ("-O2", "-std=gnu17", "-include", "sys/types.h")
CASE_NAMES = ("w", "w-vacuum", "square-parity", "three-pairs", "uc-trits", "mixed-arrow")


def inputs() -> dict[str, tuple[Case, bool]]:
    def case(cards, edges, events, arrows=()):
        names = "ABCDEF"[:len(cards)]
        observed = [
            {"id": name, "outcomes": list(map(str, range(cards[i]))),
             "parents": [names[parent] for parent, child in arrows if child == i]}
            for i, name in enumerate(names)
        ]
        sources = [{"id": f"s{i}", "children": [names[j] for j in children]}
                   for i, children in enumerate(edges)]
        return Case.from_dict({
            "version": 1, "graph": {"observed": observed, "sources": sources},
            "support": {"order": list(names), "events": [list(map(str, row)) for row in events]},
        })

    triangle = ((0, 1), (1, 2), (0, 2))
    w = ((0, 0, 1), (0, 1, 0), (1, 0, 0))
    square = ((0, 1), (1, 2), (2, 3), (0, 3))
    parity = [row for row in product(range(2), repeat=4)
              if (row[0] ^ row[1]) == (1 ^ (row[2] * row[3]))]
    three_pairs = [tuple(x for bit in bits for x in (bit, bit))
                   for bits in product(range(2), repeat=3)]
    return {
        "w": (case((2, 2, 2), triangle, w), False),
        "w-vacuum": (case((2, 2, 2), triangle, (*w, (0, 0, 0))), True),
        "square-parity": (case((2,) * 4, square, parity), False),
        "three-pairs": (case((2,) * 6, ((0, 1), (2, 3), (4, 5)), three_pairs), True),
        "uc-trits": (case((3, 2, 3), ((0, 1), (1, 2)),
                          ((0, 0, 0), (1, 0, 1), (2, 0, 2)), ((1, 0), (1, 2))), False),
        "mixed-arrow": (case((6, 2, 1), (), ((0, 0, 0), (5, 0, 0), (3, 1, 0)), ((1, 0),)), True),
    }


class Unsupported(Exception):
    """The external encoding is outside the audited comparable fragment."""


class TrialTimeout(TimeoutError):
    def __init__(self, reason: str, **metrics):
        super().__init__(reason)
        self.metrics = metrics


@dataclass(frozen=True)
class CLayout:
    cards: tuple[int, ...]
    sources: int
    parents: tuple[tuple[int, ...], ...]
    events: tuple[tuple[int, ...], ...]
    graph: str

    @property
    def k(self):
        return len(self.events)

    def starts(self):
        start = 1
        for parents in self.parents:
            yield start
            start += self.k ** len(parents)

    def response_id(self, node, state, start):
        return start + sum(self.k ** i * state[parent]
                           for i, parent in enumerate(self.parents[node]))

    def variables(self):
        return sum(self.k ** len(group) for group in self.parents) + self.k ** (self.sources + 1)

    def intended_clauses(self):
        """Generate the audited Boolean no-arrow interpretation independently."""
        starts = tuple(self.starts())
        first = sum(self.k ** len(group) for group in self.parents) + 1
        for wi, state in enumerate(product(range(self.k), repeat=self.sources)):
            response = [self.response_id(i, state, start) for i, start in enumerate(starts)]
            for ei, event in enumerate(self.events):
                helper = first + wi * self.k + ei
                wanted = [var if value else -var for var, value in zip(response, event, strict=True)]
                yield (helper, *(-lit for lit in wanted))
                yield from ((-helper, lit) for lit in wanted)
        for wi in range(self.k ** self.sources):
            yield tuple(range(first + wi * self.k, first + (wi + 1) * self.k))
        for ei in range(self.k):
            yield tuple(range(first + ei, first + ei + self.k ** (self.sources + 1), self.k))

    def support(self):
        return f"s {len(self.cards)} {self.k}\n" + "".join(
            " " + " ".join(map(str, event)) + "\n" for event in self.events
        )


def c_layout(case: Case) -> CLayout:
    if any(card != 2 for card in case.cards) or any(case.parents):
        raise Unsupported("archival C comparison only covers binary graphs without observed arrows")
    nodes = len(case.variables)
    sources = len(case.sources)
    labels = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if nodes + sources > len(labels):
        raise Unsupported("there are too few single-character C graph labels")
    edges = [(source, child) for child, group in enumerate(case.source_parents) for source in group]
    # Fraser indexes roots in first-edge encounter order, after skipping observed vertices.
    root_index = {source: i for i, source in enumerate(dict.fromkeys(src for src, _ in edges))}
    parents = tuple(tuple(root_index[src] for src in group) for group in case.source_parents)
    edge_text = " ".join(f"{labels[nodes + source]} {labels[child]}" for source, child in edges)
    return CLayout(case.cards, sources, parents, case.events,
                   f"g {nodes + sources} {len(edges)} {edge_text}\n")


def proof_additions(lines):
    steps = []
    for line in lines:
        fields = line.split()
        if not fields or fields[0] == "d":
            continue
        if fields[-1] != "0":
            raise ValueError("invalid proof terminator")
        clause = tuple(map(int, fields[:-1]))
        if 0 in clause:
            raise ValueError("unexpected zero proof literal")
        steps.append(clause)
    if not steps or steps[-1]:
        steps.append(())
    return steps


def verify_cnf(clauses, variables, model, proof):
    if model is not None:
        truths = set(model)
        if any(-lit in truths for lit in truths) or any(truths.isdisjoint(c) for c in clauses):
            raise ValueError("the Boolean model does not satisfy the emitted clauses")
        return 0
    from classical_supports._decision_rup import RupChecker

    steps = proof_additions(proof)
    largest = max((abs(lit) for clause in steps for lit in clause), default=0)
    checker = RupChecker(max(variables, largest))
    for clause in clauses:
        checker.add(clause)
    for clause in steps:
        if not checker.accepts(clause):
            raise ValueError("proof failed reverse unit propagation")
        checker.add(clause)
    return len(steps)


def evaluate(case: Case, response: Callable, source_count: int) -> set[tuple[int, ...]]:
    """Evaluate the mapped response table without the external solver."""
    image = set()
    for world in product(range(len(case.events)), repeat=source_count):
        event = [0] * len(case.cards)
        for node in case.topological:
            event[node] = response(node, world, event)
            if not 0 <= event[node] < case.cards[node]:
                raise ValueError("decoded model selected an out-of-domain outcome")
        image.add(tuple(event))
    return image


def solve_external(clauses, timeout: float):
    from pysat.solvers import Solver

    with Solver(name="g4", bootstrap_with=clauses, with_proof=True) as solver:
        with_timer = Timer(timeout, solver.interrupt)
        with_timer.start()
        try:
            sat = solver.solve_limited(expect_interrupt=True)
        finally:
            with_timer.cancel()
            with_timer.join()
        if sat is None:
            raise TimeoutError("Glucose4 reached its proof-logging solve budget")
        return (solver.get_model() if sat else None, solver.get_proof() or ())


def c_trial(case: Case, binary: Path, timeout: float):
    from pysat.formula import CNF

    start = perf_counter()
    layout = c_layout(case)
    with TemporaryDirectory(prefix="classical-support-cnf-") as directory:
        graph, support, dimacs = (Path(directory) / name for name in ("graph", "support", "legacy.cnf"))
        graph.write_text(layout.graph)
        support.write_text(layout.support())
        generator_start = perf_counter()
        generated = subprocess.run(
            [str(binary), str(graph), str(support), str(dimacs), str(layout.k)],
            check=True, capture_output=True, text=True,
        )
        generator_ms = (perf_counter() - generator_start) * 1_000
        cnf_bytes = dimacs.stat().st_size
        with dimacs.open() as contents:
            header = next(line.split() for line in contents if line.startswith("p "))
        cnf = CNF(from_file=str(dimacs))
        if header != ["p", "cnf", str(cnf.nv), str(len(cnf.clauses))]:
            raise ValueError("legacy C DIMACS header disagrees with the parsed formula")
    compiled = perf_counter()
    storage = {"variables": cnf.nv, "clauses": len(cnf.clauses), "cnf_bytes": cnf_bytes,
               "generator_ms": generator_ms, "generator_peak_kib": int(generated.stdout)}
    try:
        model, proof = solve_external(cnf.clauses, timeout)
    except TimeoutError as exc:
        raise TrialTimeout(str(exc), **storage) from exc
    solved = perf_counter()
    if cnf.nv != layout.variables() or not all(
        tuple(clause) == expected
        for clause, expected in zip(cnf.clauses, layout.intended_clauses(), strict=True)
    ):
        raise ValueError("legacy C clauses differ from the independently generated formula")
    proof_rows = verify_cnf(cnf.clauses, cnf.nv, model, proof)
    if model is not None:
        truths = set(model)
        starts = tuple(layout.starts())
        image = evaluate(
            case, lambda i, state, event: int(layout.response_id(i, state, starts[i]) in truths),
            layout.sources,
        )
        if image != set(case.events):
            raise ValueError("decoded C model does not give this exact support")
    return result(start, compiled, solved, model is not None, proof_rows=proof_rows, **storage)


def mdag_trial(case: Case, timeout: float):
    import numpy as np
    from supports import SupportTester

    start = perf_counter()
    n = len(case.cards)
    parents = tuple((*op, *(n + s for s in lp))
                    for op, lp in zip(case.parents, case.source_parents, strict=True))
    tester = SupportTester(parents, case.cards, len(case.events))
    events = np.asarray(case.events)
    forbidden = tester.forbidden_events_clauses(events)
    anchors = tester.array_of_positive_outcomes(events)
    # Use units for diagonal assumptions so the independent replay gets the exact base CNF.
    clauses = [*tester.at_least_one_outcome, *forbidden, *anchors]
    variables = tester.vpool.top
    compiled = perf_counter()
    model, proof = solve_external(clauses, timeout)
    solved = perf_counter()
    proof_rows = verify_cnf(clauses, variables, model, proof)
    if model is not None:
        truths = set(model)

        def response(node, state, event):
            context = (*[event[p] for p in case.parents[node]],
                       *[state[s] for s in case.source_parents[node]])
            return next((value for value in range(case.cards[node])
                         if tester.var(node, value, context) in truths), 0)

        if evaluate(case, response, len(case.sources)) != set(case.events):
            raise ValueError("decoded mDAG model does not give this exact support")
    return result(start, compiled, solved, model is not None, variables=variables,
                  clauses=len(clauses), proof_rows=proof_rows)


def qpc_trial(case: Case, timeout: float):
    from quantpossbl.classical import compile_classical, solve_classical, verify_classical
    from quantpossbl.domain import CausalGraph, EventSpace, Scenario, Support

    start = perf_counter()
    arrows = tuple((parent, child) for child, parents in enumerate(case.parents) for parent in parents)
    graph = CausalGraph(case.variables, arrows, case.source_children[:case.explicit_source_count])
    space = EventSpace(case.variables, tuple(tuple(range(card)) for card in case.cards))
    problem = compile_classical(Scenario(graph, space), Support(space, case.events))
    compiled = perf_counter()
    answer = solve_classical(problem, time_limit=timeout)
    solved = perf_counter()
    if answer.evidence is None:
        raise TimeoutError(answer.reason or "QuantPossblCausInf returned an unresolved decision")
    if not verify_classical(problem, answer.evidence):
        raise ValueError("QuantPossblCausInf native certificate failed replay")
    return result(start, compiled, solved, answer.status == "feasible",
                  world_count=problem.world_count,
                  proof_rows=len(getattr(answer.evidence, "steps", ())),
                  generated_nogoods=(len(answer.evidence.worlds)
                                     if hasattr(answer.evidence, "worlds") else None))


def local_trial(case: Case, backend: str, timeout: float):
    from classical_supports.decision import decide, verify_decision

    mode, strategy = backend.split("-")
    start = perf_counter()
    answer = decide(case, mode=mode, strategy=strategy, timeout=timeout)
    solved = perf_counter()
    if answer["status"] not in ("compatible", "incompatible"):
        raise TimeoutError(f"local decision unresolved: {answer.get('reason', answer['status'])}")
    if not verify_decision(case, answer):
        raise ValueError("local certificate failed replay")
    return result(start, None, solved, answer["status"] == "compatible",
                  receipt_bytes=len(json.dumps(answer, separators=(",", ":")).encode()),
                  proof_rows=len(answer.get("proof", ())),
                  stats=answer.get("stats", {}))


def result(start, compiled, solved, sat, **detail):
    checked = perf_counter()
    return {
        "status": "feasible" if sat else "infeasible",
        "compile_ms": None if compiled is None else (compiled - start) * 1_000,
        "solve_ms": (solved - (start if compiled is None else compiled)) * 1_000,
        "replay_ms": (checked - solved) * 1_000,
        "total_ms": (checked - start) * 1_000,
        **detail,
    }


def reference_pin(path: Path, backend: str, files: tuple[str, ...]):
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=path, text=True).strip()
    if sha != PINS[backend]:
        raise ValueError(f"{backend} is at {sha}, expected {PINS[backend]}")
    subprocess.run(["git", "diff", "--exit-code", "HEAD", "--", *files],
                   cwd=path, check=True, capture_output=True)


def build_c(path: Path, binary: Path, cc: str):
    reference_pin(path, "c", ("sat_builder",))
    source = path / "sat_builder"
    units = ("cnf_file_io.c", "fileio.c", "graph.c", "mixedradix.c", "support.c")
    subprocess.run([cc, *C_FLAGS, "-I", str(source),
                    str(ROOT / "benchmarks/fraser_driver.c"),
                    *(str(source / name) for name in units), "-o", str(binary)],
                   check=True, capture_output=True, text=True)
    return subprocess.check_output([cc, "--version"], text=True).splitlines()[0]


def worker(args):
    case, expected = inputs()[args.case[0]]
    name = args.backend[0]
    if name == "c":
        trial = lambda: c_trial(case, args.c_binary, args.timeout)
    elif name == "mdag":
        sys.path.insert(0, str(args.mdag_source))
        trial = lambda: mdag_trial(case, args.timeout)
    elif name == "qpc":
        sys.path.insert(0, str(args.qpc_source / "src"))
        trial = lambda: qpc_trial(case, args.timeout)
    else:
        trial = lambda: local_trial(case, name, args.timeout)
    start = perf_counter()
    try:
        samples = [trial() for _ in range(args.warmups + args.repeats)]
    except (Unsupported, TimeoutError) as exc:
        return {"status": "unsupported" if isinstance(exc, Unsupported) else "unresolved",
                "reason": str(exc), "elapsed_ms": (perf_counter() - start) * 1_000,
                "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                "case_fingerprint": case.fingerprint,
                **getattr(exc, "metrics", {})}
    wanted = "feasible" if expected else "infeasible"
    if any(row["status"] != wanted for row in samples):
        raise AssertionError(f"{name} disagrees with the known outcome for {args.case[0]}")
    timed = samples[args.warmups:]
    medians = {key: median(row[key] for row in timed)
               for key in ("compile_ms", "solve_ms", "replay_ms", "total_ms")
               if timed[0][key] is not None}
    return {"status": wanted, "samples": timed, "median": medians,
            "warmup": samples[:args.warmups],
            "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "case_fingerprint": case.fingerprint}


def package_versions():
    packages = ("python-sat", "numpy", "numba", "scipy", "networkx", "methodtools", "progressbar2")
    versions = {}
    for package in packages:
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            continue
    return versions


def run(args):
    cases = args.case or CASE_NAMES
    backends = args.backend or LOCAL
    checkout = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                              capture_output=True, text=True)
    env = dict(environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMBA_NUM_THREADS="1", PYTHONHASHSEED="0")
    with TemporaryDirectory(prefix="classical-supports-bench-") as directory:
        binary = Path(directory) / "fraser"
        compiler = None
        if "c" in backends:
            compiler = build_c(args.c_source, binary, args.cc)
        if "mdag" in backends:
            reference_pin(args.mdag_source, "mdag", ("supports.py", "utilities.py", "radix.py"))
        if "qpc" in backends:
            reference_pin(args.qpc_source, "qpc", ("src", "pyproject.toml"))
        rows = {}
        for name in backends:
            for case in cases:
                print(f"{name}: {case}", file=sys.stderr, flush=True)
                command = [sys.executable, str(Path(__file__).resolve()), "--worker",
                           "--case", case, "--backend", name, "--repeats", str(args.repeats),
                           "--warmups", str(args.warmups), "--timeout", str(args.timeout)]
                if name == "c":
                    command.extend(("--c-binary", str(binary)))
                if name in ("mdag", "qpc"):
                    command.extend((f"--{name}-source", str(getattr(args, f"{name}_source").resolve())))
                try:
                    output = subprocess.run(command, check=True, capture_output=True, text=True,
                                            timeout=args.worker_timeout, env=env)
                except subprocess.TimeoutExpired:
                    rows[f"{name}/{case}"] = {"status": "unresolved", "reason": "worker wall timeout"}
                    continue
                except subprocess.CalledProcessError as exc:
                    raise RuntimeError(f"{name}/{case} worker failed:\n{exc.stdout}\n{exc.stderr}") from exc
                rows[f"{name}/{case}"] = json.loads(output.stdout.splitlines()[-1])
    return {
        "metadata": {"python": platform.python_version(), "platform": platform.platform(),
                     "local_checkout_commit": checkout.stdout.strip() if checkout.returncode == 0 else None,
                     "package_versions": package_versions(), "pins": {name: PINS[name]
                     for name in backends if name in PINS},
                     "c_compiler": compiler, "c_flags": C_FLAGS if compiler else (),
                     "repeats": args.repeats, "warmups": args.warmups, "solver": "g4",
                     "threads": 1, "timeout_s": args.timeout, "worker_timeout_s": args.worker_timeout},
        "rows": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASE_NAMES, action="append")
    parser.add_argument("--backend", choices=BACKENDS, action="append")
    parser.add_argument("--c-source", type=Path)
    parser.add_argument("--mdag-source", type=Path)
    parser.add_argument("--qpc-source", type=Path)
    parser.add_argument("--cc", default="gcc")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--warmups", type=int, default=1)
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument("--worker-timeout", type=float, default=180)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--c-binary", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.repeats < 1 or args.warmups < 0 or min(args.timeout, args.worker_timeout) <= 0:
        parser.error("repeats and timeouts must be positive and warmups nonnegative")
    if not args.worker:
        for name in args.backend or ():
            if name in PINS and getattr(args, f"{name}_source") is None:
                parser.error(f"--backend {name} needs --{name}-source")
    if args.worker:
        print(json.dumps(worker(args)))
    else:
        print(json.dumps(run(args), indent=2))


if __name__ == "__main__":
    main()
