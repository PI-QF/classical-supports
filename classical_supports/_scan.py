"""Stream a completed response table through source worlds in product order.

Numba is optional. The compiled kernel sees only range-checked int64 indices,
visits a bounded chunk per call and returns the same indexed violations as the
Python evaluator. Both paths count every visited world, including the last hit.
"""
from functools import lru_cache
from importlib.util import find_spec
from itertools import accumulate
from math import prod
from time import monotonic
from weakref import WeakKeyDictionary

_I64_MAX = (1 << 63) - 1
_CHUNK_SIZE = 4096
_MIN_AUTO_WORLDS = 4096
_COLD_AUTO_WORK = 15_000_000  # roughly five million three-party worlds
_previous_python_work = 0
_plans = WeakKeyDictionary()
_warmed = False


def available():
    """Report whether the optional packages can be found, without importing them."""
    return find_spec("numba") is not None and find_spec("numpy") is not None


def _check_time(deadline):
    if deadline is not None and monotonic() >= deadline:
        raise TimeoutError("world scan timed out")


def _python_scan(grid, tables, limit, deadline):
    bad = []
    checked = 0
    for world in grid.worlds():
        if checked % 128 == 0:
            _check_time(deadline)
        event = grid.evaluate(tables, world)
        checked += 1
        if event not in grid.support:
            bad.append((world, event))
            if len(bad) == limit:
                break
    _check_time(deadline)
    return bad, checked, "python"


def _eligible(grid):
    # This is a numerical representation choice, not a bound on the model.
    # The pure-Python evaluator uses arbitrary precision in all three products.
    return (grid.world_count <= _I64_MAX and prod(grid.case.cards) <= _I64_MAX
            and sum(grid.entries) <= _I64_MAX)


def _chunk(start, count, limit, source_cards, cards, order, source_ids,
           source_offsets, parent_ids, parent_offsets, table_offsets, values,
           support_codes, bitmap, world, event, bad_worlds, bad_events):
    """Visit up to count worlds, or stop as soon as limit forbidden hits occur."""
    cursor = start
    for h in range(len(world) - 1, -1, -1):
        world[h] = cursor % source_cards[h]
        cursor //= source_cards[h]

    hits = 0
    for j in range(count):
        for node in order:
            slot = 0
            for i in range(source_offsets[node], source_offsets[node + 1]):
                h = source_ids[i]
                slot = slot * source_cards[h] + world[h]
            for i in range(parent_offsets[node], parent_offsets[node + 1]):
                p = parent_ids[i]
                slot = slot * cards[p] + event[p]
            event[node] = values[table_offsets[node] + slot]
        code = 0
        for node in range(len(cards)):
            code = code * cards[node] + event[node]
        if len(bitmap):
            allowed = bitmap[code] != 0
        else:
            # The support need not fit in an array indexed by all outcomes.
            low, high = 0, len(support_codes)
            while low < high:
                mid = (low + high) // 2
                if support_codes[mid] < code:
                    low = mid + 1
                else:
                    high = mid
            allowed = low < len(support_codes) and support_codes[low] == code
        if not allowed:
            bad_worlds[hits, :] = world
            bad_events[hits, :] = event
            hits += 1
            if hits == limit:
                return j + 1, hits
        for h in range(len(world) - 1, -1, -1):
            world[h] += 1
            if world[h] < source_cards[h]:
                break
            world[h] = 0
    return count, hits


@lru_cache(maxsize=1)
def _kernel():
    from numba import config, njit
    if config.DISABLE_JIT:
        return None
    try:
        return njit(cache=True, nogil=True)(_chunk)
    except RuntimeError:
        # Some read-only or zip installations have no file-backed cache locator.
        return njit(cache=False, nogil=True)(_chunk)


def _plan(grid, np):
    if grid in _plans:
        return _plans[grid]
    case = grid.case

    def packed(groups):
        indices = np.asarray([entry for group in groups for entry in group], dtype=np.int64)
        offsets = np.asarray(list(accumulate(map(len, groups), initial=0)), dtype=np.int64)
        return indices, offsets

    codes = []
    for event in grid.support:
        value = 0
        for card, x in zip(case.cards, event):
            value = value * card + x
        codes.append(value)
    domain_size = prod(case.cards)
    if domain_size <= min(1_000_000, max(4096, 8 * len(codes))):
        bitmap = np.zeros(domain_size, dtype=np.uint8)
        bitmap[codes] = 1
        codes = []
    else:
        bitmap = np.empty(0, dtype=np.uint8)
        codes.sort()
    args = (np.asarray(grid.source_cards, dtype=np.int64),
            np.asarray(case.cards, dtype=np.int64),
            np.asarray(case.topological, dtype=np.int64),
            *packed(case.source_parents), *packed(case.parents),
            np.asarray(list(accumulate(grid.entries, initial=0)), dtype=np.int64))
    answer = args, np.asarray(codes, dtype=np.int64), bitmap
    _plans[grid] = answer
    return answer


def scan_worlds(grid, tables, *, batch_size, deadline=None, backend="auto"):
    """Return (indexed violations, worlds visited, actual backend).

    A cold optional JIT may take seconds. Auto starts it only when one grid or
    previously observed pure scans justify its setup cost. A warm dispatcher can
    handle smaller grids. Explicit numba is useful for a known repeated workload.
    With a finite deadline a cold JIT is skipped, even when explicitly selected,
    because in-process compilation cannot be interrupted at the deadline.
    """
    global _warmed, _previous_python_work
    if backend not in ("auto", "python", "numba"):
        raise ValueError("scan backend must be auto, python or numba")
    if type(batch_size) is not int or batch_size <= 0:
        raise ValueError("batch_size must be a positive integer")
    _check_time(deadline)
    if backend == "python" or not _eligible(grid) or (deadline is not None and not _warmed):
        return _python_scan(grid, tables, batch_size, deadline)
    sites = len(grid.case.cards)
    if backend == "auto" and (grid.world_count < _MIN_AUTO_WORLDS or
                              (not _warmed and max(grid.world_count * sites, _previous_python_work) < _COLD_AUTO_WORK)):
        result = _python_scan(grid, tables, batch_size, deadline)
        _previous_python_work += result[1] * sites
        return result
    if not available():
        return _python_scan(grid, tables, batch_size, deadline)
    try:
        import numpy as np
        kernel = _kernel()
    except (ImportError, OSError):
        return _python_scan(grid, tables, batch_size, deadline)
    if kernel is None:
        return _python_scan(grid, tables, batch_size, deadline)
    args, codes, bitmap = _plan(grid, np)
    offsets = args[-1]
    values = np.empty(int(offsets[-1]), dtype=np.int64)
    for v, row in enumerate(tables):
        values[offsets[v]:offsets[v + 1]] = row
    world = np.empty(len(grid.source_cards), dtype=np.int64)
    event = np.empty(len(grid.case.cards), dtype=np.int64)
    capacity = min(batch_size, _CHUNK_SIZE, max(1, 65_536 // (len(world) + len(event))))
    bad_worlds = np.empty((capacity, len(world)), dtype=np.int64)
    bad_events = np.empty((capacity, len(event)), dtype=np.int64)
    bad = []
    checked = 0
    while checked < grid.world_count and len(bad) < batch_size:
        _check_time(deadline)
        size = min(_CHUNK_SIZE, max(1, 131_072 // (len(world) + len(event))), grid.world_count - checked)
        used, hits = kernel(checked, size, min(capacity, batch_size - len(bad)),
                            *args, values, codes, bitmap, world, event, bad_worlds, bad_events)
        _warmed = True
        checked += used
        bad.extend((tuple(w.tolist()), tuple(e.tolist()))
                   for w, e in zip(bad_worlds[:hits], bad_events[:hits]))
    _check_time(deadline)
    return bad, checked, "numba"
