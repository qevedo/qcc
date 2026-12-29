"""Moving a compiled circuit to a machine's best qubits.

QCC places and routes a circuit by the coupling graph alone. A machine's
calibration says which qubits, couplers and readouts are good today, and a
compiled circuit can be moved, gate for gate, to any other qubits wired the
same way: its gate counts do not change, its chance of running without an
error does. mapomatic (Nation and Treinish, arXiv:2209.15512) and Qiskit's
``VF2PostLayout`` do this after layout and routing, Qiskit's with a
call limit on its search.

:func:`best_placement` scores a placement exactly instead: the estimated
success of the compiled circuit, the product of ``1 - error`` over each of
its gates and readouts where they would run (idle errors are not in it, as
they are not in Qiskit's score), and searches every placement by branch and
bound, cheapest first. A placement costs the sum of ``-log(1 - error)``
over the circuit's gates, which splits into a cost per qubit (its
single-qubit gates and readout) and a cost per coupler (its two-qubit gates,
by direction), so the cost of a partial placement plus the cheapest each
unplaced qubit and coupler could cost bounds every completion of it.

A move keeps the circuit's wiring, and the wiring comes from a layout and a
routing chosen by the couplings alone. :func:`good_regions` gives the
compiler other places to start from: connected sets of a machine's qubits
with good qubits and couplers, grown greedily from every qubit, so that the
circuit can be compiled for each region as if it were the whole machine and
the most likely to succeed kept. This is the variation-aware allocation of
Tannu and Qureshi (arXiv:1805.10224), which compiles onto the machine's
strongest subgraph, with every candidate scored after compilation, as in
the noise-aware matching of Ji, Brandhofer and Polian (arXiv:2207.08205).

This module knows nothing of Qiskit: ``cost(name, qubits)`` gives one gate's
``-log(1 - error)`` (``math.inf`` where the gate cannot run), and
:mod:`qevedo.compiler.qiskit` builds it from a backend's ``Target``.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Callable, Iterable

__all__ = ["best_placement", "good_regions", "placement_cost"]

#: Search steps (partial placements tried) before the search stops and
#: keeps the best placement found so far. Large enough to finish on every
#: benchmark circuit on IBM's 127- to 156-qubit machines (see
#: benchmarks/compilation/calibrated.py); the result is never worse than
#: where the circuit already is, finished or not.
STEP_LIMIT = 200_000
#: A placement replaces the current one only if it costs less by more than
#: this (in -log of the estimated success): ties keep the circuit in place.
_MARGIN = 1e-12

#: How much more a coupler weighs than a qubit when regions are grown: a
#: compiled circuit has, per coupler it uses, a few times more two-qubit
#: gates than it has readouts and single-qubit gates on a qubit.
COUPLER_WEIGHT = 3.0

Gate = tuple[str, tuple[int, ...]]


def placement_cost(
    gates: Iterable[Gate],
    cost: Callable[[str, tuple[int, ...]], float],
    mapping: dict[int, int] | None = None,
) -> float:
    """``-log`` of the estimated success of ``gates`` (``(name, qubits)``
    pairs on physical qubits), each moved by ``mapping`` (unmoved where
    absent); ``math.inf`` when a gate cannot run where it lands."""
    mapping = mapping or {}
    return sum(cost(name, tuple(mapping.get(q, q) for q in qubits)) for name, qubits in gates)


def best_placement(
    gates: list[Gate],
    neighbours: dict[int, Iterable[int]],
    cost: Callable[[str, tuple[int, ...]], float],
    *,
    step_limit: int = STEP_LIMIT,
) -> dict[int, int] | None:
    """The cheapest way to move ``gates`` to other physical qubits.

    ``gates`` are ``(name, qubits)`` pairs on a machine's physical qubits,
    of one or two qubits each (barriers left out); ``neighbours`` gives each
    of the machine's qubits the qubits it is coupled to (either way: the
    direction a two-qubit gate may run is ``cost``'s to say, by returning
    ``math.inf``); ``cost`` gives a gate's ``-log(1 - error)`` where it
    would run.

    Returns a map from each qubit the gates use to the machine qubit it
    should move to (one-to-one, every two-qubit gate on a coupled pair),
    or None when no placement found within ``step_limit`` search steps is
    strictly cheaper than where the gates are.
    """
    # The circuit as a graph: its qubits and the couplers it uses.
    single: dict[int, Counter] = {}
    double: dict[tuple[int, int], Counter] = {}
    for name, qubits in gates:
        if len(qubits) == 1:
            single.setdefault(qubits[0], Counter())[name] += 1
        elif len(qubits) == 2:
            a, b = qubits
            if a == b:
                raise ValueError(f"gate {name} acts twice on qubit {a}")
            key = (min(a, b), max(a, b))
            # The gate's name and whether it runs from the pair's smaller
            # qubit to its larger one.
            double.setdefault(key, Counter())[(name, a < b)] += 1
        else:
            raise ValueError(f"gate {name} acts on {len(qubits)} qubits; expected one or two")
    used = sorted(set(single) | {q for pair in double for q in pair})
    if not used:
        return None
    machine = sorted(neighbours)
    adjacent = {p: set(neighbours[p]) for p in machine}
    for p in machine:
        for r in adjacent[p]:
            adjacent.setdefault(r, set()).add(p)
    machine = sorted(adjacent)
    if any(q not in adjacent for q in used):
        raise ValueError("the gates use a qubit the machine does not have")

    # What each circuit qubit would cost on each machine qubit, and each of
    # its couplers on each coupled pair, in both directions.
    node_cost = {
        q: {
            p: sum(count * cost(name, (p,)) for name, count in single.get(q, Counter()).items())
            for p in machine
        }
        for q in used
    }

    def edge_cost(pair: tuple[int, int], a: int, b: int) -> float:
        # The cost of the circuit's coupler `pair` on the machine's (a, b),
        # its smaller qubit on a.
        return sum(
            count * cost(name, (a, b) if forward else (b, a))
            for (name, forward), count in double[pair].items()
        )

    couplers = {(a, b) for a in machine for b in adjacent[a]}
    pair_cost = {pair: {(a, b): edge_cost(pair, a, b) for a, b in couplers} for pair in double}

    current = sum(node_cost[q][q] for q in used) + sum(
        pair_cost[pair].get(pair, math.inf) for pair in double
    )
    order = _order(used, double)
    position = {q: i for i, q in enumerate(order)}
    # Each coupler is priced when its later qubit (in `order`) is placed.
    earlier: dict[int, list[tuple[int, tuple[int, int]]]] = {q: [] for q in order}
    for a, b in double:
        first, last = (a, b) if position[a] < position[b] else (b, a)
        earlier[last].append((first, (a, b)))
    # The cheapest each qubit and coupler could cost anywhere: the bound of
    # everything from position i on is the sum of these over it.
    bound = [0.0] * (len(order) + 1)
    for i in range(len(order) - 1, -1, -1):
        q = order[i]
        least = min(node_cost[q].values()) + sum(
            min(pair_cost[pair].values()) for _, pair in earlier[q]
        )
        bound[i] = bound[i + 1] + least

    best_cost = current - _MARGIN
    best: list[int] | None = None
    image: list[int] = [0] * len(order)
    taken: set[int] = set()
    steps = 0

    def price(q: int, p: int) -> float:
        # Placing circuit qubit q on machine qubit p, beside the qubits
        # placed before it.
        total = node_cost[q][p]
        for other, pair in earlier[q]:
            r = image[position[other]]
            # The pair's smaller qubit goes first.
            total += pair_cost[pair].get((p, r) if q == pair[0] else (r, p), math.inf)
        return total

    def search(i: int, spent: float) -> None:
        nonlocal best_cost, best, steps
        if i == len(order):
            best_cost, best = spent, list(image)
            return
        q = order[i]
        if earlier[q]:
            anchor = image[position[earlier[q][0][0]]]
            candidates = adjacent[anchor] - taken
        else:
            candidates = [p for p in machine if p not in taken]
        priced = sorted((price(q, p), p) for p in candidates)
        for extra, p in priced:
            if steps >= step_limit:
                return
            if spent + extra + bound[i + 1] >= best_cost:
                # Sorted: no later candidate does better.
                return
            steps += 1
            image[i] = p
            taken.add(p)
            search(i + 1, spent + extra)
            taken.discard(p)

    search(0, 0.0)
    if best is None:
        return None
    return {q: best[position[q]] for q in used}


def _order(used: list[int], double: dict[tuple[int, int], Counter]) -> list[int]:
    """The circuit's qubits in the order the search places them: each
    connected part in turn, largest first, each qubit after one of its
    neighbours where it can be (so its candidates are that neighbour's
    neighbours), the qubit with most placed neighbours next."""
    links: dict[int, set[int]] = {q: set() for q in used}
    for a, b in double:
        links[a].add(b)
        links[b].add(a)
    parts: list[list[int]] = []
    seen: set[int] = set()
    for root in used:
        if root in seen:
            continue
        part, stack = {root}, [root]
        while stack:
            for other in links[stack.pop()] - part:
                part.add(other)
                stack.append(other)
        seen |= part
        parts.append(sorted(part))
    parts.sort(key=lambda part: (-len(part), part[0]))
    order: list[int] = []
    for part in parts:
        placed: set[int] = set()
        left = set(part)
        while left:
            # Most placed neighbours, then most neighbours, then lowest.
            q = min(left, key=lambda v: (-len(links[v] & placed), -len(links[v]), v))
            order.append(q)
            placed.add(q)
            left.discard(q)
    return order


def good_regions(
    neighbours: dict[int, Iterable[int]],
    qubit_cost: dict[int, float],
    coupler_cost: dict[frozenset[int], float],
    size: int,
    count: int = 1,
    *,
    coupler_weight: float = COUPLER_WEIGHT,
) -> list[list[int]]:
    """Up to ``count`` distinct connected sets of ``size`` machine qubits,
    cheapest first, each as a sorted list.

    ``qubit_cost`` prices each machine qubit and ``coupler_cost`` each
    coupled pair (as a frozenset), both in ``-log(1 - error)`` of a typical
    gate there (``math.inf``, or absent, where none can run). A region is
    grown from every qubit in turn: it takes the outside qubit whose own
    cost plus ``coupler_weight`` times its cheapest coupler into the region
    is lowest, until it has ``size`` qubits; its price is the sum of what
    it took. Qubits and couplers that cannot run are never taken. The
    regions are candidates only: which one a circuit runs best on is
    known once it is compiled there.
    """
    adjacent: dict[int, set[int]] = {p: set() for p in neighbours}
    for p, others in neighbours.items():
        for r in others:
            adjacent[p].add(r)
            adjacent.setdefault(r, set()).add(p)
    usable = {p for p in adjacent if math.isfinite(qubit_cost.get(p, math.inf))}
    if size < 1 or count < 1:
        return []
    found: dict[frozenset[int], float] = {}
    for seed in sorted(usable):
        region = {seed}
        price = qubit_cost[seed]
        # The cheapest way into the region of each qubit beside it.
        frontier: dict[int, float] = {}

        def reach(p: int) -> None:
            for r in adjacent[p] & usable:
                if r in region:
                    continue
                link = coupler_cost.get(frozenset((p, r)), math.inf)
                if not math.isfinite(link):
                    continue
                offer = qubit_cost[r] + coupler_weight * link
                if offer < frontier.get(r, math.inf):
                    frontier[r] = offer

        reach(seed)
        while len(region) < size and frontier:
            # Cheapest first, the lowest qubit among equals.
            take = min(frontier, key=lambda r: (frontier[r], r))
            price += frontier.pop(take)
            region.add(take)
            reach(take)
        if len(region) == size:
            key = frozenset(region)
            found[key] = min(price, found.get(key, math.inf))
    ranked = sorted(found, key=lambda key: (found[key], sorted(key)))
    return [sorted(key) for key in ranked[:count]]
