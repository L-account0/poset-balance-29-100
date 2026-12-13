"""Exact certificate for the five-label path at a displacement maximum."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path

from verify_poset_0278 import packed_height

CAP = F(".29")
FLOOR = F(".905")
THRESHOLDS = {
    (0, 1): 64, (1, 2): 51, (2, 3): 42, (3, 4): 35,
    (0, 2): 17, (1, 3): 16, (2, 4): 15, (0, 3): 9,
    (1, 4): 9, (0, 4): 7,
}


def add_last(relations, last):
    """The predecessors of a new maximum-height label form an order ideal."""
    for bits in product((False, True), repeat=last):
        if all(not bits[j] or bits[i] for i, j in relations):
            yield relations | {(i, last) for i in range(last) if bits[i]}


def caps(i, j):
    return j - FLOOR * i


def threshold(i, j):
    t = F(THRESHOLDS[i, j], 100)
    assert 0 < t <= F(".66") and packed_height(t, CAP) > caps(i, j)
    return t


def gap_lower(d, i, j):
    if d > 0:
        return d
    return -min(2, -d) - (d <= -3) / threshold(i, j)


def score(code, positions, relations):
    kind = code[0]
    if kind == "b":
        j = int(code[1:])
        return sum(gap_lower(positions[i+1] - positions[i], i, i+1)
                   for i in range(j)) - j
    i, j = int(code[1]), int(code[2])
    d = positions[j] - positions[i]
    if kind == "m":
        return gap_lower(d, i, j) - caps(i, j)
    assert (i, j) not in relations
    if kind == "p":
        return (d < 0) - CAP
    assert kind == "g"
    level = int(code.split("::")[1])
    assert 1 <= level <= 2
    return (d < -level) - (1 - threshold(i, j)) * (d <= -level)


def swaps(k, costs, orders):
    """Each swap charges the source once and both possible targets negatively."""
    charges = defaultdict(int)
    for code, weight in costs.items():
        if code[0] != "s":
            continue
        digits = tuple(map(int, code[1:]))
        order, gaps, j = digits[:k], digits[k:-1], digits[-1]
        assert order in orders and len(gaps) == k - 1
        assert all(1 <= x <= 3 for x in gaps) and gaps[j] == 2
        charges[order, gaps] += weight
        for neighbor in (j - 1, j + 1):
            target = list(gaps)
            target[j] = 1
            if 0 <= neighbor < len(gaps):
                target[neighbor] = min(3, 1 + target[neighbor])
            charges[order, tuple(target)] -= weight
    return charges


def check(k, relations, costs):
    assert all(type(v) is int and v > 0 for v in costs.values())
    orders = [o for o in permutations(range(k))
              if all(o.index(i) < o.index(j) for i, j in relations)]
    charges = swaps(k, costs, orders)
    terms = [(c, w) for c, w in costs.items() if c[0] != "s"]
    minima = []
    for gaps in product(range(1, 4), repeat=k-1):
        orbits = defaultdict(list)
        for order in orders:
            pos = {x: sum(gaps[:idx]) for idx, x in enumerate(order)}
            # A run boundary fixes the set of labels strictly to its left.
            key = tuple(frozenset(order[:j+1]) for j, g in enumerate(gaps) if g > 1)
            value = charges.get((order, gaps), 0)
            for code, weight in terms:
                value += weight * score(code, pos, relations)
            orbits[key].append(value)
        for orbit in orbits.values():
            minima.append(sum(orbit, F(0)) / len(orbit))
    assert min(minima) > 0
    return len(minima), min(minima)


def main():
    assert FLOOR == packed_height(F(1), CAP)
    for pair in THRESHOLDS:
        threshold(*pair)
    table = json.loads(Path(__file__).with_name("poset_peak_path_costs.json").read_text())
    cases = orbits = 0
    margin = None
    survivors = [set()]  # The rightmost maximum forces the first pair incomparable.
    for k in (3, 4, 5):
        pending = []
        for prior in survivors:
            for rels in add_last(prior, k-1):
                name = str(k) + "".join(f"{i}{j}" for i, j in sorted(rels))
                if name not in table:
                    pending.append(rels)
                    continue
                count, minimum = check(k, rels, table.pop(name))
                cases += 1
                orbits += count
                margin = min(margin, minimum) if margin is not None else minimum
        survivors = pending
        print(f"At {k} labels the remaining relations are {list(map(sorted, survivors))}")
    assert not table and survivors == [
        {(i, j) for i, j in combinations(range(5), 2) if j >= i + 2}
    ]
    print(f"Excluded {cases} cases on {orbits} orbits, minimum margin {margin}")


if __name__ == "__main__":
    main()
