"""Integer verification of the exterior adjacency bound at a peak with five labels."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path

SCALE = 10**7
LIMIT = 234000
ORDERS = [p for p in permutations(range(5))
          if all(p.index(i) < p.index(j) for i in range(5) for j in range(i+2, 5))]
GAPS = list(product(range(1, 4), repeat=4))


def flag(j, side, gaps):
    """Slot next to the left (0) or right (1) endpoint, identified at gap two."""
    assert 0 <= j < 4 and gaps[j] >= 2 and side in (0, 1)
    return j, side if gaps[j] == 3 else 0


def swap(gaps, j, step, new_size=1):
    """Move a single intervening label across an endpoint of the gap."""
    new = list(gaps)
    new[j] = new_size
    if 0 <= j + step < 4:
        new[j + step] = min(3, 1 + new[j + step])
    return tuple(new)


def main():
    costs = json.loads(Path(__file__).with_name("poset_exterior_costs.json").read_text())
    assert all(type(v) is int and v > 0 for v in costs.values())
    constant = defaultdict(int)
    flags = defaultdict(lambda: defaultdict(int))

    # Build the score in units of 1 / (100 * SCALE).
    # A cell gets the sum of a constant and coefficients on Boolean flags.
    simple = ("p01", "p12", "g01::2", "m02", "m03", "m04")
    for order in ORDERS:
        for gaps in GAPS:
            rank = [sum(gaps[:order.index(i)]) for i in range(5)]
            x, y, z, u, v = rank
            terms = (100*(y < x)-29, 100*(z < y)-29,
                     100*(x-y >= 3)-36*(x-y >= 2),
                     100*(z-x-2), 100*(u-x-3), 100*(v-x-4))
            constant[order, gaps] = sum(costs[k] * t for k, t in zip(simple, terms))
            # Subtract the indicator that y is immediately followed by a marked exterior label.
            j = order.index(1)
            assert j < 4
            if gaps[j] >= 2:
                flags[order, gaps][flag(j, 0, gaps)] -= 100*SCALE

    for code, weight in costs.items():
        if code in simple:
            continue
        w = 100*weight
        digits = tuple(map(int, code[1:]))
        order, gaps, j = digits[:5], digits[5:9], digits[9]
        assert order in ORDERS and gaps in GAPS and 0 <= j < 4
        if code[0] in ("s", "u"):
            # A gap-two swap, either unrestricted or with a nonmarked middle label.
            assert len(digits) == 10 and gaps[j] == 2
            restricted = code[0] == "u"
            constant[order, gaps] += w
            if restricted:
                flags[order, gaps][flag(j, 0, gaps)] -= w
            for step in (-1, 1):
                target = swap(gaps, j, step)
                constant[order, target] -= w
                if restricted and 0 <= j+step < 4:
                    flags[order, target][flag(j+step, int(step == -1), target)] += w
            continue

        assert len(digits) == 12
        side, action = digits[10:]
        source = flag(j, side, gaps)
        flags[order, gaps][source] += w
        if code[0] == "r":
            # A unit-gap swap in the block, preserving the exterior slot.
            assert 0 <= action < 4 and gaps[action] == 1
            other = list(order)
            other[action], other[action+1] = other[action+1], other[action]
            assert tuple(other) in ORDERS
            flags[tuple(other), gaps][source] -= w
        else:
            # Slide a marked exterior label across the adjacent block label.
            assert code[0] == "f" and action in (0, 1)
            step = 2*action - 1
            assert 0 <= j+step < 4 and source == flag(j, action, gaps)
            for size in ([1] if gaps[j] == 2 else [2, 3]):
                target = swap(gaps, j, step, size)
                slot = flag(j+step, 1-action, target)
                flags[order, target][slot] -= w

    # For each orbit all flags of chronological slots are unchanged by the bijection.
    worst = None
    orbits = 0
    for gaps in GAPS:
        groups = defaultdict(list)
        for order in ORDERS:
            key = tuple(frozenset(order[:j+1]) for j in range(4) if gaps[j] > 1)
            groups[key].append(order)
        for orbit in groups.values():
            total = 0
            coeffs = defaultdict(int)
            for order in orbit:
                total += constant[order, gaps]
                for slot, value in flags[order, gaps].items():
                    coeffs[slot] += value
            total += sum(min(0, v) for v in coeffs.values())
            assert total + len(orbit)*100*LIMIT > 0
            bound = Fraction(-total, len(orbit)*100*SCALE)
            worst = bound if worst is None else max(bound, worst)
            orbits += 1
    assert LIMIT * 10000 == SCALE * 234
    print(f"{len(costs)} terms, {orbits} orbits, exterior adjacency <= {worst} < .0234")


if __name__ == "__main__":
    main()
