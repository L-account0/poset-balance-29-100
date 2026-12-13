"""Exact marked-ideal checks for the displacement near the first incomparable edge."""

from functools import cache
from itertools import permutations, product
from operator import itemgetter


# Each key lists the predecessor masks on the marked labels.
# Values are ten times the weights for successive comparisons of marks.
CERTIFICATES = {
    (0, 0, 0): (60, 110),
    (0, 0, 2): (50, 0),
    (0, 0, 3): (60, 0),
    (0, 1, 0, 0): (0, 50, 100),
    (0, 1, 0, 1): (0, 50, 70),
    (0, 1, 0, 3): (0, 90, 70),
    (0, 1, 0, 4): (0, 50, 0),
    (0, 1, 0, 5): (0, 40, 0),
    (0, 1, 0, 7): (0, 40, 0),
    (0, 0, 1, 0): (180, 136, 245),
    (0, 0, 1, 2): (130, 0, 0),
    (0, 0, 1, 5): (70, 110, 0),
    (0, 0, 1, 7): (170, 110, 0),
    (0, 0, 1, 1, 1): (0, 20, 60, 100),
    (0, 0, 1, 1, 2): (30, 40, 80, 90),
    (0, 0, 1, 1, 3): (20, 50, 110, 110),
    (0, 0, 1, 1, 5): (30, 70, 90, 60),
    (0, 0, 1, 1, 7): (100, 130, 120, 80),
    (0, 0, 1, 1, 9): (0, 10, 60, 0),
    (0, 0, 1, 1, 11): (0, 0, 50, 0),
    (0, 0, 1, 1, 13): (0, 40, 30, 0),
    (0, 0, 1, 1, 15): (0, 0, 60, 0),
    (0, 0, 1, 3, 1): (30, 0, 40, 100),
    (0, 0, 1, 3, 2): (81, 0, 0, 26),
    (0, 0, 1, 3, 3): (100, 0, 0, 40),
    (0, 0, 1, 3, 5): (210, 100, 10, 40),
    (0, 0, 1, 3, 7): (140, 0, 10, 50),
    (0, 0, 1, 3, 11): (70, 0, 20, 0),
    (0, 0, 1, 3, 15): (110, 0, 0, 0),
}
FREE_LAST = (0, 0, 1, 0)
EARLY = {(0, 0, 0): 2, (0, 1, 0, 0): 1, FREE_LAST: 3}


def ideals(pred):
    for subset in range(1 << len(pred)):
        if all(mask & ~subset == 0 for i, mask in enumerate(pred) if subset >> i & 1):
            yield subset


def check_coverage():
    required = set()
    for start in ((0, 0), (0, 1, 0)):
        for mask in ideals(start):
            prefix = start + (mask,)
            if prefix != (0, 0, 1):
                required.add(prefix)
    for mask in ideals((0, 0, 1)):
        prefix = (0, 0, 1, mask)
        if mask in (1, 3):
            for last in ideals(prefix):
                required.add(prefix + (last,) if last else FREE_LAST)
        else:
            required.add(prefix)
    assert required == set(CERTIFICATES)


@cache
def count_gaps(bounds, target):
    """Count weakly increasing gap choices and sum the target mark's gap."""
    counts = [1] * bounds[0]
    costs = list(range(bounds[0])) if target == 0 else [0] * bounds[0]
    for j, bound in enumerate(bounds[1:], 1):
        next_counts, next_costs = [], []
        size = cost = 0
        for gap in range(bound):
            if gap < len(counts):
                size += counts[gap]
                cost += costs[gap]
            next_counts.append(size)
            next_costs.append(cost + (gap * size if j == target else 0))
        counts, costs = next_counts, next_costs
    return sum(counts), sum(costs)


def valid_orders(pred, weights, subset):
    n = len(pred)
    prefix = [i for i in range(n) if subset >> i & 1]
    suffix = sorted(set(range(n)) - set(prefix))
    for order in permutations(prefix):
        seen = 0
        for label in order:
            if pred[label] & ~seen:
                break
            seen |= 1 << label
        else:
            full = order + tuple(suffix)
            positions = [full.index(i) for i in range(n)]
            fee = sum(w for i, w in enumerate(weights) if positions[i] > positions[i + 1])
            target = positions[-1]
            yield order, target, 100 * fee + 1000 * (target - n + 1)


def check(pred, weights):
    n = len(pred)
    assert len(weights) == n - 1 and all(w >= 0 for w in weights)
    assert 0 < sum(weights) <= 561
    threshold = 1200 + 29 * sum(weights) + 1000 * (pred == FREE_LAST)
    if pred in EARLY:
        assert 100 * weights[-1] - 1000 * (n - 1 + EARLY[pred]) >= threshold

    baseline = min(cost for _, _, cost in valid_orders(pred, weights, (1 << n) - 1))
    limit = (threshold - baseline + 999) // 1000
    assert 1 <= limit <= 19
    checked = 0
    for subset in ideals(pred):
        if not subset >> (n - 1) & 1:
            continue
        orders = list(valid_orders(pred, weights, subset))
        if all(cost >= threshold for _, _, cost in orders):
            continue
        labels = [i for i in range(n) if subset >> i & 1]
        assert len(labels) >= 2
        projection = [
            (itemgetter(*(labels.index(i) for i in order)), target, cost - threshold)
            for order, target, cost in orders
        ]
        comparable = [(labels.index(i), labels.index(j)) for i in labels for j in labels
                      if pred[j] >> i & 1]
        for cutoffs in product(range(1, limit + 1), repeat=len(labels)):
            if any(cutoffs[i] > cutoffs[j] for i, j in comparable):
                continue
            score = 0
            for permute, target, cost in projection:
                size, gaps = count_gaps(permute(cutoffs), target)
                score += cost * size + 1000 * gaps
            assert score >= 0, (pred, subset, cutoffs, score)
            checked += 1
    count_gaps.cache_clear()
    return checked


if __name__ == "__main__":
    check_coverage()
    total = sum(check(pred, weights) for pred, weights in CERTIFICATES.items())
    print(f"{len(CERTIFICATES)} marked posets, {total} cutoff vectors checked")
