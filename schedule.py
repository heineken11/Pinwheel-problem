#!/usr/bin/env python3
"""Construct a periodic pinwheel schedule using exact arithmetic (Python 3.10+).

Use one argument per period, with an optional :count for repeated tasks.
Each period is an integer, finite decimal or fraction. Examples:

  python schedule.py 5 7:3 10:2 --slots 30
  python schedule.py 12:10 --slots 40
  python schedule.py 1000000000:800000000 --slots 15

Periods must be at least 5. Total density up to 13/15 is supported.
Each task of period a must receive at least floor(h/a) visits in every h
consecutive slots. The cover files belong in the adjacent covers directory.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from heapq import heappop, heappush
from itertools import count, cycle, islice
from math import gcd, lcm
from pathlib import Path
from string import ascii_lowercase, ascii_uppercase

THRESHOLD = Fraction(43, 50)
DENSITY = Fraction(13, 15)
WEIGHT_LIMIT = Fraction(129, 50)
SMALL = Fraction(1, 30)
LARGE = Fraction(1, 16)
MARKER = Fraction(17, 600)
COVERS = Path(__file__).resolve().parent / "covers"


def parse_tasks(specs):
    counts = Counter()
    for spec in specs:
        a, sep, n = spec.partition(":")
        try:
            period = Fraction(a)
            copies = int(n) if sep else 1
        except (ValueError, ZeroDivisionError) as err:
            raise ValueError(f"Expected period[:count], got {spec!r}") from err
        if period < 5 or copies < 1:
            raise ValueError("Periods must be at least 5 and counts must be positive.")
        counts[period] += copies
    if not counts:
        raise ValueError("Provide at least one task.")
    load = sum(m / a for a, m in counts.items())
    bound = DENSITY
    if sum(counts.values()) >= 10:
        bound = max(bound, THRESHOLD + 1/max(counts))
    if load > bound:
        raise ValueError(f"Load {load} exceeds {bound}. This method gives no conclusion.")
    return counts, load


@dataclass(frozen=True)
class Node:
    """A round-robin block of consecutive task IDs, or two alternating children."""
    rate: Fraction
    rotation: int
    start: int = 0
    children: tuple = ()

    def task(self, visit):
        node = self
        while node.children:
            node = node.children[visit % 2]
            visit //= 2
        return node.start + visit % node.rotation

    def describe(self):
        if self.children:
            return "(" + " | ".join(x.describe() for x in self.children) + ")"
        if self.rotation == 1:
            return f"T{self.start}"
        return f"[T{self.start}..T{self.start + self.rotation - 1}]"


def merge(left, right):
    # Every block with at least 2k visits gives each child at least k.
    return Node(2 * max(left.rate, right.rate),
                2 * lcm(left.rotation, right.rotation), children=(left, right))


def marker_roots(state):
    """Replay the ordinary list evolution, preserving its old minimum."""
    # The first member is the marker. In the remaining list carry the
    # original comparison rate and the actual service tree separately.
    pending = [(node.rate, node) for node in state[1:]]
    while len(pending) > 9:
        pending.sort(key=lambda pair: pair[0])
        (b, left), (c, right) = pending[:2]
        if c >= 2*b:
            raise ValueError("Unexpected change of minimum in marker replay.")
        pending[:2] = [(2*b, merge(left, right))]
    roots = [node for _, node in pending]
    # Raising each bulk rate to at least LARGE leaves strict slack.
    # A further arbitrarily small increase puts it inside the cover.
    if (state[0].rate >= MARKER or min(x.rate for x in roots) <= MARKER
            or max(x.rate for x in roots) > Fraction(1, 5)
            or sum(max(x.rate, LARGE) for x in roots) >= Fraction(133, 150)):
        raise ValueError("Marker reduction is outside the verified region.")
    return sorted(roots, key=lambda x: x.rate, reverse=True) + [state[0]]


def folded(counts):
    """Return the chosen cover name and roots of the service trees."""
    queue = []
    order = count()

    def push(node, copies=1):
        heappush(queue, (node.rate, next(order), node, copies))

    def pop():
        _, _, node, copies = heappop(queue)
        if copies > 1:
            push(Node(node.rate, node.rotation, node.start + node.rotation), copies - 1)
        return node

    start = 1
    for a, m in counts.items():
        push(Node(1/a, 1, start), m)
        start += m
    size = start - 1
    crossing = None
    while size > 10:
        _, _, node, copies = queue[0]
        if copies >= 2 and 2*node.rate < MARKER:
            # Batched folds leave a rate below MARKER. Their parent blocks
            # can rotate directly through consecutive equal-period tasks.
            heappop(queue)
            pairs = min(copies // 2, size - 10)
            push(Node(2*node.rate, 2*node.rotation, node.start), pairs)
            if copies > 2*pairs:
                push(Node(node.rate, node.rotation, node.start + 2*pairs*node.rotation),
                     copies - 2*pairs)
            size -= pairs
        else:
            a, b = pop(), pop()
            parent = merge(a, b)
            if a.rate < MARKER <= min(parent.rate, queue[0][0]):
                # Last state before the minimum reaches MARKER. The
                # remaining queue is small because all its rates are large.
                rest = [pop() for _ in range(size - 2)]
                crossing = [a, b] + rest
                for item in rest:
                    push(item)
            push(parent)
            size -= 1
    roots = [pop() for _ in range(size)]
    if size < 10:
        return f"n{size}", roots[::-1]
    b = roots[1].rate
    if b <= SMALL:
        return "small", roots[::-1]
    if b <= LARGE:
        weight = sum(3*x.rate - max(0, LARGE-x.rate) for x in roots[1:])
        if weight <= WEIGHT_LIMIT:
            return "middle", roots[::-1]
    elif sum(x.rate for x in roots[1:]) <= THRESHOLD:
        return "large", roots[::-1]
    if roots[0].rate < MARKER:
        crossing = roots
    if crossing is None:
        raise ValueError("Missing state for the marker construction.")
    return "marker", marker_roots(crossing)


def fits(positions, period, rate):
    """Test every cyclic window using the mean and exact strict gap bounds."""
    c = len(positions)
    a, b = rate.numerator, rate.denominator
    if c*b < period*a:
        return False
    t = positions + [x + period for x in positions]
    for k in range(1, c + 1):
        for i in range(c):
            if (t[i+k] - t[i] - 1)*a >= k*b:
                return False
    return True


def options(roots):
    yield roots
    if len(roots) == 10:
        # Splitting a nine-letter capacity in half serves two adjacent rates.
        # Sorting capacities places the equal halves consecutively.
        for i in range(9):
            pair = merge(*roots[i:i+2])
            yield sorted(roots[:i] + [pair] + roots[i+2:],
                         key=lambda x: x.rate, reverse=True)


def lookup(cover, roots):
    n = len(roots)
    if n <= 5:
        return ascii_uppercase[:n], roots

    trials = []
    for trial in options(roots):
        means = [(x.rate.numerator, x.rate.denominator) for x in trial]
        trials.append((trial, means))
    path = COVERS / f"{cover}.txt"
    if not path.is_file():
        raise ValueError(f"Missing cover file {path}.")
    with path.open(encoding="ascii") as f:
        for line in f:
            w = line.strip()
            if not w:
                continue
            p = len(w)
            counts = Counter(w)
            letters = ascii_lowercase[:len(counts)]
            if set(counts) != set(letters) or len(counts) not in (
                    (9, 10) if n == 10 else (n,)):
                raise ValueError(f"Invalid certificate word in {path}.")
            freq = sorted(counts.values(), reverse=True)
            indices = None
            for trial, means in trials:
                if len(trial) != len(freq):
                    continue
                if any(c*b < p*a for c, (a, b) in zip(freq, means)):
                    continue
                if indices is None:
                    indices = {s: [] for s in letters}
                    for i, s in enumerate(w):
                        indices[s].append(i)
                # Larger rates first. Every letter eligible for this rate
                # is eligible for all later ones, so greedy matching suffices.
                available = sorted(letters, key=counts.get, reverse=True)
                mapping = {}
                for label, node in zip(ascii_uppercase, trial):
                    for s in available:
                        if fits(indices[s], p, node.rate):
                            mapping[s] = label
                            available.remove(s)
                            break
                    else:
                        break
                else:
                    return "".join(mapping[s] for s in w), trial
    raise ValueError(f"No matching schedule in {path}. Check the installed certificate.")


def construct(specs):
    """Return load, base word, rotation trees by letter and a valid full period."""
    counts, load = parse_tasks(specs)
    word, roots = lookup(*folded(counts))
    groups = dict(zip(ascii_uppercase, roots))
    repeats = lcm(*(x.rotation // gcd(x.rotation, word.count(s))
                    for s, x in groups.items()))
    return load, word, groups, repeats * len(word)


def slots(word, groups):
    """Generate task labels lazily without expanding the whole schedule."""
    visits = Counter()
    for s in cycle(word):
        yield f"T{groups[s].task(visits[s])}"
        visits[s] += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tasks", metavar="period[:count]", nargs="+")
    parser.add_argument("--slots", type=int, default=0, metavar="N",
                        help="also print the first N slots in chronological order")
    args = parser.parse_args()
    if args.slots < 0:
        parser.error("--slots must be nonnegative")
    try:
        counts, _ = parse_tasks(args.tasks)
        load, word, groups, period = construct(args.tasks)
    except ValueError as err:
        parser.error(str(err))
    print(f"Load {load}   |   Base length {len(word)}   |   Full period {period} slots")
    start = 1
    for a, m in counts.items():
        name = f"T{start}" if m == 1 else f"T{start} through T{start+m-1}"
        print(f"  {name}   period {a}")
        start += m
    print(f"Repeat {word}")
    for s, group in groups.items():
        print(f"  {s} = {group.describe()}")
    print("At each (left | right), alternate starting on the left.")
    print("In each [range], cycle through tasks in increasing order.")
    print("Continue every rotation across repetitions of the word.")
    if args.slots:
        print(f"First {args.slots} slots")
        seq = islice(slots(word, groups), args.slots)
        while row := list(islice(seq, 16)):
            print(" ".join(row))


if __name__ == "__main__":
    main()
