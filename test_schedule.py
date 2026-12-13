"""Replay two whole cycles for small samples of the exact constructor."""
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
from random import Random
import unittest
from unittest.mock import patch

import schedule as scheduler
from fractions import Fraction


class ConstructorTests(unittest.TestCase):
    def replay(self, data):
        specs = data.split()
        counts, load = scheduler.parse_tasks(specs)
        answer_load, word, groups, period = scheduler.construct(specs)
        self.assertEqual(answer_load, load)
        rates = [1/a for a, copies in counts.items() for _ in range(copies)]
        seq = list(islice(scheduler.slots(word, groups), 2*period))
        self.assertEqual(seq[:period], seq[period:])
        self.assertEqual(set(seq), {f"T{i+1}" for i in range(len(rates))})
        # At each position, debt measures the maximum service deficit
        # of all suffixes ending there. Strict debt < 1 is necessary
        # and sufficient. The mean test allows removing whole periods.
        for i, rate in enumerate(rates, 1):
            task = f"T{i}"
            a, b = rate.numerator, rate.denominator
            self.assertGreaterEqual(seq.count(task)*b, 2*period*a)
            debt = 0
            for symbol in seq:
                debt = max(0, debt + a - b*(symbol == task))
                self.assertLess(debt, b)
        return len(groups)

    def branch(self, data, name):
        counts, _ = scheduler.parse_tasks(data.split())
        chosen, roots = scheduler.folded(counts)
        self.assertEqual(chosen, name)
        self.replay(data)
        return roots

    def test_boundaries(self):
        self.branch("30:10", "small")
        self.branch("29:10", "middle")
        self.branch("16:10", "middle")
        self.branch("15:10", "large")
        # Eight rates 99/1000 and one 68/1000 give exactly Q = 43/50.
        self.branch("200 250/17 1000/99:8", "large")
        self.branch("200 1000/69 1000/99:8", "marker")
        self.branch("150 15 10:7 75/7", "large")
        # A rate below 1/16 is lifted using the spare bulk budget.
        self.branch("375 125/7 1000/101:8", "marker")
        # At Q=43/50, b=1/16, the second budget is exactly 129/50.
        # The total exceeds T, so the potential-only branch is needed.
        self.branch("16:2 3200/319:8", "middle")

    def test_marker_reversal(self):
        # The nominal folds create 0.040, then 0.078, then 0.154.
        # The minimum first reaches 17/600 in the second fold.
        # Replaying from just before it keeps 0.021 as a separate task
        # and produces 0.080 and 0.160 in place of 0.078 and 0.154.
        roots = self.branch(
            "1000 50 1000/21 1000/39 1000/77 2000/177:8", "marker")
        self.assertEqual(roots[0].rate, Fraction(4, 25))
        self.assertEqual(roots[-1].rate, Fraction(21, 1000))
        self.assertEqual(roots[-1].start, 3)
        self.assertEqual(roots[0].rotation, 8)
        # Equality at 17/600 is the new minimum, so the state before
        # this transition supplies the marker.
        roots = self.branch(
            "1000 600/17:2 300/17 25/2:2 4000/337:7", "marker")
        self.assertEqual(roots[-1].rate, Fraction(1, 1000))
        # Here the total equals 13/15 and the starting minimum survives.
        roots = self.branch("375 125/12:9", "marker")
        self.assertEqual(roots[-1].rate, Fraction(1, 375))

    def test_examples(self):
        for data in [
            "5", "5 6:4", "5 7:3 10:2", "9:7", "10:8", "11:9", "12:10",
            "13:11", "11:10", "5 20/3 100/13 10 100/9 100/7 50/3 25 50 150", "15:12", "6:2 10:2 12:2 18 42:2 50:2", "10:6 22 33 500:2",
            "30:8 31:10 87:20", "5 6 7 11 15 18 50 75 110 190", "12.5:8 90/7 50 80",
            "14:11", "100:76", "16:8 40:7 72:9 500:8 600:4"
        ]:
            with self.subTest(data=data):
                self.replay(data)

    def test_both_word_types(self):
        # These tiny fixtures force a specific representation even if the
        # installed cover has multiple matching words of either type.
        for letters, word in ((9, "abcdeafghi"), (10, "abcdefghij")):
            with self.subTest(letters=letters), TemporaryDirectory() as tmp:
                for name in ("small", "marker"):
                    (Path(tmp) / f"{name}.txt").write_text(word, encoding="ascii")
                with patch.object(scheduler, "COVERS", Path(tmp)):
                    self.assertEqual(self.replay("84:10"), letters)
                    self.assertEqual(self.replay("375 125/12:9"), letters)

    def test_exact_threshold(self):
        # Three rational vectors for each dimension from 6 to 22.
        # The weights are sampled, then normalized to density exactly 13/15.
        rng = Random(1701315)
        for n in range(6, 23):
            for j in range(3):
                with self.subTest(n=n, sample=j):
                    while True:
                        weights = [rng.randint(2, 1000) for _ in range(n)]
                        if 13*max(weights) <= 3*sum(weights):
                            break
                    data = [str(Fraction(15*sum(weights), 13*x)) for x in weights]
                    self.assertEqual(scheduler.parse_tasks(data)[1], Fraction(13, 15))
                    self.replay(" ".join(data))

    def test_paper_example(self):
        from check_boundary import PERIODS, expand
        load, word, groups, period = scheduler.construct(PERIODS.split())
        self.assertEqual(load, Fraction(13, 15))
        seq = islice(scheduler.slots(word, groups), period)
        self.assertEqual([int(t[1:]) for t in seq], expand())
        self.branch(PERIODS, "marker")

    def test_large_batch(self):
        _, word, groups, _ = scheduler.construct(["1000000000:800000000"])
        seq = list(islice(scheduler.slots(word, groups), 32))
        self.assertEqual(len(seq), 32)
        self.assertTrue(all(1 <= int(s[1:]) <= 800000000 for s in seq))

    def test_invalid(self):
        for data in [[], ["4"], ["5:0"], ["5:10"], ["10:10"], ["x"]]:
            with self.subTest(data=data), self.assertRaises(ValueError):
                scheduler.construct(data)


if __name__ == "__main__":
    unittest.main()
