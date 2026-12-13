"""Directly check the 13-task equality example without reading the certificates."""
from fractions import Fraction


PERIODS = "1000 2000/33 1000/17 400/13 125/8 1000/67 100/7 1000/73 250/19 1000/79 500/41 1500/133 5"
WORD = "ABCDGAFBECAHBDCAEGBFAICDBAHECBAGFDBACHEI"
ROTATIONS = {
    "A": (13,), "B": (11, 10), "C": (5, 4, 5, 1, 5, 4, 5, 2),
    "D": (12,), "E": (9,), "F": (8,), "G": (7,), "H": (6,), "I": (3,),
}


def expand():
    visits = {letter: 0 for letter in ROTATIONS}
    word = []
    for c in WORD * 4:
        tasks = ROTATIONS[c]
        word.append(tasks[visits[c] % len(tasks)])
        visits[c] += 1
    if len(word) != 160 or any(visits[c] % len(a) for c, a in ROTATIONS.items()):
        raise ValueError("Rotations do not come back to their initial states")
    return word


def main():
    periods = [Fraction(s) for s in PERIODS.split()]
    if min(periods) != 5 or max(periods) != 1000 or len(set(periods)) != 13:
        raise ValueError("Unexpected periods")
    if sum(1/p for p in periods) != Fraction(13, 15):
        raise ValueError("Unexpected density")
    word = expand()
    n = len(word)
    checks = 0
    for task, period in enumerate(periods, 1):
        a, b = period.numerator, period.denominator
        if word.count(task)*a < n*b:
            raise ValueError(f"Mean service too low for task {task}")
        for start in range(n):
            seen = 0
            for length in range(1, n+1):
                seen += word[(start+length-1) % n] == task
                if seen < length*b//a:
                    raise ValueError(f"Failure at task {task}, start {start}, length {length}")
                checks += 1
    print(f"PASS  D=13/15  period={n}  task-window checks={checks}  all means verified")


if __name__ == "__main__":
    main()
