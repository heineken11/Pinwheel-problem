"""Finite obstruction to the ten-task potential test at 13/15.
Run with Python 3.10+ and the standard library.
"""

from fractions import Fraction


def extend(states):
    result = set()
    for a, b, c, history in states:
        # D stands for any one of the seven period-11 tasks.
        for letter in "ABCD":
            aa = 0 if letter == "A" else a + 1
            bb = 0 if letter == "B" else b + 1
            cc = max(0, c + 2 - (21 if letter == "C" else 0))
            if aa >= 8 or bb >= 10 or cc >= 21:
                continue
            # Keep at most four A/B/C slots in any eleven-slot window.
            window = (history << 1) | int(letter != "D")
            if window.bit_count() <= 4:
                result.add((aa, bb, cc, window & ((1 << 10) - 1)))
    return result


def main():
    periods = [8, 10, Fraction(21, 2)] + [11] * 7
    density = sum(Fraction(1) / p for p in periods)
    potential = density - Fraction(1, 11)
    if potential >= Fraction(13, 15):
        raise ValueError("The chosen instance is outside the proposed bound")
    print(f"Density {density}, potential {potential}")
    states = {(0, 0, 0, 0)}
    for length in range(1, 75):
        states = extend(states)
        if not states:
            print(f"PASS. No prefix of length {length} survives.")
            return
    raise ValueError(f"{len(states)} states still reachable after 74 steps")


if __name__ == "__main__":
    main()
