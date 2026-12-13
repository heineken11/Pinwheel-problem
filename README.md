# The 13/15 density bound for real-period pinwheel scheduling

This AI-assisted research draft proposes a computer-assisted proof for all finite numbers of tasks and distinct real periods at least five. It has not been peer reviewed or formalized in a proof assistant.

Each slot serves one task. A task of period a must receive at least floor(h/a) visits in every block of h slots. Write D for the sum of the reciprocal periods. The theorem gives a periodic schedule whenever D ≤ 13/15, including equality. There are infeasible examples arbitrarily close above this threshold. The result leaves the decision problem for individual higher-density instances open.

Read [the paper](Pinwheel-unrestricted.pdf) or build [the self-contained source](Pinwheel-unrestricted.tex) twice with pdfLaTeX. Section 3 gives the reconstruction retaining a rare task, Section 4 specifies the eight continuous regions, and Section 7 explains why the stronger ten-task potential test fails.

## Reproduce the checks

Use Python 3.10 or later and GCC or Clang with C++17 and signed 128-bit integer support. Linux and WSL are suitable. The supplied run used Python 3.12.16 and GCC 14.2.0 on Linux. No solver, network access or external data is needed. Verification can take several minutes. Progress appears as each region finishes.

~~~sh
python verify.py --audit
python check_boundary.py
~~~

The first command validates the SHA-256 digests of all eight certificate files, builds both checkers, verifies all eight regions twice, runs the auxiliary counterexample check and replays constructor examples. Omit the audit flag for the primary proof alone. Both verifiers reject an incomplete cover. The second command checks the paper’s equality example directly from its stated schedule.

The verification logs in this archive record the two C++ checks run separately, the constructor tests and the direct example check. Each uses the files packaged here. The optional GitHub Actions workflow runs locally reproducible commands.

## Construct a schedule

Give the periods in order as integers, exact fractions or finite decimals. A suffix such as 12:10 requests ten distinct tasks of period 12. Identical periods are grouped in order of first appearance. The printed mapping identifies all task numbers. The program can also handle the paper's potential bound when there are at least ten tasks. Rejection outside the proven bounds gives no conclusion about feasibility.

The paper's example has thirteen distinct periods and D = 13/15. Its 40-letter base word and alternating assignments yield a 160-slot schedule.

~~~sh
python schedule.py 1000 2000/33 1000/17 400/13 125/8 1000/67 100/7 1000/73 250/19 1000/79 500/41 1500/133 5 --slots 160
~~~

A second example retains the third task during the reconstruction. It has density 433/500, a base word of 22 letters and a full period of 44 slots.

~~~sh
python schedule.py 1000 50 1000/21 1000/39 1000/77 2000/177:8 --slots 44
~~~

All rotations continue across repetitions of the base word. The full period is a valid repeat length and may exceed the smallest possible one. The constructor uses exact rational inputs. The mathematical proof covers arbitrary real periods through its endpoint argument.

## Inspect the proof

| Path | Purpose |
|---|---|
| covers/*.txt | One explicit cyclic word per line, 246,022 words in total |
| SHA256SUMS | SHA-256 digests for the eight cover files |
| check_rates.cpp | Circular gaps, exact ordered endpoints and a recursive partition by first failed coordinate |
| audit.cpp | A separate implementation deriving endpoints from service deficits and using binary cuts |
| verify.py | Fresh build and check driver |
| schedule.py | Periodic schedule constructor using the certificates and alternating folds |
| test_schedule.py | Constructor tests including the transition to the retained task, ties and boundary rates |
| check_boundary.py | All 332,800 task-window checks and mean constraints for Section 8 |
| check_obstruction.py | Finite prefix search supporting the hand proof in Section 7 |
| verification.txt | Recorded verification results |

A and B in the examples are labels of the underlying service trees. In the certificate files lower-case symbols represent schedulable letters. For an n-task file they range from a through the nth letter. A ten-task region also admits a word on nine letters when one letter is split between two tasks. All capacities are recomputed by the verifier. Word generation and search heuristics are outside the trusted argument.

The two checkers share the region definitions and input words. They use different methods to reconstruct capacities and cover the continuum. Their box and node counts differ because they treat redundant bounds and subdivisions differently. Both rely on the mathematical reduction in the paper. Neither constitutes an external peer review.

## Background

- [Fujiwara, Gutowski, Ouchi and Wolff, Section 6](https://arxiv.org/abs/2611.10624)
- [Wu and Peng, four real period values](https://hexagonmath.org/pdf/2612.00093v2)
