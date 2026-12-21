# Finite attainment and undecidability for noisy channel simulation

Start with the [39-page manuscript](output/pdf/PC6847-thresholds.pdf). This is a local mathematical research draft on [Physics Commons PC-6847](https://openrsi.foundation/openrsi-physics/commons/p/PC-006847/). It concerns the general one-shot problem with a finite mixed bath, an integer supply of pure work qubits and arbitrary input references. The registered qutrit Lean milestone was already addressed by [Han](https://github.com/OpenRSI-Foundation/physics-commons/issues/408).

## What the new results say

At a fixed budget of w pure qubits, put k = 2^w. Write e_w for the infimum of achievable worst-case purified errors. The universal threshold D_k is given by equation (3) on page 3. Every individual finite target admits a simulation strictly below it. At and above the threshold the budget therefore always suffices.

| New claim | Precise scope | Proof route |
|---|---|---|
| Theorem 1 on strict separation | Fix any real tolerance strictly between zero and D_k. There are rational bounds on its two sides. Distinguishing infima strictly outside the two bounds is undecidable. The costs differ by exactly one bit throughout the intervening interval. | Sections 2–5 and Appendix A, pages 2–13 and 20–25. This route allows unbounded growth of both bath dimensions. |
| Theorem 2 on finite attainment | Fix any nonnegative tolerance below D_k whose **square** is rational. Even if the infimum is promised equal to that tolerance, deciding finite attainment is undecidable. The two costs are w and w+1. | Section 3.6 for zero. Sections 3 and 6 with Appendix B for positive tolerances, using the scalar and free estimates of Appendix A. |
| Theorem 3 on nonattainment | With unrestricted complex entries, every value in the half-open interval from zero to D_k can be an unattained infimum. The cost at that value can be w+1. | Sections 3.6 and 5.3, pages 7 and 12–13. The positive-error construction uses the exact conclusion of Lemma 1 when the supporting optimizer exists. |
| Strict separation with prescribed smaller infimum | A second construction also specifies the smaller infimum as a rational number below the target tolerance. | Section 6.6, page 18. The construction uses a finite optimizer from Proposition 2. |
| Computability | For fixed positive algebraic tolerance below D_k the ordinary decision language on rational square unital channels is complete for recursively enumerable sets under computable reductions. There is no computable bound on sufficient bath sizes in the stated promises. | Section 7, pages 18–19. The hardness input is the explicit assignment problem of Culf and Mastel. Membership uses a real-closed-field test at each size. |

Both undecidability theorems use rational real and imaginary parts of the channel entries. The system dimension varies. The strict result at a fixed arbitrary real tolerance is an existence statement about one rational reduction around that tolerance. It needs no finite description of the real number. The prescribed-infimum result imposes a separate rational-square hypothesis. The exact upper endpoint D_k is excluded from both promises.

## Relation to the existing public manuscript

The reference version is [Physics Commons #4431](https://github.com/OpenRSI-Foundation/physics-commons/issues/4431) at [a034b074fc11](https://github.com/bochencs/pc6847-unital-channel-noisy-operations-work-bounds/tree/a034b074fc11a47a41b4898d6fa40fea04302ab5). Its **19 pages already include the qutrit Weyl classification** in Section 8. The earlier 15-page version has been superseded for this comparison.

That 19-page article also contains the fixed-size optimal fidelity test, strict improvement for individual channels below the universal threshold, the dimension-free curve and a small-positive-tolerance undecidability result at particular budgets. Section 2 and Appendix A.1–A.3 of this draft recall the relevant facts and proofs. The new reductions do not require the qutrit Weyl classification.

The new parts are the single-probe average Choi gap, the separate exact coloring promise, extraction under two independently controlled bath rotations, the covariant examples with a sharp Bell probe, and the finite optimizing construction for every prescribed rational squared error in range. The last construction is the longest part. Its proof occupies Appendix B. The local comparison fixes a revision and makes no claim about later submissions, review or grading.

## How to check the argument

- For the first promise, check the constant number of labels per constraint on pages 5–6. Then inspect equations (O2)–(O12) on pages 8–10. Equation (O15) is uniform over all potential second systems and all physical bath sizes.
- For equality, first check how Proposition 2 implies the two inequalities (F1) in Section 6.4. The same proof recovers an exact finite zero-work unitary when the fidelity deficit vanishes. This step is essential for finite attainment.
- In Appendix B, Lemma B1 controls general contractions and equation (B8) identifies the sign of the contribution from one four-element block. Lemma B2 enforces scalar partial traces exactly. Lemmas B3 and B4 control the first variation and a finite-degree trial. Equation (B25) and Section B.6.2 fix the sign of the total error. Section B.7 ensures rational channel entries.
- The graph inputs are external theorems. Section 3.1 gives the exact cited statements and the uses of the finite-dimensional and closure models. The article contains no new Lean formalization.

## Reproducing the finite checks

The [test summary](checks/results.txt) records seven scripts run with Python 3.12 and NumPy 2.5. The [check notes](CHECKS.md) explain their coverage. The tests address algebra and finite examples. They cannot establish undecidability, prove a uniform estimate over all bath sizes or certify an external review.

With Python 3 and NumPy available, run the following from this directory.

    python3 -B replay.py

To rebuild the manuscript as well, use a TeX installation with pdfLaTeX, qpdf and Poppler.

    python3 -B replay.py --pdf

The optional step compiles in a temporary directory, checks PDF syntax and compares layout-preserving extracted text. TeX versions and installed fonts can change page breaks. The [main source](source/thresholds.tex) includes all sections. The vector figure is supplied. Its optional generator, [build_range.py](source/build_range.py), uses ReportLab and runs from the source directory.

[SHA256SUMS.txt](SHA256SUMS.txt) covers the files in this package except the checksum list itself. The archive does not include the earlier article or require the original working directory.

