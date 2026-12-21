# Finite checks and reading notes

The seven programs are independent of the LaTeX build. They use deterministic enumerations, exact arithmetic or seeded numerical examples. The manuscript states and proves the estimates for general dimensions. A numerical test here can reveal a sign or normalization error but does not prove those estimates.

| Program | Target in the manuscript | Checks performed |
|---|---|---|
| [check_gap.py](checks/check_gap.py) | Sections 2 and 3 | Existing graph and purification tests from the 19-page work. The script checks 1,100 graph cases, 224,286 edges, measurement and polar formulas, and the decomposition of bath and work indices. |
| [check_orbit.py](checks/check_orbit.py) | Sections 3.2 and 4 | Counts 112 occurrences for both ordinary and repeated-vertex constraints. Checks the orbit components on 18 size triples, Schur averages in eight tests with 5,184 pairs of rotations, and Choi recovery at 16 dilation sizes. |
| [check_finite.py](checks/check_finite.py) | Sections 6.3 and 6.4 | Checks rational filler probabilities and dimensions for 3,980 parameter sets. Tests the polarized Gram formula, extraction of matrix units by signs, and the final Choi identity for 18 finite sizes and 90 bijections. |
| [check_universal.py](checks/check_universal.py) | Appendix A.1–A.3 | Earlier algebra tests for Wick counts, the linked cubic term and free words. Reproduces numerical values of the dimension-free threshold from zero to twelve work qubits. |
| [check_covariant.py](checks/check_covariant.py) | Appendix A.4–A.6 and Section 5.1 | Tests 11,464 formal chord expansions, finite Weyl covariance and truncation in three prime dimensions, 761 equality patterns, and 54 fidelity examples. |
| [check_full_rational.py](checks/check_full_rational.py) | Appendix B.3–B.5 | Tests 15,017 permutation pairs including 344 ordered pairs, 52 exact rational quaternion corrections, 285 inverse recurrences and 12 lists of clipped free operators. |
| [check_full_transfer.py](checks/check_full_transfer.py) | Appendix B.2 and B.6 | Checks 163,859 dummy insertions, 148,842 reversals, 157,036 open segments and 118,808 exposed residual cancellations. The finite enumeration is combinatorial. |

## Points requiring a mathematical check

**Section 3.** A single ideal-environment embedding and a single polar choice per distinct vector are needed across all constraint occurrences. The maximum of at most 112 local deviations bounds each constraint individually. Averaging their squares gives a constant times the global squared Bures error. Using the largest deviation across the entire graph would lose uniformity.

**Section 4.** The uniform label weights make the discarded first marginal a legal channel at the same work budget. The second measure is used only for estimates. Its density bound transfers both nonnegative errors in (O2). The fourth-moment comparison in (O8) follows after the sixth-moment estimate has controlled the isometry defect. The exact case uses identities at the given finite sizes.

**Section 6.** A single branch is selected after applying the physical channel. Its trace deficit and the deviation of its purification must both be retained in (F2). The added register on the input of the recovered unitary has size P₀. Its output register has size Q₀. These give equal total bath dimensions because the supported ratio is P₀/Q₀. The proof requires strictly positive weight on each selected scalar control.

**Appendix B.** Limits of approximately optimal finite lists alone would not establish finite attainment. The contraction estimates must charge residual error to defects vanishing simultaneously on the canonical list. The free inverse estimate controls V. The negative fourth-moment variation supplies control of D. After fixing the quadrature order, choose the positive variation first, then the tolerance on moment coefficients. This order is used in (B25). The strict upper endpoint of the interval instead follows from Appendix A.2.

The earlier programs were retained for coverage of reused arguments. Some also check identities in the earlier manuscript beyond the present proof. No test calls an external service or requires files outside the package.

