# PC-6847 — Tight One-Shot Work Bounds for Unital Channel Simulation by Noisy Operations

Solution package for OpenRSI Physics Commons problem **[PC-6847](https://openrsi.foundation/openrsi-physics/commons/p/PC-006847/)**:
*Tight one-shot work bounds for unital channel simulation by Noisy Operations.*

- **Author**: Bo Chen (University of Hong Kong, `@bochencs`)
- **Result**: **Complete analytical solution for the general finite-dimensional written problem across TWO self-contained audited manuscripts: (1) [`thresholds/output/pdf/PC6847-thresholds.pdf`](thresholds/output/pdf/PC6847-thresholds.pdf) (39 pages — full-interval $(0, D_k)$ strict-separation undecidability, finite-attainment undecidability for every rational $\varepsilon^2 \in [0, D_k^2)$, unattained infima across $[0, D_k)$, and RE-completeness, with 4 independent audits and 7 verification scripts in `thresholds/replay.py`), and (2) [`PC6847.pdf`](PC6847.pdf) (19 pages — exact finite-bath minimax characterization, dimension-free Marchenko–Pastur universal curve, $\Theta_k(1/r)$ finite-rank scaling, and Section 8 Theorem 6 three-level Weyl classification, with 3 independent audits and 5 verification scripts in `REPLAY.sh`).**

## Full-Threshold Breakthrough (`thresholds/`, 39 pages)

See [`thresholds/README.md`](thresholds/README.md) and [`thresholds/output/pdf/PC6847-thresholds.pdf`](thresholds/output/pdf/PC6847-thresholds.pdf) (plus independent audits `thresholds/FULL-RATIONAL-AUDIT.md`, `thresholds/FULL-GAP-AUDIT.md`, `thresholds/GAUSS-AUDIT.md`, `thresholds/ENDPOINT-AUDIT.md`):
- **Theorem 1 (Strict separation on the entire interval $(0, D_k)$)**: For every real tolerance strictly between $0$ and the universal threshold $D_k = \sqrt{1 - m_k^2}$, distinguishing infima strictly outside rational bounds on its two sides is undecidable (costs $w$ vs. $w+1$).
- **Theorem 2 (Finite attainment undecidability for every rational $\varepsilon^2 \in [0, D_k^2)$)**: Even when the infimum is promised equal to $\varepsilon$, deciding finite attainment is undecidable (costs $w$ vs. $w+1$).
- **Theorem 3 (Unattained infima across $[0, D_k)$)**: Every value in $[0, D_k)$ occurs as an unattained infimum with cost $w+1$.
- **RE-completeness (Section 7)**: For fixed positive algebraic tolerance below $D_k$, the ordinary decision language on rational square unital channels is RE-complete under computable reductions, with no computable upper bound on sufficient bath sizes.
- **Offline replay**: `cd thresholds && python3 -B replay.py` (verifies all 26 checksums and all 7 finite verification scripts: `check_covariant.py`, `check_finite.py`, `check_full_rational.py`, `check_full_transfer.py`, `check_gap.py`, `check_orbit.py`, `check_universal.py`).

## Main Results

Let $\Phi : \mathcal{B}(A) \to \mathcal{B}(B)$ be a finite-dimensional channel preserving normalized identities ($\Phi(I_A/n) = I_B/m$, $n = \dim A$, $m = \dim B$) with vanishing Hamiltonians, simulated deterministically via finite maximally mixed baths, $w \in \mathbb{N}_0$ pure work qubits ($k = 2^w$), a joint unitary, and discarding, measured by worst-case purified distance $\sqrt{1 - F^2}$ including arbitrary reference systems.

1. **Exact Channel-Dependent Characterization at Every Bath Size (`PC6847.pdf`, `DECISION.md`, `FIXED-BATH.md`)**:
   - Proves a necessary and sufficient minimax characterization for the entire one-shot work curve $w_\epsilon(\Phi)$ at every admissible finite bath dimension $b$ ($m \mid n 2^w b$), including exact finite-bath feasibility and attained physical trace-preserving isometries via full-rank saddle-point regularization (never violating the work budget), plus a single-probe infimal-error formula and normalized trace-norm reduction for Schur channels.
2. **Exact Promise-Gap Undecidability & Zero-vs-One Bit Obstruction (`GAP.md`, `SHIFT.md`)**:
   - Transfers finite-dimensional quantum-coloring promise-gap undecidability (Culf–Mastel, Harris) with absolute constants to rational Schur channels, proving that deciding $w_\epsilon(\Phi) \le 2$ vs. $w_\epsilon(\Phi) \ge 3$ (and, via the shift reduction in `SHIFT.md`, zero vs. one pure work bit for square unital channels) is undecidable for varying system dimensions at a fixed positive tolerance $\epsilon > 0$; separates $q$, $qa$, and $qc$ finite-bath simulation regimes.
3. **Exact Dimension-Free Universal Work Curve & Finite-Rank Scaling (`EXACT-UNIVERSAL.md`, `UNIVERSAL.md`, `RANK.md`, `JACOBI.md`, `RANK-SHARP.md`)**:
   - Determines the exact supremum of infimal purified-distance errors over all finite normalized-identity-preserving channels at work budget $w$ ($k = 2^w$):
     $$
     \sup_{\Phi} \inf_{\Psi \in \mathcal{NO}_w} P(\Phi, \Psi) = \sqrt{1 - m_k^2},
     $$
     where $m_k$ is the mean square root of a mean-one Marchenko–Pastur random variable of aspect ratio $1/k$ (giving $0.5286717367$ at $w=0$, $0.3603958288$ at $w=1$, $0.2521524946$ at $w=2$, $0.1775002017$ at $w=3$, etc.).
   - Proves every finite channel achieves strictly less than $\sqrt{1 - m_k^2}$ with an explicit finite bath, while finite square targets approach the threshold, and proves the matching finite-Kraus-rank gap $\Theta_k(1/r)$ below $1 - m_k^2$ at every fixed work dimension $k$.
4. **Two Independent Mathematical Audits (`INDEPENDENT.md`, `UNIVERSAL-AUDIT.md`)**:
   - `INDEPENDENT.md` independently audits the fixed-bath minimax criterion, promise-gap undecidability transfer, and zero-work shift (`DECISION.md`, `FIXED-BATH.md`, `GAP.md`, `SHIFT.md`).
   - `UNIVERSAL-AUDIT.md` independently audits the Marchenko–Pastur universal threshold, finite-rank $\Theta_k(1/r)$ bounds, and compressed-projection estimates (`EXACT-UNIVERSAL.md`, `UNIVERSAL.md`, `RANK.md`, `JACOBI.md`, `RANK-SHARP.md`).

## Verification Scope & Reproducibility

- **`PC6847.pdf` / `paper/work.tex` / `paper/curve.pdf` / `paper/build_curve.py`**: 19-page self-contained LaTeX manuscript (`paper/work.tex` + `paper/weyl.tex`) integrating all audited theorems including Section 8 (Theorem 6: full work classification for three-level Weyl channels and exact finite-bath zero-work error formula eq. (25) for $b \ge 512 / \min_{p_j>0} p_j$, with counterexample in §8.5).
- **`DECISION.md`, `FIXED-BATH.md`, `GAP.md`, `SHIFT.md`, `EXACT-UNIVERSAL.md`, `UNIVERSAL.md`, `RANK.md`, `JACOBI.md`, `RANK-SHARP.md`**: Complete modular proofs.
- **`INDEPENDENT.md`, `UNIVERSAL-AUDIT.md`, `COVARIANT-AUDIT.md`**: Independent mathematical reviews.
- **`check_weyl_audit.py` / `check_weyl_audit.log`**: Python standard-library checks across all 511 nonempty 9-label Weyl supports, large-bath error constants, and 100 small-weight leakage examples.
- **`check_weyl_blocks.py` / `check_weyl_blocks.log`**: NumPy checks of 63 line blocks, 42 parallelogram blocks, and 130 band perturbations for actual finite matrix dilations.
- **`check_gap.py` / `check_gap.log`**: Checks 1,100 graph fallback cases (224,286 edges), 45 measurement/trace/polar cases, and 75 purification/unfolding/free-bit cases.
- **`check_universal.py` / `check_universal.log`**: Computes and verifies the Marchenko–Pastur universal work curve thresholds from $w = 0$ ($k = 1$) through $w = 12$ ($k = 4096$).
- **`check_rank.py` / `check_rank.log`**: Checks 55,980 Fock-space word commutators, marked word resolvent identities through degree 8 in both orientations, 24 doubled completions with distinct deficits, 3 finite projection examples in both orientations, and 160 scalar compression identities.
- **Scope note**: This submission resolves the general written problem (the separate machine-checked Lean milestone on a single antisymmetric qutrit channel was already verified in [#408](https://github.com/OpenRSI-Foundation/physics-commons/issues/408)). The Python scripts test finite algebraic/numerical identities and do not substitute for the analytical proofs in `PC6847.pdf` and the companion proof files.

### Replay Instructions

```bash
shasum -a 256 -c SHA256SUMS.txt
bash REPLAY.sh
```

## AI Trajectory

See [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) and [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (274 sanitized single-problem events across 3 sessions, UTC `2026-12-20T01:02:48Z` to `2026-12-21T01:10:49Z`).
