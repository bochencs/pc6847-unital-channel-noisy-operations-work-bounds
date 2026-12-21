# Independent audit of the PC-6847 work test and promise gap

20 December 2026 UTC. This review uses the [problem record](https://openrsi.foundation/openrsi-physics/commons/p/PC-006847/), the local sources under [references](https://openrsi.foundation/openrsi-physics/commons/p/PC-006847/), and the local proof drafts. The result concerns the general written problem. The separate Lean milestone on one antisymmetric qutrit channel already has a machine-verified answer in [#408](https://github.com/OpenRSI-Foundation/physics-commons/issues/408).

## 1. Scope and prior work

The input and output may have different dimensions $n,m$. The problem gives free finite maximally mixed registers, deterministic consumption of $w$ pure qubits, arbitrary unitaries and discarding. It uses worst-case purified distance with arbitrary references. The fixed-budget characterization covers these choices, including every finite bath, with the integer constraint $m\mid n2^wb$. A finite upper bound always exists by adjoining a maximally entangled spectator to an ideal dilation when $n2^w/m$ is at least its Kraus rank. A larger supply of pure bits can reproduce a smaller one by discarding the extra bits. At tolerance $\epsilon\ge1$ the cost is zero.

The graph encoding and its exact equal-rank criterion are already in [#442](https://github.com/OpenRSI-Foundation/physics-commons/issues/442). Its [review #1714](https://github.com/OpenRSI-Foundation/physics-commons/issues/1714) confirms the distribution-dependent error argument and adds bounds for one bit. [#608](https://github.com/OpenRSI-Foundation/physics-commons/issues/608) and [review #2845](https://github.com/OpenRSI-Foundation/physics-commons/issues/2845) address a qutrit family. [Bény and Oreshkov, Theorem 3](https://arxiv.org/abs/1103.0649) gives the contractive duality with a Kraus bound $d>1$. Taking their physical input channel to append the mixed bath gives the relevant overlap game. The new steps here include a trace-preserving physical optimizer at the same finite dimensions and a uniform promise-gap transfer to rational Schur targets. Appendix B of Bény and Oreshkov explains why the unrestricted singular-state polar choice needs care.

## 2. Uniform witnesses and simultaneous worst-case inputs

Write $k=2^w$, $e=nkb/m$, and let $V$ be the minimal target dilation. The occupied work subspace has dimension $nb$. Restricting the physical unitary to it gives an isometry $S$ to dimension $me=nkb$, and the remaining columns can always be completed. The purified bath dilation is $V_S=b^{-1/2}\sum_j S_j\otimes|j\rangle_R$ with $S_j=S(I\otimes|j\rangle)$. Its output on $R$ and the retained reference is a product with $I_R/b$ by invariance of the untouched marginal under a local isometry.

For fixed physical $S$ and the purification of a state $\rho$, the root fidelity equals the maximum of
\[
       h(\rho,S,W)=\operatorname{Re}\operatorname{Tr}
                        \rho V_S^*(I\otimes W)V
\]
over the contraction ball $W:C\to E\otimes R$. This is the trace norm of the cross matrix of the two purifications. It requires no comparison of their purifying dimensions. Worst-case root fidelity is the minimum over $\rho$, since a pure input of reference dimension $n$ suffices by purification, Schmidt decomposition and monotonicity. In particular the order of minimum and maximum matters. For fixed $S$, $h$ is real bilinear in $\rho,W$ on compact convex sets. Minimax supplies one $W$ valid for all inputs. Exchanging extrema on the set of isometries instead would lack this justification.

For fixed $W$, unfold $(I\otimes W)V$ into $T_W$ as in [DECISION](DECISION.md). Expanding over the purified bath index gives
\[
    h(\rho,S,W)=b^{-1/2}\operatorname{Re}\operatorname{Tr}
                     S^*T_W(\rho\otimes I_b).
\]
In particular $\rho$ acts on the right without a transpose in this convention. Maximizing in contractive $S$ gives the trace norm in DECISION (4). If $W$ is isometric, the same expression is Uhlmann's formula for the reduced target and the product of the mixed register with the reference. A second application of minimax, now at fixed $W$, provides a common contraction $S$. No step interchanges the minima with a simultaneous optimization in the pair $(S,W)$.

The spectator construction in DECISION §2 requires $eb(t^2-1)\ge\dim C$. The old purification occupies one fixed maximally entangled spectator direction. The orthogonal dilation of a contractive $W$ adds only a term orthogonal to that direction, preserving the common overlap. In the converse, the two polar isometries $U(L\pm i\sqrt{I-L^2})$ have mean $UL$ and can use a free controlled mixed bit. Their overlap with the embedded ideal purification averages linearly. This verifies both directions including equality in the tolerance.

## 3. Fixed bath and the absence of a minimax gap in value

[FIXED-BATH](FIXED-BATH.md) eliminates both dimension enlargements for a contractive $W$. The possible singularity of a minimizing state requires attention. Restrict to $\rho\ge tI/n$ for $0<t<1$. At a saddle point the maximizing contraction $S_t$ must send each right singular vector of $M=T_W(\rho_t\otimes I)$ with positive singular value to the corresponding left vector. Each scalar real overlap is at most one, so equality in the weighted sum enforces every positive term. Contractivity also forces the reverse equality under the adjoint. Every isometric extension $U_t$ therefore satisfies $U_t^*T_W=S_t^*T_W$ because $\operatorname{ran}M=\operatorname{ran}T_W$. The latter identity can fail for a rank-deficient minimizing input with $t=0$.

For an arbitrary state, mixing it with $tI/n$ gives the uniform lower bound $(d_b(W)-t)/(1-t)$ on its overlap, by $h(I/n,U_t,W)\le1$. Compactness supplies a limit isometry for the original game. Equality one forces $W$ to preserve the entire minimal environment since the complementary state at $I/n$ is faithful there. Rank deficiency of $T_W$ and a Kraus rank larger than $eb$ cause no exception. The net error bound follows from $|h(\rho,S,W)-h(\rho,S,W')|\le\|W-W'\|$ because both normalized dilations have norm at most one for contractive $S$.

For DECISION (7), combining embeddings at bath sizes $b_i$ with amplitudes $\sqrt{b_i/\sum b_i}$ gives a block diagonal unfolded matrix. The trace norm and its outside factor $1/\sqrt{\sum b_i}$ give the desired weights $b_i/\sum b_i$. Arbitrary rational weights follow by repetition. Uniform Lipschitz continuity in $\rho$ follows directly from $h$. Hence the uniform closure of the convex-in-input score functions is compact convex, and evaluation on it is linear in the function variable. Continuous convex minimax yields (7) for values. Finite attainment still requires an actual maximizer at some finite bath. A strict gap in value gives one probe that excludes every physical simulator by the same spectator argument, already at that probe.

For Schur channels, testing $\rho=|x\rangle\langle x|$ gives the upper bound in DECISION (8). A controlled polar isometry gives a diagonal real overlap matrix attaining the corresponding minimum for all $\rho$, including coherent inputs. At a fixed bath the Gram domination condition is sufficient because any linear relation among the ideal vectors has zero image by positivity, and the induced linear map on their span is contractive.

## 4. Independent constants for the reduction

All normalized traces on matrices with $b$ input columns below use $\operatorname{Tr}/b$, even when applied to the concatenation of three blocks. Denote its Hilbert–Schmidt norm by $\|\cdot\|_{2,b}$. This section gives the bound
\[
                   \max_{uv}\sqrt{L_{uv}}\le220\,\epsilon           \tag{A}
\]
from a two-bit simulator of error $\epsilon$. It implies the conservative $1224$ bound in the reviewed [GAP](GAP.md) draft.

### Schur labels

The labels $3e_i/5+z4e_j/5$ with $z=1,\mathrm i$ have unit length and rational complex coordinates. For the two polar representatives put $X=U_i^*U_j$. Their ideal linear combinations of polar representatives have Gram defects $(24/25)\operatorname{Re}X$ and $-(24/25)\operatorname{Im}X$. Each has norm at most $(1+3/5+4/5)^2\eta$ by the operator-norm estimate and the common polar distance bound $\eta^2=2-2\sqrt{1-\epsilon^2}$. The squares of the two Hermitian-part norms sum to the squared norm of $X$, even without normality. It follows that
\[
          \delta\le\min(1,6\sqrt2\,\eta)\le9\epsilon .
\]
Indeed $\epsilon=\eta\sqrt{1-\eta^2/4}$ on $[0,\sqrt2]$. Up to $\eta=1/(6\sqrt2)$ the ratio is at most $6\sqrt2/\sqrt{1-1/288}<9$. Above that point use monotonicity of $\epsilon$. At error one any isometries suffice.

In the reverse direction tensoring with distinct powers of a diagonal phase matrix, $U_i\otimes Z^i$, enforces the normalized Hilbert–Schmidt Gram matrix of the coordinate vectors. The isometry defects of both combination labels are controlled by singular values through $|s-1|\le|s^2-1|$. This gives the stated error bound $(24/25)\delta$. All operations preserve finiteness. At $k=2$ the four-clique trace inequality $16/k\le4+12\delta^2$ gives the stronger lower bound $1/(9\sqrt3)$ on the one-bit error.

### Converting the four-cliques to measurements

Let $Q$ be the anchor projection, $U$ the three concatenated isometries at a vertex and $Y=(I-Q)U$. Put
\[
               A=U^*U-I,\quad D=U^*QU,\quad t=\operatorname{Tr}/b .
\]
Then $\|A\|_{2,b}^2\le6\delta^2$, $t(D)\le3\delta^2$ and $0\le D\le I+A$. Positivity gives $t(D^2)\le t(D)+t(DA)$ without commutation. Hence
\[
    \|Y^*Y-I\|_{2,b}^2
       =\|A-D\|_{2,b}^2\le\|A\|_{2,b}^2+2t(D)-t(D^2)
       \le12\delta^2 .
\]
A unitary polar extension $R$ of $Y$ onto the anchor complement exists because both dimensions are $3b$. Its error from $Y$ is at most the Gram defect, including zero singular values. Since $QU$ and $Y-R$ have orthogonal ranges,
\[
             \|U-R\|_{2,b}^2\le t(D)+12\delta^2\le15\delta^2.
\]
For a lifted edge take the three corresponding column overlaps. Their direct-sum root mean squared norm, dividing the squared norms by three, is exactly $\sqrt{L_{uv}}$ for the rounded measurements in dimension $3b$. The original root mean squared norm is at most $\delta$. Telescoping the two changed factors and using the last bound at each vertex gives
\[
                  \sqrt{L_{uv}}\le (1+2\sqrt5)\delta .
\]
This argument avoids replacing an average over three colors by a maximum.

### Removing the two triangles

Use $\lambda$ for the largest square root of the measurement edge loss in $J$. The triangle identity in GAP §2 holds by expanding all three squares, using traciality and summing the projection ranks at each vertex. Therefore
\[
                \sum_c\|P_{v,c}-P_{v',c}\|_{2,D}^2\le24\lambda^2 .
\]
Here $D$ denotes the common measurement dimension. The sum of $\|P_{v,c}(I-P_{v',c})\|_{2,D}^2$ is exactly half this sum, because both triples have the same total trace. Insert $I=P_{v',c}+(I-P_{v',c})$ in $P_{v,c}P_{u,c}$. The edge $uv'$ controls the first summands in direct sum by $\lambda$ and the second by $\sqrt{12}\lambda$. The original edge therefore satisfies $\sqrt{L_{uv}}\le(1+2\sqrt3)\lambda$. This works also for a loop and for repeated constraints. Combining the three stages proves (A), since $9(1+2\sqrt5)(1+2\sqrt3)<220$.

In the forward direction copying a measurement to $v'$ and using its cyclic shifts makes both residual triangles exact. On four copies of the measurement space, the anchor takes one copy and each other column cycles the three color projections on the rest. Its rank is the original measurement dimension, and the squared normalized overlap on a lifted edge equals the old loss. Thus the two-bit upper transfer has factor $24/25$ as claimed. The stated classical fallback uses four colors on $J$ and five on $H$, proving that three bits always suffice.

## 5. Undecidability inputs and strictly positive errors

I checked the following statements in the local primary texts.

* [Culf and Mastel, v2](https://arxiv.org/abs/2410.21223), Definition 4.11, uses an infimum over finite-dimensional tracial states. Theorem 8.7 gives the three-color case for the assignment model $a$. Corollaries 4.16 and 4.18 include the explicit finite assignment problem at a fixed gap. In the assignment model each variable has an order-three unitary, equivalently a triple of spectral projections, with no cross-vertex commutation requirement. The defect at an inequality constraint is the sum of equal-color squared product norms by the weight definition and Lemma 8.2. Its average is linear in the trace. A finite-dimensional trace splits into a convex combination of normalized matrix traces, one of which has no larger average. Hence the matrix assignment formulation preserves the infimum. Zero infimal average loss implies zero infimal maximum loss for each fixed finite instance because every tested constraint has positive weight. The nonzero promise transfers in the other direction directly by maximum dominating average.
* [Harris](https://arxiv.org/abs/2305.18116), Corollary 4.13 for $t=q$, gives undecidability of finite-dimensional exact quantum three-colorability. The synchronous tracial characterization permits projections with zero loss. Example 4.11 separately gives graphs separating $q$ from $qa$ and $qa$ from $qc$ at three colors. The latter graph is existential in that source. A numerical positive lower bound for that particular graph does not follow from the quoted separation alone.

Taking $\gamma>0$ to be the gap for the **explicit** assignment problem, (A) gives the uniform physical gap $\epsilon_*=\sqrt\gamma/220$. One need not identify the constants in the succinct and explicit formulations. This threshold lies below the four-clique one-bit obstruction. At any fixed rational tolerance strictly between zero and this threshold, finite two-bit feasibility in the yes case follows from the infimum even when zero is unattained. At zero, exact feasibility uses Harris's finite-dimensional theorem separately.

For the $qa$ versus $q$ example, approximation of the triple projections can be done by coding them as the spectral projections of an order-three unitary. Lifting to the hyperfinite factor, approximating simultaneously by a matrix algebra, polar rounding and then spectral rounding preserve the required moments in tracial $2$-norm. The bounds are uniform for a fixed finite list because conditional expectations are operator-norm contractions and each spectral projector is a fixed quadratic polynomial in the rounded unitary. Conversely, arbitrarily small finite losses on every edge would give a perfect $qa$ assignment in a tracial ultrapower. This excludes a vanishing infimum in the $qc$ versus $qa$ example and proves strict positivity of its physical infimum by (A). The abstract commuting witness only rules out lower bounds based on positivity and identities valid in every tracial algebra. It does not exclude constraints specific to finite matrix algebras.

Finally fixed-size feasibility at rational thresholds is semialgebraic for the rational graph dilations. Enumerating bath sizes gives a procedure halting on the positive side. A computable upper bound on sufficient sizes there, a uniform algorithm for arbitrary additive precision, or a complete effectively checkable negative certificate system on the promise would decide the gap. These impossibility statements concern varying dimensions. They do not settle complexity at any one fixed system dimension.

## 6. The zero-work shift and the remaining one-bit boundary

In [SHIFT](SHIFT.md) the initial pure input label reinstates the original work bits for the necessity direction. The converse pinching and depolarization are finite averages of block unitaries. The nonzero subspace must include all $K-1$ directions, as specified. Thus the remaining reference on that sector is uncorrelated with the new output, whose eigenvalue ratios are $y=(K-x)/(K-1)$ for those of the zero sector's mixed-input output. For $K\ge4$ the pointwise square-root estimate follows from $(\sqrt K+1)/(K-1)\le1$. The two sector fidelities combine with their actual input weights, and discarding the flag only increases fidelity. The argument preserves exact feasibility and needs no approximation to a finite mixture.

For $K=2$ the pointwise estimate can fail, even after averaging. Take qutrits and a simulator replacing every input by $\operatorname{diag}(4,1,1)/6$. It is feasible with one pure bit. Swap to a free mixed qutrit, include a free mixed bit and permute the six occupied basis states among the three output rows in counts $4,1,1$. Each row has four slots. Then $x=(2,1/2,1/2)$ gives root fidelity $2\sqrt2/3$ with the mixed state. Its reflected state $y=(0,3/2,3/2)$ has smaller fidelity $\sqrt{2/3}$. This example concerns the proposed eigenvalue estimate alone. It does not disprove equality of the optimal work costs, and the draft does not use that estimate at $K=2$. Its exact and Schur exceptions have the needed normalized-identity-preserving approximants separately.

## 7. Verification limits

The reviewed [check_gap.py](check_gap.py) ran locally and checked 1,100 graph cases, 224,286 edges, 45 measurement and polar cases, and 75 purification cases. Those samples check the conservative draft estimates. The tighter constants above have separate algebraic proofs. The external undecidability theorems and tracial characterizations are cited inputs. I checked their stated hypotheses and conclusions against the local papers without reproving their full reductions. This review supplies neither formal verification nor an official Commons grade.

