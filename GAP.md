# Deciding between two and three work bits

PC-6847, local research draft. We use the channel model of [DECISION](DECISION.md), including finite baths, a deterministic work supply, and worst-case purified distance with an arbitrary reference. Here every target is a Schur channel with rational real and imaginary parts, of varying finite dimension. The basis vectors of a dilation have at most two nonzero environment components. Every target constructed here has an exact implementation with three work bits.

**Theorem.** There exists an absolute $\epsilon_*>0$ for which distinguishing the following cases is undecidable.

* The infimal error using two work bits is zero.
* The infimal error using two work bits is at least $\epsilon_*$.

One bit always incurs error at least $1/(12\sqrt3)$ in this family. Consequently for any single fixed rational $0<\epsilon<\epsilon_*$ the cost at tolerance $\epsilon$ is either two or three, and distinguishing them is undecidable. The same dichotomy at $\epsilon=0$ is undecidable by a separate exact reduction. Some individual channels have cost three at zero and two at every sufficiently small positive tolerance.

The quantum coloring inputs are established results of Culf and Mastel and of Harris. The zero-error Schur construction comes from [Physics Commons #442](https://github.com/OpenRSI-Foundation/physics-commons/issues/442). The point here is a two-way transfer of errors with **absolute** constants for the physical simulation model, including an upper promise of three work bits.

## 1. A uniform graph comparison

For a nonempty finite simple graph $H$, take vertex labels $v_i=e_i$, and, for each edge with one chosen orientation, add two labels
\[
      v_{+,ij}=\alpha e_i+\beta e_j,\qquad
      v_{\mathrm i,ij}=\alpha e_i+\mathrm i\beta e_j,\qquad
      \alpha=3/5,\quad\beta=4/5 .
\]
Use the channel with dilation $|x\rangle\mapsto|x\rangle v_x$. These coefficients give rational complex entries in the channel. Write $\delta_k(H)$ for the infimum over $b\ge1$ and isometries $U_i:\mathbb C^b\to\mathbb C^{kb}$ of
\[
                  \delta=\max_{ij\in E(H)}\|U_i^*U_j\|_{2,b},
                  \qquad \|X\|_{2,b}^2=\operatorname{Tr}|X|^2/b.
\]
The maximum of no defects is zero. For $k=2^w$ the fixed-budget infimal error obeys
\[
           \delta_k(H)/12\ \le\ \epsilon_{\inf}(\Phi_H,w)
                          \ \le\ (24/25)\delta_k(H).                  \tag{1}
\]
Both directions act on individual finite witnesses, so zero transfers also with attainment.

Indeed a physical simulator of error $\epsilon<1$ gives a single linear Hilbert–Schmidt embedding $v_x\mapsto B_x$ and isometries $U_x$ within $\eta=\sqrt{2-2\sqrt{1-\epsilon^2}}\le\sqrt2\epsilon$ in the displayed norm, by (9) of DECISION. For $z=1,\mathrm i$, $A_z=\alpha U_i+z\beta U_j$ is within $(1+\alpha+\beta)\eta$ of the respective label isometry and has operator norm at most $\alpha+\beta$. Thus
\[
        \|A_z^*A_z-I\|_{2,b}\le (1+\alpha+\beta)^2\eta.
\]
The two defects are $2\alpha\beta$ times the real and negative imaginary Hermitian parts of $X=U_i^*U_j$. Their squared Hilbert–Schmidt norms add to $(2\alpha\beta)^2\|X\|_{2,b}^2$. Hence $\|X\|_{2,b}\le6\sqrt2\eta\le12\epsilon$. The inequality is automatic at $\epsilon=1$.

In reverse tensor $U_i$ with the $i$th power of a diagonal unitary listing all $N=|V(H)|$ roots of unity. The resulting matrices have normalized Gram matrix $I$ and unchanged overlap norms, now at size $bN$. Extend $e_i\mapsto B_i=U_i\otimes Z^i$ linearly. For either combination label,
\[
            \|B_x^*B_x-I\|_{2,bN}\le2\alpha\beta\delta .
\]
Since $|s-1|\le |s^2-1|$ for each singular value $s\ge0$, its nearest isometry is at most this far away. By (8)–(9) of DECISION an error at most $2\alpha\beta\delta$ suffices, since a polar distance $h$ gives fidelity $1-h^2/2$ and purified distance at most $h$. This proves (1).

If $H$ contains a four-clique then for its four range projections $P_i$, Cauchy–Schwarz gives
\[
          16/k\le\operatorname{Tr}(\textstyle\sum_iP_i)^2/b
                          \le 4+12\delta^2 .
\]
At $k=2$ this proves the stated one-bit lower bound. Monotonicity covers zero bits as well. Any proper coloring with at most $k$ colors gives zero defect by coordinate subspaces.

## 2. Three-color measurements with a universal four-color fallback

A three-color assignment on $G$ in dimension $D$ consists of three orthogonal projections $P_{v,c}$ summing to $I$ at each vertex. Zero projections are allowed. With $\operatorname{tr}_D=\operatorname{Tr}/D$, the edge loss is
\[
          L_{uv}=\sum_{c=0}^2\operatorname{tr}_D(P_{u,c}P_{v,c})
                =\sum_c\|P_{u,c}P_{v,c}\|_{2,D}^2 .
\]
There is no commutation assumption across vertices.

Orient each constraint $(u,v)$ of $G$. Replace it by the edge $(u,v')$ and two triangles $(v,p,q)$ and $(v',p,q)$, with $v',p,q$ new and private for this constraint. Call the resulting graph $J$. This operation also works for repeated constraints and loops. The graph is simple and four-colorable, using color zero on all original vertices, one on each $v'$, two on $p$, three on $q$. We can always add an isolated original vertex to make $J$ nonempty.

A given assignment on $G$ extends by copying $v$ to $v'$ and using the two cyclic shifts of its color measurement at $p,q$. The triangle losses vanish, and all old losses are preserved on the new edges $(u,v')$. Conversely suppose the edge losses on $J$ are all at most $\lambda^2$. On any triangle $(x,y,z)$,
\[
        \sum_c\|P_{x,c}+P_{y,c}+P_{z,c}-I\|_{2,D}^2
                              =2(L_{xy}+L_{yz}+L_{zx})\le6\lambda^2.
\]
Subtract the two triangle identities in the direct sum of three matrix spaces, using the triangle inequality on their residuals. Then
\[
     \Big(\sum_c\|P_{v,c}-P_{v',c}\|_{2,D}^2\Big)^{1/2}
                               \le2\sqrt6\lambda .
\]
Left multiplication by each $P_{u,c}$ is contractive. Restricting to old vertices gives $\sqrt{L_{uv}}\le(1+2\sqrt6)\lambda\le6\lambda$ for every original constraint.

## 3. From measurements to equal-rank subspaces and back

Let
\[
                           H=(J\square K_3)\vee K_1.
\]
The final vertex $a$ is universal. Each $v$ gives a four-clique $a,(v,0),(v,1),(v,2)$. For $uv\in E(J)$ join $(u,c)$ to $(v,c)$ for every $c$. We use the graph appearing in [Kidmose-Frederiksen and Nielsen, Lemma 3.1](https://arxiv.org/abs/2610.05280), here to compare *subspace overlaps* with measurement losses. The four-coloring $f$ of $J$ gives a five-coloring of $H$ by $f(v)+c\bmod4$ and a separate color for $a$. Thus three bits suffice exactly.

From a measurement on $J$, use four copies of $\mathbb C^D$. The anchor $a$ occupies the first copy, and on the remaining three copies the range projection of $(v,c)$ is
\[
                          \bigoplus_{t=0}^2P_{v,c+t\bmod3}.
\]
Every projection has rank $D$. The four-cliques are orthogonal. For an edge lifted from $uv$ the squared overlap normalized by $D$ is exactly $L_{uv}$. Thus the representation has $k=4$ and $\delta\le\max\sqrt{L_{uv}}$.

Conversely take isometries $U_i$ at $k=4$ with maximum overlap $\delta$. At each $v$, concatenate the three isometries to form $U=[U_{v,0}\ U_{v,1}\ U_{v,2}]$. Write $Q=U_aU_a^*$ and $Y=(I-Q)U$. For these rectangular matrices keep the normalization by $b$. Block sums and $\|U\|_{\rm op}\le\sqrt3$ give
\[
 \|Y-U\|_{2,b}\le\sqrt3\delta,\qquad
 \|U^*U-I\|_{2,b}\le\sqrt6\delta,\qquad
 \|U^*QU\|_{2,b}\le3\delta.
\]
Since $Y$ maps between spaces of dimension $3b$, its polar factor extends to a unitary onto the complement of $Q$. Its distance from $Y$ is at most $\|Y^*Y-I\|_{2,b}\le(\sqrt6+3)\delta$. Hence each of the three new isometries differs from its original by at most $8\delta$. On every edge lifted from $J$ the new overlap is bounded by $17\delta$ by a two-term telescoping estimate. Their range projections at a vertex form a measurement on the same $3b$-dimensional space. Summing the three overlaps squared and changing normalization from $b$ to $3b$ gives $\sqrt{L_{uv}}\le17\delta$ on $J$.

Combining §§1–3, every two-bit physical simulator of error $\epsilon$ produces a finite measurement assignment on $G$ with
\[
                      \max_{uv}\sqrt{L_{uv}}\le1224\epsilon.          \tag{2}
\]
Conversely any finite assignment gives a two-bit simulator of error at most $(24/25)\max_{uv}\sqrt{L_{uv}}$.

## 4. The two undecidability inputs and the threshold

Use [Culf and Mastel, arXiv:2410.21223v2](https://arxiv.org/abs/2410.21223), Definition 4.11, Theorem 8.7 and Corollary 4.18, in the assignment model $a$ for the inequality relation over three colors. These results give a fixed $\gamma=1-s>0$ such that distinguishing infimal average edge loss zero from infimal average edge loss greater than $\gamma$ is undecidable for finite explicit instances. In their notation $\mu_{a,\pi}$ evaluates the squared products of equal-color projections on an edge, as also used in Lemma 8.2. A finite-dimensional tracial state is a convex combination of normalized matrix traces after decomposing the finite algebra. One component is at least as good on the scalar average, so the infimum is unchanged by using single normalized traces. Repeated constraints are allowed. For a fixed finite instance, convergence of the average loss to zero implies convergence of the maximum loss to zero over all constraints, since each occurs with positive weight. No dimension bound uniform in instances is used.

In the first case §§1–3 give infimal two-bit error zero. In the second case (2) implies that every two-bit error is at least $\sqrt\gamma/1224$. We can therefore take
\[
                        \epsilon_*=\sqrt\gamma/1224 .
\]
This is below the uniform one-bit obstruction. The three-bit upper bound always holds. The constant comes from a fixed promise gap, and no numerical value for that external gap is claimed here.

For the exact result, use [Harris, Corollary 4.13](https://arxiv.org/abs/2305.18116) on quantum three-colorability. A perfect finite-dimensional strategy is equivalent to a triple of projections per vertex in a matrix algebra with zero edge loss, by the synchronous tracial characterization on pp. 2–3 and 7 of that paper. All maps above preserve exact witnesses in both directions. This proves undecidability of the exact two-bit question.

## 5. Endpoints and finite lower certificates

Harris, Example 4.11, gives a graph with $\chi_{qa}=3<\chi_q$. Its perfect assignment in the tracial ultrapower of the hyperfinite factor gives finite matrix assignments of arbitrarily small loss. To spell out the approximation, lift each three-outcome measurement by lifting its unitary with eigenvalues the three cube roots of unity. A bounded lift has its two unitarity defects and its cube defect tending to zero in tracial $2$-norm along the ultrafilter. At a sufficiently good simultaneous index, approximate the finitely many lifts by trace-preserving conditional expectations onto a common full matrix subalgebra of the hyperfinite factor. The uniform operator bounds and all small defects are retained up to arbitrarily small error. Round each matrix to a unitary by polar decomposition as in §1. Its cube remains close to identity in the same norm. Spectral rounding to the nearest cube root changes it by at most a constant times the cube defect, since this holds on the circle. The three spectral projections are fixed polynomials in the rounded matrix. Thus their pairwise traces converge to those of the original measurements. This proves the needed approximation. No finite assignments have zero loss, so this channel has the asserted discontinuity between zero and small positive tolerance.

There are three further consequences.

1. Even for the promise in the theorem, there is no total computable bound on the sufficient bath size in positive instances at a fixed rational tolerance in the stated interval. Otherwise test all those sizes by the real closed field decision procedure. The dilation and worst-case fidelity test are finite semialgebraic conditions at each size. The same argument applies to exact instances.
2. There is no algorithm approximating the infimal two-bit error uniformly on rational channel descriptions to arbitrary additive precision. A fixed sufficiently precise approximation would solve the gap promise. Nor is there a complete effectively checkable finite certificate system for the strict negative side of this promise. The positive side is already enumerable by trying all finite bath sizes at a fixed rational threshold. Dovetailing two enumerations would decide the promise.
3. Even all finite-degree constraints from arbitrary tracial models can miss a positive lower bound. Harris, Example 4.11, also gives a graph with $\chi_{qc}=3<\chi_{qa}$. Its matrix assignment losses have strictly positive infimum, since a sequence vanishing on each edge would give a perfect assignment in a tracial ultrapower of the hyperfinite factor by embedding each matrix algebra there. By (2) its channel has strictly positive infimal two-bit error. Yet it satisfies the exact abstract tracial Schur conditions in a tracial algebra. Indeed start with the perfect commuting strategy in its tracial form. Extend to $J$ by §2. For $(v,c)$ take the column with first entry zero and remaining entries $P_{v,c+t\bmod3}$, and use the first coordinate for the anchor. The columns are isometries with orthogonal ranges on every edge. Tensor with the finite diagonal phases of §1 to obtain the required normalized Gram matrix in the amplified trace. Consequently every finite moment matrix from this model is positive and satisfies the exact column and trace equations. A positivity argument valid for all tracial algebras with these equations alone cannot exclude zero error. This observation concerns such tracial relaxations specifically.

The theorem takes the system dimension as part of the input. It does not give an undecidability result at fixed system dimension. All constructions of actual physical witnesses above use finite maximally mixed registers only.
