# The dimension-free worst-case work law

PC-6847. All channels here preserve normalized identities. The error includes arbitrary references. All physical constructions use finite maximally mixed registers, a joint unitary, discarding and the stated number of initially pure bits. Let $k=2^w$. Define
\[
          D_k=\sup_{n,m,\Phi}\ \inf_{\text{finite simulators at }w}
                           P_{\rm worst}(\Phi,\Psi).
\]
The dimensions in the supremum may grow with $k$.

**Theorem.** For all $k$ in the stated sequence,
\[
      D_k\le\frac{1}{\sqrt{k+1}},\qquad
                         \lim_{k\to\infty}\sqrt k\,D_k=\frac12.        \tag{1}
\]
The first bound and the asymptotic upper estimate below hold with actual finite simulators for every channel. For the matching lower bound it suffices to use square channels with rational real and imaginary entries. In particular
\[
         \sup_\Phi w_\epsilon(\Phi)=2\log_2(1/\epsilon)+O(1)
                                         \quad(\epsilon\downarrow0).
\]
At any positive tolerance a dimension-independent finite work budget suffices. At zero the exact work cost is unbounded, for example by the complete graph family of [Damböck #442](https://github.com/OpenRSI-Foundation/physics-commons/issues/442). The asymptotic statement (1) gives the constant before rounding work to an integer. It is compatible with the undecidability of the individual fixed-threshold question in [GAP](GAP.md).

## 1. A finite moment construction

Write $K_i:A\to B$ for $r$ Kraus operators of $\Phi$, taking a minimal list. Let $n=\dim A$, $m=\dim B$, $\alpha=n/m$. Thus
\[
                 \sum_i K_i^*K_i=I_A,\qquad
                 \sum_i K_iK_i^*=\alpha I_B.
\]
Take $b$ a positive multiple of $m$ and $e=k\alpha b$. For $1\le i\le r$ let $G_i$ be independent $e$ by $b$ matrices with independent entries $g/\sqrt e$. Take $g$ to have uniform fifth-root phase, independent of its squared magnitude. Use squared magnitudes $0,1,2,5$ with probabilities $9/30,15/30,5/30,1/30$. For $0\le a,c\le4$,
\[
                  \mathbb E\,\bar g^a g^c=\mathbf1_{a=c}\,a!.
\]
Thus moments up to four factors and four conjugates obey complex Gaussian pairings exactly. Use **all** configurations with their rational frequencies on a single finite uniform list of size $N$, repetitions included.

Set $B_i=\bigoplus_{\ell=1}^N G_i(\ell)$. Then
$\operatorname{Tr}(B_i^*B_j)/(bN)=\delta_{ij}$.
The rule $W|i\rangle=\operatorname{vec}(B_i)/\sqrt{bN}$ is an exact ideal-environment isometry with bath size $bN$ and discarded dimension $eN$. At each summand put
\[
              X=\sum_i K_i\otimes G_i,\qquad A_0=X^*X.
\]
Use a polar isometry of $X$ extended over its kernel. Their direct sum is a physical supported isometry at the displayed size because $me=knb$. Its overlap with the ideal embedded dilation on any purified input of marginal $\rho$ equals
\[
           \mathbb E\,\omega_\rho(\sqrt{A_0}),\qquad
                \omega_\rho(M)=\operatorname{Tr}((\rho\otimes I_b/b)M).
                                                                    \tag{2}
\]
This follows by unfolding the bath index or directly by expanding the polar overlap. It gives a lower bound on the actual root fidelity for every reference.

### 1.1. Two moments

With $h=1/k$ the two pairings of the fourth-degree product give
\[
         \mathbb E\,\omega_\rho(A_0)=1,\qquad
         \mathbb E\,\omega_\rho(A_0^2)=1+h .                         \tag{3}
\]
The direct pairing uses $\sum_i K_i^*K_i=I$ twice. The other gives
$(b/e)\sum_{i,j} K_i^*K_jK_j^*K_i=(b/e)\alpha I=hI$.
For the spectral probability law in (2), Hölder interpolation of the first moment between orders $1/2$ and $2$ gives $\mathbb E\,\omega_\rho(\sqrt{A_0})\ge1/\sqrt{1+h}$. This proves the first assertion of (1) with an actual finite witness.

### 1.2. Four moments

We give details of the small-error constant to keep the estimate uniform over the input and explicit in the preliminary size $b$. For $p=1,2,3,4$ pair the conjugate Gaussian factor in place $a$ in $(X^*X)^p$ with the unconjugated factor in place $\pi(a)$. Put $\sigma=(1\ 2\ \cdots\ p)$, and let $c$ count permutation cycles, including fixed points. The contribution has prefactor
\[
                   e^{c(\pi)-p} b^{c(\sigma\pi)-1}.                   \tag{4}
\]
Indeed the row indices are identified along $\pi$ and the bath columns along $\sigma\pi$, with a $1/b$ from the normalized trace. The system factor is a sum of $r^p$ terms, each a state applied to a product of contractions. Kraus labels are equated along the paired factors.

The leading permutations have $c(\pi)+c(\sigma\pi)=p+1$. For these small $p$ the following table can also be checked by enumerating all 33 permutations in the four rows. In each leading pairing there is an adjacent matched pair on the line of $2p$ alternating factors. Repeatedly erase such a pair. An adjoint followed by an ordinary factor contributes $I$, and the reverse type contributes $\alpha I$. Exactly $j=p-c(\pi)$ reverse erasures occur. The contribution with (4) is $h^j$.

| $p$ | counts by $j=0,1,\ldots,p-1$ | other permutations |
|---|---|---|
| 1 | 1 | 0 |
| 2 | 1, 1 | 0 |
| 3 | 1, 3, 1 | 1 |
| 4 | 1, 6, 6, 1 | 10 |

For the other permutations the cycle sum is $p-1$. Each contribution in absolute value is at most $L^p/b^2$, with $L=r\max(1,1/(k\alpha))$. Hence
\[
       \mathbb E\,\omega_\rho((A_0-I)^4)
             \le 2h^2+h^3+14L^4/b^2 .
\]
Choose a finite multiple $b$ of $m$ making the last term at most $h^3$. For $y\ge-1$ one has
\[
              \sqrt{1+y}\ge1+y/2-y^2/8-(3/8)|y|^3 ,
\]
by factoring the remainder as $(\sqrt{1+y}-1)^3(\sqrt{1+y}+3)/8$. Equations (2)–(3) and Cauchy–Schwarz now give
\[
             F_{\rm worst}\ge
                 1-\frac h8-\frac38\sqrt{h(2h^2+2h^3)}.              \tag{5}
\]
Consequently every channel admits an actual finite simulator with worst-case purified distance at most $(1+O(k^{-1/2}))/(2\sqrt k)$. Neither the preliminary bath nor the uniform list is asserted to be efficient.

## 2. A finite family probing sixth-order moments

We turn to the converse. For each $k\ge2$ let $r=k^2$. Choose permutations $U_1,\ldots,U_r$ in a common finite-dimensional regular representation such that each nontrivial reduced word of length at most six has trace zero. Here the generators are free through the indicated length. For a direct construction take the set of reduced words of length at most six. For each generator, left multiplication and reduction whenever the result stays in the set is a partial bijection. Extend it to a permutation. Every reduced word of length at most six sends the empty word to a distinct word under these permutations, with the inverse action correct wherever the partial inverse is defined. Pass to the left regular action of the finite group they generate. Every nonidentity element has no fixed point in this action.

Let $H$ be the real normalized Walsh matrix of order $r$. Write $z=(z_1,\ldots,z_r)$ for all choices of fourth roots of unity. On a direct sum over $z$ of copies of the group space take the $r$ Kraus operators with blocks
\[
                     K_i(z)=\frac1{\sqrt r}
                                \sum_{j=1}^r H_{ji} z_i U_j.        \tag{6}
\]
On each block the rotation of Kraus labels is unitary, so both identity equations hold. Because these are direct sums, the channel also specifies all off-diagonal input blocks between different $z$. Its matrices have rational complex entries since $H_{ji}=\pm1/\sqrt r$. The Kraus list is independent, already on any single block.

Suppose an arbitrary physical simulation at budget $w$ attains error $\epsilon<1$. Put
\[
                    \eta=\sqrt{2-2\sqrt{1-\epsilon^2}} .
\]
We may assume $\eta\le1/\sqrt k$ when deriving the asymptotic lower estimate. Larger values already give a stronger bound, since $\epsilon=\eta\sqrt{1-\eta^2/4}$ is increasing in $\eta\in[0,\sqrt2]$.

By the common Uhlmann embedding of [DECISION §2](DECISION.md), after a harmless mixed spectator there are matrices $B_i$ of size $kb$ by $b$ with $\operatorname{Tr}(B_i^*B_j)/b=\delta_{ij}$. The unfolded ideal operator
\[
      X_0=\sum_i K_i\otimes B_i,\qquad
      X_0(z)=\sum_j U_j\otimes C_j^0(z),\qquad
      C_j^0(z)=r^{-1/2}\sum_i H_{ji} z_i B_i
\]
lies within $\eta$ of a physical isometry $U$ in normalized Hilbert–Schmidt norm, by applying the common overlap to the maximally mixed system input with its purification. The single maximally entangled probe alone suffices for this step. The isometry $U$ need not respect any block structure. For clarity, normalized traces below use the full system dimension and divide further by $b$, including for operators on the larger output space. Denote that trace by $\mathcal T$ and $\operatorname{Tr}/b$ on the bath alone by $\tau$. Thus $\tau(I_{kb})=k$.

### 2.1. Bounded column covariance

Set $P_0=r^{-1}\sum_i B_i^*B_i$ and $T=\max(I,P_0)^{-1/2}$ by functional calculus. Put $X=X_0(I\otimes T)$, $Y=U(I\otimes T)$, and write $C_j=C_j^0T$. At every $z$,
\[
 P=\sum_j C_j^* C_j=T P_0 T\le I,\qquad
 Q=\sum_j C_j C_j^*=r^{-1}\sum_i B_i T^2 B_i^* .
\]
Also $\|X-Y\|_2\le\eta$ in the indicated trace, $\|Y\|_{\rm op}\le1$, and $Y^*Y=I\otimes T^2$. If $q=\tau Q=\tau P$, then
\[
                          1-2\eta\le q\le1.                         \tag{7}
\]
Indeed $P_0$ is the normalized system partial trace of $X_0^*X_0$. Its normalized trace distance from $I$ is at most $2\eta$ by trace norm contraction of this partial trace and Cauchy–Schwarz on $X_0^*X_0-U^*U$. Both original operators have normalized Hilbert–Schmidt norm one. The clipping loses at most this trace distance.

## 3. The test and its three moments

Choose $c=\sqrt k$ and the positive contraction $S=(I+c Q)^{-1}$. Define
\[
 R=\sum_j C_j^* S C_j,\quad
 Z=X^*(I\otimes S)X-I\otimes R,\quad
 A=X^*X,\quad
 W=\tau(Q^2S).
\]
Here $R$ is independent of $z$ by the common coefficient rotation. The system conditional mean of $Z$ is zero. Cauchy–Schwarz gives
\[
                      W\ge\frac{q^2}{k+c q}.                       \tag{8}
\]
We will show, with $d=(1+W)/r$, that
\[
        \mathcal T(AZ)\ge W-d,\qquad
        \mathcal T(Z^2)\le W,\qquad
        \mathcal T(AZ^2)\le (1+1/c)W+d.                            \tag{9}
\]

### 3.1. Two-factor traces and the diagonal term

Write $\mathbb E_z$ for uniform averaging over phase blocks. In a block, $Z$ consists of the terms $U_i^*U_j\otimes C_i^* S C_j$ with $i\ne j$. A product of two such words has nonzero trace only for reversed indices. Therefore
\[
 \mathcal T(AZ)=W-D,\qquad
 D=\mathbb E_z\sum_i\tau(C_i^*C_i C_i^* S C_i),\qquad
 \mathcal T(Z^2)\le\tau(Q S Q S)\le W .
\]
To estimate $D$, put $L_i=B_iT/\sqrt r$, so $C_j=\sum_i H_{ji}z_iL_i$. Averaging over phases retains the two possible pairings of conjugated with unconjugated indices, with the all-equal term counted only once. The repeated contribution is nonnegative. Since $|H_{ji}|=1/\sqrt r$,
\[
               D\le\frac{\tau(P R)+\tau(Q^2 S)}{r}
                          \le\frac{1+W}{r}=d .                      \tag{10}
\]
Here $P\le I$ and $\tau R\le q\le1$. The rotation prevents any individual bath matrix of large operator norm from dominating the estimate.

### 3.2. The sixth-order trace

The diagonal part $I\otimes P$ of $A$ contributes at most $\mathcal T(Z^2)$ to $\mathcal T(AZ^2)$. For an off-diagonal term of $A$ all three words $U_i^*U_j$ in the product are reduced of length two. The product reduces to the identity only around an oriented triangle of distinct indices. Indeed at least one of the two internal joins must cancel, and then the other must also cancel since the remaining word was already reduced. The remaining contribution at each $z$ is
\[
                \sum_{i,j,l\ {\rm distinct}}
                    \tau(C_i^* C_j C_j^* S C_l C_l^* S C_i).
\]
For fixed $i\ne l$, sum over $j$ by inserting $Q-C_iC_i^*-C_lC_l^*$. The $Q$ term is at most $\tau(Q^3 S^2)\le W/c$ after adding the missing $i=l$ terms, each a trace of a product of two positive operators because $QS$ is positive. The $-C_iC_i^*$ term is nonpositive by the same trace observation. For the $-C_lC_l^*$ term sum first over all $i$, then add back $i=l$. The all-$i$ contribution is nonpositive since it is minus the trace of $(C_l^* S C_l)(C_l^* S Q C_l)$. The total correction is
\[
           \sum_l\tau\big(C_l^* C_l (C_l^* S C_l)^2\big)
                          \le\sum_l\tau(C_l^* C_l C_l^* S C_l),
\]
as $C_l^* S C_l\le P\le I$. Averaging gives at most $D$ by (10). Taking real parts throughout is legitimate, and the displayed terms used for comparison are real. This proves (9).

## 4. Sharp lower constant

Since $\mathcal T(Y^*Y Z)=0$, the test of (9) gives
\[
 \begin{aligned}
 W-d
 &\le \mathcal T((X^*X-Y^*Y)Z)\\
 &\le \eta\big(\|XZ\|_2+\|YZ\|_2\big)\\
 &\le \eta\left(\sqrt{(1+1/c)W+d}+\sqrt W\right).                   \tag{11}
 \end{aligned}
\]
The first inequality used no condition on the physical isometry apart from its supported input columns. By (7)–(8), $W\ge(1-O(k^{-1/2}))/k$ under $\eta\le1/\sqrt k$. Thus $d/W=O(k^{-1})$ at $r=k^2$. Divide (11) by $\sqrt W$ to conclude
\[
                    \eta\ge\frac{1-O(k^{-1/2})}{2\sqrt k}.
\]
The same estimate holds for $\epsilon$ by its relation to $\eta$. It is uniform in the bath dimension and therefore survives taking the infimum over all finite baths. Together with (5) this proves (1). The finite family in §2 is chosen for a rigorous converse and has very large system dimension.
