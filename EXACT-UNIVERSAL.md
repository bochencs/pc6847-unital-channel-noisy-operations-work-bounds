# The exact dimension-free work curve

PC-6847. Local research draft. The physical model, root fidelity and convention on arbitrary reference inputs are those of [DECISION](DECISION.md). The elementary finite estimates of [UNIVERSAL](UNIVERSAL.md) are independent of the limit argument here.

Write $k=2^w\ge1$ and $h=1/k$. Define
\[
 x_\pm=(1\pm\sqrt h)^2,\qquad
 d\mu_h(x)=
 \frac{\sqrt{(x_+-x)(x-x_-)}}{2\pi h x}\mathbf1_{[x_-,x_+]}(x)\,dx,
 \qquad m_k=\int\sqrt x\,d\mu_h(x).
\]
This is the mean-one Marchenko–Pastur law for $0<h\le1$. Its appearance here will follow directly from scalar moments. At zero work $m_1=8/(3\pi)$.

**Theorem.** Over all finite channels preserving normalized identities, with no bound on the system dimensions,
\[
  \sup_{\Phi}\inf_{\Psi\ {\rm at}\ w} P_{\rm worst}(\Phi,\Psi)
                              =\sqrt{1-m_k^2}.                       \tag{1}
\]
Every individual finite channel admits a finite simulation **strictly** below the right side. Conversely, already square unital channels approach it arbitrarily closely from below. Consequently at every $\epsilon>0$
\[
        \sup_\Phi w_\epsilon(\Phi)
             =\min\{w\in\mathbb N_0:\sqrt{1-m_{2^w}^2}\le\epsilon\}. \tag{2}
\]
This includes equality with any one of the thresholds. At zero tolerance the supremum is infinite. The worst-case law is compatible with the fixed-channel undecidability in [GAP](GAP.md) and [SHIFT](SHIFT.md).

The proof has three ingredients. Large matrices with finitely many tested moments give actual witnesses. A cubic correction gives strictness on each finite target. In reverse, a resolvent inequality controls arbitrary coefficient matrices uniformly over bath sizes.

## 1. Moment conventions and finite models

We record the elementary facts needed about Gaussian moments so the two uses of limits are explicit. Let $G_i$ be independent complex Gaussian matrices of dimensions $e$ by $b$ with independent centered circular entries of variance $1/e$, taking $b,e\to\infty$ with $b/e=\beta>0$ fixed. In applications the ratio is rational. In an alternating word of $p$ adjoints and $p$ ordinary factors starting with an adjoint, take the expectation of the trace divided by $b$. Pair conjugate entries with entries of the same label. The complex Gaussian rule follows from the scalar moments $\mathbb E\bar g^a g^c=\delta_{ac}a!$ at variance one and independence. Pairings without a label match contribute zero.

In the limit keep only noncrossing pairs on the ordered $2p$ positions. In such a pairing successively erase an adjacent matched pair. For $G_i^*G_i$ the factor is one and for $G_iG_i^*$ it is $\beta$. To see the rule directly, in the cyclic trace pair each occurrence with its conjugate, identifying row endpoints and column endpoints. The quotient of the $2p$-edge walk has at most $p+1$ vertices since it is connected and uses $p$ paired edges. The normalization is $1/(be^p)$ and the index sum gives a factor $b$ or $e$ for each column or row vertex. Only the case of a tree with $p+1$ vertices survives. Traversing a leaf of a tree erases an adjacent matched pair, in reverse order on the two traversals of the edge. One may choose a leaf away from the starting vertex. Iteration gives the noncrossing rule. Conversely an adjacent erasure removes a free vertex, so every noncrossing pairing is of leading order. The two erasure weights are exactly the costs of the free row and free column indices. Square Gaussian matrices allow arbitrary words, with the same tree rule and weights one. Matrix coefficients on a separate tensor factor retain their order.

At a fixed finite size, expectations of any finite list of integrable matrix entries can be approximated to arbitrary accuracy by uniform finite lists, for instance by the law of large numbers on the real and imaginary parts. One uses a block direct sum over the list. This is a deterministic existence statement for finite matrices. All moments below that involve limits can be taken along a diagonal sequence of such finite lists. No random register with a continuous law is required in the physical model.

For $K_i:A\to B$ Kraus operators of a channel in (1), set $\alpha=n/m$, where $n,m$ are the system dimensions, and take $e=k\alpha b$. Put
\[
                X=\sum_i K_i\otimes G_i,\qquad A_0=X^*X .
\]
In all following limits the expectation includes the normalized bath trace, leaving an operator on the system. We write it as $\mathcal E_b$. With $\beta=1/(k\alpha)$ the adjacent erasures in the preceding rule on $A_0^p$ now have scalar weights $1$ and $\alpha\beta=h$, since $\sum K_i^*K_i=I$ and $\sum K_iK_i^*=\alpha I$. The limiting moments are scalar multiples of $I_A$.

For completeness let $M(z)$ be the generating series of these scalar moments and $N(z)$ that for a word starting on the opposite side, with constant terms one. Pairing the first factor with its partner and splitting the inside and outside of that pair gives
\[
                 M=(1-z N)^{-1},\qquad N=(1-hzM)^{-1}.
\]
Thus $hz M^2-(1+(h-1)z)M+1=0$. Selecting the branch with $M(0)=1$ gives the Cauchy transform
\[
     \frac1u M(1/u)
        =\frac{u+h-1-\sqrt{(u-x_-)(u-x_+)}}{2hu}
\]
with the square root asymptotic to $u$ at infinity. Its jump on the cut gives exactly the displayed density and there is no pole of positive mass at zero for $h\le1$. Equivalently integrate around the cut to recover the series. The limiting measure is compactly supported since the number of pairings is at most $4^p$ and the weights here are at most one.

Thus $\mathcal E_b f(A_0)\to I\int f\,d\mu_h$ for every continuous $f$ of at most polynomial growth on $[0,\infty)$. Indeed test on each of finitely many pure states spanning the Hermitian matrices. For each, convergence of moments to a compactly supported measure gives weak convergence by tightness and moment uniqueness, and higher moments bound all needed tails. This also justifies taking the limits of the expected overlaps used below.

## 2. Strict upper bound by a cubic perturbation

For each label put
\[
     Y_i=G_iG_i^*G_i-(1+\beta)G_i,\quad
     \Delta=\sum_i K_i\otimes Y_i,\quad
     H_0=\sum_i(K_i^*K_i)^2 .
\]
Under the limiting normalized bath inner product the $G_i$ are orthonormal, the $Y_i$ are orthogonal of squared norm $\beta$, and the two lists are mutually orthogonal. Distinct labels are orthogonal by independent phases. The same-label calculation uses the first three moments $1,1+\beta,1+3\beta+\beta^2$ of $G_i^*G_i$ from the erasure rule. Also $H_0\ge I/r$ for $r$ Kraus labels, by summing $(K_i^*K_i-I/r)^2$.

The mixed moment identity needed in the argument is
\[
 \lim_b\mathcal E_b\big(A_0^p X^*\Delta\big)
       =\frac{H_0}{\alpha}
           \int x^{p+1}(x-1-h)\,d\mu_h(x),\qquad p\ge0 .            \tag{3}
\]
Here is a verification. Compare the last three positions in $X X^*X$ with the three positions in $G_iG_i^*G_i$ multiplied by $K_i$. In the former expression the terms with a pair internal to those three positions contribute $(1+h)X$ in the pairing expansion. In the latter they contribute $(1+\beta)G_i$ times $K_i$. The two possible internal pairs are disjoint cases, since a pairing uses any position once. Thus subtracting these terms leaves exactly the pairings connecting all three positions to earlier factors. Each noncrossing pairing connects them in reverse order. The remaining earlier intervals pair internally and collapse to the same scalar factors in both expressions by §1. For the three connections, the system factors in the unrestricted case sum to
\[
                \sum_{i,j,l}K_l^*K_jK_i^* K_iK_j^*K_l
                             =\alpha I .
\]
In the same-label case they sum to $\sum_i K_i^*K_iK_i^*K_i=H_0$. The powers of $\beta$ from the bath depend only on the pairing. This proves (3) by comparing to $A_0^p X^*(X X^*X-(1+h)X)$.

Choose a full polar isometry $U$ of $X$ on each summand. Then the limiting normalized partial trace of $U^*\Delta$ equals
\[
                 -\frac{a_k}{\alpha} H_0,\qquad
            a_k=(1+h)m_k-\int x^{3/2}\,d\mu_h(x)>0 .                \tag{4}
\]
To justify the polar limit, approximate $x^{-1/2}$ in $L^2(x\,d\mu_h)$ by real polynomials $p_0(x)$. The measure has no atom at zero. For every unit input vector the limiting squared norm of $U-Xp_0(A_0)$ on that vector with the normalized bath is $\int(1-\sqrt x\,p_0(x))^2d\mu_h(x)$, using $U^*X=\sqrt{A_0}$ and $U^*U=I$. Cauchy–Schwarz controls its overlap with $\Delta$, whose second moments are bounded. Apply (3) to the polynomial and take the approximation limit. This argument covers $k=1$ and any choice of finite kernel extension. Positivity in (4) follows from strict monotonicity of $\int x^{s+1}d\mu_h/\int x^s d\mu_h$ in $s$ between $1/2$ and $1$, by strict Cauchy–Schwarz or the positive covariance of $x$ and $\sqrt x$ under the $\sqrt x$ tilt. The ratio at $s=1$ is $1+h$.

For fixed $t>0$ use the list
\[
                        B_i=\frac{G_i-tY_i}{\sqrt{1+\beta t^2}} .
\]
Take uniform finite lists as in §1, direct-summing the matrices for each label, including the polar isometries. The normalized Gram matrix of the $B_i$ tends to $I$. For sufficiently large lists multiply the label map by the inverse square root of its Gram matrix, making it exactly isometric. This perturbation tends to zero in normalized Hilbert–Schmidt norm for each label, hence in every input overlap by Cauchy–Schwarz and the fixed finite number of labels. Each resulting $B_i$ has dimensions $eN$ by $bN$ for that finite list length $N$. The corresponding ideal-environment embedding is $|i\rangle\mapsto\operatorname{vec}(B_i)/\sqrt{bN}$. The physical supported isometry is the direct sum of the **original** polar isometries, with discarded dimension $eN$.

The limiting real overlap operator on the input for these choices, by (4), is
\[
              \frac{m_k I+t a_k H_0/\alpha}{\sqrt{1+\beta t^2}} .
\]
For a sufficiently small fixed $t>0$ this is strictly above $m_k I$. The inequality then holds at finite sizes. The operator overlap lower bound holds on every purification, giving a physical simulator strictly better than the threshold. Optimizing the scalar lower estimate using $H_0\ge I/r$ gives in particular an infimal-error bound
\[
          \inf_\Psi P_{\rm worst}(\Phi,\Psi)^2
              \le 1-m_k^2-\frac{k\,a_k^2}{\alpha r^2}.               \tag{5}
\]
This last bound is a limit bound and is not needed for exact feasibility at the threshold of (1).

## 3. An inequality for arbitrary rectangular coefficient matrices

We now use the scalar noncrossing model for independent square Gaussians to bound all possible embeddings for a sequence of targets. The steps below give the operator realization and the inequality explicitly.

On the Hilbert space of finite words over $2r$ symbols, with the words as an orthonormal basis, let $\ell_i,\ell'_i$ be the left creation isometries for the two copies of each label. They have pairwise orthogonal ranges. Set $c_i=\ell_i+(\ell'_i)^*$ and take expectation in the empty word. A surviving term in a product must pop each pushed letter in reverse order, with an adjoint paired to an ordinary factor of the same label. The expectation is precisely the sum over noncrossing pairings with these rules, each of weight one. The rule is cyclically invariant and so gives a tracial expectation on the algebra generated by the $c_i$. In particular $\|c_i\|\le2$. We denote the empty-word expectation leaving any matrix factor intact by $\mathcal E$.

Let $B_i$ be **arbitrary** matrices of size $kb$ by $b$ satisfying
\[
            \tau\left(\sum_i B_i^*B_i\right)\le1,
                     \qquad \tau=\operatorname{Tr}/b
\]
on either side, so $\tau I_{kb}=k$. Write
\[
        X=\sum_i c_i\otimes B_i,\qquad
        \mathcal L(F)=\sum_i B_i F B_i^*,\qquad
        \mathcal L^*(G)=\sum_i B_i^* G B_i .
\]

**Lemma.** $\tau\mathcal E|X|\le m_k$.

**Proof.** At $t>0$ use the two positive definite matrices
\[
            F=\mathcal E\frac{t}{t^2+X^*X},\qquad
            G=\mathcal E\frac{t}{t^2+XX^*}.
\]
The noncrossing pairings give the coupled equations
\[
          F=(tI+\mathcal L^*(G))^{-1},\qquad
          G=(tI+\mathcal L(F))^{-1}.                                \tag{6}
\]
For large $t$, expand in powers of $-1/t^2$. Pairing the first factor with its partner gives the generating-series identity $M=I+z\mathcal L^*(N)M$ for the moments of $X^*X$ with $N$ the series for $XX^*$. The same identity with the two sides interchanged gives (6). Multiplying out these equations removes the matrix inverses, and real analyticity gives the identities for all $t>0$. Their inverses are well defined by positivity.

Let $f_i,g_j$ be the eigenvalues of $F,G$ and $P_i,Q_j$ their spectral projections. Define a finite nonnegative array
\[
          w_{ij}=f_i g_j\, \tau(Q_j\mathcal L(P_i)).
\]
The row and column sums from (6) are respectively $(1-t f_i)\tau P_i$ and $(1-tg_j)\tau Q_j$. Its total mass is
\[
               a=1-t\tau F=k-t\tau G
                 =\tau\mathcal E\frac{X^*X}{t^2+X^*X}.
\]
If $a=0$ the desired bound for this $t$ is immediate. Otherwise the row and column means under $w/a$ satisfy
\[
            \bar f=\frac{\tau F-t\tau F^2}{a}\le\tau F,\qquad
            \bar g=\frac{\tau G-t\tau G^2}{a}\le\tau G/k,
\]
by Cauchy–Schwarz. The function $(f,g)\mapsto1/(fg)$ is jointly convex on the positive quadrant, as its Hessian is positive definite. Jensen therefore yields
\[
           1\ \ge\ \sum_{ij}\frac{w_{ij}}{f_i g_j}
              \ \ge\ \frac{a}{\bar f\bar g}
              \ \ge\ \frac{a t^2}{(1-a)(1-a/k)} .                   \tag{7}
\]
For the balanced scalar model in §1 the value
$a_0(t)=\int x/(t^2+x)\,d\mu_h(x)$ satisfies
$a_0t^2=(1-a_0)(1-a_0/k)$ by its generating series. Since $a\in[0,1)$, (7) implies $a\le a_0(t)$. Integrating with
\[
                 \sqrt x=\frac2\pi\int_0^\infty
                                      \frac{x}{t^2+x}\,dt
\]
proves the lemma. All integrands are nonnegative. $\square$

## 4. Finite unital targets attaining the supremum in the limit

First fix an integer $r$. Choose square matrices $Z_i$ of a common dimension $d$ whose normalized traces of words in them and their adjoints converge to the moments of $c_i$ as $d$ increases along a sequence. They exist by §1 for square Gaussians using one direct sum of uniform lists. For clarity one can first choose a base size at which the expectations of all words of degree at most $j$ differ from their limits by at most $1/j$, then use a sufficiently large finite list approximating these expectations within $1/j$ simultaneously. Take $j\to\infty$.

Put $M_i=Z_i/\sqrt r$, $P=\sum_i M_i^*M_i$, $Q=\sum_iM_iM_i^*$ and write $\operatorname{tr}_d=\operatorname{Tr}/d$. By the two noncrossing fourth-order pairings,
\[
       \operatorname{tr}_d P,\operatorname{tr}_d Q\longrightarrow1,\qquad
       \operatorname{tr}_d(P-I)^2,\operatorname{tr}_d(Q-I)^2
                                            \longrightarrow1/r .    \tag{8}
\]
These matrices need not yet be Kraus operators. To repair both identity constraints set
\[
       T=\max(I,P)^{-1/2},\qquad S=\max(I,Q)^{-1/2},\qquad
       K_i=S M_i T .
\]
They obey $\sum_i K_i^*K_i\le I$ and $\sum_i K_i K_i^*\le I$. In the normalized Hilbert–Schmidt norm on $d$ by $d$ matrices,
\[
      \limsup_d\left(\sum_i\|M_i-K_i\|_2^2\right)^{1/2}\le 2/\sqrt r .
                                                                    \tag{9}
\]
Indeed each of the right and left corrections has squared error at most the corresponding quantity in (8) since $(\sqrt x-1)_+^2\le(x-1)^2$. Split $M_i-SM_iT$ as $M_i(I-T)+(I-S)M_i T$.

The two positive deficits $D_R=I-\sum_iK_i^*K_i$ and $D_L=I-\sum_iK_iK_i^*$ have equal ordinary trace $u$. If $u>0$, add Kraus operators
\[
                    K_{ab}'=D_L^{1/2}|a\rangle\langle b|D_R^{1/2}
/\sqrt u
\]
for all pairs of basis indices. Their two sums supply exactly the missing deficits. If $u=0$ add none. The resulting channel $\Phi_{r,d}$ is unital and trace preserving. By (8)–(9), for $r\ge4$,
\[
              \limsup_d\sum_{ab}\|K_{ab}'\|_2^2
                      =\limsup_d\operatorname{tr}_d D_R\le4/\sqrt r .
                                                                    \tag{10}
\]

### 4.1. Uniformity over arbitrary finite baths

For any simulator of $\Phi_{r,d}$ at work dimension $k$, test on the maximally entangled input. Uhlmann's theorem gives an isometric embedding of the ideal environment into the actual purified bath output after adjoining a sufficiently large mixed spectator. This holds also for our nonminimal Kraus list, by extending from the minimal support. Thus there are normalized Hilbert–Schmidt orthonormal matrices $A_i,A'_{ab}$ of sizes $kb$ by $b$, where $b$ may depend arbitrarily on the target and simulator. The root fidelity on the probe is bounded above by
\[
           \frac1{db}\left\|\sum_i K_i\otimes A_i+
                                    \sum_{ab} K_{ab}'\otimes A'_{ab}\right\|_1 .
                                                                    \tag{11}
\]
Indeed the physical isometry gives a trace overlap with this unfolding, bounded by its trace norm. The normalized trace norm is at most the normalized Hilbert–Schmidt norm since the domain has dimension $db$. By orthonormality, (9)–(10) permit replacing the operator in (11) by $\sum_i M_i\otimes A_i$ at a cost in the limsup of at most $2/\sqrt r+2/r^{1/4}$, uniformly over every bath.

We claim
\[
        \limsup_d\sup_{b,\ A_i}
              \frac1{db}\left\|\sum_i M_i\otimes A_i\right\|_1
                          \le m_k ,                                  \tag{12}
\]
where it suffices to assume $\tau(A_i^*A_i)=1$ for each $i$. This uniformity is essential since the required bath size is not bounded in advance.

Truncate each $A_i$ by removing singular values greater than $L$, obtaining $A_i^{(L)}$. Its discarded normalized trace norm is at most $1/L$. By multiplicativity on tensor products and (8), the limsup of the cost of this change in (12) is at most $\sqrt r/L$. Keep $r,L$ fixed for now.

For the clipped list, compare the finite matrix
\[
              X_d=\sum_i Z_i\otimes A_i^{(L)}/\sqrt r
\]
to $X=\sum_i c_i\otimes A_i^{(L)}/\sqrt r$ in the lemma. For every fixed polynomial $p$,
\[
       \frac1{db}\operatorname{Tr}p(X_d^*X_d)
                      -\tau\mathcal E p(X^*X)\longrightarrow0
\]
uniformly in $b$ and the clipped matrices. Expand the polynomial. There are only finitely many scalar words for fixed $r,p$. Each coefficient trace on the other side has absolute value bounded by the product of the operator norms of its factors, since it is normalized on the input. No bound on $d$-matrix operator norms is required.

Now $\|X\|\le2\sqrt r L$. For any $R>4rL^2$ the odd-order Taylor polynomials of $\sqrt x$ about $R$ majorize it on the entire nonnegative half-line. This follows from the negative even derivatives and continuity at zero. They converge uniformly on $[0,R]$, for example by the absolutely summable binomial series for $\sqrt{1-y}$ on $[0,1]$. Apply such a polynomial first to $X_d^*X_d$, then use the uniform moment comparison and approximate on the bounded spectrum of $X^*X$. The lemma applies since $\tau\sum_i (A_i^{(L)})^* A_i^{(L)}/r\le1$. This proves the upper bound $m_k$ for the clipped expression. Let $L\to\infty$ to obtain (12).

### 4.2. Order of limits and conclusion

For each fixed $r\ge4$ the limsup over $d$ of the **best** worst-case root fidelity on these targets is at most $m_k+2/\sqrt r+2/r^{1/4}$. Let $r\to\infty$. The single entangled probe in (11) thus forces the lower bound in (1), uniformly over all finite simulations. All target channels used are finite-dimensional and square. Nothing in the converse prescribes a common bath bound or passes a single infinite bath off as an implementation.

Section 2 gives strict finite achievability for each fixed target, proving (1). For (2), the proposed budget suffices by §2. Every smaller budget is ruled out on some finite target by §4, since the requested error is strictly below its supremal infimum. The minimum is finite for every positive tolerance by [UNIVERSAL §1.1](UNIVERSAL.md). For zero tolerance there is no finite universal budget since $m_k<1$ by strict concavity. This completes the proof.
