# A tight one-shot work test from the complementary channel

PC-6847. Local research draft. We address the stated general problem of deterministic simulation of a unital channel by a unitary with a finite maximally mixed bath and a supply of pure work qubits, followed by discarding. The separate formal milestone on the antisymmetric qutrit Werner–Holevo channel was already solved by Han in Physics Commons #408. Our statements concern arbitrary dimensions and the natural-language problem.

Let $A,B$ be the input and output spaces of dimensions $n,m$. Let $\Phi$ be a channel satisfying $\Phi(I_A/n)=I_B/m$ and choose its minimal Stinespring isometry $V:A\to B\otimes C$. Its complement is $\widehat\Phi:A\to C$ in channel notation. Our proof also works for a general channel without the normalized identity assumption. Write $k=2^w$ for the dimension of the work register, initially pure. A bath of dimension $b$ requires a discarded space $E$ of dimension
\[
                         e=\frac{nkb}{m}\in\mathbb N .
\]
An actual unitary restricts on the initial pure work column to an isometry $S:A\otimes\mathbb C^b\to B\otimes E$. Conversely every such isometry extends to a unitary of the correct size. The register $R$ of dimension $b$ purifies the maximally mixed bath. The error is the supremum of $\sqrt{1-F^2}$ over inputs including arbitrary references, with $F$ the root fidelity.

[FIXED-BATH](FIXED-BATH.md) strengthens the formula to each prescribed bath dimension by allowing a contraction in place of an isometric witness and removing all need for additional mixed registers.

## 1. Exact test including the equality threshold

For any isometry $W:C\to E\otimes R$, set
\[
     \mathcal N_W(\rho)=\operatorname{Tr}_E W\widehat\Phi(\rho)W^* ,
\qquad
     D(W)=\min_{\rho}
     F\left((\mathcal N_W\otimes{\rm id})(\psi_\rho),
                       \frac{I_R}{b}\otimes\rho_{\rm ref}\right).     \tag{1}
\]
Here $\psi_\rho$ denotes any pure purification of a system density matrix $\rho$ and $\rho_{\rm ref}$ its reference marginal. Dimension $n$ suffices. This test compares an embedded part of the *ideal complementary channel* to a maximally mixed constant channel with the input reference retained.

**Theorem.** For $0\le\epsilon<1$ a finite simulation with $w$ bits and error at most $\epsilon$ exists if and only if there exist finite $b$ as above and $W$ with
\[
                            D(W)\ge\sqrt{1-\epsilon^2}.               \tag{2}
\]
If a simulator exists at dimension $b$, a witness exists at $b'=bt$ for any integer $t$ with $eb(t^2-1)\ge\dim C$. If an isometric witness exists at $b$, a simulator exists at bath dimension $2b$. For the exact endpoint a witness at $b$ already gives a simulation there. No closure or limit over bath sizes is used in (2).

The infimal error at fixed $w$ is therefore
\[
            \epsilon_{\inf}(\Phi,w)
                   =\sqrt{1-\big(\sup_{b,W}D(W)\big)^2}.             \tag{3}
\]
If a requested tolerance is exactly this infimum, the supremum must be attained. Taking the least nonnegative integer $w$ passing (2) gives the work cost. In particular every $w$ failing (2) is a strict lower bound on that cost. The distinction at equality is essential. [GAP](GAP.md) gives examples with zero infimal error but positive error for every finite implementation at the indicated budget. It also explains why no uniform terminating evaluation of these inequalities is possible even away from the exact endpoint.

### 1.1. Computing the score at fixed embedding

Let $T_W:A\otimes\mathbb C^b\to B\otimes E$ be the matrix obtained by unfolding the final $R$ index of $(I_B\otimes W)V$. Thus
\[
         (I_B\otimes W)V |\xi\rangle
                   =\sum_{j=1}^b T_W(|\xi\rangle\otimes|j\rangle)
                                                       \otimes|j\rangle .
\]
Then
\[
                  D(W)=\min_{\rho\ge0,\ \operatorname{Tr}\rho=1}
                          \frac1{\sqrt b}
                              \|T_W(\rho\otimes I_b)\|_1 .            \tag{4}
\]
The norm is the trace norm. In particular the minimization is convex and has an ordinary finite semidefinite description. It can be written as the minimum of $(\operatorname{Tr}X+\operatorname{Tr}Y)/(2\sqrt b)$ subject to the same state constraints and
\[
            \begin{pmatrix}
                       X&T_W(\rho\otimes I_b)\\
                       (\rho\otimes I_b)T_W^*&Y
            \end{pmatrix}\ge0 .
\]
For verification, the polar decomposition supplies a feasible block with the desired trace. Conversely evaluation on the graph of a norm-one contraction dual to the off-diagonal block gives the matching lower bound.

## 2. Necessity with one embedding for all reference states

For a physical isometry $S$ the actual channel has dilation
\[
            V_S|\xi\rangle=\frac1{\sqrt b}
                   \sum_j S(|\xi\rangle\otimes|j\rangle)\otimes|j\rangle_R .
\]
The retained reference and $R$ have product state $\rho_{\rm ref}\otimes I_R/b$ on every input. For a fixed $\rho$, Uhlmann's theorem gives the fidelity of the actual and ideal channel outputs on the purified input as
\[
             \max_{\|W_0\|\le1}
                 \operatorname{Re}\operatorname{Tr}
                          \rho V_S^*(I_B\otimes W_0)V ,             \tag{5}
\]
where $W_0:C\to E\otimes R$ is a contraction. This form follows directly by the trace norm of the cross matrix of two purifications and polar decomposition, also when the ancillary dimensions differ. The minimum over $\rho$ of (5) is the worst-case channel root fidelity, since any mixed input with a reference is a partial trace of a pure one and fidelity increases under partial trace.

Both sets in (5) and the minimization are compact convex, with a real bilinear objective. Finite-dimensional minimax interchanges their order. Thus a simulator of fidelity at least $f$ admits one contraction $W_0$ whose overlap is at least $f$ on all inputs.

Append a free maximally mixed spectator of dimension $t$ and discard it unchanged. The new dilation is $V_S$ times a spectator maximally entangled vector on $\mathbb C^t\otimes\mathbb C^t$. Reorder factors, and let $J:E\otimes R\to E'\otimes R'$ be this spectator embedding. Here $e'=et,b'=bt$. Choose an isometry $J_1:C\to\operatorname{ran}(J)^\perp$ using the dimension inequality in the theorem. Then
\[
             W=JW_0+J_1(I-W_0^*W_0)^{1/2}
\]
is an isometry with the same overlap against the enlarged actual dilation as $W_0$ had before enlargement. Partial trace of both purifications down to $R'$ and the reference now gives $D(W)\ge f$. This proves necessity, including a common witness for all inputs.

## 3. Sufficiency with only one extra free bit

Fix an isometric witness $W$. For a given purification of $\rho$, the two states in (1) have purifications in additional spaces $B\otimes E$ and $A\otimes\mathbb C^b$. The first is obtained using $(I_B\otimes W)V$, the second by adjoining a maximally entangled pair to $\psi_\rho$. Applying the same contraction form of Uhlmann's theorem gives
\[
       \max_{\|S_0\|\le1}\frac1{\sqrt b}
             \operatorname{Re}\operatorname{Tr}
                       S_0^* T_W(\rho\otimes I_b) .                  \tag{6}
\]
The contraction maps the second additional space to the first. The dual trace norm proves (4). Interchanging the maximum and the minimum over $\rho$ again by compact bilinear minimax gives one contraction $S_0$ attaining the guaranteed overlap $D(W)$ for every input.

The codomain dimension is at least the domain dimension. Extend the polar partial isometry of $S_0$ to an isometry $U$ and put $L=|S_0|$. Then
\[
                 S_\pm=U\big(L\pm i\sqrt{I-L^2}\big)
\]
are isometries with average $S_0$. Use one extra maximally mixed bit to select them with equal probabilities, keep the control unchanged and discard it. Compare its dilation to the ideal embedded dilation tensored with the corresponding spectator maximally entangled pair. Their real overlap on each purification is exactly (6) evaluated at $S_0$. Thus the simulated channel has worst-case fidelity at least $D(W)$. The control requires no pure work. When $D(W)=1$, the overlap-one condition forces the original unfolded $\sqrt b\,T_W$ itself to be an isometry. Equivalently $\mathcal N_W$ is the completely mixed constant channel, and equality of its matrix entries for all matrix units gives $T_W^*T_W=I/b$. This proves sufficiency, including the endpoint.

A finite cost always exists. Take an integer $k=2^w$ with $nk/m\ge\dim C$ and a bath clearing denominators. Then $C\otimes\mathbb C^b$ embeds in $E$. Append a maximally entangled pair between that copy of $\mathbb C^b$ and $R$ to define $W$. This makes $\mathcal N_W$ constant and gives exact simulation.

## 4. A no-gap variational lower bound via a single test state

Define $d_W(\rho)=b^{-1/2}\|T_W(\rho\otimes I_b)\|_1$. Even though the bath dimension is unbounded, the infimal-error version admits the interchange
\[
                 \sup_{b,W}\min_\rho d_W(\rho)
                          =\min_\rho\sup_{b,W}d_W(\rho).              \tag{7}
\]
Indeed direct-sum two embeddings with dimensions $(b_i,e_i)$ by placing their ranges in orthogonal matched blocks of the larger $E\otimes R$ and multiplying by $\sqrt{b_i/(b_1+b_2)}$. This is an isometry and its function is the weighted average of the two original functions with weights $b_i/(b_1+b_2)$. Repetition gives arbitrary rational weights by clearing the bath sizes. The functions take values in $[0,1]$ and are uniformly Lipschitz in trace norm. This follows from (6), since $V_{S_0}$ formed from a contraction has norm at most one. Thus their uniform closure on the compact state space is compact convex by Arzelà–Ascoli. Each function is convex in the input. Ordinary continuous convex minimax gives (7). The closure is used only for the value, and cannot be used to infer exact finite attainment. Failure with strict slack in (2) can therefore be witnessed by just one reference-assisted probe, independent of the candidate bath and embedding.

## 5. Specialization to Schur channels

Let the target have basis dilation $V|x\rangle=|x\rangle v_x$ for unit vectors $v_x\in C$. For a witness $W$ write $Wv_x=\operatorname{vec}(B_x)/\sqrt b$, with $B_x$ of size $kb$ by $b$. Thus $v_x\mapsto B_x$ preserves the normalized Hilbert–Schmidt Gram matrix and all linear relations. Then
\[
                       D(W)=\min_x\frac{\operatorname{Tr}|B_x|}{b}.  \tag{8}
\]
Testing the basis states gives one inequality by (4). Conversely choose a nearest polar isometry $U_x$ for each $B_x$. The controlled isometry $|x\rangle|\xi\rangle\mapsto|x\rangle U_x|\xi\rangle$ realizes overlap at least the displayed minimum for every input, since the overlap matrix on the system is diagonal. This gives the reverse inequality directly in (6) and removes the extra bit in this specialization.

Thus any simulator with error at most $\epsilon$ yields a single linear embedding with all polar distances
\[
        \|B_x-U_x\|_{2,b}\le
                    \eta(\epsilon):=\sqrt{2-2\sqrt{1-\epsilon^2}},
             \qquad \|D\|_{2,b}^2=\operatorname{Tr}(D^*D)/b .        \tag{9}
\]
Conversely such a linear embedding and nearest isometries suffice. This strengthens the separate weighted probe estimates in [Physics Commons #442](https://github.com/OpenRSI-Foundation/physics-commons/issues/442) to one common embedding. The exact zero-error Schur implication and graph encoding are from that contribution. The uniformity in (9) will permit a size-independent promise gap in [GAP](GAP.md).
