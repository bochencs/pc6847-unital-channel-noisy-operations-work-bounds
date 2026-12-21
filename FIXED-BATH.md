# Sharp test at the actual bath dimension

PC-6847, local research draft. This result strengthens [DECISION](DECISION.md) for a prescribed finite bath. Even the free extra mixed bit and spectator in that proof can be dispensed with. The price is that the auxiliary witness is allowed to be a contraction. The scores at any fixed bath size are attained.

Fix $n,m,k,b$ with $k=2^w$ and $e=nkb/m$ integral. Use the minimal ideal Stinespring isometry $V:A\to B\otimes C$ and let $R=\mathbb C^b$, $E=\mathbb C^e$. Unfold $(I_B\otimes W)V$ as in DECISION (4), this time for **any contraction** $W:C\to E\otimes R$. In particular the ideal Kraus rank may exceed $eb$. Write
\[
  d_b(W)=\min_{\rho\ge0,\ \operatorname{Tr}\rho=1}
     \frac{\|T_W(\rho\otimes I_b)\|_1}{\sqrt b}.
\]
The same semidefinite formula computes the score. In the interpretation of DECISION (1) the first state is now subnormalized and the overlap uses the ordinary trace norm of the product of square roots, with the second state normalized.

**Theorem.** The largest worst-case root fidelity achievable at this exact bath dimension is
\[
                  \max_{\|W\|\le1} d_b(W).                            \tag{1}
\]
A maximizer gives a single deterministic supported isometry at the same dimensions. A score of one forces an isometric witness on the minimal ideal environment.

### Relation to prior work

The use of a contractive auxiliary map and complementary-channel minimax is established. In particular [Bény and Oreshkov, Approximate simulation of quantum channels, Theorem 3](https://arxiv.org/abs/1103.0649) compares trace-nonincreasing completely positive postprocessings with a Kraus bound on each side. In our setting its physical-side input channel appends the fixed maximally mixed bath. Its complement outputs the constant $\pi_R$. The dual channel is the ideal complement, and the common bound on the Kraus count is $e$. Their formula therefore yields the contractive relaxation here, with the scalar overlap of subnormalized outputs against normalized targets. At $e=1$ the same minimax proof applies directly. Our additional step below is to keep the exact prescribed dimensions while making the supported physical map trace preserving by a single isometry. Completing an arbitrary trace-nonincreasing map by extra Kraus operators could violate the budget. The special range identity for the bath-appending channel and regularization of the minimizing state address this point. Compare the full-rank polar argument and singular-state issue around (94) in that paper.

## Proof

Necessity follows from DECISION (5), its compact bilinear minimax step and the trace norm duality in (6), with no spectator enlargement. Explicitly, writing
\[
             h(S,\rho)=\frac{1}{\sqrt b}
                 \operatorname{Re}\operatorname{Tr}
                   S^*T_W(\rho\otimes I_b),
\]
the common overlap furnished by that argument is at most $d_b(W)$ after taking the minimum over $\rho$. Conversely a lower bound on $h(S,\rho)$ common to all $\rho$ at fixed $W$ and isometric $S$ gives the same worst-case root fidelity lower bound by (5).

Fix $W$. For $0<t<1$, restrict the input states in computing $d_b(W)$ to $\rho\ge t I_A/n$. Let $d_t$ be that restricted minimum. The compact convex game that maximizes $h$ over contractions $S$ and minimizes over these states has a saddle pair $(S_t,\rho_t)$ with value $d_t\ge d_b(W)$. Put $M=T_W(\rho_t\otimes I_b)$. In the nonzero singular directions $u_j,v_j$ of $M$,
\[
                     \operatorname{Re}u_j^*S_tv_j=1 .
\]
Indeed each term is at most one, and the weighted sum at the saddle point is the trace norm. Consequently $S_tv_j=u_j$ and $S_t^*u_j=v_j$. Extend the partial isometry $v_j\mapsto u_j$ to any full isometry $U_t$ using $me\ge nb$. Then $U_t^*$ and $S_t^*$ agree on the range of $M$, which is the entire range of $T_W$ since $\rho_t$ has full rank. Therefore
\[
                  U_t^*T_W=S_t^*T_W .
\]
In particular the full saddle guarantee survives the replacement, for **all** states in the restricted set.

For an arbitrary state $\rho$ use $\rho'=(1-t)\rho+tI_A/n$ in that set. The overlap $h(U_t,I_A/n)$ is at most one by contraction of $W$ and isometry of the physical dilation. Hence
\[
                  h(U_t,\rho)\ge\frac{d_b(W)-t}{1-t}.
\]
Pass along a convergent subsequence as $t\downarrow0$ using compactness of the finite Stiefel manifold. The limit is a physical isometry giving the full value on all states simultaneously. This argument does not require a full-rank minimizing state in (1), nor a nondegenerate singular value, nor uniqueness of the polar extension. The contraction ball for $W$ is compact and the score continuous by minimization of a continuous function over a compact set, so a maximizing witness exists.

If the common overlap equals one, equality of the two dilation vectors holds on every pure input. Thus $V^*(I_B\otimes(I-W^*W))V=0$. The environment marginal of the maximally mixed input is faithful on the minimal Stinespring environment. Positivity gives $W^*W=I_C$, and the unfolded columns satisfy $T_W^*T_W=I/b$ as before.

## Finite upper and lower checks

A proposed contraction $W$ is sufficient at threshold $f$ precisely when the finite convex score satisfies $d_b(W)\ge f$. A direct physical isometry can also be found by real polynomial feasibility in $U$ using $U^*U=I$ and the single $n$-dimensional Hermitian inequality
\[
       \frac{1}{\sqrt b}\operatorname{Re}
                 \operatorname{Tr}_{\mathbb C^b}(U^*T_W)\succeq f I_A .
\]
Here $\operatorname{Re}$ is the Hermitian part. The proof guarantees feasibility at the best score. In the opposite direction a finite operator-norm $\xi$-net in the contraction ball gives a rigorous upper bound by adding $\xi$ to the largest net score. Indeed $d_b$ is 1-Lipschitz by the overlap formula, since the physical test contraction has a dilation of norm at most one and $V$ is an isometry. These finite-dimensional checks do not bound the required bath dimension when it is a free resource, as shown in [GAP](GAP.md).

For Schur targets the same fixed-size test is especially simple. Let $B_x=\sqrt b\,\operatorname{unvec}(Wv_x)$. Their normalized Gram matrix is bounded above by the ideal Gram in Loewner order. Conversely any such list arises from a contraction by extending the given linear rule on the span. The score remains $\min_x\operatorname{Tr}|B_x|/b$ by the diagonal controlled-isometry argument. Hence at each fixed size an optimal physical simulation can be chosen to be a Schur channel, even if the ideal Gram has rank greater than $kb^2$.
