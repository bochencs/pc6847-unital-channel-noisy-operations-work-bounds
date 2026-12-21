# Independent review of the universal and finite-rank results for PC-6847

21 December 2026 UTC. This review covers [UNIVERSAL](UNIVERSAL.md), [EXACT-UNIVERSAL](EXACT-UNIVERSAL.md), and [RANK-SHARP](RANK-SHARP.md). The individual-channel arguments are in the [earlier independent review](INDEPENDENT.md). These checks concern local drafts. They give no formal verification or external grade.

## 1. What the stated question needs

The [problem record](https://openrsi.foundation/openrsi-physics/commons/p/PC-006847/), entry PC-006847, asks for tight **channel-dependent** work lower bounds with worst-case purified distance, arbitrary references and the exact endpoint. It allows different input and output dimensions. Its separate registered Lean milestone for the antisymmetric qutrit was solved by [Han #408](https://github.com/OpenRSI-Foundation/physics-commons/issues/408). [Review #1714](https://github.com/OpenRSI-Foundation/physics-commons/issues/1714) treats the written graph result separately, and [review #2845](https://github.com/OpenRSI-Foundation/physics-commons/issues/2845) describes the Werner family result as partial.

The strongest direct answer is [DECISION](DECISION.md) with [FIXED-BATH](FIXED-BATH.md) and [GAP](GAP.md). One explicit form of the integer lower test is as follows. Fix a proposed budget $w$ and put $k=2^w$. For each $b\ge1$ with $e=nkb/m$ integral let
\[
 f_b = \max_{\|W:C\to\mathbb C^e\otimes\mathbb C^b\|\le1}
                 \min_{\rho\in{\cal D}(A)}
           \frac{\|T_W(\rho\otimes I_b)\|_1}{\sqrt b},
\]
where $T_W$ is the unfolded ideal dilation of DECISION (4). Then
\[
 w_\epsilon(\Phi)\ge w+1
     \quad\Longleftrightarrow\quad
    (\forall b\text{ admissible})\quad f_b<\sqrt{1-\epsilon^2}
             \qquad (0\le\epsilon\le1).                              \tag{A}
\]
Monotonicity in the supply of work follows by ignoring extra pure bits. Compactness at each fixed $b$ and the trace-preserving polar extension in FIXED-BATH give the strict inequality for each individual test, including equality in the requested error. Replacing the right side by a strict inequality on $\sup_b f_b$ loses cases where the supremum is approached only in the limit. Writing $w_\epsilon$ as a sum of indicators of (A) over budgets below the elementary exact dilation upper bound makes the integer nature explicit. For $\epsilon\ge1$ the answer is zero.

At a strict separation from the limiting threshold, DECISION (7) gives a common input marginal witnessing the obstruction across **all** baths. That identity concerns the value. At zero tolerance an exact finite witness must pass the isometry equations, and GAP supplies an instance with supremum one and no such witness. The same finite-versus-limit distinction is required at positive equality thresholds unless attainment is proved separately.

I recommend keeping the following qualifications with the result.

* Even a large fixed-bath computation alone yields no general lower bound on work. Formula (A) is a countable family with a universal quantifier. At each size the inner problem is convex. The outer maximization over $W$ has no claimed general convex formulation.
* GAP shows why a uniform complete computable lower test cannot be demanded for varying dimension. Its fixed positive tolerance result relies on an external absolute gap. It does not give its decimal value or prove undecidability in every fixed dimension. The separate exact theorem uses a different coloring input.
* The fixed-bath specialization must be compared with Bény and Oreshkov's contraction duality. The isometric completion at an unchanged bath, the promise reduction and the uniform extremal curve are distinct claims. [INDEPENDENT §1](INDEPENDENT.md) details this comparison.
* The universal sharp error in EXACT-UNIVERSAL gives a dimension-free threshold. Individual values still require the channel-dependent test. [SHIFT](SHIFT.md) adds a useful zero-work consequence for the gapped instances. The remaining positive-error one-bit shift for general targets has no role in (A).
* At every equality endpoint, finite realizability must accompany any claimed upper bound. The rank-dependent bounds stated only for infimal error permit arbitrary strict relaxation. Strict finite improvement is established separately for the universal threshold.

## 2. Checks of the elementary proof

The four radial moments of the proposed finite distribution are exactly $1,2,6,24$. The independent fifth-root phase kills the unwanted powers up to degree four on each side. The direct sum over a finite uniform list therefore gives an *exact* Gram identity. The polar construction uses supported isometries with $knb$ output rows and $nb$ occupied columns. Pairings of the cyclic bath walk leave row and column cycles counted by $c(\pi)$ and $c(\sigma\pi)$. The trees for orders one through four have weights
\[
       1,\quad 1+h,\quad 1+3h+h^2,\quad 1+6h+6h^2+h^3 .
\]
The leftover count for the centered fourth power is bounded by ten fourth-order terms plus four third-order terms, accounting for $14L^4/b^2$ since $L\ge1$. The square-root remainder equals $(s-1)^3(s+3)/8$ for $s=\sqrt{1+y}$ after subtracting $1+y/2-y^2/8$. Its magnitude for $s\le1$ is bounded by $(3/8)|y|^3$ since $(s+3)/(s+1)^3\le3$. These checks yield the stated finite error constants.

For the lower family, extending partial left actions on reduced words indeed keeps each nonempty reduced word of length at most six distinct from the identity. Inverse steps along the prescribed path stay in the finite word ball. Passing to the left regular representation of the generated finite group gives the normalized trace test for all needed products. No independence of long words is required.

The simultaneous coefficient matrices from the entangled probe have normalized Hilbert–Schmidt norms one. The clipping estimate in (7) even gives $q\ge1-\eta$, since the clipping loses the positive part of $P_0-I$ whose trace is half the trace norm. This uses $\tau P_0=1$. The weaker displayed $1-2\eta$ suffices. The phase average in (10) keeps the two matchings, with the repeated all-equal term positive before subtraction. In the sixth-order term the only reduced products with trace one are the directed triangles of three distinct indices. If exactly one internal join cancels, the remaining two length-two words must be inverses for the trace to survive. This forces the other join as well.

The noncommuting subtractions in §3.2 require care. Writing $V_i=C_i C_i^*$ on the row space, the summand after insertion of $Q-V_i-V_l$ is
\[
             \tau[V_i (Q-V_i-V_l)S V_l S] .
\]
For $Q$ the omitted equal-index term is $\tau[(C_i^* Q S C_i)(C_i^*S C_i)]\ge0$. The subtraction with $V_i$ has sign from $\tau[V_i^2 S V_l S]\ge0$. Summing the $V_l$ subtraction over all $i$ gives $\tau[(C_l^* S Q C_l)(C_l^* S C_l)]\ge0$ before the minus sign. Removing $i=l$ gives exactly the correction quoted in that proof. Furthermore $C_l^* S C_l\le I/c$ follows from $C_l C_l^*\le Q$. Thus the correction can be bounded by $D/c$. All traces here are normalized by the input bath size even for the output. With $r=k^2$ the stated weaker estimate already gives the sharp leading constant.

## 3. Exact curve and uniformity over finite baths

I checked the following places where an order of limits or normalization could affect the answer.

* With variance $1/e$, an adjacent $G_iG_i^*$ costs $b/e=1/(k\alpha)$. Its system sum contributes $\alpha$ in an alternating word. Thus the relevant parameter is $1/k$, independently of $n/m$. The generating functions give $hzM^2-(1+(h-1)z)M+1=0$. At $h=1$ the singularity of the density at zero is integrable and there is no atom.
* In (3) the unrestricted last three terms can have one of two internal pairs. After their subtraction all three matches to the earlier part occur in reverse order. The unrestricted system weight is $\sum_{i,j,l} K_l^* K_j K_i^* K_i K_j^* K_l=\alpha I$. Requiring the same label gives $H_0$. This gives $H_0/\alpha$ without an extra factor from the internal bath indices. The polar approximation uses $L^2(x\,d\mu_h)$, where $x^{-1/2}$ has finite norm even for $h=1$. The missing kernel contribution is zero in the limit because $\mu_h(\{0\})=0$. A limit of real overlaps strictly above the threshold is enough for exact finite feasibility at that threshold, including after Gram normalization. The optimizing $t$ for the scalar lower estimate is $a_k/(\alpha r\beta m_k)$, giving (5).
* The empty-word law of the circular family is tracial since the oriented noncrossing matching rule is invariant under cyclic rotation. The coupled resolvents hold for large spectral parameter by power expansion. After multiplying out the equations each entry is real analytic on $(0,\infty)$ and the continuation there is legitimate. Positivity gives nonsingular denominators.
* In the spectral array, the row means and column means use traces of total masses $1$ and $k$. Thus $\tau G^2\ge(\tau G)^2/k$, and the weighted means are at most $\tau F$ and $\tau G/k$. The Hessian determinant of $1/(fg)$ equals $3/(f^4g^4)$ and its first diagonal entry is positive. Jensen gives the direction in (7). The ratio $a/((1-a)(1-a/k))$ increases strictly on $[0,1)$. A smaller coefficient mass therefore gives a smaller resolvent transform. Integrating nonnegative integrands yields the upper bound on fidelity needed for the converse.
* The order of limits in §4.1 is essential. At fixed $r$ and cutoff $L$, each matrix coefficient trace in a fixed polynomial is bounded uniformly in $b$ by the product of the norms because the trace starts on the input. The discarded normalized trace norm of the bath matrices is at most $1/L$ for each label. In the comparison with the finite Gaussian models the odd Taylor majorant is valid on the entire nonnegative half-line by the negative even derivative. Its approximation accuracy matters only on the bounded spectrum of the word model. Hence no operator-norm convergence over the finite lists is needed. Taking the supremum over baths before $d\to\infty$ is justified. Then $L\to\infty$ at fixed $r$, followed by $r\to\infty$.
* Matching a nonminimal Kraus list in a common Uhlmann embedding is valid after increasing the discarded and bath dimensions by a spectator. The additional environmental vectors extend the isometry off the support and do not change the overlap. For the deficits, the two-sided clipping cost in list Hilbert–Schmidt norm is at most $2/\sqrt r$ in the limit. The filled deficit contributes at most $2/r^{1/4}$ by orthonormality. These losses vanish in the required final limit.

These checks support the exact dimension-free curve and its strict finite-target statement. The converse need not yield a single finite maximizer, since strict improvement rules one out. If rational square channels are desired for this unrestricted supremum, mix a square channel's normalized Choi matrix with a small positive amount of the completely depolarizing Choi matrix. This gives positive definiteness in the rational affine subspace of both marginal constraints. Rational Hermitian matrices there are dense by linear elimination. An approximation preserving positivity therefore exists. The distance between finite-dimensional channels tends to zero under these approximations by compactness of the reference-assisted input set and continuity of purified distance. The infimum of the distance to any fixed simulator set is 1-Lipschitz in the target by the triangle inequality. This observation does not preserve a fixed rank bound.

## 4. Fixed work and growing rank

For [RANK-SHARP](RANK-SHARP.md) I found the marked pairing, the trace-zero operator bound, and the doubled completion valid. Here are independent computations.

**Marked moments.** Write $N_j=\mathcal E(XX^*)^j$ and $M_j=\mathcal E(X^*X)^j$. In the word $c_i c_i^*(XX^*)^j$ the $c_i c_i^*$ pair is canceled by $-I$ in $D$ after averaging. Otherwise the second mark pairs to an $X$ and the first to a subsequent $X^*$. The $XX^*$ prefix before this $X$, the $X^*X$ interior and the $XX^*$ suffix cannot share any pair. For $j\ge1$ this gives the coefficient
\[
 \begin{aligned}
 \mathcal E[(D\otimes I)(XX^*)^j]
   &= r^{-2}\!\sum_{i,\,s+t+u=j-1}
                     N_s A_i M_t A_i^* N_u\\
   &=r^{-1}\sum_{s=0}^{j-1}N_s N_{j-s}.
 \end{aligned}
\]
The second equality is the first-pair recursion for $N_{j-s}$. No matrix factors were commuted. This is (4), including the negative sign of the resolvent correction at negative real argument after summation. Integrating the complementary resolvent reverses the sign as required by (3).

**Trace-zero action.** For left and right creation maps the only nonzero basic commutators are $[\ell_i^*,R_j]=\delta_{ij}|\Omega\rangle\langle\Omega|$ and $[\ell_i,R_j^*]=-\delta_{ij}|\Omega\rangle\langle\Omega|$ with matching copies. Thus $R'_i+R_i^*$ commutes with all left circular generators and their adjoints. Its vacuum value is $c_i^*\Omega$, so it acts as right multiplication by $c_i^*$ on polynomial vectors. The two mixed sums in $r\mathcal A$ send $wi$ to $iw$ for unprimed last letters, and $i'w$ to $wi'$ for primed first letters, on their respective domains. On nonempty words they have norms at most one. On the vacuum the second sum gives $r\Omega$, so the trace-zero hypothesis is necessary in this proof. The double creation term has orthogonal isometric summands. The adjoint of the double annihilation term has the same property. This yields exactly $2/\sqrt r+2/r$. No invariance of the trace-zero subspace is invoked.

**Residual estimates.** The compression of $D$ by the isometric part of the Kraus column is $I/r+r^{-2}\sum_i(\ell_i'\ell_i+(\ell_i'\ell_i)^*)$. The remaining terms have combined norm at most $(2/\sqrt r+1/r)\|D\|$. This proves the initial order $r^{-1}$ in operator norm for both residuals. In (8) each trace correction contributes $a_j/2$ to the linear part of the next column residual. The two give $a_jI$ up to second order. The difference from using $\mathcal A_j^*(a_jI)$ is $O_{\rm op}(r^{-2})$. The centered part contracts in trace $2$-norm by $O(r^{-1/2})$ using (7) and the list correction factors within $O(r^{-1/2})$ of identity. Two steps therefore give $O(r^{-2})$ in trace $2$-norm. The assertion needed after returning to finite dimensions uses only convergence of polynomial traces.

**Doubled completion.** With $V_i$ clipped on both sides the original column and row deficits are $B,C$. On the doubled space the first $r$ columns have deficit $\operatorname{diag}(B,C)$ and rows have $\operatorname{diag}(C,B)$. For $L=\left(\begin{smallmatrix}0&\sqrt C\\\sqrt B&0\end{smallmatrix}\right)$,
\[
        L^*L=\operatorname{diag}(B,C),\qquad
        LL^*=\operatorname{diag}(C,B).
\]
This works even for noncommuting deficits with different eigenvalue lists. Its squared normalized Hilbert–Schmidt norm is $\operatorname{tr}_d B=\operatorname{tr}_d C=O(r^{-2})$ in the stated limsup. Dropping it costs $O(r^{-1})$, and the remaining two blocks have the same uniform upper estimate by exchanging the primed and unprimed Fock symbols. Passing from $r+1$ to an arbitrary larger rank budget preserves the asserted order.

## 5. Finite checks and limitations

[check_rank.py](check_rank.py) uses NumPy. Its independent integer word expansion checks both marked resolvent identities through degree eight for rectangular noncommuting coefficients. It also checks 55,980 commutators on basis words, 24 doubled completions with distinct deficits, three finite projection examples in both orientations, and 160 scalar compression identities for [JACOBI](JACOBI.md). These checks passed locally. They concern finite identities. They do not test compactness, the all-bath supremum, or a formal proof. I did not run a Lean checker, alter the primary drafts, or upload any materials.
