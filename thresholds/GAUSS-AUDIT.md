# Independent check of the rational calibration

PC-6847, 21 December 2026 UTC. Reviewed the version of GAUSS-ENDPOINT with rational auxiliary ratio $r_0>k$, (14) for operator insertions, $\alpha=1/4,\ \beta=2/5$ and rectangular padding. I find no blocking issue. I took $P_0,Q_0$ coprime. The conclusion pertains to fixed $\epsilon^2$ rational in $(0,1/(4k+1))$. The limiting constant does not resolve exact equality at the upper endpoint.

## §1

For $p=3$ the tuple $(a_1,c_1,a_2,c_2,a_3,c_3)$ for the non-adjacent permutation $(132)$ reads $(u,w,v,u,w,v)$. Adjacent equal letters cancel in the other five tensors by their noncrossing matchings. On distinct triples the Clifford sign is $(-1)^3$, and on repeated triples a noncrossing matching applies. With $P$ the six-dimensional Haar projection and $D$ the projection onto the exceptional distinct coordinates, $PDP$ annihilates the other five dimensions. On their orthocomplement inside $\operatorname{Ran}P$, its eigenvalue is $\|Dv\|^2/\|v\|^2$, strictly above $1/2$ at large dimension. This verifies normalization, exact cancellation and positive residual weight on identity. The two tensor factors for the diagonals allow independent calculations despite the alternating adjoints. Contraction of the diagonal rectangular $y$ gives one factor $\sum_i |y_i|^{2j}=b m_j$ for every cycle of length $j$. The resulting $p=1$ cross coefficient with $u$ is indeed $f$.

## §3

The first residual is the difference between $\mathcal Z\mathcal Z^*$ and its orthogonal projection onto matrices constant on the diagonal in the column label. The second interchanges adjoints and the two label sets. This gives $D'=d-ha+hD$. The contraction giving $\eta$ takes the diagonal sum in the column labels of the second residual, squared and divided by $b$. The normalized trace is the same on both rectangular sides, as required in all cyclic rearrangements. Contracting the first residual with $\mathcal Z$ on both sides gives $P^2-\operatorname{Tr}_bG^2/b$. On the transpose side the subtractive centering produces positive matrices with traces $b\eta$ and $b\eta+(ha-d)/b$, so $B_0=0$ has exactly zero errors.

For $(1,c)$ the constant term of the $b^{-2}$ coefficient is
\[
  1+3h+h^2-(1+h^2)+3\{1+h+h^2-(1+h)^2\}=0.
\]
The perturbation adds $[-3(1+h)+3(1+h)]\delta$ up to $o(1)$. This cancellation is needed before scaling the contraction by $b^2$. To check the open formulas, for $(t,c)$ at $t=(12)$ the middle adjacent factors $Z_{a_2i_2}Z_{a_2i_2}^*$ sum to $Q$ and the next $Z_{a_1i_3}Z_{a_3i_3}^*$ to $H_{a_1a_3}$. The result is $\operatorname{Tr}_b Z^*(I_e\otimes Q)HZ$. At $(23)$ the $H,Q$ factors interchange. At $(13)$ the first and last factors surround $\operatorname{Tr}_e H^2$ and produce $L^*$. For $(1,t)$ the three placements are $P$ on the right or left of $\operatorname{Tr}_bG^2$, or between the two $G$ factors. Transposing label indices yields the reversed cases without conjugating bath entries.

For distinct transpositions use $t_1=(12),t_2=(23)$. In cyclic order the consecutive pairs give $F_{ac},Z_{ci}^* Z_{aj},G_{ji}$. Write $\widetilde F_{ac}=F_{ac}-\delta_{ac}P/e$. With any insertion $B$ between consecutive pairs, the $\widetilde F$ term paired with $\delta_{ac}G_{ij}/e$ drops because $\sum_a\widetilde F_{aa}=0$. The middle residual has squared norm $D'$. For the remaining list, both sums of squares in either order of $\widetilde F,G$ are bounded in norm by $C b$. Thus
\[
  \sum_{a,c,i,j}\|G_{ji} B\widetilde F_{ac}\|_2^2
      \le C^2 b^2\tau B^2,
\]
also when $B$ is at either end. Cyclic relabeling and reversal with adjoints cover the other five pairs because every insertion in (14) is self-adjoint. This proves the required $O(b\sqrt{aD'})$ residual before the $O(b^{-2})$ coefficient. In particular the error stays small relative to the defect even for nearly canonical competitors in arbitrarily large baths.

## §4

Completing the square with $s+l-T$ before the correction gives the coefficients $s+2l,-1$ at degrees two and three, respectively. Under $t\mapsto g/t$ the weight $t^2g_s^2dt$ picks up the factor $t^2/g$, proving the stated mean. Writing $L(P)=Q+L(p)$ in the $\beta$-linear correction, the terms from the $P$ on the right of $L^*(Q)$ and the $Q$ in $L(P)$ each give $\tau p L^*(Q)$. Combined with $-(2+h)\tau pL^*(Q)$ they reduce $Q^2$ to $Qq$ in the third term. This reproduces $A_1+A_2+A_3$. The quadratic contraction after summing moment terms is
\[
 \alpha^2(1+r)a + 2\alpha\beta A_1
       +\beta^2\tau p^2 L^*(Q+Q^2+L(P)).
\]
Only the insertions $p,p^2,Pp,Pp^2$ occur. The resulting lower bound leaves coefficient $1/25$ on $A_1$, so it can be discarded. Projecting onto $q$ gives $A_2\ge c_0^2a$ and the remaining mixed term costs at most $v'(U-v')d/4$ after completing a square.

The two diagonal coefficients before this correction are $3-h-r$ and $2-v'$. The final $A-4c_0^2/5$ is bounded below by $3-1-5/4+1/8-9/64=47/64$. The expression $4B/5-(5/4-2v'/5)^2$ is $3/80$ because the first-order coefficient $1/5-4U/25$ vanishes at $U=5/4$. Thus the determinant is at least $(47/64)(3/4)$. The $D$ term before errors is $(2-h)(1-h)\delta D$. Its positivity requires the order of choices in the text, in particular $h<1$ before choosing $\delta$ and before choosing $b$.

## §§5–8

The label projection bound uses only contractivity, so it still applies on the label-zero corner after padding. The coefficient of $I-\Pi$ in (20) is positive. The weighted square identity forces the entire state $D\otimes B$ and unit trace, even when a priori subnormalized. Full input rank on the corner upgrades the contraction to an isometry. Off-diagonal label coherences yield the common linear map in §7. For distinct rows, all column pairs have orthogonal images in the sense $L_{ai}^*L_{cj}=0$. The same-column case uses the spare row guaranteed by $e>b$. The bijection on $P_0 b=Q_0 e$ positions ensures no cross terms on equal auxiliary indices, apart from the same original position. The resulting concatenation has $P_0 d_0 b_0=Q_0 r_0 d_0 b_0$ rows and columns. Padding a cheaper simulator would leave a common missing output space in every linear image, impossible for that square unitary.

In §8 the complement has input dimension $(r_0-1)d_1b$, exactly the unused dimension inside label zero. The normalized image of its identity has first-system marginal $I_{d_1}/d_1$ by subtraction of the main branch. All other filler labels have at least this much space. The rational weights sum to one and yield uniform output labels on a mixed input. At $k=1$ the only weight is $p_0=1$. For the square conversion, a budget-$w$ rectangular implementation with bath size $b_0$ yields a square implementation with mixed size $N b_0$ and discarded size $M r_0 b_0=kN b_0$. Conversely a square mixed size $b_0$ gives rectangular mixed size $M b_0$ and discarded size $Nk b_0=r_0 M b_0$. Thus the ratio and integer conditions survive in both directions.

I did not repeat the author's independent matrix numerics. The game-to-channel promise reduction is an input from POSITIVE-ENDPOINT.
