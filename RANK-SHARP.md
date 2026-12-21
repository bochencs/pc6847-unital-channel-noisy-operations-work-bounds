# The sharp order of the finite-rank correction

PC-6847. Use [EXACT-UNIVERSAL](EXACT-UNIVERSAL.md) for $m_k$, the finite bath normalization, the circular word model and the uniform coefficient estimate, and [RANK](RANK.md) for the improvement at finite Kraus rank.

For each fixed $k=2^w$, let $D_{k,r}$ be the supremum of the infimal worst-case purified distance at that budget over normalized-identity-preserving channels of Kraus rank at most $r$, in arbitrary dimensions.

**Theorem.** At fixed $k$,
\[
                    1-m_k^2-D_{k,r}^2=\Theta_k(1/r).                \tag{1}
\]
The same order holds on just the square channels. The lower bound on this positive difference follows from RANK (1). Here we prove the reverse inequality by constructing nearly worst-case square channels with at most $r+1$ Kraus operators and error at least $\sqrt{1-m_k^2-O(1/r)}$ in the limit. Replacing $r$ by $r-1$ then gives (1).

The construction has two points that matter for the rate. We bound the change of a trace norm to first order when normalizing the Gaussian matrices. We also complete the two identity constraints using only one more Kraus operator, regardless of the system dimension.

## 1. A signed trace estimate for the first correction

Use the square circular operators $c_i$ of EXACT-UNIVERSAL §3, the empty-word trace $\varphi$, $M_i=c_i/\sqrt r$ and
\[
           P=\sum_i M_i^*M_i,\quad Q=\sum_i M_i M_i^*,\quad
           E=P-I,\quad D=Q-I .
\]
On the word space $c_i=\ell_i+(\ell'_i)^*$. The $2r$ left creation maps have orthogonal ranges. Expanding the sums gives
\[
                 \|D\|,\|E\|\le 2/\sqrt r+1/r=:\lambda.             \tag{2}
\]
Indeed $D$ consists of $\sum_i\ell_i\ell_i^*/r$, a projection divided by $r$, and $\sum_i\ell_i\ell'_i/r$ plus its adjoint, with the sum before division of norm $\sqrt r$. Interchanging the two label families gives $E$.

Let $A_i$ have size $kb$ by $b$, with $\tau=\operatorname{Tr}/b$ on both spaces, and $\tau\sum_i A_i^*A_i/r\le1$. Put
\[
                 X=\sum_i M_i\otimes A_i,\qquad
                       \mathcal T=\varphi\otimes\tau.
\]
We claim the two trace inequalities
\[
              \mathcal T((E\otimes I)|X|)\ge0,\qquad
              \mathcal T((D\otimes I)|X^*|)\ge0.                    \tag{3}
\]
They hold for all coefficients, without any orthogonality or norm bound. Here $|X^*|=\sqrt{XX^*}$.

To see the second, put $N(z)=\mathcal E(I-zXX^*)^{-1}$, $M(z)=\mathcal E(I-zX^*X)^{-1}$ for the empty-word expectation leaving the matrix factor. Let $\mathcal L(T)=\sum_i A_i T A_i^*/r$. The noncrossing expansion gives
\[
 \mathcal E\big((D\otimes I)(I-zXX^*)^{-1}\big)
     =\frac zr N(z)\mathcal L(M(z))N(z)
     =\frac1r\big(N(z)^2-N(z)\big).                                  \tag{4}
\]
Indeed the two initial positions in $D$ are $c_i c_i^*/r$ summed over $i$, with their internal pairing subtracted. The second must connect to an $X$ and the first to a later $X^*$. The three remaining intervals necessarily pair internally, giving the factors $N,M,N$ in order. Matching both marked indices to the same $i$ gives exactly the coefficients in $\mathcal L$ and the extra $1/r$. The final equality uses $N=I+z\mathcal L(M)N$ as in EXACT-UNIVERSAL (6). This proves (4) for small $z$, hence for every negative real $z$ by analyticity. Since $0\le N(-1/t^2)\le I$, the right side is negative semidefinite. The identity term has zero marked expectation $\varphi(D)=0$. Subtracting (4) from zero and integrating the resolvent for $\sqrt{XX^*}$ gives the second inequality of (3). Interchange the two sides for the first. All operators at fixed coefficient sizes are bounded, so the resolvent integral converges in norm both at zero and infinity.

Take the first corrected list
\[
                  K_i^{(1)}=(I-D/2) M_i (I-E/2).                    \tag{5}
\]
For self-adjoint left and right factors $L,R$,
\[
      \mathcal T|LXR|\le
         \tfrac12\big(\mathcal T(L^2|X^*|)+\mathcal T(R^2|X|)\big).
\]
This follows by splitting the polar decomposition of $X$ at $|X|^{1/2}$, applying trace Cauchy–Schwarz and then the arithmetic-geometric mean. Operators on the system alone are tensored with the relevant identity. By (2)–(3), the negative linear terms in the squares of the two factors in (5) can be dropped in this upper estimate. Therefore
\[
       \mathcal T\left|\sum_i K_i^{(1)}\otimes A_i\right|
          \le (1+\lambda^2/4)\mathcal T|X|
          \le (1+\lambda^2/4)m_k .                                  \tag{6}
\]
The last step is the arbitrary-coefficient lemma in EXACT-UNIVERSAL. Replacing every $K_i^{(1)}$ by its adjoint gives the same bound since the $c_i^*$ are another circular family obtained by exchanging the primed and unprimed creation maps.

## 2. Correcting the residuals in the word model

The norm $\|\cdot\|_2$ in this section is that of the trace $\varphi$. We use both the operator norm and the trace norm of order two. All constants below are independent of $r$ for sufficiently large $r$.

For the raw map $\mathcal A(H)=\sum_i M_i H M_i^*$ and its trace adjoint, on the trace-zero subspace,
\[
       \|\mathcal A(H)\|_2,\ \|\mathcal A^*(H)\|_2
                    \le (2/\sqrt r+2/r)\|H\|_2 .                    \tag{7}
\]
Here is a direct word-space proof. A polynomial $H$ is represented by $H\Omega$ at the empty word. Right multiplication by $c_i^*$ on such vectors equals $R'_i+R_i^*$, with $R_i,R'_i$ the right creation maps. Indeed this operator commutes with each $c_j,c_j^*$ by cancellation of the empty-word commutators, and agrees on $\Omega$. Consequently $r\mathcal A$ acts by
\[
             \sum_i(\ell_i+(\ell'_i)^*)(R'_i+R_i^*) .
\]
The double creation sum has norm $\sqrt r$ and the double annihilation sum has norm at most $\sqrt r$ by orthogonality of the corresponding double creation ranges in its adjoint. On nonempty words the mixed sums each move one endpoint letter to the other end on their allowed words, and vanish on the rest. Each is a partial permutation of norm at most one. Trace zero places $H\Omega$ in the nonempty subspace. This proves (7), and the adjoint follows by exchanging the two copies.

We first verify that the two residuals of (5) have operator norm $O(1/r)$. Expanding its column sum reduces this to $\|\mathcal A^*(D)\|=O(1/r)$, since $(I-E/2)(I+E)(I-E/2)=I+O(\lambda^2)$ and $\|\mathcal A^*(D^2)\|\le\|P\|\lambda^2$. Write the column operator with entries $M_i$ as $J+L$ with entries $\ell_i/\sqrt r$ and $(\ell'_i)^*/\sqrt r$. Then $J$ is isometric, $\|L\|=1/\sqrt r$, and
\[
          J^*(I_r\otimes D)J=r^{-1}\sum_i\ell_i^* D\ell_i
             = I/r+r^{-2}\sum_i\big(\ell'_i\ell_i+(\ell'_i\ell_i)^*\big).
\]
The last equality follows from the expansion in (2). The sum of double creation terms before division has norm $\sqrt r$. The remaining terms containing $L$ are bounded by $(2/\sqrt r+1/r)\lambda$. The row assertion follows by adjoints.

For a current list $K_i^{(j)}$ write its column and row residuals as
\[
       E_j=\sum_i (K_i^{(j)})^*K_i^{(j)}-I,\quad
       D_j=\sum_i K_i^{(j)}(K_i^{(j)})^*-I,\quad
       a_j=\varphi E_j=\varphi D_j .
\]
Perform two additional polynomial corrections, $j=1,2$,
\[
 K_i^{(j+1)}
  =(I-D_j/2+a_j I/4)\ K_i^{(j)}\ (I-E_j/2+a_j I/4).                 \tag{8}
\]
At both steps the two residuals have operator norm $O(1/r)$, as follows by expanding (8) and using positivity and boundedness of the current transfer maps. Moreover
\[
              \max(\|D_j\|_2,\|E_j\|_2)=O(r^{-(j+1)/2}),
                                      \qquad j=1,2,3.               \tag{9}
\]
For clarity write $\mathcal A_j(H)=\sum_i K_i^{(j)} H(K_i^{(j)})^*$. Its difference from $\mathcal A$ in induced $2$-norm is $O(r^{-1/2})$. Indeed the list has the form $L_j M_i R_j$ with $L_j,R_j$ within $O(r^{-1/2})$ of identity in operator norm by (2), (5) and (8). The raw transfer map has bounded induced $2$-norm by (7) and the bound on $Q$. The same statements apply to adjoints. Expanding (8) through linear terms, including the common trace correction, gives
\[
           E_{j+1}=-\mathcal A_j^*(D_j-a_jI)+O_{\rm op}(r^{-2}),
           \qquad
           D_{j+1}=-\mathcal A_j(E_j-a_jI)+O_{\rm op}(r^{-2}).
\]
For example the first expansion before centering gives $-\mathcal A_j^*(D_j)+a_j I$ up to products of two residuals, and $a_j\mathcal A_j^*(I)-a_j I=a_j E_j$. Applying (7) and the transfer difference proves (9) by induction. The cumulative normalized list distance between the first and third corrections is
\[
        \left(\sum_i\|K_i^{(3)}-K_i^{(1)}\|_2^2\right)^{1/2}=O(1/r),
                                                                    \tag{10}
\]
by the operator bounds on the two added corrections and bounded total squared norm.

## 3. Return to finite matrices and exact rank control

Use the finite square matrix models for $c_i$ from EXACT-UNIVERSAL §4 at each fixed $r$. Replace $\varphi$ by normalized matrix trace and apply the same polynomial formulas (5), (8), including the scalar traces. Every trace of a fixed polynomial in these corrected lists converges to its value in the word model. In particular the limsup as the finite dimension $d$ grows obeys (9)–(10) with the same bounds, measured in normalized Hilbert–Schmidt norm. No convergence of operator norms of the finite models is needed.

For any bath size and matrices $A_i$ with $\operatorname{Tr}A_i^*A_i/b=1$, the bound (6) carries over to the **limsup of the supremum** over the baths for the finite first correction. Indeed truncate each $A_i$ at operator norm $L$ as in EXACT-UNIVERSAL §4.1. The error is at most $\sum_i\|K_i^{(1)}\|_2/L$, bounded at fixed $r$ times $1/L$ by polynomial moment convergence. For the truncated coefficients use an odd Taylor majorant of the square root, taking the center larger than the uniform norm bound on the squared word-model operator at fixed $r,L$. The trace comparison for every polynomial is uniform in $b$ because coefficient norms are bounded and the system moments converge. Then let the majorant accuracy tend to zero and $L\to\infty$. All arguments apply also to the adjoint first correction.

For the finite third correction $J_i=K_i^{(3)}$, form
\[
        V_i=\max(I,\textstyle\sum_j J_jJ_j^*)^{-1/2}
              J_i\,\max(I,\textstyle\sum_j J_j^*J_j)^{-1/2}.
\]
Both sums are now at most identity. By the clipping calculation of EXACT-UNIVERSAL (9) and the present (9), the limsup of the distance of the two lists is $O(r^{-2})$ in normalized Hilbert–Schmidt norm. Thus the deficits
\[
            B=I-\sum_i V_i^*V_i,\qquad C=I-\sum_i V_iV_i^*
\]
are positive with equal normalized trace of limsup $O(r^{-2})$. To see the trace bound, the original deficit of the third correction has normalized absolute trace bounded by its $2$-norm, and the change in the sum of squared list norms is at most the list distance times the sum of list norms.

On the doubled system take the $r+1$ Kraus matrices
\[
      N_i=\begin{pmatrix}V_i&0\\0&V_i^*\end{pmatrix},\qquad
      N_{r+1}=\begin{pmatrix}0&\sqrt C\\ \sqrt B&0\end{pmatrix}.
\]
The column deficit of the first $r$ is $\operatorname{diag}(B,C)$ and the row deficit $\operatorname{diag}(C,B)$. The single last matrix fills both exactly, with normalized Hilbert–Schmidt norm of limsup $O(1/r)$.

Finally use the maximally entangled probe in EXACT-UNIVERSAL (11). For any approximant the corresponding bath coefficient list $A_i$ is orthonormal in normalized Hilbert–Schmidt norm, also if the Kraus list here is nonminimal. Dropping $N_{r+1}$ and reverting to the doubled first correction costs $O(1/r)$ in the limsup of the normalized trace norm, by orthonormality, (10), and the clipping bound. For the doubled first correction the normalized trace norm is the average of the two block norms. Both satisfy the uniform upper estimate (6). The limsup of optimal root fidelity is therefore at most $m_k+O(1/r)$. Taking the supremum over finite targets and combining with RANK (1) proves the theorem.
