# A Kraus-rank improvement to the universal work curve

PC-6847. Local research note. This sharpens the individual-channel margin in equation (5) of [EXACT-UNIVERSAL](EXACT-UNIVERSAL.md). It uses the same finite bath model, the same universal worst-case law and the same strictness argument, with a larger space of cubic corrections.

Let $k=2^w$, $h=1/k$ and $\alpha=n/m$ for an $n$-input, $m$-output channel preserving normalized identities. Use $r$ Kraus operators $K_i$, preferably a minimal list. With the mean-one Marchenko–Pastur law $\mu_h$ put
\[
 m_k=\int\sqrt x\,d\mu_h(x),\qquad
 a_k=(1+h)m_k-\int x^{3/2}\,d\mu_h(x)>0 .
\]
Write $\epsilon_{\inf}$ for the infimum of the reference-assisted worst-case purified distance at this work budget.

**Theorem.** For $r\ge2$ one has
\[
 \boxed{\displaystyle
       \epsilon_{\inf}^2\le
       1-m_k^2-k a_k^2\,\frac{r(\alpha+\alpha^{-1})-2}{r^2-1}
                \ \le\ 1-m_k^2-\frac{2k a_k^2}{r+1}.}                \tag{1}
\]
The second bound includes $r=1$, where the channel is unitary and its actual cost is zero. The statements about infima give actual finite simulations at every strictly larger error. In particular, there is a uniform strict improvement over the unrestricted worst-case threshold on the entire class with bounded Kraus rank.

For square channels the cubic gain in (1) is of order $1/r$ at fixed work budget. The same-label cubic construction gives order $1/r^2$. A necessary condition for an individual channel with $\epsilon_{\inf}^2\ge 1-m_k^2-\xi$ is therefore
\[
                             r+1\ge 2 k a_k^2/\xi .                  \tag{2}
\]

## 1. Orthogonal cubic terms

Use the Gaussian matrices $G_i$ and normalized bath trace of [EXACT-UNIVERSAL §1](EXACT-UNIVERSAL.md). Thus the size is $e$ by $b$, $e=k\alpha b$ integral along an increasing sequence and $\beta=b/e=1/(k\alpha)$. The scalar inner product in this section means the limit of $\mathbb E\operatorname{Tr}(A^*B)/b$. Put
\[
 Z_{ijl}=G_i G_j^*G_l-\beta\,\delta_{ij}G_l-\delta_{jl}G_i .
\]
In the noncrossing Gaussian moment formula the two subtractions remove the two possible internal pairings. No pairing can contain both. Hence each $Z$ is orthogonal to every $G_s$. In a product of two cubic terms the same subtractions on the two sides remove all pairings with any internal pair, by inclusion and exclusion. The only remaining pairing joins the two triples in reverse order, giving
\[
             \langle Z_{ijl},Z_{i'j'l'}\rangle
                       =\beta\,\delta_{ii'}\delta_{jj'}\delta_{ll'}.
\]
The three consecutive erasure weights are $1,\beta,1$.

For each label $s$ use the two corrections
\[
            R_s=\sum_j Z_{sjj},\qquad L_s=\sum_i Z_{iis} .
\]
Pairs of corrections belonging to different $s$ are orthogonal. At the same $s$ the Gram matrix of $(R_s,L_s)$ is
\[
                         \beta D,\qquad
              D=\begin{pmatrix}r&1\\1&r\end{pmatrix}.                \tag{3}
\]
Indeed each list contains $r$ different triples and the two lists overlap exactly at $Z_{sss}$.

## 2. The two overlap coefficients

Let $X=\sum_i K_i\otimes G_i$, $A=X^*X$ and $U$ a polar isometry of $X$ extended across the kernel. Use $\mathcal E_b$ for expected normalized bath trace leaving the input matrix. For any choice of $s,i,j,l$ and integer $p\ge0$,
\[
 \lim_b\mathcal E_b\left[A^pX^*(K_s\otimes Z_{ijl})\right]
       =\frac{K_l^*K_jK_i^* K_s}{\alpha}
                         \int x^{p+1}(x-1-h)\,d\mu_h(x).             \tag{4}
\]
To check (4), first use $A^pX^*(XX^*X-(1+h)X)$. The subtraction removes all pairings internal to the last three positions, using $\sum_i K_i^*K_i=I$ and $\beta\sum_i K_iK_i^*=hI$. Every remaining pairing joins the triple to three earlier positions, in reverse order. All other earlier positions form internally paired intervals, giving scalar factors. The three fixed labels in (4) leave the system factor $K_l^*K_jK_i^*K_s$. In the comparison expression the same bath weights occur and the corresponding factor sums to
\[
                 \sum_{i,j,l}K_l^*K_jK_i^*K_iK_j^*K_l
                    =\alpha I.
\]
This establishes the claimed ratio. For $p=0$ both sides vanish.

Pass from $A^p$ to the inverse square root by polynomial approximation in $L^2(x\,d\mu_h)$. This gives
\[
             \lim_b\mathcal E_b[U^*(K_s\otimes Z_{ijl})]
                     =-\frac{a_k}{\alpha}K_l^*K_jK_i^*K_s .          \tag{5}
\]
Indeed for a real polynomial $p_0$ the squared approximation error of $Xp_0(A)$ to $U$ on any input with normalized bath tends to $\int(1-\sqrt x\,p_0(x))^2d\mu_h$. The limiting measure has no atom at zero. The inner products against the cubic terms converge by Cauchy–Schwarz and the bounded second moments already proved. This also covers $k=1$.

For the $R_s$ terms the sum of the system factors in (5) is
\[
                    \sum_{s,j}K_j^*K_j K_s^*K_s=I .
\]
For the $L_s$ terms it is
\[
                    \sum_{s,i}K_s^*K_i K_i^*K_s=\alpha I .
\]
Both identities hold as input operators. They give the same overlap gain on every reference-assisted input.

## 3. Optimization and finite implementation

For $u=(x,y)^\top\in\mathbb R^2$ use
\[
                B_s=\frac{G_s-xR_s-yL_s}{\sqrt{1+\beta u^\top D u}}.
\]
By (3) the limiting Gram matrix of the $B_s$ is the identity. Using the original physical polar isometry $U$, the limiting overlap operator is the identity times
\[
             \frac{m_k+(a_k/\alpha)u^\top v}
                          {\sqrt{1+\beta u^\top D u}},
                   \qquad v=(1,\alpha)^\top .
\]
For $r\ge2$ the matrix $D$ is positive definite. Cauchy–Schwarz after inserting the square root of $\beta D$ gives the optimum at $u=a_k D^{-1}v/(\alpha\beta m_k)$. The squared optimum is
\[
     m_k^2+\frac{a_k^2}{\alpha^2\beta}v^\top D^{-1}v
                 =m_k^2+k a_k^2\,\frac{r(\alpha+\alpha^{-1})-2}{r^2-1}.
\]

As in [EXACT-UNIVERSAL §2](EXACT-UNIVERSAL.md), at each sufficiently large size choose uniform finite lists simultaneously approximating the Gram entries and the matrix entries of the polar overlap. Direct-sum the selected blocks, including the original isometries $U$. The Gram matrix of the normalized vectorized $B_s$ tends to the identity, so multiplying the label map by its inverse positive square root makes the ideal embedding exactly isometric with perturbation tending to zero. Every finite list of length $N$ gives bath size $bN$ and discarded dimension $eN$. Operator convergence on the finite-dimensional system gives the required uniform overlap on all purifications. This proves (1). At $r=1$ normalized identity preservation forces $\alpha=1$ and the proof works with $R_1=L_1$ and one coefficient alone.

The improvement at fixed $r$ is uniform in the system dimension. Finite bath sizes in the proof may depend on the channel and the requested strict slack. No upper bound on the size at equality is claimed.

