# A dimension- and rank-sensitive upper bound from two projections

PC-6847. Local research note. We give a second finite-bath construction for the model of [DECISION](DECISION.md). Its improvement is greatest when the Kraus rank is close to the available work dimension. This bound and the cubic bound of [RANK](RANK.md) can be used separately.

Let $k=2^w$, $h=1/k$, $n=\dim A$, $m=\dim B$, $\alpha=n/m$, and $r$ the Kraus rank of a channel preserving normalized identities. Its Kraus operators obey
\[
                \sum_i K_i^*K_i=I_A,\qquad
                \sum_i K_iK_i^*=\alpha I_B .
\]
In particular $1/r\le\alpha\le r$ by rank counting. Define
\[
 p_*=\min\!\left(h,\max\!\left\{\frac{\alpha}{r},
                                \frac{1}{k\alpha r}\right\}\right),
 \qquad
 a_{h,p}(u)=\frac{2}{1+h+u^2+
                  \sqrt{(1+h+u^2)^2-4(h+p u^2)}} ,
 \qquad
 M_{h,p}=\frac2\pi\int_0^\infty a_{h,p}(u)\,du .
\]
For $u>0$ the displayed function is the unique $a\in(0,1)$ solving
\[
                u^2a(1-pa)=(1-a)(1-ha).                            \tag{1}
\]
It increases strictly in $p$ on $0\le p\le h$. At $p=0$ its integral gives the Marchenko–Pastur constant $m_k$ of [EXACT-UNIVERSAL](EXACT-UNIVERSAL.md). At $p=h$ one has $a_{h,h}(u)=1/(1+u^2)$ and $M_{h,h}=1$.

**Theorem.** The infimal worst-case reference-assisted purified error obeys
\[
 \boxed{\displaystyle
      \epsilon_{\inf}^2 \le 1-M_{h,p_*}^{\,2}
                          \le\frac{h-p_*}{1+h-p_*}.}                \tag{2}
\]
Every strict relaxation of the first error bound is achieved by an actual finite bath. If $p_*=h$ exact simulation is finite as well. This yields a separate proof of strict finite improvement over the unlimited-dimension worst-case threshold on each individual channel.

For square channels with $r>k$ the relevant parameter is $p_*=1/r$. As $k\to\infty$ the following estimate is uniform in $r>k$,
\[
       \epsilon_{\inf}^2
                  \le\frac14\left(\frac1k-\frac1r\right)
                                         (1+O(k^{-1})).             \tag{3}
\]
In particular $r=k+O(1)$ allows error of order $1/k$. The difference from the unrestricted $1/\sqrt{k}$ scale concerns a rank-constrained class. See [UNIFORM-RANK](UNIFORM-RANK.md) for a matching leading term as $k$ grows, uniform in all $r>k$.

## 1. The two projection compressions

Write $J\xi=\sum_i K_i\xi\otimes|i\rangle$ and $P=JJ^*$ on $B\otimes\mathbb C^r$. Its normalized partial trace satisfies
\[
                       \operatorname{tr}_r P=pI_B,\qquad p=\alpha/r .
\]
Here $\operatorname{tr}_s=\operatorname{Tr}_{\mathbb C^s}/s$ always leaves the other factors intact. Amplify $P,J$ by the identity on $\mathbb C^b$. Choose $e=k\alpha b$ integral on a growing sequence. If $e\ge rb$, use $r$ mutually orthogonal isometries from $\mathbb C^b$ to $\mathbb C^e$ as the unfolded environmental matrices. The resulting ideal dilation itself gives a physical isometry, hence exact implementation. Otherwise set
\[
             q=\frac{e}{rb}=kp\in(0,1).
\]
Let $W:\mathbb C^{rb}\to\mathbb C^e$ be a random coisometry with uniformly distributed row space, and set $Q=W^*W$. A specific realization uses a complex Gaussian matrix $Z$ of size $e$ by $rb$, with independent circular entries of variance $1/(rb)$, and $W=(ZZ^*)^{-1/2}Z$. It has full row rank almost surely. Tensor $W,Q$ with the identity on $B$ whenever necessary. With column blocks $W_i$ of width $b$, put
\[
       G_i=W_i/\sqrt q,\qquad
       X=\sum_i K_i\otimes G_i=\frac{1}{\sqrt q}WJ,\qquad
       X^*X=\frac{1}{q}J^*QJ.                                       \tag{4}
\]
Invariance gives $\mathbb E Q=qI$, so $\mathbb E\operatorname{tr}_b(G_i^*G_j)=\delta_{ij}$.

We prove an expectation limit for both compressions. In this step $0<p\le1$ and $0<q<1$ are arbitrary fixed ratios allowed by the dimensions, with no ordering requirement. For $t>0$ write $\lambda>0$ for the unique root
\[
 q=(1-p)\frac{\lambda}{1+\lambda}
                   +p\frac{(1+t)\lambda}{1+(1+t)\lambda},
 \qquad A(t)=\frac{t\lambda}{1+(1+t)\lambda}.                         \tag{5}
\]
The right side of the first equation increases from zero to one. With $T=J^*QJ$ and $T'=WPW^*$, the limits are
\[
 \begin{aligned}
    \mathbb E\operatorname{tr}_b[tT(I+tT)^{-1}]&\longrightarrow A(t)I_A,\\
    \mathbb E\operatorname{tr}_e[tT'(I+tT')^{-1}]&\longrightarrow
                                                      (p/q) A(t)I_B .
 \end{aligned}                                                       \tag{6}
\]
These are the two compressed projection laws often called free Jacobi laws. We derive the particular formulas in §§2–3 by Gaussian pairings and linear algebra.

For (4) use the first limit at $t=1/(qu^2)$. Eliminating $\lambda$ in (5) gives
\[
               t(1-A)(q-pA)=A(1-pA) .
\]
This is (1) with $h=p/q$ and $a=A$. Since $\|X\|^2\le1/q$, integration against $(2/\pi)\,du$ uses the integrable majorant $\min(1,1/(qu^2))$. It follows that
\[
          \mathbb E\operatorname{tr}_b |X|\longrightarrow M_{h,p} I_A .
\]
The finite conversion in §4 therefore gives the first choice $p=\alpha/r$ in (2).

## 2. A resolvent computation

Put $D=I+tP$, acting identically on the additional bath. Write $\mathcal Z=I_B\otimes Z$ and $Y=\mathcal Z D^{1/2}$. For $s>0$ use the limits
\[
 F_s=\lim_b\mathbb E\operatorname{tr}_b(I+Y^*Y/s)^{-1},\qquad
 G_s=\lim_b\mathbb E\operatorname{tr}_e(I+YY^*/s)^{-1}.
\]
Here $F_s$ retains the $B$ and label factors, and $G_s$ retains $B$. We justify existence and compute them together.

Divide $Z$ into $r$ independent blocks of size $e$ by $b$. The two one-pair contractions for $\mathcal Z^*(H\otimes I_e)\mathcal Z$ and $\mathcal Z(L\otimes I_b)\mathcal Z^*$ are
\[
     H\mapsto q(H\otimes I_r),\qquad L\mapsto\operatorname{tr}_r L
\]
after suppressing the output bath identity. Indeed the free index contributes $e/(rb)=q$ in the first case and $b/(rb)=1/r$ per label in the second. All $B$ and label dimensions remain fixed. In the expansion of a trace of a power, contracting Gaussian entries identifies edges of the cyclic index walk in pairs. The resulting connected walk with $j$ paired edges has at most $j+1$ independent bath indices. Any smaller count vanishes in the limit by the normalization of the entries and the trace. In the equality case the graph is a tree. Erase a leaf away from the starting vertex to remove an adjacent matched pair. Iteration gives precisely the noncrossing pairings, each evaluated by the two contractions above. Conversely an adjacent matched pair contributes a free bath index, proving that all such pairings survive. This is the argument of [EXACT-UNIVERSAL §1](EXACT-UNIVERSAL.md) with two new weights.

For limiting moments of $Y^*Y$ and $YY^*$ let $M(z),N(z)$ denote the series in the power index, including constant terms $I$. Pairing the first position with its partner, and summing the inside and outside intervals separately, gives
\[
 \begin{aligned}
 M &= I+ z q D^{1/2}(N\otimes I_r) D^{1/2} M ,\\
 N &= I+ z \operatorname{tr}_r(D^{1/2} M D^{1/2})N .
 \end{aligned}                                                        \tag{7}
\]
Each coefficient at order $j$ has norm at most $4^j(1+t)^j$. The two contractions have norm at most one, each copy of $D^{1/2}$ has norm at most $\sqrt{1+t}$, and there are at most $4^j$ pairings. Test on finitely many unit vectors whose projectors span the Hermitian matrices. The expected spectral laws have convergent moments and are tight. Higher moments give uniform integrability of each fixed power. Every subsequential limit has the same moments and support in $[0,4(1+t)]$ by the growth bound. Polynomial approximation then gives uniqueness. Thus $F_s,G_s$ exist for every $s>0$ and depend real analytically on $s$. They satisfy (7) at $z=-1/s$ by the convergent series at large $s$ and analytic continuation on the positive real axis.

For every function on the spectrum of $D$,
\[
 \operatorname{tr}_r f(D)=((1-p)f(1)+p f(1+t))I_B.
\]
Consequently (7) gives by induction scalar coefficients of $N$ and coefficients of $M$ in the algebra generated by $D$. Thus $G_s=g_s I_B$ and $F_s=(I+\lambda_s D)^{-1}$, where $\lambda_s=qg_s/s$ satisfies
\[
   q=s\lambda_s+(1-p)\frac{\lambda_s}{1+\lambda_s}
                   +p\frac{(1+t)\lambda_s}{1+(1+t)\lambda_s}.
\]
It follows that $\lambda_s\uparrow\lambda$ of (5) as $s\downarrow0$.

Let $Q_t$ be the orthogonal projection onto the row space of $Y$. The positive difference
\[
       (I+Y^*Y/s)^{-1}-(I-Q_t)
\]
has expected normalized full trace tending to $s\lambda_s$. Indeed $Y$ has full row rank $me$ almost surely and $\operatorname{tr}_{mr}F_s=1-q+s\lambda_s$. The norm of the expected normalized bath trace of this difference is bounded by $mr$ times its expected normalized full trace. Send $b\to\infty$ at fixed $s$, then $s\downarrow0$, obtaining
\[
    \lim_b \mathbb E\operatorname{tr}_b Q_t=I-(I+\lambda D)^{-1}.      \tag{8}
\]
This argument needs no uniform lower bound on the nonzero singular values.

## 3. Both compressions and the reverse construction

Using the full row rank of $Z$, write $Y=(I_B\otimes(ZZ^*)^{1/2})W D^{1/2}$. Therefore
\[
        Q_t=D^{1/2}W^*(I+tT')^{-1}W D^{1/2}.
\]
It follows that $J^*Q_tJ=(1+t)T(I+tT)^{-1}$, by pushing $WJ$ through the inverse. For the other side use
\[
  \operatorname{tr}_e[t T'(I+tT')^{-1}]
     =\frac{t}{q}\operatorname{tr}_{rb}
                         [P D^{-1/2}Q_t D^{-1/2}].
\]
The cyclic move here passes $W$ only, which acts on the traced factors, and changes the normalized trace by $rb/e=1/q$. Applying (8) proves both formulas in (6).

We now obtain the second choice of parameter in (2). For $\alpha r=1$ the matrix with horizontal blocks $\sqrt r K_i$ is a square unitary. Applying it to the system with the maximally mixed register of dimension $r$ gives the target exactly. Otherwise use the normalized adjoint channel with Kraus operators $K_i^*/\sqrt\alpha$, from $B$ to $A$. Its column and row sums are $I_B$ and $I_A/\alpha$. Apply the two-compression calculation with bath sizes interchanged, so
\[
            p'=\frac{1}{\alpha r},\qquad
            q'=\frac{b}{re}=\frac{p'}k<1.
\]
In this calculation no physical implementation of the reverse map is required. Its random blocks are $G'_i=W'_i/\sqrt{q'}$ of size $b$ by $e$, and its unfolded operator is $X'=\sum_i (K_i^*/\sqrt\alpha)\otimes G'_i$. Return to the original orientation by setting
\[
    G_i=\sqrt{b/e}\,(G'_i)^*,\qquad
    X=\sum_i K_i\otimes G_i=\frac{(X')^*}{\sqrt k}.
\]
Cyclicity gives $\mathbb E\operatorname{tr}_b G_i^*G_j=\delta_{ij}$. Now $X^*X$ is the **row** compression for the primed construction divided by $kq'=p'$. At $t=1/(p'u^2)$ its limiting transform is $a=(p'/q')A(t)$ by the second equation of (6). Substitution in $t(1-A)(q'-p'A)=A(1-p'A)$ gives (1) with $h=q'/p'$ and $p=q'$. The same dominated integration applies using $\|X\|^2\le1/p'$. This proves the second choice $p=1/(k\alpha r)$, completing the two constructions. We may select whichever gives the larger overlap.

## 4. Obtaining actual finite baths

At each size choose a uniform finite list of $N$ samples approximating both expectations $\mathbb E\operatorname{tr}_b G_i^* G_j$ and $\mathbb E\operatorname{tr}_b|X|$ to within a prescribed accuracy tending to zero. This is possible by the law of large numbers on finitely many scalar entries. Take the direct sum of each label over the list. Multiplying the label map by the inverse square root of its normalized Gram matrix gives matrices $B_i$ with $\operatorname{tr}_{bN} B_i^* B_j=\delta_{ij}$. The change of each label in normalized Hilbert–Schmidt norm tends to zero because the Gram matrices tend to identity in fixed dimension.

On each sample choose a full column isometry in the polar decomposition of $X$, extending over its kernel. Such an extension exists since $me=knb$. Their direct sum $U$ gives the physical isometry, completable to a unitary with a pure register of dimension $k$, mixed bath $bN$ and discarded register $eN$. Embed the ideal Kraus label $i$ as $\operatorname{vec}(B_i)/\sqrt{bN}$. The partial overlap operator is
\[
      \operatorname{tr}_{bN}\!\left(U^*
                            \sum_i K_i\otimes B_i\right).
\]
Before the Gram correction this is the average of $\operatorname{tr}_b |X|$. The correction changes every matrix element between unit system vectors by at most the sum of the normalized Hilbert–Schmidt label changes weighted by $\|K_i\|$, by Cauchy–Schwarz and $U^*U=I$. The real part of the overlap therefore tends to $M_{h,p_*}I_A$ in operator norm. Applying each input marginal gives a fidelity lower bound for every purification at once. This proves finite achievability under every strict relaxation and the first inequality of (2). The exact cases were covered in §§1 and 3.

## 5. Size of the improvement

In either orientation the expected spectral laws of $X^*X$ in normalized full trace have uniformly bounded support. Any subsequential limit has transform $\int x/(u^2+x)=a_{h,p}(u)$ by (6), so its first two moments follow by the expansion at large $u$ in (1). They are $1$ and $1+h-p$. Hölder interpolation gives $M_{h,p}\ge1/\sqrt{1+h-p}$ and proves the remaining part of (2).

Set $v=h-p$, $a=a_{h,p}(u)$, and $a_{\rm det}=1/(1+u^2)$. An exact rearrangement of (1) gives
\[
            a_{\rm det}-a
                   =v\frac{u^2a^2}{(1+u^2)(1-ha)} .
\]
For $h\le1/2$, $a\le a_{\rm det}$, $u^2a^2\le1/4$, and $1/(1-ha)=1+O(h)$. Thus $a/a_{\rm det}=1+O(h)$ uniformly. Integration yields
\[
  1-M_{h,p}
        =\frac2\pi v(1+O(h))\int_0^\infty\frac{u^2}{(1+u^2)^3}\,du
        =\frac v8(1+O(h)).
\]
Hence $1-M_{h,p}^2=(h-p)(1+O(h))/4$, which implies (3).

