# Moving the work threshold to zero

PC-6847. Let $\Phi:A\to B$ preserve normalized identities, where $\dim A=n$, $\dim B=m$. Put $l=2^r$ and attach an input label $L$ and output label $L'$ of dimension $l$. Write $\pi_X$ for the normalized identity, $P=|0\rangle\langle0|_L$, $Q=I-P$. Define a channel
\[
 \mathcal P_r(\Phi)(X)
  =\left[\,\Phi(X_{00})+
               \operatorname{Tr}((I_A\otimes Q)X)\pi_B\,\right]\otimes\pi_{L'}.
                                                                    \tag{1}
\]
This keeps the target's normalized identity property. If the original channel is square, so is the new one. Rationality of entries is preserved.

**Theorem.** For $r\ge2$ and all $0\le\epsilon\le1$,
\[
           w_\epsilon(\mathcal P_r(\Phi))
                        =\max\{0,w_\epsilon(\Phi)-r\}.                \tag{2}
\]
More precisely, feasibility at every budget $w\ge0$ on the left is equivalent to feasibility at $w+r$ on the original channel at the very same error bound, including equality. This last assertion holds for $r=1$ as well if $w\ge1$ or $\epsilon=0$, or if $\Phi$ is a Schur channel in any dimension. No claim for the remaining $r=1$ case is needed here.

### Necessity

Initialize $L$ with $r$ pure work bits, run the given simulation of (1) and discard $L'$. The result simulates $\Phi$ at budget $w+r$ with error at most the same bound by fidelity monotonicity. The same reasoning covers the endpoint.

### Sufficiency

Let a physical implementation of $\Psi$ approximate $\Phi$ to the prescribed accuracy with $w+r$ pure bits. Padding the supply with unused pure bits is harmless. Its initial work space $D$ has dimension $K=2^{w+r}$, and we realize $D=L\otimes\mathbb C^{2^w}$ using the input label and only $w$ new pure bits.

Before the physical unitary, pinch the zero versus nonzero sectors of $D$. On zero, leave $A$ and $D$ unchanged. On nonzero, completely depolarize both $A$ and the $(K-1)$-dimensional nonzero subspace of $D$. These operations are finite uniform averages of unitaries. A random sign between the two sectors kills their coherence. On the nonzero sector the finite shift and phase operators in the computational basis, with the identity on the zero sector, implement the required depolarization. A finite maximally mixed register selects these unitaries. In particular depolarize over *all* $K-1$ nonzero basis states, including states outside the initial support of the $w$ newly supplied bits.

Run the original physical implementation and freely append $\pi_{L'}$. On a reference-assisted input its zero sector implements $\Psi$ with the original reference. The other sector replaces its input by
\[
                 \omega=\frac{K\pi_B-\Psi(\pi_A)}{K-1} .             \tag{3}
\]
Indeed the original unitary with a fully mixed input on $A,D$ and its bath gives $\pi_B$ after discarding. The sector $D=0$ has weight $1/K$ in that calculation. Each sector retains the appropriate subnormalized input reference, and (3) is a product with the reference on its sector.

If $K\ge4$, the root fidelity $F(\omega,\pi_B)$ is at least $F(\Psi(\pi_A),\pi_B)$. To see this, take any eigenvalue $x/m$ of $\Psi(\pi_A)$. Positivity of (3) gives $0\le x\le K$. Put $y=(K-x)/(K-1)$. Then
\[
       |\sqrt y-1|
          =|\sqrt x-1|\frac{\sqrt x+1}{(K-1)(\sqrt y+1)}
          \le\frac{|\sqrt x-1|}{\sqrt K-1}
          \le|\sqrt x-1|.
\]
Average the squares and use mean eigenvalue ratios one. Hence the nonzero sector is within the required purified distance by the normalized-identity hypothesis on $\Phi$. The reference on that sector is identical on both sides. The zero sector already has this guarantee, conditional on any nonzero weight of that sector. Keeping the two flags gives root fidelity at least the prescribed threshold by the weighted sum formula, and removing them only increases it. This proves sufficiency using finite baths and establishes (2).

At zero tolerance (3) is exactly $\pi_B$ for any $K\ge2$. This also holds whenever the original approximant preserves normalized identities. For Schur targets such an approximant exists at every feasible budget by [FIXED-BATH](FIXED-BATH.md), even at each feasible bath size.

### Consequences for noisy operations

Applying (1) at $r=2$ to [GAP](GAP.md) gives square unital channels with rational complex entries, each exactly implementable with one pure bit. At a fixed sufficiently small positive rational tolerance, deciding if a completely mixed environment suffices with **zero** pure bits remains undecidable. The same statement holds at zero. For a square channel zero work is exactly a unitary on the input and a finite maximally mixed bath with the bath output discarded. Thus this is the finite matrix factorization question with an a priori one-bit upper promise. The promised alternatives at positive tolerance can again be separated by an absolute gap in the infimal zero-work error. There are also rational square channels which admit arbitrarily accurate such finite factorizations but no exact finite one.

These statements concern finite baths, and exact finite feasibility is distinguished throughout from membership in a closure. In particular the result does not replace the prescribed finite bath by an arbitrary tracial von Neumann algebra.
