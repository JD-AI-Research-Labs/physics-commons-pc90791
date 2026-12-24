# Selection of the positive vacuum in large rings

We prove a uniform form comparison after subtraction of the **actual** ground energy. The constants may depend on the fixed transverse field $0<h_x<1$. Write $h=h_z$, $\sigma=\bar\sigma$, $\chi=2\sigma h$ and $m=\omega(0)>0$. Use the [free rotation](free.md). Let $Q$ count the walls, $D$ the down spins, and write $\Omega_\pm$ for the two constant product vectors ($+$ is up). In the notation there put
$$
       T^0_L=T_L-\sum_{p=\pm1}\delta_{p,L}P_p,\qquad
       P_p=(1+p\Pi)/2
$$
where $\Pi$ flips all spins. Thus $T^0_L$ kills the two constant spin vectors, preserves $Q$, and satisfies $m Q\le T^0_L\le \|\omega\|_\infty Q$.

**Claim.** For all sufficiently small $h>0$, and all sufficiently large $L$ depending on $h$, there is a translation-preserving unitary change of coordinates, including the free rotation, taking the full Hamiltonian minus its lowest eigenvalue to
$$
         A_L=T^0_L+\chi D+R_L,\qquad A_L\Omega_+=0 ,
$$
with unique ground state, and
$$
  -C(h^{3/4}Q+h^{5/4}D)\ \le\ R_L\ \le\
                   C(h^{3/4}Q+h^{5/4}D).                         \tag{D1}
$$
In addition $A_L$ is a sum of rapidly decaying interactions annihilating the local up vector, with local coefficients converging at fixed $h$ as $L\to\infty$. This last assertion will give existence of the individual mass limits.

The distinction between the two powers matters. A term of order $h$ per down spin would affect the leading force between the walls. A term of order $h^{2/3}$ per wall would already interfere with the first level spacing.

## 1. The interpolation and its locality

We always allow $L$ to be sufficiently large at **fixed** $h$. In particular we may take $\chi L\ge4m$ and any exponentially small free ring errors smaller than $h^2$ even after any specified fixed polynomial loss. In the rotated coordinates, up to a scalar, take the following path for $0\le s\le1$:
$$
 H(s)=H_*+s W,\qquad H_*=T_L^0+\chi D,\qquad
 W=\sum_p\delta_{p,L}P_p+h(V_L-2\sigma D).                         \tag{D2}
$$
At zero the up vacuum is the unique ground state with gap at least $2m$ because any nonconstant configuration has at least two walls. At one the model is exactly the required one. Moreover
$$
       |\langle\Omega_\pm,W\Omega_\pm\rangle|/L\le C h^2            \tag{D3}
$$
by the two magnetization expectations in the free calculation. Both $H(s)$ and $W/h$ have exponentially decaying interactions uniformly, including the tiny whole-ring term.

Here and below a rapidly decaying sum of size $b$ means a translation-covariant sum of interval terms whose norm totals **per center**, multiplied by any fixed power of one plus the interval length, are bounded by $C_k b$. We can use translates of a single term for each length by centering at the left endpoint and grouping. A translation-invariant whole-ring error smaller than any power of $1/L$ can be divided among all centers. Local convergence means norm convergence at each fixed length in the natural coordinates, with a choice of decomposition as above. Scalars per site are allowed.

Fix a filter before looking at gaps along the path. Let $G_s$ be the anti-Hermitian generator whose matrix elements between energies with difference $\xi=E_i-E_j$ are
$$
             (G_s)_{ij}=g(\xi)W_{ij},\qquad
             g(\xi)=-(1-\zeta(\xi))/\xi ,
$$
where $\zeta$ is even real smooth, equal to one near zero and supported in $(-m,m)$. Set $g(0)=0$ and let $U_s'=G_s U_s$, $U_0=1$. This is a version of quasi-adiabatic continuation. If the simple ground state stays separated by at least $m$ up to $s$, its projection is $U_s|\Omega_+\rangle\langle\Omega_+|U_s^*$. Indeed differentiating the eigenvalue equation gives precisely these ground-to-excited matrix elements of the derivative in a parallel phase convention. We will verify this gap by continuity. The locality assertions below hold on the entire parameter interval independently of that verification.

In particular
$$
       B_s=U_s^* H(s) U_s-H_*
$$
is a rapidly decaying sum of size $h$ with local convergence, and
$$
   \left|\langle\Omega_\pm,B_s\Omega_\pm\rangle\right|/L\le Ch^2.   \tag{D4}
$$
For details of the locality used here see also [Nachtergaele, Sims and Young, Theorem 3.1 and §6](https://arxiv.org/pdf/1810.02428). We give the estimates to specify the uniformity and the ring limit.

1. For the physical-time evolution of $H(s)$ the Lieb–Robinson bound of that theorem with $F(d)=e^{-\mu d}(1+d)^{-2}$, $\mu$ small, bounds a commutator with a norm-one single-site observable at distance $d$ from an initial interval $I$ by $C\|O_I\| |I| e^{v|t|-\mu d}$. The summability and convolution constants are uniform on circles. For the convolution use the triangle inequality and the fact that one of the two distances is at least half the total distance. The exponential hypothesis in (D2) bounds the interaction norm since the number of placements at fixed length meeting a site is at most that length.
2. Fourier inversion writes $G_s$ as the time integral of the evolution of $W$ against a kernel with all absolute moments finite. Indeed $g$ is square integrable and every positive-order derivative is integrable. Its inverse transform is integrable locally by Cauchy–Schwarz and decreases faster than any power at infinity by integration by parts. Apply this integral to each interval term. Localize a time-evolved term to its distance-$d$ enlargement by taking normalized trace over the complement. The error is bounded by the sum of the above commutator bounds there, by averaging one-site unitaries successively. Split at $|t|=\mu d/(2v)$ (increase $v$ if needed), using the trivial error $2\|O_I\|$ on the tail. The integrated error is bounded by $C_k\|O_I\|(1+|I|)(1+d)^{-k}$ for each $k$. Telescope the successive localizations with the last one exact on the ring. This proves rapid decay of size $h$ for $G_s$.
3. For the parameter evolution of $G_s$ over length at most one the same Lieb–Robinson bound applies with $F(d)=(1+d)^{-k}$ for every $k>1$, using the corresponding higher moment bound on its terms. Thus conjugation by $U_s$ preserves rapid decay with uniform constants by the same telescoping. Commutators of two rapid sums are rapid of the product size. Only overlapping terms occur, with at most the sum of their lengths in relative placements, and the union length is bounded by that sum. All polynomial losses are absorbed by the available moments.
4. These constructions preserve local convergence. For fixed times and a fixed initial interval, compare the ring evolution to that restricted to a large finite surrounding interval. The Duhamel error is the integral of the commutators with omitted terms, using the restricted evolution inside the commutator. Terms shorter than half the margin have support at distance at least half the margin when they cross the boundary, and disjoint exterior terms commute. Sum the Lieb–Robinson bound over the crossing terms and their sites. Longer terms meeting the restricted interval have norm sum bounded by its length times a rapidly decaying tail. The error tends to zero uniformly in large rings. At fixed restriction convergence is finite-dimensional, by convergence of the interaction coefficients, also for the time-dependent parameter evolution by dominated convergence. This proves local convergence first for the physical evolution, then for the integrated terms of $G_s$ and then for conjugation by $U_s$. The local trace differences at fixed enlargement converge by this same approximation. The rapid bounds allow all remaining sums and the time integrals. Any convention needed when the support fills the ring affects only a rapid tail.

In particular for a rapid sum $Y$ of size $b$, $U_s^* Y U_s-Y$ is rapid of size $O(hb)$ by integrating $U_v^*[Y,G_v]U_v$. Applying this once more gives
$$
 B_s=sW+\int_0^s [H_*,G_v]\,dv +\text{a rapid sum of size }O(h^2).
$$
Both product vacua are exact eigenvectors of $H_*$, though their eigenvalues differ by $\chi L$. The commutator has zero expectation in each. This proves (D4) by (D3).

## 2. Turning global vacuum cancellation into local cancellation

We give the elementary decomposition needed here. Suppose a translation-invariant self-adjoint rapid sum $B$ of size $b$ has $\Omega_+$ as an eigenvector. After subtracting its eigenvalue it is a self-adjoint rapid sum of the same size, with **every term** killing its own all-up vector. Local convergence is preserved.

First take the terms self-adjoint and subtract each individual up expectation. Separate intervals of length less than $L/3$ from the remaining tail, whose total norm is $O_k(b L^{-k})$ for every $k$. For a short interval $I$ and its term $O_I$, decompose $O_I|\uparrow_I\rangle$ into orthogonal components according to the first and last down spin in $I$. If their hull is $J\subset I$, the component is an all-up vector outside $J$ times a vector $\eta_J$ on $J$, of norm at most $\|O_I\|$. Both endpoints are down, also allowing a singleton. Subtract from $O_I$ the operators
$$
     |\eta_J\rangle\langle \uparrow_J|
             +|\uparrow_J\rangle\langle\eta_J|
$$
tensored with the identity elsewhere. The remaining operator on $I$ kills all-up. The cost is at most quadratic in the length. Now gather the subtracted operators by $J$ over all the short terms. Upon acting on $\Omega_+$ the resulting vectors for distinct $J$ are orthogonal. Indeed each nonempty configuration so obtained has a unique short hull on the circle. Their sum has norm at most the norm of the long tail, by the eigenvector property. The norm of the sum of the gathered operators is therefore at most $CL$ times this tail norm by Cauchy–Schwarz over $O(L^2)$ possible hulls. Put that sum and the original long tail together as a whole-ring term. It kills $\Omega_+$, is translation invariant and has norm $O_k(bL^{-k})$ for every $k$. At fixed short length the retained operators depend only on the original terms of that length, proving the convergence assertion.

## 3. A relative estimate and the gap

Assume for now the gap is at least $m$ along the path up through parameter $s$. Then $\Omega_+$ is an eigenvector of $B_s$, so apply §2 and write the result as $\sum_I Y_I$. Put $d_j=(1-Z_j)/2$, choose the left endpoint $j(I)$, and put $a_I=\langle\downarrow_I,Y_I\downarrow_I\rangle$. By (D4) and translation invariance,
$$
      \sum_I a_I d_{j(I)}=\alpha_s D,\qquad |\alpha_s|\le Ch^2,
$$
since the left side in the all-down vector is the difference of the two extensive expectations. Subtract $a_I d_{j(I)}$ term by term. The new operators $Z_I'$ still kill all-up and now have zero expectation in all-down. Their norms are at most $2\|Y_I\|$. Write $P_I^-$ for the all-down projection and $M_I$ for the projection on configurations with both signs present in $I$. We have
$$
     P_I^-\le d_{j(I)},\qquad M_I\le\sum_{\text{bonds inside }I} n_j .
$$
The second bound holds also if a whole-ring term is split among choices of starting point. For any normalized test vector,
$$
 \left|\langle Z_I'\rangle\right|
  \le 2\|Y_I\|\left(\langle M_I\rangle
                +2\sqrt{\langle M_I\rangle\langle P_I^-\rangle}\right).
$$
Sum, using Cauchy–Schwarz and the rapid bound per center. The result, including the $\alpha_s D$ term, is bounded by
$$
 C\left(h\langle Q\rangle
      +h\sqrt{\langle Q\rangle\langle D\rangle}+h^2\langle D\rangle\right)
 \le C'\left(h^{3/4}\langle Q\rangle+h^{5/4}\langle D\rangle\right).
$$
The constants do not depend on $s,L$. Thus (D1) holds already at parameter $s$, with subtraction of the current vacuum eigenvalue.

It follows on the orthogonal complement of $\Omega_+$ that the energy above the ground state is at least
$$
       \min\{2(m-Ch^{3/4}),\ L(\chi-Ch^{5/4})\}.
$$
Indeed use $T_L^0\ge mQ$ in the form bound, then use the joint spin basis of $Q,D$. For $h$ sufficiently small and $\chi L\ge4m$ this exceeds $3m/2$. By continuity of the finite-dimensional spectrum there can be no first point with gap $m$, since the estimates up to and including that point give a larger gap. This proves the claim at $s=1$.

Finally apply the decomposition in §2 also to $H_*$, which kills the up vector. Adding the decomposition of $B_1$ after vacuum subtraction gives precisely the stated local representation of $A_L$. No gap in an excited band and no assumption on the fate of the reversed vacuum at nonzero field were used.
