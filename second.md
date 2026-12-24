# The next coefficient for the full spin system

We strengthen [the mass formula](limit.md) to
$$
 \boxed{
 \mu_j(h,P)=d_P+a_P^{1/3}z_j\chi^{2/3}
       +\frac{\omega^{(4)}(P/2)z_j^2}{60a_P^{4/3}}\,\chi^{4/3}
       +O(h^2),\qquad \chi=2\bar\sigma h .}                        \tag{S1}
$$
As in [the leading proof](dressing.md), $h=h_z$, with $h_x$ fixed. The isolated half-line computation (A11) of [airy.md](airy.md) gives this coefficient for a kinetic multiplier plus a linear potential. Here we justify why the omitted spin couplings do not change it. The two orientations of a single wall contribute opposite first-order amplitudes. At nonzero momentum these can survive as imaginary relative hopping, and controlling just the size of the perturbation would not suffice.

## 1. Two orders of the dressing transformation

Keep the notation (D2) and set $Z=2\bar\sigma D-\bar\sigma L$ and $W_1=V_L-2\bar\sigma D$. Both are real and odd under spin flip. The whole-ring term $\Delta_L=\sum_p\delta_{p,L}P_p$ and all polynomial losses times it can be taken $O(h^3)$ as $L\to\infty$ at fixed $h$. In rapid sums below we may require $L$ large enough that $e^{-bL/2}\le h^3$, leaving exponential decay for all the moment bounds.

Use the same filter as in (D2). At zero field let
$$
         G^{(1)}=g(\operatorname{ad}_{T_L^0})W_1,\qquad
         Y=W_1+[T_L^0,G^{(1)}],
         \qquad \operatorname{ad}_T O=[T,O].
$$
Then $Y$ is a real symmetric odd rapid sum of size one. This follows also from the real energy basis, as $g$ is real and odd. Its compression to the two vacua is exponentially small by (F10), and it has no matrix elements from that subspace to the orthogonal complement. Indeed $1+\xi g(\xi)=0$ for $|\xi|\ge m$, and the nonzero energies of $T_L^0$ are at least $2m$. Remove the vacuum compression from $Y$ as another exponentially small whole-ring term and continue to write $Y$ for the result. Thus $Y$ kills both product vectors.

The transformed perturbation before ground subtraction satisfies
$$
                 B_1=hY+h^2Y_2+O_{\rm rapid}(h^3),                 \tag{S2}
$$
where $Y_2$ is an even rapid sum of size one. We justify the order and parity uniformly in volume. For field parameter $v$ and fixed path point $s$, ignore the scalar in the reference energy and use $T_L^0+v(Z+sW_1)$ in the physical-time evolution. Its conjugate under spin flip is the same expression at $-v$. The filtered evolution of $W_1$ has two bounded $v$ derivatives as rapid sums of size one. Thus the generator in the parameter evolution has expansion $hG^{(1)}+h^2G^{(2)}_s+O_{\rm rapid}(h^3)$ with the second coefficient even. Inserting $s\Delta_L$ into the physical Hamiltonian and $\Delta_L$ into its parameter derivative changes this by a rapid $O(h^3)$, by the same first-derivative estimate. Expand $U_s^* H(s) U_s$ by integrating commutators with the generator as in §1 of the dressing proof. The first coefficient in $B_1$ is the displayed $Y$. Every term of degree two is even by the two parities. The remainder is bounded by the rapid commutator estimates, iterating the integral at most three times. Scalars commute exactly.

Here are details on differentiating the physical evolution for this assertion. At real time $t$ the evolution of a size-one rapid sum has each fixed rapid moment bounded by a polynomial in $1+|t|$, uniformly for bounded $v$. Indeed for each term first localize directly to distance $\lceil C(1+|t|)\rceil$ with $C$ greater than the Lieb–Robinson speed. Its norm has not increased, and each higher localization difference has exponentially small tail in the excess radius by the exponential bound of [dressing.md](dressing.md). The length moments therefore incur only polynomial losses. In finite volume each $v$ derivative inserts an integrated commutator with $Z+sW_1$ between evolutions, by Duhamel's formula. Two derivatives give twice the ordered double integral. Applying the polynomial bounds and the rapid commutator estimate at each step bounds each fixed moment by another polynomial. The filter has all absolute time moments, proving the Taylor bound including its remainder. The exponential whole-ring term also obeys these estimates as an additional perturbation with exponentially small coefficient.

We will use
$$
 A_L=T_L^0+\chi D+hY+E,\qquad E\Omega_+=0,\qquad
       |\langle\Omega_-,E\Omega_-\rangle|\le C h^3 L .              \tag{S3}
$$
Indeed subtract the exact ground energy. Now $E$ is rapid of size $h^2$ by (S2) and satisfies the last bound because $Y_2$ is even.

## 2. Local terms and separation at second order

One can decompose $Y$ into real odd self-adjoint local terms **each killing both constant configurations** with rapid decay of size one. We spell out the modification of §2 of [dressing.md](dressing.md). First average the terms to impose reality, self-adjointness and oddness. For each translated short term subtract its up expectation times the single-site $Z_j$ of its left endpoint, giving zero diagonal expectations in both constants. Do the same for the long terms. These changes sum to zero by translation invariance and $Y\Omega_+=0$.

For a short term perform the hull construction on each of its two constant inputs separately. To the subtracted creation operator on the hull $J$ and its adjoint attach projectors on each of the two neighboring sites immediately outside $J$, requiring those two spins to match the **input** constant sign. This may enlarge the support by one on each end. It makes both operators vanish on the opposite constant. For the input sign the creation piece acts as before and the adjoint vanishes. For each sign separately the gathered hull vectors are still orthogonal on that constant vector. After grouping by sign and hull the resulting operator norm is again bounded by a polynomial times the long tail, as the guards depend only on sign and hull. The remaining whole-ring term kills both vacua. Symmetrize again if necessary. In particular $-CQ\le Y\le CQ$ by the mixed-pattern bound in the dressing proof.

Use the single-vacuum decomposition on $E$. Subtract its local all-down expectations times the down indicator at the left endpoint as in §3 there. The aggregate equals $\alpha D$ with $|\alpha|\le Ch^3$ by (S3). This gives
$$
 \begin{split}
       &-C h^2 D\le E\le C h^2 D,\\
       &|\langle v,E v\rangle|
               \le Ch^2\|v\|^2+Ch^3\langle v,Dv\rangle
                      \qquad (Qv=2v).                             \tag{S4}
 \end{split}
$$
For the first line it suffices to use the up cancellation. For the second, after removing $\alpha D$, pad the intervals by a site on each side. Each term has zero expectation on both constant patterns, so a change from either padded constant creates at least two additional walls, impossible within the two-wall compression. This is the same argument as for (F11), and controls the compressed sum by $Ch^2 Q$. Terms too long for padding are rapid whole-ring errors with norm $O(h^2)$.

In the momentum space of [limit.md](limit.md) with the vacuum removed, decompose a vector into its $Q=2$ component $v$ and the remaining component $w$. The off-diagonal form of $hY+E$ is bounded, including both cross terms, by
$$
 \epsilon\langle w,(Q+hD)w\rangle
       +C_\epsilon\big(h^2\|v\|^2+h^3\langle v,Dv\rangle\big).
$$
Indeed use the two-sided form bounds in $Q$ and $D$ and Cauchy–Schwarz after conjugating by their inverse square roots on the respective supports. Choose $\epsilon>0$ small enough, independent of $h$, so that even after this loss the $w$ block stays above $d_P+\delta/2$ for all large rings. This follows directly from (A6), $\chi=2\bar\sigma h$, and (S4) on the full space. The all-down vector is also covered since $(2\bar\sigma-\epsilon-Ch)hL$ tends to infinity.

Min-max, restricting to $v$ for the upper estimate and using this block lower bound for the lower estimate, therefore sandwiches the low levels by the two-wall levels of
$$
       D_{P_L,L}+(\chi\pm C h^3)N
              +hY^{(2)}_{P_L,L}\ \pm C h^2 .                     \tag{S5}
$$
Here $N$ multiplies the length and $Y^{(2)}$ denotes the two-wall compression. Both comparison levels are indeed below the $w$ threshold by (A3)–(A4) and $\|Y^{(2)}\|\le2C$. We may take the effective force $\chi'=\chi\pm C h^3$ separately in each comparison.

## 3. What remains of the linear perturbation on two walls

Use the basis (F6) and the real odd terms of §2. Write $Y_l$ for the sum of all translates of terms of length $l$, with total norm of the representatives at most $c_l$. All polynomially weighted sums of $c_l$ are bounded uniformly. We describe the two-wall compression for $l<L/10$. For lengths $2l<n<L-2l$, an interval acting nontrivially must contain one of the walls strictly inside. Its exterior spins are fixed. To have exactly two walls in the output, it must leave exactly one wall in the neighborhood of that original wall. Thus the action is a sum of the two single-wall hoppings, with displacements $|d|\le l$.

For a down-to-up wall the total amplitude $t_d$ to move by $d$ is independent of the starting location by translation, real by reality and satisfies $t_{-d}=t_d$ by self-adjointness. It is the matrix element summed over placements meeting that wall, equivalently computed with the two constant half-lines on its sides. Only placements meeting the wall in both input and output can contribute because each local term kills the constants. The up-to-down wall has amplitudes $-t_d$ by oddness. For a change from length $n$ to $n+d$, moving the right wall by $d$ or the left by $-d$ shifts the center by $\pm d/2$. Consequently the total coefficient is
$$
      t_d(e^{iP_L d/2}-e^{-iP_L d/2}),\qquad |t_d|\le l c_l .
$$
This defines a purely imaginary antisymmetric convolution compressed to the interval $1\le n<L$, with zero diagonal. The difference of $Y_l^{(2)}$ from this matrix has nonzero columns only within $2l$ of either end, hence the same row restriction by self-adjointness. Its norm is bounded by $C(1+l)^2 c_l$, using the mixed-pattern bound for $Y_l$ and summing the convolution coefficients. At $l\ge L/10$ the total compressed norm is smaller than every inverse polynomial in $L$, by rapid decay.

Put $s=(\chi')^{1/3}$ and take the normalized sampled Airy trial vector of [§4 of the Airy calculation](airy.md) at the limiting $P$, restricted to the ring and renormalized. Denote it by $v$. All following estimates take $L\to\infty$ at fixed $h$ first. For its zero extension the norm of the unit first difference is $O(s)+o_L(1)$ by the integral of the squared derivative of the Airy function. The squared mass within $2l$ of the left end is bounded by $C s^3(1+l)^3$ by the zero boundary value and bounded derivative. The right-end contribution tends to zero at each fixed $l$.

The convolution has zero expectation in this real vector. Its action in norm is bounded by the first-difference norm times $\sum_d 2|d t_d|$, by subtracting the vector itself in each translated term. Estimate the boundary contribution in expectation with the squared boundary mass and in norm with its square root. Summing with the rapid moments gives
$$
        |\langle v,Y^{(2)}v\rangle|\le Cs^3+o_L(1),\qquad
             \|Y^{(2)}v\|\le Cs+o_L(1).                            \tag{S6}
$$
This is where reality, spin flip and the center phase in (F6) are all used.

## 4. Spectral error

For the unperturbed part of (S5), the Rayleigh quotient on $v$ and its residual about $d_P+a_P^{1/3}z_j s^2$ have the estimates in the proof of (A11) up to $o_L(1)$. Indeed at fixed $s$ the tail of the sampled vector tends to zero also in the norm weighted by length, and the bounded discrete kinetic operators converge strongly on fixed vectors as proved in §2 of [airy.md](airy.md). By (S6), adding the last two terms of (S5) changes the quotient by $O(s^6)+o_L(1)$ and the residual in norm by $O(s^4)+o_L(1)$.

For fixed small $h$ and sufficiently large $L$, all levels other than the $j$th in (S5) have distance at least $c_j s^2$ from $d_P+a_P^{1/3}z_j s^2$. The $j$th level has distance less than half that lower bound. This follows from (A3)–(A4) for the adjacent levels, simplicity of the Airy zeros, and the $O(h)$ perturbation norm at the adjusted force. The spectral expansion argument following (A11) bounds the difference of the trial quotient and the $j$th level by the squared residual times $2/(c_j s^2)$, hence by $O(s^6)+o_L(1)$. Finally changing $\chi'$ back to $\chi$ in the two explicit powers of (A11) costs $O(h^{8/3})$. Using the sandwich (S5) and existence of the limit already proved in [limit.md](limit.md) gives (S1). We have not calculated the order-$h^2$ term.
