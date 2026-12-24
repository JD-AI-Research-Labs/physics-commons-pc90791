# Passage from the spin rings to the mass levels

Fix $0<h_x<1$ and a momentum $|P|<2\arccos h_x$. Choose any allowed ring momenta $P_L\to P$, with $e^{iL P_L}=1$. Throughout we work in the translation eigenspace with eigenvalue $e^{iP_L}$. We subtract the global ground energy and remove the ground vector when $P_L=0$. Let $\mu_{j,L}$, $j=1,2,\ldots$, be the resulting levels in increasing order with multiplicities. At zero momentum these are exactly the differences requested in [PC-90791](https://github.com/OpenRSI-Foundation/physics-commons/issues/5812). Put $h=h_z$ and $\chi=2\bar\sigma h$.

## 1. Separation of the low levels

In the coordinates of [the dressing estimate](dressing.md) the operator after subtraction is $A_L$ and the removed vector is all up. By (D1) we have comparison on the remaining space with the two operators
$$
          T_L^0 \ \pm C h^{3/4} Q +(\chi\pm C h^{5/4})D .
                                                                    \tag{R1}
$$
The same sign is used twice. These two comparators preserve $Q$. We do **not** make this assumption on $A_L$. We use the notation and kinetic thresholds of [the Airy calculation](airy.md).

For $Q=2$, the free part $T_L^0$ acts as the discrete sine multiplier $D_{P_L,L}$ by [the exact free rotation](free.md). In the length basis $D$ is multiplication by $n$ on $1\le n<L$, and $Q$ is twice the identity. Thus the $j$th two-wall comparison levels are
$$
            \eta_{j,L}(\chi\pm C h^{5/4},P_L)\ \pm 2 C h^{3/4}.     \tag{R2}
$$
For $Q=k\ge4$, the free part has energies bounded below by
$d_{P_L}+(k-2)\delta$, where $\delta=\delta_{h_x}>0$ in (A5) depends only on $h_x$. Indeed the allowed one-body momenta add to $P_L$, and §1 of the Airy calculation permits combining two of them at cost at least $\delta$ in the energy difference, leaving two after $k-2$ operations. On this subspace the lower comparator is therefore at least $d_{P_L}+\delta$ for $h$ small enough, using $C h^{3/4}\le\delta/4$ and $\chi-C h^{5/4}>0$. The only remaining $Q=0$ vector, if present, is all down with comparison energy at least $(\chi-C h^{5/4})L$.

Fix an index $j_0$. By (A3)–(A4), for all sufficiently small $h>0$ and then all sufficiently large $L$, the first $j_0$ levels of both comparators come from (R2) and lie below $d_P+\delta/4$. Thus for $1\le j\le j_0$,
$$
 \eta_{j,L}(\chi-C h^{5/4},P_L)-2C h^{3/4}
       \le\mu_{j,L}\le
 \eta_{j,L}(\chi+C h^{5/4},P_L)+2C h^{3/4}.                         \tag{R3}
$$
We record two more consequences. First, for fixed small $h$ there are positive $c_h,C_h$, independent of $L$, for which
$$
          c_h D\le A_L\le C_h D.                                  \tag{R4}
$$
Indeed $0\le T_L^0\le\|\omega\|_\infty Q$ and $Q\le 2D$. Second, on the remaining momentum space there is an $M_h$ independent of $L$ such that
$$
    \langle u,A_L u\rangle\ge(d_P+\delta/2)\|u\|^2
       \quad\text{if }u\perp\{|n;P_L\rangle:1\le n\le M_h\}.       \tag{R5}
$$
Here $|n;P_L\rangle$ denotes the translation wave of a single down interval of length $n$ as in the free calculation. For (R5) use the lower comparator. The compressed two-wall kinetic part is at least $d_{P_L}$, so choose $M_h$ with $(\chi-C h^{5/4})M_h>2\delta$. All other sectors were bounded above the cutoff already. In particular widely separated multiple droplets cannot carry low-level vectors away to infinity.

## 2. A fixed space of finite droplets

The bounds (R3) alone would leave a band of possible accumulation points at each fixed field. We now show actual convergence without narrowing that band at fixed $h$.

Index a Hilbert space $\mathcal H$ by finite nonempty subsets $S$ of the integer line with $\min S=0$, with orthonormal basis $e_S$. Such a subset records the locations of **all** down spins, modulo translation. Use $D e_S=|S|e_S$ and let $\mathcal V$ consist of the vectors with finite squared norm $\sum_S |S|\,|u_S|^2$. Finite-support vectors are dense in this form domain. To compare a fixed finite collection of coordinates with the ring, take $L$ so large that all diameters are less than $L/3$. Map
$$
   e_S\longmapsto J_L e_S=L^{-1/2}\sum_{x\ {\rm mod}\ L}
                e^{-iP_L x}\,|x+S\rangle
$$
where the ket has precisely those down spins. This is an isometry on the collection, preserving the $D$ form. Each orbit has length $L$ and the orbits are distinct by the unique long complementary gap. For a single interval the vectors differ at most by phases from those in (R5). No identification of arbitrary long periodic configurations is needed.

For finite-support $u,v$ the limit
$$
          a_{h,P}(v,u)=\lim_{L\to\infty}
                \langle J_L v,A_L J_L u\rangle                    \tag{R6}
$$
exists and depends on the limiting momentum only. Indeed take first the terms of interval length at most $b$ in the local representation at the end of [dressing.md](dressing.md). Each kills its own up vector, so it acts only where the interval meets a down spin. By self-adjointness it leaves at least one down spin there in every output configuration. On a given finite subset this gives a finite list of outputs, all in a fixed bounded enlargement, with the corresponding phases for resetting the left endpoint. Matrix elements converge by local convergence and continuity of those finitely many phases. This also proves that the truncated operator on any $J_L v$ lands in a **fixed finite list** of orbit coordinates for large $L$.

For the discarded part $F_{L,b}$,
$$
       -\varepsilon_b D\le F_{L,b}\le\varepsilon_b D,\qquad
                   \varepsilon_b\longrightarrow0                 \tag{R7}
$$
uniformly at fixed $h$. Each local term killing its up vector is bounded in absolute form by its norm times the number of down spins in its support. Sum over placements and lengths, using the first moment of the rapid tail. By polarization, or conjugating by $D^{-1/2}$ on the nonempty configurations, (R7) gives the same bound on pairings with the product of the two $\mathcal V$ norms. This proves (R6). By (R4), $a_{h,P}$ extends to a positive closed form with domain $\mathcal V$, with the same two norm bounds.

## 3. No loss of levels or multiplicity

Let $\mu_j$ be the variational level
$$
     \inf_{\substack{F\subset\mathcal V\\\dim F=j}}
                  \sup_{0\ne u\in F}\frac{a_{h,P}(u,u)}{\|u\|^2}.
$$
For each finite-dimensional test space its basis can first be approximated in $\mathcal V$ by finite-support vectors. The Gram and form matrices converge, so taking only those tests gives the same infimum. Map them to the rings using (R6). Min-max gives $\limsup_L\mu_{j,L}\le\mu_j$.

Take a subsequence on which the first $j_0$ ring levels converge and choose orthonormal eigenvectors $w_{j,L}$ at those levels. By (R4) their $D$ expectations are bounded for fixed $h$. Extract a further subsequence on which all the coordinates $\langle J_L e_S,w_{j,L}\rangle$ converge to numbers $w_j(S)$. These define $w_j\in\mathcal V$ by the bound on finite sums. For each finite-support test $v$, the eigenvalue equation passes to
$$
         a_{h,P}(v,w_j)=\ell_j\langle v,w_j\rangle,\qquad
                     \ell_j=\lim\mu_{j,L}.                         \tag{R8}
$$
In fact act on $J_L v$ with the truncated operator from §2. Only finitely many convergent coordinates are then needed. The tail in (R7) contributes uniformly little by the $D$ bound on the eigenvectors, and the same tail estimate applies to the limiting form by density. This proves (R8), extending to all $v\in\mathcal V$.

The $w_j$ remain linearly independent. If a fixed unit linear combination had zero limit, the corresponding normalized combinations on the rings would have projection norm tending to zero on the fixed finite list in (R5). Subtract these projections. Their energies tend to zero by (R4), hence all cross terms tend to zero by positivity of $A_L$ and the uniform energy bound on the combinations. The remaining vectors have norm tending to one and energy at least $d_P+\delta/2-o(1)$ by (R5). This contradicts the upper bound $d_P+\delta/4$ on the original energies.

Different limiting levels give orthogonal vectors by (R8), and within an equal level the whole span has that quotient. Testing the first $j$ limiting vectors therefore gives $\mu_j\le\ell_j$. Together with the upper limit inequality, this proves convergence of each level including multiplicities. The same proof applies to every sequence of the allowed momenta. It also shows why the global form comparison must be supplemented by a locality argument.

## 4. The mass formula

Take $L\to\infty$ in (R3) at fixed $h$, then $h\downarrow0$. By (A3)–(A4), since $\chi\pm C h^{5/4}=\chi(1+O(h^{1/4}))$ and $h^{3/4}=o(h^{2/3})$, we obtain
$$
       \mu_j(h,P)=2\omega(P/2)
          +(2\bar\sigma h)^{2/3}\omega''(P/2)^{1/3}z_j
          +o(h^{2/3}).
$$
At $P=0$ the threshold is $4(1-h_x)$ and $\omega''(0)=2h_x/(1-h_x)$. The limiting zeros are Dirichlet Airy zeros. This proves the claimed formula for every fixed index, including the specified nonzero momenta.
