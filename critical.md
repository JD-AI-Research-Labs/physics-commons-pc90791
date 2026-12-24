# Coalescing minima and the rest of the momentum circle

In this extension we keep $g=h_x\in(0,1)$ fixed, $h=h_z$ and $\chi=2\bar\sigma h$. Write $P_c=2\arccos g$ and reduce the momentum by reflection to $0\le P\le\pi$. Use the exact free multiplier $\epsilon_P$ of (A1) and write
$$
      d(P)=\min_p\epsilon_P(p),\qquad
      B=\frac{g^2}{2\sqrt{1-g^2}} .
$$
For each fixed $j$, the thermodynamic spin levels $\mu_j(h,P)$ of [limit.md](limit.md) exist also for $P_c\le P\le\pi$ at sufficiently small $h$. We give the leading terms in the regimes of [Rutkevich, (89), (90), (92)](https://arxiv.org/pdf/0712.3189v1), stating the quartic constants as spectral values in the physical energy convention (F1). We include a window connecting the two types of minima.

1. For fixed $P>P_c$ put $p_0=\arccos(\cos(P/2)/g)$ and $a=\epsilon_P''(p_0)/2$. Then $a>0$ and
$$
     \mu_j(h,P)=d(P)+\chi^{2/3}a^{1/3}\zeta_j+o(\chi^{2/3}),        \tag{K1}
$$
where $\zeta_j$ is the increasing merge of the positive solutions of $\operatorname{Ai}(-z)=0$ and $\operatorname{Ai}'(-z)=0$.
2. If $(P-P_c)/\chi^{2/5}\to b\in\mathbb R$, take the thermodynamic limit at each field and momentum first. Then
$$
    \mu_j(h,P)=\epsilon_P(0)+\chi^{4/5}\Lambda_j(b)+o(\chi^{4/5}).   \tag{K2}
$$
Here $\Lambda_j(b)$ are the variational levels on **odd** functions on $\mathbb R$ of
$$
   B\int |u''|^2-g b\int |u'|^2+\int |x|\,|u|^2,\qquad
       u\in H^2(\mathbb R),\quad |x|^{1/2}u\in L^2.
$$
This specifies the condition at the origin by odd continuation. The subtraction in (K2) uses the value at zero relative momentum, which need not be the minimum for $b>0$. At $P=P_c$ the threshold is $4\sqrt{1-g^2}$ and the limiting constants are positive. Section 5 identifies the constants with an oscillatory equation.

## 1. Kinetic analysis and applicability to the original chain

Use $c=\cos(P/2)$ and $y=\cos p$. Then $\epsilon_P(p)^2/8$ equals
$$
       A(y)+\sqrt{A(y)^2-4g^2(1-c^2)(1-y^2)},
       \qquad A(y)=1+g^2-2gcy .
$$
For $c<1$ the square root is strictly convex in $y$. Indeed its radicand is
$(2gy-(1+g^2)c)^2+(1-g^2)^2(1-c^2)$.
The derivative of the sum vanishes at $y=c/g$ by substitution, giving $d(P)=4\sin(P/2)$ and positive quadratic curvature in $p$ when $c<g$. This includes $P=\pi$. At $c=g$ the minimum is uniquely at $p=0$ modulo $2\pi$ and is quartic. In fact (A7)'s curvature formula, continued across the critical point, gives
$$
 \omega''(q_c+u)=-2gu+3g^2u^2/\sqrt{1-g^2}+O(u^3),
                         \qquad q_c=P_c/2 .
$$
Consequently the quadratic coefficient in $\epsilon_P(p)$ at $p=0$ is $-g(P-P_c)+O((P-P_c)^2)$, and the quartic coefficient there tends to $B$.

The proof of (A3) at fixed positive $\chi$ uses only continuity and boundedness of the kinetic multiplier, so remains valid. The proof of (R1)–(R8) uses the lower kinetic threshold, the strict subadditivity (A5) for arbitrary angles, and convergence of the first finitely many two-wall levels to the threshold as $\chi\downarrow0$. This last convergence is uniform on the momentum circle. Indeed on the half-line, in the sine representation the kinetic spectral projection below $d(P)+\varepsilon$ has infinite rank. Approximate a finite orthonormal family there by finitely supported vectors in the length representation and then take $\chi$ small. The bound persists in a neighborhood by continuity. A finite cover gives uniformity. This proves existence with $d(P)$ substituted throughout for $d_P$. At the seam $P=\pi$ use reflection or take representatives converging to $\pi$.

For the comparison (D1) we may replace $3/4,5/4$ by $9/10,11/10$, since the two exponents still sum to two and the second exceeds one. Thus (R3) controls the spin levels to additive $O(h^{9/10})$ and a relative change $O(h^{1/10})$ in the force. This suffices for both (K1) and (K2), since the momentum window parameter has the same limit for either perturbed force. We need only prove the corresponding half-line asymptotics.

## 2. A scaling argument on the full line

Identify half-line vectors unitarily with odd sequences on $\mathbb Z$ by taking their odd extension divided by $\sqrt2$. The kinetic multiplier is unchanged and the potential becomes $\chi |n|$. Use Fourier transform $\widehat v(p)=\sum_n v_n e^{-inp}$ with measure $dp/(2\pi)$ on a period. On the continuum use the same sign and $dk/(2\pi)$.

We give some details on compactness and recovery that apply to both scalings. For a sequence $v$ and length mesh $s$ write $J_s v$ for the step function of value $v_n/\sqrt s$ on each centered cell of width $s$ at $sn$. Norms and oddness are preserved. The potential $\sum s|n||v_n|^2$ differs from $\int |x|\,|J_s v|^2$ by at most $s\|v\|^2$. If the norms and these potentials are bounded and
$$
          \int_{-\pi}^\pi p^2 |\widehat v(p)|^2\,\frac{dp}{2\pi}
                    \le C s^2,                                    \tag{K3}
$$
then the step functions are precompact in $L^2$. Indeed the corresponding linear interpolants have bounded derivative norm and differ by $O(s)$ in $L^2$ by the first-difference bound. Use compactness on bounded intervals and tightness from the potential. On each bounded frequency interval,
$$
        \sqrt s\,\widehat v(sk)\ \longrightarrow\ \widehat u(k)
                              \quad\text{in }L^2
$$
along each convergent subsequence $J_s v\to u$, since the step-function Fourier transform has just the additional factor $\sin(sk/2)/(sk/2)$.

For smooth compactly supported $u$ the samples $v_n=\sqrt s\,u(sn)$ realize the continuum norm and potential by Riemann sums. In the frequency range $|k|\le\pi/s$, $\sqrt s\,\widehat v(sk)$ tends to $\widehat u(k)$ on compact sets and is bounded by $C_l(1+|k|)^{-l}$ for each $l$. This follows by $l$ summations by parts and the bounds on the sampled differences. These statements also hold after extracting the carrier $e^{ip_*n}$ for a sample modulated by that carrier.

## 3. The quartic window

Take $s=\chi^{1/5}$ and $P=P_c+(b+o(1))s^2$. Subtract $\epsilon_P(0)$ and divide by $s^4$, so the potential is $s|n|$. On $[-\pi,\pi]$ the scaled kinetic multiplier $m_s(p)$ obeys
$$
 c_1(p/s)^4-C\le m_s(p)\le C(1+(p/s)^4),\qquad
       m_s(sk)\to Bk^4-g b k^2 .
$$
Indeed use the expansion in §1 near zero and the strict minimum at the critical momentum off that neighborhood. The lower bound absorbs a bounded multiple of $(p/s)^2$ into the fourth power and a constant. Convergence holds locally uniformly in $k$.

Bounded norms and scaled forms therefore give (K3) and bounded potential. Along a convergent subsequence add a constant to the kinetic multiplier to make it nonnegative, restrict first to a fixed bounded range of $k$ and then exhaust the line. The frequency convergence gives the lower kinetic bound, in particular $u\in H^2$. The potential has the corresponding lower bound by truncation. For recovery use the odd smooth samples in §2 and dominated convergence with the fourth-power bound. Such tests are dense in the limiting form domain by cutting off at infinity and symmetric smoothing. The form shifted by a constant is coercive in $H^2$ with the first spatial moment, so has compact embedding. Using min-max on finite-dimensional trial spaces, and for the reverse bound on limits of the first $j$ orthonormal eigenvectors and their linear combinations as in (A8)–(A10), gives precisely (K2).

## 4. Two separate minima

Fix $P>P_c$, put $s=\chi^{1/3}$, subtract $d(P)$ and divide by $s^2$. The kinetic multiplier is now comparable to the squared circular distance from $\{p_0,-p_0\}$ divided by $s^2$, by §1. The scaled potential is again $s|n|$. Choose smooth real cutoffs $\rho_+$ and $\rho_-(p)=\rho_+(-p)$ in $[0,1]$ supported on disjoint small arcs about the minima and equal to one on smaller neighborhoods. Write $v^\pm$ for the resulting Fourier localizations of an odd sequence with bounded norm and scaled form. The remainder $v-v^+-v^-$ has norm $O(s)$ by the kinetic bound. Also $v^-_n=-v^+_{-n}$ exactly.

The demodulated sequence $w_n=e^{-ip_0 n}v^+_n$ satisfies (K3). Its potential stays bounded because the Fourier cutoff is convolution by a rapidly decreasing sequence, and
$\sqrt{s|n|}\le \sqrt{s|n-l|}+\sqrt{s|l|}$.
Thus $J_s w\to u$ strongly in $L^2$ along a subsequence. The other demodulated limit is $-u(-x)$. The limiting norm squared is $2\|u\|^2$ by disjoint frequency supports. For the kinetic lower bound retain both cutoffs, using $\rho_+^2+\rho_-^2\le1$. The argument in §3, now with local multiplier limit $ak^2$, gives at least $2a\|u'\|^2$.

For a bounded continuous compactly supported weight in $x$, the cross term between the two carriers tends to zero. Indeed the demodulated products converge in $L^1$ and the stepwise phases $e^{2ip_0 n}$ tend weakly against $L^1$ to zero. This last assertion follows first on intervals from the bounded geometric sums because $2p_0\notin2\pi\mathbb Z$, then by density. The same holds at $P=\pi$. Apply this to increasing bounded compactly supported truncations of $|x|$ and discard the norm-small remainder for each fixed truncation. This proves the lower potential bound $2\int |x|\,|u|^2$.

For the converse start with arbitrary $u\in C_c^\infty(\mathbb R)$ and take
$$
      v_n=\sqrt s\big(e^{ip_0 n}u(sn)-e^{-ip_0 n}u(-sn)\big).
$$
The sequence is odd. The norm and the potential converge to the two stated values by the same phase cancellation. For the kinetic form the Fourier profiles concentrate on disjoint arcs with arbitrary polynomial decay away from their respective centers by §2. On each arc use the quadratic upper bound and the local multiplier limit. Mixed terms and the complement are $o(1)$ even after division by $s^2$, using that at least one Fourier profile there is $O(s^l)$ for arbitrarily large $l$.

The limiting variational problem therefore has **one unrestricted** full-line function, with the factor two in both form and norm canceling. The compactness and recovery arguments apply to finite families and all their linear combinations, giving convergence of each level by the same min-max proof. The operator $-a\partial_x^2+|x|$ on the line has even and odd sectors. Restricting to the positive half-line gives Neumann and Dirichlet conditions respectively, hence (K1). The extra Neumann levels here do not occur in the single-minimum regime.

## 5. Identifying the quartic constants

For clarity, we prove the connection with the oscillatory equation (93) of [Rutkevich, arXiv v1](https://arxiv.org/pdf/0712.3189v1). At $b=0$, rescale $x=(4B)^{1/5}y$ in (K2). Then
$$
          \Lambda_j(0)=(4B)^{1/5}c_j ,
$$
where $c_j$ are the increasing real roots in (93). In using (92) one must track the dispersion normalization. In physical units (A1) the threshold here is $4\sqrt{1-g^2}$ and $\epsilon_{P_c}^{(4)}(0)=24B=12g^2/\sqrt{1-g^2}$. These follow by differentiation above. The values immediately below (92) in v1 do not give those derivatives of the physical two-wall energy.

In fact for arbitrary real $d$ consider the odd spectral problem of
$$
      \tfrac14\partial_y^4-d\partial_y^2+|y|.
$$
Taking $d=-gb/(4B)^{3/5}$ recovers all the rescaled window constants. On the half-line the conditions are $v(0)=v''(0)=0$. This follows from oddness and local regularity by the distributional equation, which gives four local weak derivatives in $L^2$. Conversely these two conditions allow odd extension without a distributional boundary term.

Write $P_z(t)=t^5/20+d t^3/3+zt$. For real $z$ define
$$
 \begin{split}
    C(z)&=\int_0^\infty \cos(P_z(t))\,dt,\\
    S(z)&=\int_0^\infty\left(\sin(P_z(t))
                      -e^{-t^5/20+d t^3/3-zt}\right)dt .
 \end{split}
$$
These are independent real solutions of $v^{(4)}/4-dv''+zv=0$, tending to zero with every derivative at positive infinity. To see this, integrate $e^{iP_z(t)}$ from zero on the ray at angle $\pi/10$, and subtract its integral on the positive imaginary ray. On the real $z$ axis the result is $C+iS$. Indeed the first ray rotates to the real axis also with factors $t^j$, $j\le2$. On the joining arc of radius $R$ the absolute integrand without the polynomial is bounded by $e^{-cR^5\theta}$ for large $R$ and $0\le\theta\le\pi/10$, at fixed $z$. The second ray gives the subtracted imaginary integral exactly. Differentiating on the rays is legitimate to all orders. The differential equation follows by integrating the total derivative in $t$, with cancellation of the two lower endpoints. The joined contour can bypass the origin on a unit arc in the upper half-plane, which gives exponential decay in positive $z$ including every derivative.

For $z\to-\infty$ the real-axis oscillatory integral grows at most polynomially. Bound the initial part up to a large multiple of $1+|z|^{1/4}$ trivially and integrate by parts on the remainder using $P_z'(t)\gtrsim t^4$. The nonoscillatory integral grows faster than a polynomial already by restricting to $[1,2]$. Also $C$ is not identically zero. Twice $C$ is the Fourier integral on the full real line of the nonzero tempered function $e^{iP_0(t)}$ with positive Fourier sign, as follows by truncation, locally uniform convergence and testing against compactly supported smooth functions. This proves independence.

For any real candidate $c$, the two functions $C(y-c)$ and $S(y-c)$ span the entire space of solutions in the form domain at positive infinity. Indeed a solution in that space with zero value and first derivative at a sufficiently large $R$ must vanish. Test on $[R,\infty)$ by the solution itself, justified by approximation in the form norm by compactly supported clamped tests. The form there after subtracting $c$ is strictly positive by $\|v'\|^2\le\|v\|\|v''\|$ and $y-c\ge R-c$. Thus the space has dimension at most two.

Consequently the exact characteristic equation is
$$
            C(-c)S''(-c)-S(-c)C''(-c)=0.
$$
For $d=0$ the two second derivatives are the negatives of the respective integrals with $t^2$ inserted and the minus before the real exponential in $S$ changed to a plus. This is precisely (93). The eigenvalues are simple. A multiplicity of at least two would give a nonzero real solution with $v(0)=v'(0)=v''(0)=0$. Multiplying its equation on the positive half-line by $v'$ and integrating gives $-\tfrac12\int v^2=0$, since the boundary terms vanish. At $d=0$ positivity of the operator makes all real roots positive, as required.
