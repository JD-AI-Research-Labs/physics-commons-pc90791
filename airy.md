# Two-kink kinetic thresholds and the Airy limit

This part of the proof for [PC-90791](https://github.com/OpenRSI-Foundation/physics-commons/issues/5812) concerns the relative-coordinate operator with the exact free dispersion and linear potential. The physical prediction is [S. B. Rutkevich, Eqs. (9), (31)–(32) and (87)](https://arxiv.org/pdf/0712.3189v1). The argument below proves a spectral limit for this operator. Justifying its use in the interacting spin spectrum requires the separate many-body comparison.

Write $t=h_x\in(0,1)$, $\bar\sigma=(1-t^2)^{1/8}$ and $\chi=2h_z\bar\sigma$. For momentum $P\in(-2\arccos t,2\arccos t)$ put
$$
 \begin{split}
 \omega(q)&=2\sqrt{1+t^2-2t\cos q},\\
 \epsilon_P(p)&=\omega(P/2+p)+\omega(P/2-p),\\
 d_P&=2\omega(P/2),\qquad a_P=\omega''(P/2)>0 .
 \end{split}                                                       \tag{A1}
$$
Momentum addition is taken modulo $2\pi$. For $n\ge1$ let $N$ denote multiplication by the relative coordinate $n$. On $\ell^2(\{1,2,\ldots\})$ let $D_P$ be the sine transform multiplier $\epsilon_P(p)$, $0<p<\pi$, using the orthonormal basis $\sqrt{2/\pi}\sin(np)$. This implements the odd extension at zero. On $1\le n<L$, let $D_{P,L}$ have the same multiplier at $p_m=\pi m/L$, $1\le m<L$, in the orthonormal basis $\sqrt{2/L}\sin(np_m)$. These are the two Dirichlet ends $0,L$ of the relative coordinate. We write
$$
  \eta_j(\chi,P)=\lambda_j(D_P+\chi N),\qquad
  \eta_{j,L}(\chi,P)=\lambda_j(D_{P,L}+\chi N),                     \tag{A2}
$$
starting these **relative** eigenvalue indices at $j=1$ and counting multiplicities. The infinite operator is self-adjoint on the domain of $N$ and has compact resolvent for $\chi>0$ by bounded perturbation of a diagonal operator.

**Claims.** For every fixed $j\ge1$ and each fixed $\chi>0$,
$$
      P_L\to P \quad\Longrightarrow\quad
      \lim_{L\to\infty}\eta_{j,L}(\chi,P_L)=\eta_j(\chi,P).          \tag{A3}
$$
As $\chi\downarrow0$,
$$
       \eta_j(\chi,P)=d_P+\chi^{2/3}a_P^{1/3}z_j+o(\chi^{2/3}),
            \qquad \operatorname{Ai}(-z_j)=0,\quad
                       0<z_1<z_2<\cdots .                          \tag{A4}
$$
The error is uniform on every compact subinterval of the displayed momentum interval. The same expansion holds for $\eta_{j,L}(\chi,P_L)$ with $P_L$ used on the right, if $\chi\downarrow0$ and $L\chi^{1/3}\to\infty$. In particular no rate of $P_L\to P$ is needed for (A3). In the joint limit it is important to subtract the threshold at the actual momentum.

Both statements allow an additional finite-ring self-adjoint correction of norm $O(e^{-cL})$ for any fixed $c>0$, by min-max. The same limits also apply to the finite-section compression of $D_P$ to $1\le n<L$ in place of $D_{P,L}$. We give the gap to higher free sectors in §1 and the proof of (A3)–(A4) in §§2–3. The last section gives a refinement for the isolated half-line model only.

## 1. Kinetic thresholds

Let $\kappa=1-t>0$ and $b_q=2\sqrt t\,|\sin(q/2)|$. Then $b_{u+v}\le b_u+b_v$. The triangle inequality in $\mathbb R^2$ gives
$$
 \begin{split}
 \omega(u)+\omega(v)-\omega(u+v)
    &\ge 2\left(\sqrt{4\kappa^2+(b_u+b_v)^2}
                         -\sqrt{\kappa^2+(b_u+b_v)^2}\right)\\
    &\ge \delta_t:=2\left(\sqrt{4\kappa^2+16t}-\sqrt{\kappa^2+16t}\right)>0 .
 \end{split}                                                       \tag{A5}
$$
In the last line the difference decreases with the nonnegative sum $b_u+b_v\le4\sqrt t$. Iterating the inequality until two momenta remain proves for any $k\ge2$,
$$
        \sum_{i=1}^k\omega(q_i)
           \ \ge\ \min_p\epsilon_P(p)+(k-2)\delta_t,
                  \qquad \sum_i q_i=P\pmod{2\pi}.                  \tag{A6}
$$
The merged momenta are just real angles. They need satisfy neither finite-ring quantization nor Pauli exclusion to use this lower bound. In particular four or more free kinks have a fixed strictly positive separation from the two-kink minimum at the same momentum, even when other momentum sectors overlap in energy.

To find the minimum set $c=\cos(P/2)>t$, $g=1+t^2-2tc>0$, $A=g+2tc(1-\cos p)$ and $B=2t\sin(P/2)\sin p$. Then $A\pm B\ge(1-t)^2$ and
$$
               \epsilon_P(p)^2/8=A+\sqrt{A^2-B^2}.
$$
At $p=0$ this equals $2g$. For $0<p\le\pi$ it is strictly larger if $A\ge2g$. In the other case use
$$
 \begin{split}
 A^2-B^2-(2g-A)^2
    &=4t(1-\cos p)\big[2gc-t(1-c^2)(1+\cos p)\big]\\
    &\ge 8t(1-\cos p)(c-t)(1-tc)>0 .
 \end{split}
$$
Thus the minimum is uniquely at $p=0$ modulo $2\pi$ and is $d_P$. Also
$$
                   a_P=\frac{2t(c-t)(1-tc)}{g^{3/2}}>0 .
$$
For $\mu(p)=2-2\cos p$, on compact momentum intervals as above,
$$
 c_1\mu(p)\le \epsilon_P(p)-d_P\le c_2\mu(p),\qquad
 |\epsilon_P(p)-d_P-a_P\mu(p)|\le C\mu(p)^2 .                       \tag{A7}
$$
Indeed at zero use the even Taylor expansion and $a_P>0$, then compactness away from zero. These estimates include $P=0$.

## 2. First limit at fixed field

Let $B_0$ denote the positive discrete Dirichlet Laplacian $2u_n-u_{n-1}-u_{n+1}$, with $u_0=0$ and also $u_L=0$ for the finite interval. It is the multiplier $\mu(p)$ in the corresponding sine basis. Thus
$$
 D_P=F_P(B_0),\qquad F_P(x)=\epsilon_P(\arccos(1-x/2)),\quad 0\le x\le4,
$$
and similarly on the finite interval. For every fixed finitely supported $v$ and $P_L\to P$, $D_{P_L,L}v\to D_Pv$ in norm after zero extension. Indeed $F_{P_L}\to F_P$ uniformly, and for a polynomial in $B_0$ the two actions coincide for sufficiently large $L$. Uniform polynomial approximation proves the assertion. This convergence also holds for the finite-section compression.

Finite-support vectors form a form core since $D_P$ is bounded, so the upper eigenvalue bound in (A3) follows by min-max on finite-dimensional trial subspaces. For the lower bound take the first $j$ orthonormal eigenvectors along a subsequence realizing the lower limit. Their kinetic operators are nonnegative, so the upper bound controls $\sum n|u_n|^2$ uniformly for these vectors at fixed $\chi$. This makes the zero extensions precompact in $\ell^2$ by the tail estimate. Extract orthonormal limits, also extracting limits of the eigenvalues. Testing the eigenvalue equations on finite-support vectors gives the limiting equations by the norm convergence just proved. The limits belong to the operator domain because $\chi Nu$ now equals an $\ell^2$ vector coordinatewise. We obtain $j$ orthonormal eigenvectors with eigenvalues no greater than the lower limit, proving (A3).

## 3. Airy scaling by compactness of the forms

Set $s=\chi^{1/3}$. We prove (A4) along any sequence $s\downarrow0$, $P_s\to P$ in the allowed interval, either on the half-line or on intervals with $sL\to\infty$. Use $K_s$ for the kinetic operator minus $d_{P_s}$. After subtracting the threshold and dividing by $s^2$, the form is
$$
        \mathfrak q_s(u)=s^{-2}\langle u,K_su\rangle
                             +s\sum_{n\ge1} n |u_n|^2 .             \tag{A8}
$$
Identify a vector with its piecewise linear interpolation $J_su$ taking values $u_n/\sqrt s$ at $sn$, with $u_0=0$ and zero extension beyond the interval. Then, with the sum over edges starting at zero,
$$
 \begin{split}
 \|(J_su)'\|_2^2&=s^{-2}\sum_{n\ge0}|u_{n+1}-u_n|^2,\\
 \|J_su\|_2^2&=\|u\|^2-\tfrac16\sum_{n\ge0}|u_{n+1}-u_n|^2,\\
 \int_0^\infty x|J_su(x)|^2\,dx&\le s\sum_{n\ge1}n|u_n|^2 .
 \end{split}                                                       \tag{A9}
$$
The first two identities follow by integrating on each interval. For the third, bound the squared modulus by its linear interpolation by convexity. The hat at $sn$ has integral $s$ and center of mass $sn$. The edge sum is the Laplacian form, so (A7) bounds the derivative in (A9) by the scaled kinetic form, up to a constant. For a finite-section compression use the same zero extension in the half-line form.

A bounded sequence of norms and forms in (A8) thus gives a subsequence with $J_su_s\to u$ strongly in $L^2(0,\infty)$ and weakly in $H^1_0(0,\infty)$. This uses compactness on bounded intervals and the first moment bound for tightness. The norms are preserved in the limit by (A9), and inner products by polarization. The limiting potential energy is bounded by the lower limit of the potential terms by truncating the weight $x$.

Here is the kinetic lower bound with its exact coefficient. For $v\in C_c^\infty(0,\infty)$ let $v_{s,n}=\sqrt s\,v(sn)$. Taylor expansion on its fixed compact support gives
$$
         \|B_0^2 v_s\|=O(s^4),\qquad J_s v_s\to v
                                           \text{ strongly in }H^1.
$$
The same estimates hold on the finite intervals since the support lies strictly inside them on this scale. The multiplier bound (A7) yields $\|(K_s-a_{P_s}B_0)v_s\|\le C s^4$, also for a finite-section compression by projecting the half-line estimate. Thus (A9) and weak convergence imply
$$
           s^{-2}\langle u_s,K_s v_s\rangle\longrightarrow
                         a_P\langle u',v'\rangle .
$$
The same calculation with $u_s=v_s$ gives convergence of the trial kinetic energy. By nonnegativity on $u_s-v_s$,
$$
 \liminf_{s\downarrow0}s^{-2}\langle u_s,K_su_s\rangle
   \ \ge\ a_P\big(2\operatorname{Re}\langle u',v'\rangle-\|v'\|^2\big).
$$
Taking the supremum over $v$ gives $a_P\|u'\|^2$ by density. This avoids applying a small-momentum approximation to uncontrolled frequencies of $u_s$.

Consequently the limiting form is
$$
 \mathfrak q(u)=a_P\int_0^\infty |u'|^2\,dx+
                       \int_0^\infty x|u|^2\,dx,
 \qquad u\in H^1_0(0,\infty),\quad \sqrt x\,u\in L^2 .               \tag{A10}
$$
Indeed the lower bound holds for every convergent subsequence as above. The sampled smooth tests give equality in the limit by Riemann sums and the trial kinetic calculation. These tests are form dense by first cutting off at infinity and then using $H^1_0$ approximation on a bounded interval. The limiting form has compact embedding by the same first moment argument. For each fixed $j$, min-max on sampled finite-dimensional trial spaces gives the upper limit for the $j$-th scaled eigenvalue. For the reverse inequality take the first $j$ orthonormal eigenvectors along a subsequence realizing its lower limit. The bounded forms and (A9) give $j$ orthonormal limits. For every fixed linear combination the lower bound on both terms gives limiting Rayleigh quotient no larger than the subsequential lower limit. Apply min-max to their span. This proves eigenvalue convergence counting multiplicities.

The decaying solution of $-a_P u''+xu=\lambda u$ is a multiple of $\operatorname{Ai}((x-\lambda)/a_P^{1/3})$. The other independent solution grows at infinity. See NIST DLMF [§9.2](https://dlmf.nist.gov/9.2), [§9.7](https://dlmf.nist.gov/9.7) and [§9.9](https://dlmf.nist.gov/9.9). The trace at zero vanishes by the odd extension. Thus the spectrum of (A10) is the sequence of simple eigenvalues $a_P^{1/3}z_j$ in increasing order. This proves (A4), uniformly on compact momentum subintervals by subsequence extraction. In particular, at zero momentum,
$$
 \eta_j(2h_z\bar\sigma,0)
 =4(1-h_x)+(2\bar\sigma)^{2/3}
                \left(\frac{2h_x}{1-h_x}\right)^{1/3} z_j h_z^{2/3}
                +o(h_z^{2/3}).
$$

## 4. Refinement for the isolated half-line operator

For this operator alone one can sharpen (A4) to
$$
 \eta_j(\chi,P)=d_P+a_P^{1/3}z_j\chi^{2/3}
          +\frac{\omega^{(4)}(P/2)\,z_j^2}{60a_P^{4/3}}\chi^{4/3}
          +O(\chi^2).                                              \tag{A11}
$$
The error is uniform on the same compact momentum sets. This coefficient concerns the kinetic approximation with the exactly linear potential. The effect of the remaining spin interactions is analyzed separately in [second.md](second.md).

Write $a=a_P$, $b=\omega^{(4)}(P/2)/12$, $\lambda=a^{1/3}z_j$. Near zero $\epsilon_P(p)-d_P=ap^2+bp^4+O(p^6)$. Hence the half-line kinetic difference $K=D_P-d_P$ satisfies
$$
       K=aB_0+(b+a/12)B_0^2+E,\qquad
       |E|\le C B_0^3
$$
by the scalar multiplier bound, extended away from zero by compactness. Take $f$ a normalized real eigenfunction of (A10) of eigenvalue $\lambda$, and write $v_n=\sqrt{s}\,f(sn)$. All derivatives decay rapidly by the Airy equation and its asymptotics. Taylor's formula at $sn$, $n\ge1$, gives in $\ell^2$
$$
    B_0v=-s^2[f'']_s-\tfrac1{12}s^4[f^{(4)}]_s+O(s^6),
           \qquad [g]_{s,n}=\sqrt s\,g(sn).
$$
There is no negative sample in this formula. At the endpoint $f(0)=f''(0)=0$ by the differential equation, so applying $B_0$ to the first term using the same leading approximation is valid also at $n=1$. Since $B_0$ is bounded this gives $\|B_0^2v\|=O(s^4)$. In particular $|\langle v,Ev\rangle|\le C\|B_0v\|\|B_0^2v\|=O(s^6)$. The Taylor estimates in norm follow by bounding the pointwise remainders by the indicated powers times $\sqrt{s}$ and a common rapidly decreasing majorant, uniformly for $a$ on compact subsets of $(0,\infty)$.

It follows from (A7) and the eigenfunction equation that
$$
          \|(K+s^3N-s^2\lambda)v\|=O(s^4).
$$
For the expectation, $\|B_0v\|^2=s^4\|f''\|_2^2+O(s^6)$ and $\langle v,[f^{(4)}]_s\rangle=\|f''\|_2^2+O(s^2)$ by two integrations by parts and the trapezoidal rule. The endpoint products vanish and the second derivatives of the integrands are integrable, giving trapezoidal error $O(s^2)$ by the interval Taylor remainder. Likewise $\|v\|^2=1+O(s^2)$. Thus
$$
     \frac{\langle v,(K+s^3N)v\rangle}{\|v\|^2}
                   =s^2\lambda+b s^4\|f''\|_2^2+O(s^6).
$$
By (A4) all eigenvalues except the $j$-th lie at least $c s^2$ away from $s^2\lambda$, and the $j$-th differs from it by $o(s^2)$. Expanding the normalized trial vector in the eigenbasis, the sum of squared deviations from $s^2\lambda$ weighted by squared coefficients is $O(s^8)$. For every other eigenvalue its distance to the $j$-th is at most twice its distance to $s^2\lambda$. Dividing the squared deviation bound by the gap therefore bounds the difference between the Rayleigh quotient and the $j$-th eigenvalue by $O(s^6)$.

Finally $\|f''\|_2^2=a^{-4/3}z_j^2/5$. To check this, scale to the normalized solution $u$ of $-u''+yu=z_j u$, $u(0)=0$. Write $M_k=\int y^k u^2\,dy$ on the half-line. Multiplying by $y^{k-1}u$ and by $y^k u'$ for $k=1,2$ and integrating by parts gives respectively
$$
     \int y^{k-1}|u'|^2=z_j M_{k-1}-M_k,\qquad
     k\int y^{k-1}|u'|^2=(k+1)M_k-kz_jM_{k-1}.
$$
Thus $M_1=2z_j/3$, $M_2=8z_j^2/15$, and $\int |u''|^2=\int(y-z_j)^2u^2=z_j^2/5$. Rescaling proves the formula and (A11).
