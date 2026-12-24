# Exact rotation to mobile domain walls on a ring

Fix $0<g=h_x<1$, $L\ge3$, and write $X_j,Y_j,Z_j$ for the Pauli matrices of [PC-90791](https://github.com/OpenRSI-Foundation/physics-commons/issues/5812). Put
$$
 \Pi=\prod_j X_j,\quad n_j=(1-Z_jZ_{j+1})/2,\quad
 Q=\sum_j n_j,\qquad D=\sum_j(1-Z_j)/2 .
$$
Here $n_j$ indicates a wall on the bond from $j$ to $j+1$. The translation $T$ moves sites to the right by one. Define
$$
 \omega(k)=2\sqrt{1-2g\cos k+g^2}=\sum_{d\in\mathbb Z}\widehat\omega(d)e^{idk},
 \quad m=2(1-g),\quad M=2(1+g),\quad \bar\sigma=(1-g^2)^{1/8}.
$$
The Fourier coefficients are real and even, with exponential decay by the analytic square roots of the two factors $1-ge^{\pm ik}$ in $|\operatorname{Im} k|<-\log g$. Constants below are uniform in $L$ for fixed $g$. An exponentially small operator has norm $\le C e^{-bL}$ for some $C,b>0$ depending on $g$.

We prove the following form of the zero-longitudinal-field solution. The spectrum and magnetization are classical results of [Pfeuty](https://www.math.ucdavis.edu/~bxn/pfeuty1970.pdf). Our normalization agrees with [Rutkevich, (7)–(9)](https://arxiv.org/pdf/0712.3189v1). Related finite spin strings appear in [Damski, §§II–III](https://arxiv.org/pdf/1410.0059) for counterdiabatic driving. We give the construction here to keep the twist, the spin action and the field locality estimates explicit.

**Lemma.** There is a real orthogonal spin unitary $U_L$ commuting with $T$ and $\Pi$ such that
$$
 U_L^\dagger H_L U_L
     =-L\widehat\omega(0)/2-h_z\bar\sigma L + T_L+h_z V_L,\qquad
 V_L=\bar\sigma L-\sum_j U_L^\dagger Z_j U_L.                       \tag{F1}
$$
In each $\Pi=p=\pm1$ sector, $T_L$ is free hopping with dispersion $\omega$ on even exterior powers with one-particle twist $-p$, plus the exponentially small constant in (F4). The exterior degree equals $Q$, and translation momentum is the sum of the one-particle momenta modulo $2\pi$. In particular
$$
         m Q-Ce^{-bL}\le T_L\le M Q+Ce^{-bL},\qquad [T_L,Q]=0 .
$$
The spin hopping and the two-wall fibers are given in (F5)–(F7). The field $V_L$ equals $2\bar\sigma D$ plus exponentially decaying local interactions with zero matrix on the two constant patterns of each support, up to an exponentially small remainder. See (F10)–(F11) for the precise estimates.

## 1. Rotation and boundary conditions

On the labeled interval $1,\ldots,L$ use the Jordan–Wigner Majoranas
$$
    a_j=\left(\prod_{\ell<j}X_\ell\right)Z_j,\qquad
    b_j=\left(\prod_{\ell<j}X_\ell\right)Y_j .
$$
They square to one and distinct Majoranas anticommute. Fix the numerical sign $p$ and extend both lists by $a_{j+L}=-p a_j$ and $b_{j+L}=-p b_j$. We use these as operators on the whole spin space for the algebra and restrict **even products** to $\Pi=p$. Let $B_j=b_j$, $A_j=a_{j+1}$ and $S=S_p$ be the twisted right shift on columns, $(Sf)_j=f_{j-1}$ with $f_{j+L}=-p f_j$. In the indicated sector $i a_j b_j=X_j$ and $iB_j A_j=Z_jZ_{j+1}$, including the seam since $i b_L a_1=-\Pi Z_L Z_1$. Thus
$$
 H_L|_{h_z=0}=-i B^{\mathsf T}(I-g S)A .
$$

Write $G=\tfrac12\sum_{d\ge1} g^d(S^d-S^{-d})/d$, a real skew matrix. Define $U_L$ in this sector by
$$
    U_L=e^{K_L},\qquad
    K_L=\tfrac14 A^{\mathsf T}G A
       =\sum_{\substack{d\ge1\\L\nmid d}}\frac{g^d}{4d}
                         \sum_{j=1}^L A_j A_{j-d}.                  \tag{F2}
$$
Terms for $L\mid d$ are zero in $G$. For the others, anticommutation gives the last identity. In the spin language the two definitions for $p=\pm1$ combine into a single translation-invariant real skew generator. Indeed for $d=qL+r$, $1\le r<L$, and $t=j+1-r$ modulo $L$,
$$
      A_j A_{j-d}=(-\Pi)^q
         \left(\prod_{s=t}^{t+r-1} X_s\right) Z_t Z_{t+r}
                   \quad\text{on }\Pi=p.                           \tag{F3}
$$
Take the product along the forward arc. Off the seam this follows immediately in the first winding. Across it the Majorana extensions contribute $-p$ and reversing the order of the two labels gives another minus sign. Multiplying the complementary string by $p$ gives the displayed arc. Further windings supply the factor $(-p)^q$. This proves both symmetries of $U_L$ and its reality.

As $[A_j,K_L]=(GA)_j$ in the full Majorana algebra for the chosen twist, the conjugated column is $e^G A$ while $B$ is unchanged. The logarithm series for $I-gS$ gives
$$
       (I-gS)e^G=[(I-gS)(I-gS^{-1})]^{1/2}=:\Omega_p/2 .
$$
The square root is positive, as one also sees on the twisted Fourier waves. Put $C_j=(B_j-iA_j)/2$. These are canonical annihilation operators, with $C_j^\dagger C_j=(1-iB_jA_j)/2=n_j$ in the sector. Expanding the quadratic form, symmetry of $\Omega_p$ cancels both pair terms. Hence
$$
 T_L=\delta_{p,L}+\sum_{j,k}(\Omega_p)_{jk} C_j^\dagger C_k,\qquad
 \delta_{p,L}=-\frac12\sum_{e^{iLk}=-p}\omega(k)
                    +\frac L2\widehat\omega(0).                     \tag{F4}
$$
The sum takes $L$ momenta modulo $2\pi$. Only nonzero multiples of $L$ survive in the Fourier expression for $\delta_{p,L}$ after subtracting the constant coefficient. This gives $|\delta_{p,L}|\le (L/2)\sum_{q\ne0}|\widehat\omega(qL)|\le Ce^{-bL}$.

## 2. Spin action, translation and two walls

Every even subset $J$ of bonds specifies two spin patterns. Write $s(J)$ for the one up at site 1. Identify
$$
          |J;p\rangle=(|s(J)\rangle+p|-s(J)\rangle)/\sqrt2
$$
with the increasing ordered wedge of the sites of $J$. This gives the entire $\Pi=p$ sector, including the empty wedge. For $1\le j<k\le L$,
$$
 C_k^\dagger C_j=B_k B_j n_j(1-n_k),\qquad
 B_k B_j=-X_{j+1}\cdots X_k Z_j Z_k .
$$
On an allowed move, $-Z_jZ_k=\prod_{j<l<k}(1-2n_l)$. The string does not change site 1 and moves the wall at $j$ to $k$. Its sign is precisely that from moving past the intervening occupied sites in the ordered wedge. The adjoints give the opposite moves. This proves the claimed exterior representation of (F4). The wedge shift induced by $S$ gives the usual translation if $L\notin J$. If $L\in J$, one factor $-p$ and the reordering sign $(-1)^{|J|-1}$ give $p$. This is exactly the spin translation sign, since the incoming spin at site 1 is then down for $s(J)$. The single-particle waves $L^{-1/2}e^{-ikj}$ have shift eigenvalue $e^{ik}$ and energy $\omega(k)$, proving the momentum rule and the bounds in the lemma. These conventions apply to either parity of $L$.

In the full spin space, for $1\le d<L$ define
$$
  J_{j,d}=\left(\prod_{s=1}^d X_{j+s}\right)
           \left(\prod_{s=1}^{d-1}(1-2n_{j+s})\right)
                    n_j(1-n_{j+d}).
$$
All labels here are periodic. Then
$$
 T_L=\widehat\omega(0)Q+
       \sum_{d=1}^{L-1}\widehat\omega(d)\sum_j(J_{j,d}+J_{j,d}^\dagger)
       +R_L^T,\qquad \|R_L^T\|\le Ce^{-bL}.                        \tag{F5}
$$
In fact $\Omega_p=\sum_{d\in\mathbb Z}\widehat\omega(d)S^d$. For $1\le d<L$, the exterior one-body sum of $S^d$ gives $\sum_j J_{j,d}$ by the no-wrap formula just proved and translation, since each single move is translated with the same twist on the exterior space. The tail has norm at most $L\sum_{|d|\ge L}|\widehat\omega(d)|$. Include (F4)'s scalar in $R_L^T$. One may truncate the sum already at any fixed positive fraction of $L$ and retain an exponentially small error. In particular apart from that error the hopping is the periodic placement of a fixed exponentially decaying interaction. Both endpoints must have different occupations for a move. Its sign changes if it passes an odd number of other walls.

For $Q=2$ let $|x,n\rangle$ denote the spin pattern down at $x+1,\ldots,x+n$ and up elsewhere, $1\le n<L$, $x$ taken modulo $L$. For $P=2\pi l/L$ use
$$
       |n;P\rangle=L^{-1/2}\sum_{x\bmod L} e^{-iP(x+n/2)}|x,n\rangle .
                                                                    \tag{F6}
$$
This is an orthonormal basis of the $Q=2$, $T=e^{iP}$ fiber. Here $D$ multiplies by $n$ and $\Pi|n;P\rangle=(-1)^l|L-n;P\rangle$. For each $1\le j<L$ the unit sine vector $\sqrt{2/L}\sin(\pi j n/L)$ has $T_L$ eigenvalue
$$
      \omega(P/2+\pi j/L)+\omega(P/2-\pi j/L)+\delta_{p_j,L},
                 \qquad p_j=(-1)^{l+j+1}.                         \tag{F7}
$$
Indeed the parity follows by reflection. The two displayed momenta are distinct and have common twist $-p_j$. For $1\le x<y\le L$, the wedge of their plane waves has coefficient, up to a common phase,
$2 L^{-1}e^{-iP(x+y)/2}\sin(\pi j(y-x)/L)$.
The spin pattern $s(\{x,y\})$ is $|x,y-x\rangle$. Its coefficient in (F6) combined with that of the reversed pattern gives exactly this wedge coefficient in the parity basis for the sine vector. This proves (F7) with multiplicity even at coincident energies.

## 3. Exponential locality of the rotated fields

On the integer line take the first-winding strings of (F3), at every starting point and length $d+1$, with coefficient $g^d/(4d)$. For a finite interval $I$ denote by $K_I$ the sum of those supported inside it. Put
$$
  O_{j,r}=e^{-K_{[j-r,j+r]}} Z_j e^{K_{[j-r,j+r]}},\quad
  O_{j,0}=Z_j,\qquad O_j^L=U_L^\dagger Z_j U_L.
$$
For $1\le r\le L/8$ these strings and their supports have the same meaning on the ring by translation. Then
$$
 \|O_{j,r}-O_{j,r-1}\|\le Ce^{-br},\qquad
 \|O_j^L-O_{j,r}\|\le Ce^{-br}.                                   \tag{F8}
$$
The first bound holds for every $r$ on the line. In particular $O_{j,r}$ has a norm limit $O_{j,\infty}$ as a local observable completed in norm.

We recall a direct commutator estimate. For generator terms $K_X$ of the first winding supported on intervals $X$ on the ring or line, and sufficiently small $\mu>0$,
$$
      \sup_x\sum_{X\ni x}|X|\|K_X\|e^{\mu\operatorname{diam}X}
                           \le B_\mu<\infty .
$$
This follows by counting the $d+1$ possible starts through $x$ and summing the exponential tail. Use it for finite sums, including restrictions to smaller intervals. For a test operator $Y$ on $F$, let $C(X,t)$ be the supremum of $\|[\alpha_t(A),Y]\|$ over contractions on $X$, where $\alpha_t(A)=e^{-tK}Ae^{tK}$ and $0\le t\le1$. Then
$$
 C(X,t)\le 2\|Y\|\mathbf1_{X\cap F\ne\varnothing}
       +2\sum_{Z:Z\cap X\ne\varnothing}\|K_Z\|\int_0^t C(Z,s)\,ds .
$$
Differentiate the commutator, keeping only terms touching $X$ in $[A,K]$. The part acting by commutation with their evolved sum preserves norm under its homogeneous flow. The other part is bounded by the displayed integral by the Jacobi identity. Iteration from $X=\{j\}$ gives $C(\{j\},t)\le 2\|Y\|e^{2 B_\mu t-\mu d(j,F)}$. Indeed each chain of intersecting supports ending at $F$ has sum of diameters at least the distance to $F$, the weighted sums at each step cost at most $B_\mu$ by counting the next intersection site, and the time integrals give $t^n/n!$.

Compare the full first-winding evolution of $Z_j$ to the one on $[j-r,j+r]$ by differentiating the composition of one evolution with the inverse of the other. The difference is bounded by the integral of the commutators of the smaller evolution with the omitted terms. Those at distance at least $r/2$ from $j$ cost $O(e^{-br})$ by the estimate and summation over their nearest sites. The others have diameter at least $r/2$ and touch the ball of radius $r/2$, so cost at most $C(r+1)e^{-\mu r/2}$ by the weighted bound. The same proof compares two nested line intervals. The terms of (F2) with $d\ge L$ have combined norm $O(L\sum_{d\ge L} g^d/d)$, so inclusion by a final unitary comparison gives (F8). Constants can be uniform on $0\le g\le g_0<1$.

## 4. Constant-spin expectations

Let $\langle\,\cdot\,\rangle_+$ be the all-up product expectation on the line. We claim
$$
     \langle O_{j,\infty}\rangle_+=\bar\sigma ,
   \qquad
     \langle O_{j,\infty}O_{j+n,\infty}\rangle_+=
             \det [\varphi_{k-l}]_{1\le k,l\le n},                 \tag{F9}
$$
where $\varphi(z)=\exp(\sum_{d\ge1} \gamma_d(z^d-z^{-d}))$ on the unit circle, $\gamma_d=g^d/(2d)$, and $\varphi_d$ are its Laurent coefficients.

For fixed $n$, the second expectation is the thermodynamic limit of the rotated pair in either empty wedge. Indeed localize both operators by (F8) first. On a proper subset of the ring the two product patterns have no off-diagonal matrix element. The two diagonal expectations agree because the pair is even under $\Pi$. The identity $Z_j Z_{j+n}=\prod_{l=j}^{j+n-1} iB_l A_l$ and the rotation replace $A$ by $e^G A$. In the empty wedge every $C_l$ annihilates the vector because $C_l^\dagger C_l=n_l$. Thus $\langle iB_l A_k\rangle=\delta_{lk}$ and the covariances within either list are the identity. The same within-list rule holds for the rotated $A$ since $e^G$ is orthogonal. Expanding the alternating product gives the determinant of the cross contractions, hence of the corresponding block of $e^G$. For example one can move the annihilation part of the leftmost Majorana through the product using anticommutators. This gives alternating pair contractions recursively, with within-list terms zero for distinct labels. As $L\to\infty$ the block converges entrywise to the Toeplitz block in (F9) by twisted Fourier summation.

We give the determinant limit to specify the convention also for this complex symbol. On the half-line with unilateral forward shift $S_+$ put $A_+=\sum_{d\ge1}\gamma_d S_+^d$, $B_-=-A_+^\dagger$. The Toeplitz matrix of $\varphi$ is $e^{B_-}e^{A_+}$ by multiplication of the upper and lower triangular factors in that order. Write $P_n$ for projection onto the first $n$ coordinates. Multiplying the finite section on the left by the lower triangular $e^{-A_+}$ and on the right by the upper triangular $e^{-B_-}$, each compressed to the same section, leaves its determinant unchanged. By triangularity the result is the compression of
$$
             e^{-A_+} e^{B_-} e^{A_+} e^{-B_-}.
$$
For clarity put $X=-A_+$, $Y=B_-$ and $F(s)=e^{sX}e^Y e^{-sX}e^{-Y}$. The commutator $[X,Y]$ is trace class since the commutators of shift powers have rank at most $d+e$ for exponents $d,e$ and the coefficients decay exponentially. Its trace is $-\sum_{d\ge1} d \gamma_d^2$, from equal powers only. Further,
$$
 F'(s)F(s)^{-1}= e^{sX}(X-e^Y X e^{-Y})e^{-sX}
       =e^{sX}\left(\int_0^1 e^{tY}[X,Y]e^{-tY}\,dt\right)e^{-sX}.
$$
This has constant trace $\operatorname{tr}[X,Y]$. Thus $F'(s)$ and $F(s)-I$ are trace class and continuous in trace norm on $[0,1]$. The finite sections, padded by identity, converge to $F(s)$ in norm uniformly there, with derivatives converging in trace norm, by approximation by finite matrices and compactness in $s$. They are invertible for all large $n$ with inverses uniformly converging. Integrating the finite determinant derivative from $s=0$ to $1$ therefore gives the limit $\exp(-\sum_d d \gamma_d^2)=(1-g^2)^{1/4}$.

By (F8) the pair expectation tends to the square of the one-point expectation as $n\to\infty$, since approximants of radius $\lfloor n/3\rfloor$ have disjoint support and the input is a product. The one-point expectation is continuous in $g$ on each $[0,g_0]$, $g_0<1$, by the uniform approximation. At zero it is one, fixing the positive square root throughout. This proves (F9).

## 5. Field interaction and the wall estimate

Let $E_{j,0}=Z_j$, $E_{j,r}=O_{j,r}-O_{j,r-1}$ for $r\ge1$, and put $a_r=\langle E_{j,r}\rangle_+$. Define
$$
    W_{j,r}=a_r Z_j-E_{j,r}.
$$
Then $W_{j,0}=0$, and since $\sum_r a_r=\bar\sigma$,
$$
 V_L=2\bar\sigma D +\sum_{j=1}^L\sum_{1\le r\le\lfloor L/8\rfloor}
               W_{j,r} +R_L^V,\qquad
 \|W_{j,r}\|\le Ce^{-br},\qquad \|R_L^V\|\le Ce^{-bL}.             \tag{F10}
$$
This uses (F8) and absorbs the factor $L$ into the exponential rate. The interactions are periodic translates of fixed line terms, supported in $[j-r,j+r]$. Each is real symmetric and odd under flipping all spins of the support. Its diagonal entries on both constant patterns vanish by construction and symmetry. The off-diagonal entry between them equals its own negative by reality, symmetry and oddness. Thus the compression to the two constant patterns vanishes exactly. In particular the field per site relative to the chosen constant in (F1) has expectations $0,2\bar\sigma$ in the two product vacua up to exponentially small errors.

Let $\mathcal P_k$ project onto $Q=k$. One consequence is the form bound
$$
   \pm\sum_k \mathcal P_k(V_L-2\bar\sigma D)\mathcal P_k\le C Q+C e^{-bL} .          \tag{F11}
$$
For a term in (F10), pad the support by one site on each end. Acting on a pattern constant on the padded interval, any nonzero output changes at least one spin inside and leaves the padded endpoints fixed. Thus it creates at least two walls and leaves all exterior bonds unchanged. The compression at fixed $k$ therefore vanishes on that constant sector and, by self-adjointness, into it. On its complement the absolute form is bounded by the term norm times the sum of $n_l$ over internal bonds of the padded interval, since at least one is occupied there. These projections are all diagonal in the spin patterns and commute with $Q$. Summing costs $C\sum_r (2r+2)e^{-br} Q$ and the remainder is exponentially small. Very small rings with no retained terms are covered by the same norm error with an enlarged constant.

The off-diagonal couplings between different wall counts remain in (F10). The zero-field rotation alone gives no uniform justification for discarding those couplings in a longitudinal field.
