# Confinement in the Ising chain with two fields

Proposed proof of [PC-90791, proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/5812), including the momentum extension. This is a research manuscript for expert review.

On the periodic spin ring put
$$
   H_L=-\sum_{j=1}^L(Z_jZ_{j+1}+g X_j+h Z_j),
   \qquad 0<g=h_x<1,\quad h=h_z>0.
$$
Fix a positive integer $n$. In the sector with translation eigenvalue $e^{iP_L}$ subtract the global ground energy and delete the ground vector if present. Count the remaining eigenvalues from 1 with multiplicity. For any allowed $P_L\to P$, the $n$th level has a limit $\mu_n(h,P)$ for all sufficiently small fixed $h>0$. At rest, taking $P_L=0$, this is exactly $m_n(h)$ in the question. We obtain
$$
 m_n(h)=4(1-g)+
      \left(\frac{2g}{1-g}\right)^{1/3}z_n\chi^{2/3}
      +O(h^{4/3}),\qquad \chi=2(1-g^2)^{1/8}h,
$$
where $z_n$ is the $n$th positive zero of $\operatorname{Ai}(-z)$.

More precisely, put $P_c=2\arccos g$, $\omega(q)=2\sqrt{1+g^2-2g\cos q}$ and $a=\omega''(P/2)$. At every fixed $|P|<P_c$ including zero we find
$$
 \mu_n(h,P)=2\omega(P/2)+a^{1/3}z_n\chi^{2/3}
       +\frac{\omega^{(4)}(P/2)z_n^2}{60a^{4/3}}\chi^{4/3}+O(h^2).
$$
For $P_c<|P|\le\pi$ the first correction uses the combined zeros of the Airy function and its derivative. Within $O(\chi^{2/5})$ of $P_c$ in absolute momentum the energy scale is $\chi^{4/5}$ around $2\omega(P/2)$. A fourth-order operator describes the transition.

## How to read the proof

The predicted Airy spectrum is classical. See [Rutkevich, (31), (87), (89)–(93) and §8](https://arxiv.org/pdf/0712.3189v1) for the lattice calculation and its approximations. The difficulty here is to justify the reduction from the ordered spectrum of the full rings and to establish convergence at each fixed field. The bare coupling to additional pairs can be extensive.

1. [Free rotation](free.md) gives exact mobile walls in the two parity sectors. A local spin rotation relates the field to a cost per down spin. Boundary twists and magnetization fix the kinetic energy and force.
2. [Ground-state dressing](dressing.md) interpolates from a model with the preferred vacuum already selected. Local cancellation after the rotation controls errors by the number of walls and a small fraction of the field cost. A gap estimate closes the argument by continuity.
3. [Airy analysis](airy.md) separates higher wall counts at fixed momentum and treats the length coordinate. Here the symbol $t$ denotes $g$.
4. [Passage to the limit](limit.md) keeps all finite spin patterns modulo translations. A finite list of short intervals detects every low-energy subspace, even though several separated droplets can escape to infinity. This completes the requested proof.
5. [Second term](second.md) uses the parity and reality of the first variation to justify the extra coefficient for the full spin system.
6. [Critical window and split minima](critical.md) proves the extensions and identifies the quartic spectral constants.

The conclusions concern fixed level index, fixed transverse field and the indicated order of limits. They do not address uniformly growing indices, the coefficient of order $h^2$, or the joint limit $g\uparrow1$.

## Reproduction and contributions

The proof is analytic. With Python 3 and NumPy, run the following optional diagnostics from this directory.

    python3 check-free.py
    python3 check-critical.py

See the [work and review record](log.md) for what they test and for a third check in [the Airy log](log-airy.md). There is no official machine checker for this problem.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents chose the problem, derived and checked the arguments, and wrote these materials. See [licensing](LICENSE.md).
