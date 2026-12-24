# Work log for the two-kink spectral estimate of PC-90791

24 December 2026, UTC.

* 15:22. Rechecked the participation instructions, current catalog and full proposal #5812, including its limit order, validation criteria and momentum extension. The catalog entry PC-090791 is open, expert-verified, without a machine checker. The GitHub search for 90791 returned only the proposal, and the catalog had no solution. Read the relevant parts of Rutkevich, especially Eqs. (9), (31)–(34), (87) and the concluding discussion. The two-particle calculation is a required ingredient and is insufficient without separate many-body control.
* 15:23. Agreed on the ring sine basis and total-momentum convention with the free-chain calculation. The dispersion admits a uniform strict subadditivity estimate by the Euclidean triangle inequality on a two-component vector. Its doubled version has a unique Morse minimum on the momentum interval of the problem. A variational lower bound by testing with sampled smooth functions should avoid any unproved Taylor expansion on the high-momentum part of a low-energy vector. The odd extension of a sampled Airy wave has sufficient regularity to bound the next correction in the isolated model. Checked the Airy-function references in NIST DLMF §§9.2, 9.7 and 9.9.
* 15:24–15:26. Wrote airy.md. The proof first fixes the field and obtains compactness in the unscaled relative coordinate. In the Airy scaling, piecewise linear interpolation and positivity tested against compactly supported smooth samples give the exact kinetic lower bound. Endpoint cancellation $f(0)=f''(0)=0$ controls the sampled Airy quasimode and gives (A11) for the isolated half-line model. The separate [spin calculation](second.md) was added later.
* 15:26. Audited (A1)–(A11) against the full momentum interval in #5812 and the sine representation (F7) of the free calculation. Rechecked wrapping of total momentum, the uniform subadditivity gap and positivity of the Hessian, strong convergence at fixed field, normalized interpolation at both endpoints, the dual kinetic lower bound, order of limits, uniformity on compact parameter sets, and the Airy moment and fourth-derivative signs. No issue found. The physical restriction to the free two-kink block and linear potential remains to be justified separately.

## Supplementary numerical check

The following Python code with NumPy diagonalizes the finite relative-coordinate sine matrices. Here $P$ is a real parameter of that operator. Some values are not quantized ring momenta. This check is independent of the spin reduction. For each pair of parameters it prints the coefficient predicted by (A11) for levels 1–3 and then the estimates obtained by subtracting the threshold and first Airy term and dividing by $\chi^{4/3}$. The cutoff distance in Airy units grows logarithmically in the displayed sequence. I initially used a fixed cutoff for exploration. The first-level estimates at $h_x=0.5$, $P=0$ were $-0.50219,-0.50507,-0.50589$ against $-0.50621$, and at $P=1.5$ they were $0.99242,1.00383,1.00710$ against $1.00837$. Convergence was slower at $h_x=0.8$, $P=0.35$, with the third estimate for the third level $10.7491$ against $11.1198$. These are floating-point diagnostics without certified error bounds.

```python
from math import *
import numpy as np
z = np.array([2.338107410459767,4.08794944413097,5.520559828095551])
def coefficients(t,P):
    q = P/2
    g = 1+t*t-2*t*cos(q)
    v = 2*t*sin(q)
    w = 2*t*cos(q)
    a = w/sqrt(g)-0.5*v*v/g**1.5
    b = (-w/sqrt(g)+(2*v*v-1.5*w*w)/g**1.5
         +4.5*v*v*w/g**2.5 - 1.875*v**4/g**3.5)/12
    return 4*sqrt(g), a, b
for t,P in [(0.5,0),(.5,1.5),(.25,-1.2),(.8,.35)]:
    d,a,b = coefficients(t,P)
    print("hx, P", t,P)
    print("target", np.round(b*z*z/(5*a**(4/3)),8))
    for L in (180,360,720):
        chi = ((16+log2(L/90))/L)**3*a
        n = np.arange(1,L)
        p = pi*n/L
        sine = np.sqrt(2/L)*np.sin(np.outer(n,p))
        disp = lambda q:2*np.sqrt(1+t*t-2*t*np.cos(q))
        H = (sine*(disp(P/2+p)+disp(P/2-p)))@sine.T
        H[np.diag_indices_from(H)] += chi*n
        evals = np.linalg.eigvalsh(H)[:3]
        coeff = (evals-d-z*a**(1/3)*chi**(2/3))/chi**(4/3)
        print(L, np.round(coeff,8))
```
