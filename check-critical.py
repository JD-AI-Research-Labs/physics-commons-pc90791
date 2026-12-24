"""Numerical diagnostics for (K1) and (K2) of critical.md. Needs NumPy.

Tests the kinetic minimum and the relative-coordinate model (A2) only.
Finite cutoff and floating-point errors are not certified. In the scaling
test g=1/2, so Pc=2*pi/3 and pi are both allowed for L divisible by six.
"""

from math import acos, cos, log2, pi, sin, sqrt

import numpy as np


def kinetic(g, P, p):
    def omega(k):
        return 2 * np.sqrt((1-g)**2 + 4*g*np.sin(k/2)**2)
    return omega(P/2+p) + omega(P/2-p)


def check_minima():
    errors = []
    p = np.linspace(0, pi, 65537)
    for g in (0.25, 0.5, 0.75):
        pc = 2*acos(g)
        for P in [*np.linspace(0, pi, 17), pc]:
            if P <= pc:
                p0 = 0.0
                d = 4*sqrt(1+g*g-2*g*cos(P/2))
            else:
                p0 = acos(cos(P/2)/g)
                d = 4*sin(P/2)
            errors.append((abs(kinetic(g, P, p0)-d),
                           abs(kinetic(g, P, p).min()-d)))
    residual = np.max(errors, axis=0)
    print("Maximum errors at analytic minimizer and on grid", residual)
    if residual[0] > 1e-12 or residual[1] > 1e-8:
        raise ArithmeticError("Kinetic minimum comparison failed")


def quartic_reference(B, R, modes):
    """Sine Galerkin on (0,R) for the odd quartic problem at b=0.

    For basis sqrt(2/R) sin(m*pi*x/R), the potential entries are the
    difference of two cosine integrals evaluated below exactly.
    """
    m = np.arange(1, modes+1)

    def integral(k):
        value = np.zeros_like(k, dtype=float)
        value[k == 0] = R/2
        odd = k % 2 == 1
        value[odd] = -2*R/(pi*k[odd])**2
        return value

    V = integral(m[:, None]-m) - integral(m[:, None]+m)
    A = V + np.diag(B*(pi*m/R)**4)
    return np.linalg.eigvalsh(A)[:4]


def scaled_levels(g, P, d, power, L):
    # s = chi**(1/power). Both s -> 0 and s*L -> infinity.
    s = (14 + log2(L/120))/L
    n = np.arange(1, L)
    p = pi*n/L
    S = sqrt(2/L)*np.sin(np.outer(n, p))
    kinetic_scaled = (kinetic(g, P, p)-d)/s**(power-1)
    H = (S*kinetic_scaled) @ S.T + np.diag(s*n)
    return np.linalg.eigvalsh(H)[:4]


def check_levels():
    g = 0.5
    R0 = sqrt(1-g*g)
    B = g*g/(2*R0)
    quartic = quartic_reference(B, 30, 180)
    change = np.max(abs(quartic-quartic_reference(B, 20, 90)))
    print("Quartic reference change under cutoff increase", change)
    if change > 1e-6:
        raise ArithmeticError("Quartic reference is unstable")

    # Change variables to the coefficient 1/4 of k**4 suggested by the
    # phase k**5/20 in Rutkevich, arXiv:0712.3189v1, (93). This comparison
    # with rounded numbers does not prove equivalence of the two problems.
    rescaled = quartic[:3]/(4*B)**(1/5)
    print("Rescaled quartic values vs. (93)", rescaled, "vs. 1.787 3.544 5.086")
    if np.max(abs(rescaled-[1.787, 3.544, 5.086])) > 5e-4:
        raise ArithmeticError("Rounded quartic comparison failed")

    # First four positive z with Ai'(-z)=0 or Ai(-z)=0, alternating.
    # See https://dlmf.nist.gov/9.9
    zeta = np.array([1.018792971647471, 2.338107410459767,
                     3.248197582179836, 4.087949444130970])
    a = 2*g*g/(1-g*g)
    for label, P, d, power, reference in [
        ("Pc", 2*acos(g), 4*R0, 5, quartic),
        ("pi", pi, 4.0, 3, a**(1/3)*zeta),
    ]:
        print("P =", label, "target", reference)
        errors = []
        for L in (120, 240, 480, 960):
            levels = scaled_levels(g, P, d, power, L)
            errors.append(np.max(abs(levels-reference)))
            print("  L =", L, levels, "max error", errors[-1])
        if errors[-1] > 0.005 or errors[-1] > errors[0]/10:
            raise ArithmeticError("Scaled level comparison failed")


if __name__ == "__main__":
    check_minima()
    check_levels()
