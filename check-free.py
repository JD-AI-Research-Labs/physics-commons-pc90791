"""Small-ring comparison of (F1)-(F7) with direct spin matrices. Needs NumPy."""

from math import ceil, log, pi

import numpy as np


def check(L, h):
    n = 1 << L
    z = np.arange(n)
    bit = lambda j: 1 << (j % L)
    shift = ((z << 1) & (n-1)) + (z >> (L-1))
    walls = z ^ ((z >> 1) + ((z & 1) << (L-1)))
    q = np.array([bin(x).count("1") for x in walls])
    H = np.diag((2*q-L).astype(float))
    for j in range(L):
        H[z ^ bit(j), z] = -h
    K = np.zeros_like(H)
    for d in range(1, ceil(log(1e-17)/log(h))+1):
        wind, r = divmod(d, L)
        if not r:
            continue
        for j in range(L):
            sign = 1 - 2*((walls >> j) & 1)
            mask = bit(j)
            for k in range(1, r):
                sign *= 1 - 2*((walls >> ((j+k) % L)) & 1)
                mask |= bit(j+k)
            if wind % 2:
                mask ^= n-1
                sign *= -1
            K[z ^ mask, z] += (h**d/(4*d))*sign
    a, V = np.linalg.eigh(1j*K)
    U = (V*np.exp(-1j*a)) @ V.conj().T
    rotated = U.conj().T @ H @ U
    errors = [np.max(abs(K.T+K)), np.max(abs(U.imag)),
              np.max(abs(U[np.ix_(shift, shift)]-U))]
    for p in (1, -1):
        positive = z[::2]
        J = [[j for j in range(L) if w & bit(j)] for w in walls[positive]]
        index = {tuple(I): i for i, I in enumerate(J)}
        k = (2*pi*np.arange(L) + (p == 1)*pi) / L
        wave = np.exp(-1j*np.outer(np.arange(L), k))/np.sqrt(L)
        omega = 2*np.sqrt(1-2*h*np.cos(k)+h*h)
        hop = (wave*omega) @ wave.conj().T
        exact = np.eye(n//2, dtype=complex)*(-sum(omega)/2)
        for col, I in enumerate(J):
            for j in I:
                for l in range(L):
                    if l in I and j != l:
                        continue
                    target = sorted((set(I)-{j}) | {l})
                    sign = (-1)**(I.index(j)+target.index(l))
                    exact[index[tuple(target)], col] += sign*hop[l,j]
        block = (rotated[::2,::2]+p*rotated[::2,::-2])
        errors.append(np.max(abs(exact-block)))
    for l in range(L):
        P = 2*pi*l/L
        for m in range(1, L):
            v = np.zeros(n, complex)
            for x in range(L):
                mask = 0
                for d in range(1, L):
                    mask |= bit(x+d)
                    v[mask] = (np.sqrt(2)/L*np.sin(pi*m*d/L)
                               *np.exp(-1j*P*(x+d/2)))
            p = (-1)**(l+m+1)
            k = (2*pi*np.arange(L)+(p == 1)*pi)/L
            f = lambda q: 2*np.sqrt(1-2*h*np.cos(q)+h*h)
            E = f(P/2+pi*m/L)+f(P/2-pi*m/L)-sum(f(k))/2
            errors.append(np.linalg.norm(rotated @ v - E*v))
            errors.append(np.linalg.norm(v[shift]*np.exp(1j*P)-v))
    return max(errors)


if __name__ == "__main__":
    maximum = max(check(L, h) for L in range(3, 9) for h in (0.2, 0.53, 0.9))
    print("Maximum residual", maximum)
    if maximum > 1e-10:
        raise ArithmeticError("Small-ring comparison failed")
