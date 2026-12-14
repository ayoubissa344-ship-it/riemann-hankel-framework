"""Hankel matrices H_r = (p_{i+j+1}), K_r = (p_{i+j+2}), spectra and Gauss nodes."""
import mpmath as mp


def hankel_matrix(p, r, shift=1):
    """(r+1)x(r+1) matrix with entries p[i+j+shift]; shift=1 is H_r, shift=2 is K_r."""
    H = mp.matrix(r + 1, r + 1)
    for i in range(r + 1):
        for j in range(r + 1):
            H[i, j] = p[i + j + shift]
    return H


def min_eig(p, r, shift=1):
    return min(mp.eigsy(hankel_matrix(p, r, shift), eigvals_only=True))


def gauss_nodes(p, r):
    """(r+1)-point Gauss nodes of mu = sum a_n delta_{a_n} (needs H_r positive definite)."""
    H = hankel_matrix(p, r, 1); K = hankel_matrix(p, r, 2)
    L = mp.cholesky(H); Li = L ** -1
    S = Li * K * Li.T
    S = (S + S.T) / 2
    return sorted(mp.eigsy(S, eigvals_only=True), reverse=True)
