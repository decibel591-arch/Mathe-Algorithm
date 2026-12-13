#!/usr/bin/env python3
"""
Improved Sliding-Window Legendre Smoother
=========================================

Local least-squares fit of Legendre polynomials in a sliding window.

Usage:
    python3 improved_LgndrSmth.py trial.dta 3 5

Arguments:
    1. data file   (two columns: y  x)
    2. order       (highest Legendre degree, e.g. 3)
    3. window_halfwidth  (e.g. 5 → window of 11 points)
"""

import sys
import numpy as np
from numpy.polynomial.legendre import legval, legder
import matplotlib.pyplot as plt


def legendre_smooth(y, window_halfwidth=5, order=3, return_derivative=False):
    """
    Sliding-window Legendre polynomial smoother.

    Parameters
    ----------
    y : array_like
        Input signal (1-D).
    window_halfwidth : int
        Half-width of the window. Total window length = 2*window_halfwidth + 1.
    order : int
        Highest Legendre polynomial degree to use.
    return_derivative : bool
        If True, also return an estimate of the first derivative.

    Returns
    -------
    y_smooth : ndarray
        Smoothed signal.
    dy : ndarray, optional
        First derivative (only if return_derivative=True).
    """
    y = np.asarray(y, dtype=float)
    n = y.size

    if window_halfwidth < 1:
        raise ValueError("window_halfwidth must be >= 1")
    if order < 0:
        raise ValueError("order must be >= 0")

    m = 2 * window_halfwidth + 1          # full window length
    if m > n:
        raise ValueError(f"Window length ({m}) is larger than data length ({n})")
    if order >= m:
        raise ValueError(f"Polynomial order ({order}) must be < window length ({m})")

    # ------------------------------------------------------------------
    # Pre-compute everything that is constant
    # ------------------------------------------------------------------
    x = np.linspace(-1.0, 1.0, m)         # local coordinate in [-1, 1]

    # Legendre matrix: P[k, j] = P_k(x_j)
    P = np.zeros((order + 1, m))
    for k in range(order + 1):
        coef = np.zeros(k + 1)
        coef[k] = 1.0
        P[k, :] = legval(x, coef)

    # Simpson weights
    w = np.ones(m)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    w *= 1.0 / (3.0 * (m - 1))

    # Discrete norms  N_k = sum_j w_j * P_k(x_j)^2
    norms = np.sum(w * P**2, axis=1)
    norms = np.maximum(norms, 1e-12)

    # Centre evaluation (x=0)
    P_centre = P[:, window_halfwidth]

    if return_derivative:
        dP = np.zeros_like(P)
        for k in range(order + 1):
            c = np.zeros(k + 1)
            c[k] = 1.0
            dc = legder(c)
            dP[k, :] = legval(x, dc)
        dP_centre = dP[:, window_halfwidth]

    # ------------------------------------------------------------------
    # Main smoothing
    # ------------------------------------------------------------------
    y_smooth = np.empty(n)
    if return_derivative:
        dy = np.empty(n)

    # ----- left edge -------------------------------------------------
    for i in range(window_halfwidth):
        xi = (i - window_halfwidth) / float(window_halfwidth)   # [-1, 0]
        window = y[:m]

        c = (w * window) @ P.T / norms
        Pk = np.array([legval(xi, [0]*k + [1]) for k in range(order + 1)])
        y_smooth[i] = c @ Pk

        if return_derivative:
            dPk = np.array([legval(xi, legder([0]*k + [1])) for k in range(order + 1)])
            dy[i] = (c @ dPk) / window_halfwidth

    # ----- centre region ---------------------------------------------
    for i in range(window_halfwidth, n - window_halfwidth):
        window = y[i - window_halfwidth : i + window_halfwidth + 1]
        c = (w * window) @ P.T / norms
        y_smooth[i] = c @ P_centre

        if return_derivative:
            dy[i] = (c @ dP_centre) / window_halfwidth

    # ----- right edge ------------------------------------------------
    for i in range(n - window_halfwidth, n):
        xi = (i - (n - 1 - window_halfwidth)) / float(window_halfwidth)  # [0, 1]
        window = y[-m:]

        c = (w * window) @ P.T / norms
        Pk = np.array([legval(xi, [0]*k + [1]) for k in range(order + 1)])
        y_smooth[i] = c @ Pk

        if return_derivative:
            dPk = np.array([legval(xi, legder([0]*k + [1])) for k in range(order + 1)])
            dy[i] = (c @ dPk) / window_halfwidth

    if return_derivative:
        return y_smooth, dy
    return y_smooth


def LgndrSld(filename="trial.dta", order=3, window_halfwidth=5,
             return_derivative=False, plot=True):
    """
    Load data and apply Legendre smoothing.

    Data file format: two columns  y  x
    """
    try:
        data = np.loadtxt(filename)
    except Exception as e:
        print(f"Cannot read file '{filename}': {e}")
        return

    if data.ndim == 1:
        y = data
        x = np.arange(len(y))
    else:
        # Original format used in your repo: first column = y, second = x
        y = data[:, 0]
        x = data[:, 1]

    print(f"Loaded {len(y)} points")
    print(f"X range: {x.min():.4f} → {x.max():.4f}")
    print(f"Y range: {y.min():.4f} → {y.max():.4f}")

    result = legendre_smooth(y,
                             window_halfwidth=window_halfwidth,
                             order=order,
                             return_derivative=return_derivative)

    if return_derivative:
        y_smooth, dy = result
    else:
        y_smooth = result

    if plot:
        plt.figure(figsize=(12, 6))
        plt.plot(x, y, 'b-', lw=1.4, alpha=0.75, label='Original')
        plt.plot(x, y_smooth, 'r-', lw=2.0, label='Legendre smooth')
        plt.title(f"Legendre Smoothing  (order={order}, window={2*window_halfwidth+1})")
        plt.xlabel("x")
        plt.ylabel("y")
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.show()

        if return_derivative:
            plt.figure(figsize=(12, 4))
            plt.plot(x, dy, color='C2', lw=2)
            plt.title("Estimated first derivative")
            plt.xlabel("x")
            plt.ylabel("dy/dx")
            plt.grid(True, alpha=0.3)
            plt.tight_layout()
            plt.show()

    if return_derivative:
        return x, y_smooth, dy
    return x, y_smooth


# ----------------------------------------------------------------------
if __name__ == "__main__":
    filename = "trial.dta"
    order = 3
    wnd = 5

    if len(sys.argv) > 1:
        filename = sys.argv[1]
    if len(sys.argv) > 2:
        order = int(sys.argv[2])
    if len(sys.argv) > 3:
        wnd = int(sys.argv[3])

    print(f"Running: file={filename}, order={order}, window_halfwidth={wnd}")
    LgndrSld(filename, order=order, window_halfwidth=wnd, return_derivative=False)
