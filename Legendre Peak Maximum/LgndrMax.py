#!/usr/bin/env python3
"""
Legendre Peak Maximum - Improved version
Finds the maximum of a (possibly asymmetric) peak by fitting
a cubic Legendre polynomial in a local window.
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import legfit, legval


def LgndrMax(filename="trial.dta", iow=5, ipx=143, plot=True):
    # -------------------------------------------------
    # Read data (format: y  x)
    # -------------------------------------------------
    try:
        data = np.loadtxt(filename)
    except Exception as e:
        print(f"Cannot open or read file '{filename}': {e}")
        return None

    if data.ndim != 2 or data.shape[1] < 2:
        print("Invalid data format. Expected two columns: y  x")
        return None

    y = data[:, 0]
    x = data[:, 1]
    n = len(y)

    # -------------------------------------------------
    # Define fit window
    # -------------------------------------------------
    half_width = 2 + iow          # total points = 5 + 2*iow
    start = ipx - half_width
    end   = ipx + half_width + 1

    if start < 0 or end > n:
        print(f"Peak window [{start}:{end}] is outside data range (0..{n-1})")
        return None

    x_win = x[start:end]
    y_win = y[start:end]
    n_win = len(y_win)

    # Normalise x to [-1, 1]
    x_mid = x_win[half_width]
    x_span = (x_win[-1] - x_win[0]) / 2.0
    if x_span == 0:
        print("Window has zero width.")
        return None

    t = (x_win - x_mid) / x_span          # t ∈ [-1, 1]

    print(f"Window size : {n_win} points")
    print(f"Centre index: {ipx}   x = {x_mid:.6g}")
    print(f"x range     : {x_win[0]:.6g} → {x_win[-1]:.6g}")

    # -------------------------------------------------
    # Least-squares Legendre fit (degree 3)
    # -------------------------------------------------
    coeffs = legfit(t, y_win, deg=3)      # [c0, c1, c2, c3]

    print("\nLegendre coefficients:")
    for i, c in enumerate(coeffs):
        print(f"  L{i}: {c:.8g}")

    # -------------------------------------------------
    # Convert to power basis:  y = a + b t + c t² + d t³
    # Legendre → monomial conversion for degree 3:
    #   P0 = 1
    #   P1 = t
    #   P2 = (3t² - 1)/2
    #   P3 = (5t³ - 3t)/2
    # -------------------------------------------------
    c0, c1, c2, c3 = coeffs

    a = c0 - 0.5 * c2
    b = c1 - 1.5 * c3
    c = 1.5 * c2
    d = 2.5 * c3

    # Derivative:  b + 2c t + 3d t² = 0
    # Solve 3d t² + 2c t + b = 0
    if abs(d) < 1e-14:
        # Almost quadratic
        if abs(c) < 1e-14:
            print("Fit is essentially linear – no maximum.")
            return None
        t_max = -b / (2 * c)
    else:
        disc = c*c - 3 * d * b
        if disc < 0:
            print("No real stationary point found.")
            return None
        sqrt_disc = np.sqrt(disc)
        t1 = (-c - sqrt_disc) / (3 * d)
        t2 = (-c + sqrt_disc) / (3 * d)

        # Prefer the root inside [-1.2, 1.2] (slightly relaxed)
        candidates = [t for t in (t1, t2) if abs(t) <= 1.2]
        if not candidates:
            print("Stationary point(s) lie outside the window.")
            return None
        # Choose the one closer to zero (more central)
        t_max = min(candidates, key=lambda t: abs(t))

    # Maximum value
    y_max = legval(t_max, coeffs)
    x_max = x_mid + t_max * x_span

    # -------------------------------------------------
    # Rough error estimates from residuals
    # -------------------------------------------------
    y_fit = legval(t, coeffs)
    residuals = y_win - y_fit
    dof = max(n_win - 4, 1)
    sigma = np.sqrt(np.sum(residuals**2) / dof)

    # Curvature at maximum (second derivative)
    # y'' = 2c + 6d t
    curvature = 2*c + 6*d * t_max
    if curvature >= 0:
        print("Warning: stationary point is not a maximum (curvature >= 0)")
    err_x = sigma / np.sqrt(abs(curvature)) if abs(curvature) > 1e-12 else np.nan
    err_y = sigma

    # -------------------------------------------------
    # Results
    # -------------------------------------------------
    print("\n----- Result -----")
    print(f"Peak position : x = {x_max:.8g}  ± {err_x:.3g}")
    print(f"Peak height   : y = {y_max:.8g}  ± {err_y:.3g}")
    print(f"t_max (norm.) : {t_max:.6f}")

    # -------------------------------------------------
    # Plot
    # -------------------------------------------------
    if plot:
        plt.figure(figsize=(9, 6))

        # Full data (light)
        plt.plot(x, y, 'o-', color='steelblue', markersize=3, linewidth=1,
                 alpha=0.6, label='Data')

        # Window data
        plt.plot(x_win, y_win, 'o', color='darkblue', markersize=5, label='Fit window')

        # Fitted curve (denser)
        t_dense = np.linspace(-1, 1, 300)
        x_dense = x_mid + t_dense * x_span
        y_dense = legval(t_dense, coeffs)
        plt.plot(x_dense, y_dense, 'r-', linewidth=2, label='Cubic Legendre fit')

        # Maximum
        plt.plot(x_max, y_max, '*', color='limegreen', markersize=16,
                 markeredgecolor='black', label='Peak maximum')

        plt.title("Legendre Peak Maximum Fit (Cubic)")
        plt.xlabel("x")
        plt.ylabel("y")
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        plt.show()

    return {
        "x_max": x_max,
        "y_max": y_max,
        "err_x": err_x,
        "err_y": err_y,
        "t_max": t_max,
        "coeffs": coeffs
    }


# -------------------------------------------------
# Command line interface (same style as before)
# -------------------------------------------------
if __name__ == "__main__":
    filename = "trial.dta"
    iow = 5
    ipx = 143

    if len(sys.argv) > 1:
        filename = sys.argv[1]
    if len(sys.argv) > 2:
        iow = int(sys.argv[2])
    if len(sys.argv) > 3:
        ipx = int(sys.argv[3])

    LgndrMax(filename, iow, ipx)








