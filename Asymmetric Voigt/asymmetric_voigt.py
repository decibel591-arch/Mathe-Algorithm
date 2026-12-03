
import numpy as np
import matplotlib.pyplot as plt

from scipy.special import voigt_profile, erfc
from scipy.optimize import curve_fit


# ============================================================
# 1. ASYMMETRIC VOIGT FUNCTION
# ============================================================

def asymmetric_voigt(
    x, x0, sigma_av, sigma_df, sigma_g, gamma,
    amplitude=1.0, offset=0.0
):
    """
    Asymmetric Voigt profile.

    Based on:
    Beilstein J. Nanotechnol. 2026, 17, 1282-1289.
    DOI: 10.3762/bjnano.17.88

    Parameters
    ----------
    x : array
        Energy axis.
    x0 : float
        Peak position.
    sigma_av : float
        Average Gaussian width.
    sigma_df : float
        Difference between limiting Gaussian widths.
    sigma_g : float
        Width controlling the asymmetry transition.
    gamma : float
        Lorentzian HWHM.
    amplitude : float
        Intensity scaling factor.
    offset : float
        Constant background.

    Returns
    -------
    y : array
        Asymmetric Voigt profile.
    """

    dx = np.asarray(x) - x0

    # Position-dependent Gaussian width
    sigma_x = (
        sigma_av
        + sigma_df / 2
        - sigma_df * (1 - 0.5 * erfc(dx / sigma_g))
    )

    if np.any(sigma_x <= 0):
        raise ValueError("Gaussian width must remain positive.")

    # Asymmetric Voigt profile
    y = voigt_profile(dx, sigma_x, gamma)

    return amplitude * y + offset


# ============================================================
# 2. EXAMPLE DATA
# ============================================================

x = np.linspace(-5, 5, 1000)

# Generate synthetic asymmetric Voigt data
y_true = asymmetric_voigt(
    x,
    x0=0.0,
    sigma_av=0.5,
    sigma_df=0.3,
    sigma_g=0.8,
    gamma=0.2,
    amplitude=100,
    offset=2
)

# Add Gaussian noise
rng = np.random.default_rng(42)
y_data = y_true + rng.normal(0, 0.5, len(x))


# ============================================================
# 3. CURVE FITTING
# ============================================================

# Initial fitting parameters:
# x0, sigma_av, sigma_df, sigma_g, gamma, amplitude, offset

p0 = [
    0.0,
    0.5,
    0.2,
    0.8,
    0.2,
    100,
    2
]

# Parameter bounds
lower_bounds = [
    -np.inf,
    1e-6,
    -np.inf,
    1e-6,
    1e-6,
    0,
    -np.inf
]

upper_bounds = [
    np.inf,
    np.inf,
    np.inf,
    np.inf,
    np.inf,
    np.inf,
    np.inf
]

# Perform nonlinear least-squares fitting
popt, pcov = curve_fit(
    asymmetric_voigt,
    x,
    y_data,
    p0=p0,
    bounds=(lower_bounds, upper_bounds),
    maxfev=20000
)

# Calculate fitted spectrum
y_fit = asymmetric_voigt(x, *popt)


# ============================================================
# 4. DISPLAY FITTING PARAMETERS
# ============================================================

parameter_names = [
    "x0",
    "sigma_av",
    "sigma_df",
    "sigma_g",
    "gamma",
    "amplitude",
    "offset"
]

print("\nFITTING RESULTS")
print("----------------------------")

for name, value in zip(parameter_names, popt):
    print(f"{name:15s} = {value:.6f}")

# Calculate limiting Gaussian widths
sigma_a = popt[1] + popt[2] / 2
sigma_b = popt[1] - popt[2] / 2

print("\nLimiting Gaussian widths:")
print(f"sigma_a = {sigma_a:.6f}")
print(f"sigma_b = {sigma_b:.6f}")


# ============================================================
# 5. PLOT EXPERIMENTAL DATA AND FIT
# ============================================================

plt.figure(figsize=(8, 5))

plt.plot(
    x, y_data,
    'o',
    markersize=3,
    alpha=0.5,
    label="Experimental data"
)

plt.plot(
    x, y_fit,
    'r-',
    linewidth=2,
    label="Asymmetric Voigt fit"
)

plt.xlabel("Binding energy (eV)")
plt.ylabel("Intensity (a.u.)")

plt.title("Asymmetric Voigt Profile")

plt.legend()
plt.grid(alpha=0.3)

plt.tight_layout()
plt.show()


# ============================================================
# 6. FITTING UNCERTAINTIES
# ============================================================

errors = np.sqrt(np.diag(pcov))

print("\nPARAMETER UNCERTAINTIES")
print("----------------------------")

for name, value, error in zip(
    parameter_names, popt, errors
):
    print(f"{name:15s} = {value:.6f} +/- {error:.6f}")












