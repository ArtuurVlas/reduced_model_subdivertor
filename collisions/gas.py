"""Properties of real D2 for the collision models."""
import numpy as np

from radiosity.constants import K_B, M_D2

EV = 1.602176634e-19

# Viscosity of dilute normal D2 [uPa s], Assael, Mixafendi & Wakeham, J. Phys. Chem. Ref. Data 16 (1987) 189, Table 2: +-1 % at 250-350 K, +-4 % at the
# highest temperatures. The formula printed in the paper is 1.3 % (300 K) to 3 % off its own table; the table fits the measurements.
_T = np.array([100, 200, 300, 400, 500, 600, 800, 1000, 1200, 1500, 1800, 2200.0])
_ETA = np.array([5.860, 9.582, 12.64, 15.38, 17.92, 20.32, 24.81, 29.02, 33.00, 38.63, 43.93, 50.59])


def viscosity_d2(T):
    """[Pa s]. Straight lines in log-log; outside 100-2200 K the last slope goes on (extrapolation, not data)."""
    x, X, Y = np.log(T), np.log(_T), np.log(_ETA * 1e-6)
    i = np.clip(np.searchsorted(X, x) - 1, 0, len(X) - 2)
    return np.exp(Y[i] + (x - X[i]) * (Y[i + 1] - Y[i]) / (X[i + 1] - X[i]))


def rate_d2(T):
    """Collision rate per density [m^3/s] with which BGK and Shakhov have the viscosity of real D2: k T / viscosity. EIRENE's constant is 4.505e-16."""
    return K_B * np.asarray(T) / viscosity_d2(T)


def rate_eirene(T):
    """Collision rate per density [m^3/s] of EIRENE's BGK collisions of D2 with D2 at the local temperature T [K]: AMMONX R-H2-H2, exp(-20.945) T^0.25 cm^3/s with T in eV.
    The data are for H2: EIRENE takes half the temperature for D2 (ADDTL) and nothing below 0.1 eV (TMINL; both xstel.f). So constant up to 2300 K."""
    return 1e-6 * np.exp(-20.945 + 0.25 * np.maximum(np.log(np.asarray(T, float) * K_B / EV / 2), -2.3))


# Cross section of D2 with D2 for even scattering in all directions [m^2], against the energy of the moving molecule [eV]. Up to 0.75 eV 3/2 of the viscosity cross section in the
# Silvera-Goldman H2-H2 potential (arXiv 1306.4332): its viscosity is 5-8 % above the measured one up to 600 K, 11 % at 1000 K, 19 % at 1500 K. From 1.3 eV momentum transfer of Phelps, J. Phys. Chem. Ref. Data 19 (1990) 653, Table 10.
# Made by docs/research/reference_checks/hot_molecules/make_table.py; the particle simulation uses the same table.
ENERGY = np.array([
    0.004, 0.005022, 0.006305, 0.007917, 0.00994, 0.01248, 0.01567, 0.01967, 0.0247, 0.03101, 0.03893, 0.04888, 0.06137, 0.07705, 0.09674, 0.1215,
    0.1525, 0.1915, 0.2404, 0.3018, 0.379, 0.4758, 0.5974, 0.75, 1.334, 1.778, 2.371, 3.162, 4.217, 5.623, 7.5, 10, 13.34, 17.78, 23.7, 31.6, 42.1,
    56.2, 75, 100, 133.4, 177.8, 237, 316, 422, 562, 750, 1000])
CROSS = 1e-20 * np.array([
    91.11, 85.04, 81.98, 77.72, 67.72, 57.26, 48.62, 42.08, 37.27, 33.75, 31.11, 29.07, 27.42, 26.03, 24.8, 23.69, 22.64, 21.64, 20.68, 19.73, 18.8,
    17.89, 16.99, 16.11, 11.4, 10.35, 9.43, 8.25, 7.15, 6.15, 5.15, 4.25, 3.43, 2.68, 2.1, 1.59, 1.19, 0.87, 0.63, 0.445, 0.315, 0.212, 0.136, 0.088,
    0.055, 0.034, 0.0202, 0.0114])


def speed_rate(g):
    """g Q(g) [m^3/s] at relative speed g [m/s]."""
    return g * np.exp(np.interp(np.log(0.5 * M_D2 * np.maximum(g, 1.0)**2 / EV), np.log(ENERGY), np.log(CROSS)))


def _tables():
    """BGK rate for the viscosity of a gas with this cross section, against T; and the mean rate between two Maxwellians, against rms relative speed and the part of its square that is drift."""
    y = np.linspace(0.01, 6, 600)
    w, T = y**6 * np.exp(-y * y), np.geomspace(100, 1e6, 120)
    own = [0.5 * w @ speed_rate(y * np.sqrt(4 * K_B * t / M_D2)) / w.sum() for t in T]
    g, part = np.geomspace(100, 3e6, 240), np.linspace(0, 1, 21)
    x, a = np.polynomial.hermite.hermgauss(48)          # along the drift
    r, b = np.polynomial.laguerre.laggauss(24)          # square of the speed across it
    a, b, x, r = a[a > 1e-25], b[b > 1e-25], x[a > 1e-25], r[b > 1e-25]
    wide = np.sqrt((1 - part) / 1.5)[None, :, None, None] * g[:, None, None, None]
    v2 = (np.sqrt(part)[None, :, None, None] * g[:, None, None, None] + wide * x[:, None])**2 + wide**2 * r
    weight = a[:, None] * b * v2
    pair = (weight * speed_rate(np.sqrt(v2))).sum((2, 3)) / weight.sum((2, 3))
    return np.log(T), np.array(own), np.log(g), np.log(pair)


_LT, _OWN, _LG, _PAIR = _tables()


def self_rate(T):
    """BGK rate [m^3/s] with the viscosity of a gas of molecules with this cross section: half the mean of g Q(g) with weight y^6 exp(-y^2), y = g / sqrt(4 k T / m)."""
    return np.interp(np.log(T), _LT, _OWN)


def pair_rate(T_sum, slip):
    """Mean of g Q(g) [m^3/s] over the pairs of two Maxwellians, T_sum [K]: sum of their temperatures, slip [(m/s)^2]: square of the difference of their flows.
    Weight g^2: the exchange of momentum and energy (without slip the weight y^5 Q of Chapman and Cowling's first integral Omega(1,1))."""
    square = 3 * K_B * T_sum / M_D2 + slip
    p = np.clip((0.5 * np.log(square) - _LG[0]) / (_LG[1] - _LG[0]), 0, len(_LG) - 1.001)
    q = np.clip(slip / square, 0, 1) * (_PAIR.shape[1] - 1.001)
    i, j = p.astype(int), q.astype(int)
    p, q = p - i, q - j
    return np.exp((1 - p) * ((1 - q) * _PAIR[i, j] + q * _PAIR[i, j + 1]) + p * ((1 - q) * _PAIR[i + 1, j] + q * _PAIR[i + 1, j + 1]))
