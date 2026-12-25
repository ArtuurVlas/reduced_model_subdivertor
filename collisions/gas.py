"""Properties of real D2 for the collision models."""
import numpy as np

from radiosity.constants import K_B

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
