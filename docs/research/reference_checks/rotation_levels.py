"""Rotational and vibrational energy and heat capacity of D2 against temperature, from its levels (Dunham constants of D2, Huber & Herzberg 1979, written from memory: rotational constant 30.44 cm^-1,
bond stretching 1.08, centrifugal term 0.0114, vibration 3115.5 and 61.8 cm^-1). Normal D2: 2/3 ortho (even J), 1/3 para (odd J), no conversion. Prints degrees of freedom: 2 E / (R T) and 2 c / R."""
import numpy as np
C2 = 1.438777; J = np.arange(0, 60); B, al, D, we, wx = 30.44, 1.08, .0114, 3115.5, 61.8
v = np.arange(0, 15)[:, None]; E = (we * (v + .5) - wx * (v + .5)**2) + (B - al * (v + .5)) * J * (J + 1) - D * (J * (J + 1))**2; E = np.where(np.diff(E, axis=1, prepend=-1e9) > 0, E - E[0, 0], 1e9)
def energy(T, vib):
    tot = 0
    for w, p in ((2 / 3, 0), (1 / 3, 1)):
        e = (E if vib else E[:1])[:, p::2]; b = (2 * J[p::2] + 1) * np.exp(-C2 * e / T); tot += w * (b * np.minimum(e, 1e6)).sum() / b.sum()
    return C2 * tot
def zero():
    return 1 / 3 * C2 * E[0, 1]
if __name__ == "__main__":
    print("theta_rot %.1f K, theta_vib %.0f K" % (C2 * (B - al / 2), C2 * (we - 2 * wx)))
    for T in (100, 200, 300, 500, 812, 1000, 1500, 2000, 3000, 5000):
        r = energy(T, False); a = energy(T, True); d = T * 1e-3; print("%5d K: rotation 2E/RT %.3f, 2c/R %.3f; with vibration 2E/RT %.3f, 2c/R %.3f" % (T, 2 * r / T, (energy(T + d, 0) - energy(T - d, 0)) / d, 2 * a / T, (energy(T + d, 1) - energy(T - d, 1)) / d))
