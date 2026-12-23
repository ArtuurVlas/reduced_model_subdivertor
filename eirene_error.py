import numpy as np

KB = 1.380649e-23


def average_over_triangles(moments, corners, mass):
    """
    Gas of the reduced model averaged over triangles, as Eirene gives it.

    Each triangle is cut into 4 equal ones. Density, flux and momentum tensor are averaged over their centres;
    temperature, pressure and speed follow from those averages.

    Parameters
    ----------
    moments : callable
        points (M, 2) [m] -> dict with n [m^-3], nu [m^-2 s^-1] (M, 3) and momentum tensor M [Pa] (M, 3, 3)
    corners : numpy.ndarray (ntria, 3, 2)
        Corners R, Z [m]
    mass : float
        Mass of a molecule [kg]

    Returns
    -------
    dict
        n [m^-3], T [K], p [Pa] and speed (in-plane) [m/s], one value per triangle
    """
    weights = np.array([[2, 2, 2], [4, 1, 1], [1, 4, 1], [1, 1, 4]]) / 6.0
    points = np.einsum("qc,tcx->tqx", weights, corners)
    m = moments(points.reshape(-1, 2))
    n, nu, M = (m[k].reshape(len(corners), 4, *m[k].shape[1:]).mean(axis=1) for k in ("n", "nu", "M"))
    u = nu / n[:, None]
    p = (np.trace(M, axis1=1, axis2=2) - mass * n * (u ** 2).sum(axis=1)) / 3.0            # without the flow energy
    return {"n": n, "T": p / (n * KB), "p": p, "speed": np.hypot(u[:, 0], u[:, 1])}


def average_over_panels(reduced, panels):
    """
    Arriving flux of the reduced model averaged over the Eirene surfaces, weighted by length.

    The panels are matched by their position along the segment, as a fraction of its length.

    Parameters
    ----------
    reduced : dict
        Result of the reduced model (run_model)
    panels : PanelFluxes
        Boundary, from subdivertor_fluxes; its segments have the names of the reduced model

    Returns
    -------
    numpy.ndarray
        Arriving flux [m^-2 s^-1], one value per Eirene surface
    """
    Phi = np.empty(len(panels.length))
    for name in np.unique(panels.segment):
        k, kr = panels.segment == name, reduced["panels"]["segment"] == name
        if not kr.any():
            raise ValueError(f"average_over_panels: the reduced model has no segment {name}")
        s = np.r_[0.0, np.cumsum(panels.length[k])]
        sr = np.r_[0.0, np.cumsum(reduced["panels"]["length"][kr])]
        s *= sr[-1] / s[-1]
        arrived = np.r_[0.0, np.cumsum(reduced["Phi"][kr] * np.diff(sr))]                  # up to sr
        Phi[k] = np.diff(np.interp(s, sr, arrived)) / np.diff(s)
    return Phi


def error_percent(reduced, eirene, scale=None):
    """Error of the reduced model [%], positive where it is too high; relative to scale (default: the Eirene value)."""
    return 100.0 * (reduced - eirene) / (eirene if scale is None else scale)


def error_summary(error, weight):
    """Weighted mean, weighted rms and largest value (with its sign) of an error."""
    return (np.average(error, weights=weight), np.sqrt(np.average(error ** 2, weights=weight)),
            error[np.abs(error).argmax()])


def check_same_inflow(eirene, reduced, tolerance=1e-3):
    """Stop if the inflow {gate: rate} of the two models differs: then they are not the same case."""
    for gate in {**eirene, **reduced}:
        e, r = eirene.get(gate, 0.0), reduced.get(gate, 0.0)
        if abs(r - e) > tolerance * abs(e):
            raise ValueError(f"check_same_inflow: not the same case, the inflow through {gate} is {e:.4e} in Eirene "
                             f"and {r:.4e} D2/(s m) in the reduced model")
