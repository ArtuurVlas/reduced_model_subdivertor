# DRAFT: density, flow, temperature and pressure in the 2D box

Status: draft for the user to check (2026-12-03). Not implemented. Extends
`derivation.md` Step 7 to the 2D (extruded) box. Notation as in `derivation.md`.

## Decisions so far

- Pressure: the familiar scalar pressure p = n k T, with T the kinetic temperature
  (so p = tr(P)/3). Note for later: a sub-divertor gauge does not measure this; model
  the gauge the way it actually measures (e.g. the normal momentum or particle flux on
  its sensing surface) when comparing with gauge readings.
- Moments are evaluated at the nodes of a 2D triangle mesh of the interior, made by the
  same gmsh call and conforming to the boundary panels.

## 1. Moments as an integral over the in-plane direction

Velocity in the extruded box: v = (w e_phi, v_z), with in-plane speed w >= 0, in-plane
direction of motion e_phi = (cos phi, sin phi), out-of-plane component v_z.
Volume element: d^3v = w dw dphi dv_z.

Free streaming (Step 1): f(x, v) = f(y, v), where y = y(phi) is the boundary point found
by tracing back from x against e_phi. In the 2D box y depends only on phi (not on w or
v_z), and in the convex box every direction phi hits exactly one boundary point. So any
moment psi(v) is

    <psi>(x) = int_0^{2 pi} dphi  int_0^inf w dw  int dv_z  psi(w e_phi, v_z) f_{y(phi)}(w e_phi, v_z)

The speed and v_z integrals can be done in closed form; only the angle integral remains.

## 2. Speed integrals for one drifting Maxwellian

Every source in the model is (a sum of) Maxwellians restricted to the directions that
leave the boundary into the gas:
- a gate component: density n, beta = m / (2 k T), drift V = (U, V_z), U in-plane;
- a wall or pump panel with emitted flux J at temperature T_w (Step 2): the same
  form with U = 0, V_z = 0 and density n_w = 2 sqrt(pi beta_w) J
  (since J * Mhat = n_w (beta/pi)^{3/2} exp(-beta C^2) with J = n_w vbar / 4).

For one such Maxwellian, with a = U . e_phi, integrating v_z first and then w:

    A(phi) = n (beta/pi) exp(-beta (U^2 - a^2))
    K_j(a) = int_0^inf w^j exp(-beta (w - a)^2) dw,   x = sqrt(beta) a:
      K_1 = [ exp(-x^2) + sqrt(pi) x erfc(-x) ] / (2 beta)
      K_2 = a exp(-x^2) / (2 beta) + (sqrt(pi) / (2 sqrt(beta))) (a^2 + 1/(2 beta)) erfc(-x)
      K_3 = (a^2 + 1/beta) exp(-x^2) / (2 beta) + (sqrt(pi) a / (2 sqrt(beta))) (a^2 + 3/(2 beta)) erfc(-x)

Moment densities per radian of direction phi (m = molecule mass):

    density                 A K_1
    particle flux, in-plane A K_2 e_phi
    particle flux, z        A K_1 V_z
    momentum flux, in-plane m A K_3 e_phi e_phi
    momentum flux, zz       m A K_1 (V_z^2 + 1/(2 beta))
    momentum flux, in-plane/z   m A K_2 V_z e_phi

(A K_2 is exactly G(alpha) of the gate source, which is a useful cross-check.) All six
were checked numerically against a brute-force double integral over (w, v_z): ratios 1 to
1e-10. As with G, the exponent -beta (U^2 - a^2) is never positive, so nothing overflows.

## 3. Wall and pump panels: closed form per panel

With U = 0 the factors become constants (per panel i, with beta_i = m / (2 k T_i)):

    A K_1 = sqrt(beta_i/pi) J_i,   A K_2 = J_i / 2,   A K_3 = J_i / sqrt(pi beta_i),
    zz:  J_i / (2 sqrt(pi beta_i))

J is constant per panel (as in the flux model), so the angle integral over the directions
phi in [phi_1, phi_2] under which panel i is seen from x (directions of motion from the
panel's end points to x; theta_i = phi_2 - phi_1 is the angle the panel subtends at x) is
also closed form:

    theta_i                         = phi_2 - phi_1
    E_i  = int e_phi dphi           = (sin phi_2 - sin phi_1,  cos phi_1 - cos phi_2)
    Q_i  = int e_phi e_phi dphi:  xx = theta_i/2 + (sin 2phi_2 - sin 2phi_1)/4
                                  yy = theta_i/2 - (sin 2phi_2 - sin 2phi_1)/4
                                  xy = (cos 2phi_1 - cos 2phi_2)/4

Wall and pump contributions:

    n     += sqrt(beta_i/pi) J_i theta_i
    n u   += (J_i / 2) E_i                         (in-plane; no z part)
    M_ip  += m J_i / sqrt(pi beta_i) Q_i           (in-plane 2x2 block of m <v v>)
    M_zz  += m J_i / (2 sqrt(pi beta_i)) theta_i

Here the wall temperature enters for the first time (through beta_i); the fluxes J did
not depend on it.

## 4. Gates: one angle integral per gate

A gate emits only its prescribed inflow (it is an open boundary): for the directions phi
under which gate g is seen from x, sum the section 2 moment densities over its
Maxwellian components and integrate over phi numerically (Gauss-Legendre over the gate's
angular range; the integrand is smooth). Zero drift reduces to the panel formulas of
section 3 with J = n vbar / 4.

## 5. Flow, temperature, pressure

    n u  = sum of particle-flux contributions        (3-vector; z part only from gates)
    u    = (n u) / n
    M    = sum of momentum-flux contributions         (3x3: in-plane block, xz/yz, zz)
    P    = M - m n u u                                (pressure tensor)
    T    = tr(P) / (3 n k)                            (kinetic temperature)
    p    = n k T = tr(P) / 3                          (decision above)

In free-molecular flow P is anisotropic and the gas is not a Maxwellian, so T is a
kinetic temperature (derivation.md Step 7).

## 6. Checks (become tests)

1. Closed box, all walls at T_w with uniform J: n = 4 J / vbar, u = 0, P isotropic,
   T = T_w, p = n k T_w (checked numerically above).
2. No pump, both gates at rest with n_g and T_g = T_w: every panel has J = n_g vbar / 4
   (an existing solver test), so the gas is a uniform Maxwellian: n = n_g, u = 0,
   T = T_g everywhere.
3. Particle conservation: the net downward particle flux through any horizontal line
   y = c equals the pumped rate: int_0^W (n u_y)(x, c) dx = -(pumped rate per metre).
   Exact for the exact solution; converges with the panel size for the discrete J.
4. A gate component at rest gives the same contributions as a wall panel with
   J = n vbar / 4.
   Checks 2 and 3 were run with a throwaway prototype on the current solver output:
   check 2 gives n / n_g = 1 to 2e-8, |u| < 2e-5 m/s, T = 300.000000 K at three points;
   check 3 gives flux / pumped = 1.0000, 0.9998, 1.0000 at y = 0.1, 0.25, 0.4 m (mesh
   0.02 m) and 1.0000 at all three on mesh 0.005 m, both for gates at rest and for the
   drift (600, -600, 300) m/s. Example, drift case at the box centre: n = 1.44e19 m^-3,
   u = (17.5, -118.6, 47.0) m/s (the out-of-plane drift is carried into the box),
   T = 324 K.
5. Against the TPMC (slow test): cell-averaged n, u, T from a track-length estimator
   (time spent in each cell = chord length / in-plane speed w), which needs the sampled
   speeds for the first time.

## 7. Approximations and limits

- Same as the flux model: J constant per panel. Near a wall the angle integrals are exact
  for that piecewise-constant J; the error is O(panel size), largest close to the
  boundary and in corners.
- At a point on the boundary itself, the panel containing the point subtends theta = pi
  (limit from inside); boundary nodes are evaluated as that limit.

## 8. Open points for the user

1. Wall temperature: one T_w = 300 K for all walls and the pump, or per panel?
2. Interior mesh size: same as the panel size by default?
3. TPMC check: I would tally on a simple square grid of cells (e.g. 10 x 10 cells of
   5 cm; simple to ray-trace) and compare with the deterministic moments averaged over
   each cell, rather than tallying on the triangles.
