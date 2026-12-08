# Free-molecular D2 sub-divertor model — derivation and decisions

Handover notes for implementation. The user guides the direction and makes the
decisions; build step by step and check each step with the user before moving on.

## Scope (decided)

- Free-molecular (collisionless) flow, steady state, D2 only.
- Deterministic (no Monte Carlo).
- Geometry: simple 2D box (extruded, infinitely long out of plane), two gates on top
  (inflow), pump on the bottom.
- Walls: diffuse, full accommodation (Maxwell kernel with alpha = 1) at wall temperature.
- Pump: capture probability zeta (0 < zeta <= 1); the rest is diffusely re-emitted.
- Gates: open boundaries (everything arriving leaves, zeta = 1); inflow is prescribed,
  e.g. a drifting Maxwellian whose drift may point in any 3D direction.
- Own Python mesh first (SOLPS grid later).
- View factors: the geometry is a convex box without obstructions, so they follow
  directly from the geometry (see "View factors in the 2D box" below).

Later (not now): collisions (method-of-characteristics extension), sums of drifting
Maxwellians, transients, D/D2 mixture.

## Derivation (steady state throughout)

### Step 0 — Free-streaming Boltzmann equation

    v . grad_x f(x, v) = 0      in the gas domain

f has units s^3 m^-6. n is the unit normal pointing INTO the gas. Boundary data is
needed only for velocities leaving the boundary (v . n > 0).

### Step 1 — Characteristics

Write v = C * Omega (speed C = |v|, unit direction Omega). Along the straight line
x0 + s * Omega (s = path length, not time):

    d/ds f(x0 + s Omega, v) = Omega . grad f = (1/C) v . grad f = 0

So f is constant along each straight line parallel to v (it can differ between lines).
Trace back from x to the first boundary point:

    y = x - r * Omega,      f(x, v) = f(y, v)

y depends only on the direction, not on the speed.

### Step 2 — Boundary conditions

Fluxes at a boundary point (units m^-2 s^-1):

    Phi(y) = integral_{v.n<0} |v.n| f dv      (arriving)
    J(y)   = integral_{v.n>0}  (v.n) f dv     (leaving)

Walls and pump (Maxwell kernel, alpha = 1): isotropic half-Maxwellian, flux-normalised:

    f(y, v) = J(y) * Mhat(C; T_y),   Mhat = (2 beta^2 / pi) exp(-beta C^2),
    beta = m / (2 k T_y)

- C is the full speed (C^2 = v_n^2 + v_t1^2 + v_t2^2); "half" only restricts the
  directions to v.n > 0.
- integral (v.n) Mhat dv = [integral cos(theta) dOmega = pi] * [integral C^3 Mhat dC = 1/pi] = 1
- Equivalent density form: J * Mhat = n_w (beta/pi)^(3/2) exp(-beta C^2),
  with J = n_w vbar / 4 and vbar = sqrt(8 k T / (pi m)).
- Isotropic f gives Knudsen's cosine law for the emitted flux.
  (Do NOT put cos(theta) in f; that would give a cos^2 flux law.)

Balance:  J = (1 - zeta) * Phi   (zeta = 0 on walls, 0 < zeta <= 1 on the pump).

Gates: zeta = 1 (so J = 0); the prescribed emission f_gate is carried separately as a
source term (Phi_dir below).

### Step 3 — Arriving flux at a wall point x

Viewing direction w = -Omega (w . n_x > 0); arriving v = -C w; |v.n_x| = C cos(theta_x);
back-traced hit point y = x + r w.

    Phi(x) = integral dOmega cos(theta_x) integral_0^inf C^3 f(y, -C w) dC

- y on a wall or the pump: integral C^3 Mhat dC = 1/pi for ANY T_y, so the contribution
  is cos(theta_x) J(y)/pi dOmega. Wall temperature drops out of the flux problem.
- y on a gate: integral C^3 f_gate(-C w) dC depends on direction (only place the
  inflow distribution enters).

### Step 4 — Solid angle to surface area

    dOmega = cos(theta_y) dA_y / r^2,   cos(theta_y) = n(y) . (x - y) / r

V(x, y) in {0, 1} = visibility (first hit only). Arriving velocity v = C (x - y)/r.

    Phi(x) = integral_{walls+pump} K(x, y) J(y) dA_y + Phi_dir(x)
    K(x, y) = V cos(theta_x) cos(theta_y) / (pi r^2)
    Phi_dir(x) = integral_{gates} V cos(theta_x) cos(theta_y) / r^2
                 * [ integral_0^inf C^3 f_gate(C (x - y)/r) dC ] dA_y

### Step 5 — Continuous radiosity equation (Clausing's integral equation)

    J(x) = (1 - zeta(x)) [ integral_{walls+pump} K(x, y) J(y) dA_y + Phi_dir(x) ]

### Step 6 — Discretise: radiosity matrix

Panels P_i (area A_i), J constant per panel:

    N_i  = A_i J_i                                   emitted rate [s^-1]
    F_ji = (1/A_j) int_{P_i} int_{P_j} K dA dA       view factor j -> i [-]
    Y_i  = int_{P_i} Phi_dir dA                      direct gate arrival rate [s^-1]

    N_i = (1 - zeta_i) ( sum_j F_ji N_j + Y_i )
    (I - D_{1-zeta} F^T) N = D_{1-zeta} Y

Same as Araki (JCP 406, 2020, 109146) Eq. (1).

### Step 7 — Outputs

Pumped rate: sum over pump panels of zeta_i * (sum_j F_ji N_j + Y_i).

Any moment psi(v) at an interior point x (Omega = (x - y)/r; no cos(theta_x)):

    <psi>(x) = integral_{walls+pump} V cos(theta_y)/r^2 J(y)
               [ integral psi(C Omega) C^2 Mhat(C; T_y) dC ] dA_y  + (gates, with f_gate)

Wall speed integrals:  int C^2 Mhat dC = 1/(pi vbar),  int C^3 Mhat dC = 1/pi,
int C^4 Mhat dC = (3/(4 pi)) sqrt(2 pi k T / m).

- density n = <1>; flux n u = <v>; pressure tensor P = m <v v> - m n u u;
  p = tr(P)/3; kinetic temperature T = p / (n k).
- In free-molecular flow P is anisotropic and T is a translational kinetic temperature
  of a non-Maxwellian mixture. Pressure on a wall = normal momentum flux (arriving +
  re-emitted), not tr(P)/3. Model any gauge the way it actually measures.
- Check: a point surrounded by walls at T_w (no pump, no gates) must give
  n = 4J/vbar, u = 0, p = n k T_w, T = T_w.

## 2D (extruded) box

- Integrating over the out-of-plane direction turns K into the 2D kernel
  cos(theta_x) cos(theta_y) / (2 r)  (per unit length).
- View factors in the 2D box: the box is convex with no obstructions, so V = 1 between
  panels on different walls and F = 0 between panels on the same straight wall.
  For two straight panels, the exact 2D view factor is the crossed-string rule
  (just distances between end points):
      F_ij = [(crossed_1 + crossed_2) - (uncrossed_1 + uncrossed_2)] / (2 L_i)
- Gate source in 2D: the out-of-plane velocity component is integrated out, so an
  out-of-plane drift does not affect the fluxes. Exact 2D form: see next section.

### Gate source in 2D for drifting Maxwellians (derived and approved 2026-12-03)

Gate input: per gate a sum of drifting Maxwellians, component k with density n_k, temperature
T_k and 3D drift V_k. n_k is the density of the full Maxwellian OUTSIDE the gate; only its
inward half (v . n > 0) enters.

1. Only the in-plane velocity w matters. Integrating f over v_z:

       g(w) = n (beta/pi) exp(-beta |w - U|^2),   U = (V_x, V_y),   beta = m / (2 k T)

   V_z drops out (same as integrating the 3D kernel of Step 4 over the extrusion direction).

2. In-plane direction e(alpha) = cos(alpha) n_g + sin(alpha) t_g, alpha in (-pi/2, pi/2)
   measured from the gate's inward normal n_g toward its tangent t_g. Rate per metre depth
   leaving gate element ds into dalpha: ds dalpha cos(alpha) G(alpha), with (a = U . e(alpha))

       G(alpha) = int_0^inf w^2 g(w e) dw
                = (n/pi) [ (a/2) e^{-beta U^2}
                           + (sqrt(pi beta)/2) (a^2 + 1/(2 beta)) e^{-beta (U^2 - a^2)} erfc(-sqrt(beta) a) ]

   Derivation. e(alpha) is the 2D counterpart of Omega (one angle instead of two); w = |w| is
   the in-plane speed sqrt(v_x^2 + v_y^2), not the 3D speed C. In polar coordinates
   w = w e(alpha), d^2w = w dw dalpha and w . n_g = w cos(alpha), so the rate through ds with
   velocity in d^2w is (w . n_g) g d^2w ds = ds dalpha cos(alpha) w^2 g(w e) dw; integrating
   over w gives G. For fixed alpha, a = U . e is a constant (no w in it).

   A. Complete the square: |w e - U|^2 = w^2 - 2 w a + U^2 = (w - a)^2 + (U^2 - a^2). The
      factor without w comes out of the integral:

          G = n (beta/pi) e^{-beta (U^2 - a^2)} I,     I = int_0^inf w^2 e^{-beta (w - a)^2} dw

   B. Shift xi = w - a (only the integration variable changes; a stays a constant):

          I = int_{-a}^inf (xi + a)^2 e^{-beta xi^2} dxi = I_2 + 2 a I_1 + a^2 I_0,
          I_k = int_{-a}^inf xi^k e^{-beta xi^2} dxi

   C. I_0 = (sqrt(pi) / (2 sqrt(beta))) erfc(-sqrt(beta) a)        (t = sqrt(beta) xi)
      I_1 = e^{-beta a^2} / (2 beta)                                 (d/dxi e^{-beta xi^2} = -2 beta xi e^{-beta xi^2})
      I_2 = -a e^{-beta a^2} / (2 beta) + I_0 / (2 beta)            (by parts: f = xi, dg = xi e^{-beta xi^2} dxi,
                                                                     g = -e^{-beta xi^2}/(2 beta); boundary term
                                                                     is 0 at infinity, +a e^{-beta a^2}/(2 beta) at -a)

   D. I = a e^{-beta a^2} / (2 beta) + (a^2 + 1/(2 beta)) I_0

   E. Multiply by n (beta/pi) e^{-beta (U^2 - a^2)}: the first term gives (n/pi)(a/2) e^{-beta U^2}
      (the a^2 exponents cancel), the second (n/pi)(sqrt(pi beta)/2)(a^2 + 1/(2 beta))
      e^{-beta (U^2 - a^2)} erfc(-sqrt(beta) a). Each step checked numerically (stop 3a walkthrough,
      gate 1 at alpha = -0.5 rad: I_0, I_1, I_2, I and G agree with quadrature to 10 digits).

3. Inflow per unit gate length (U_n = U . n_g):

       gamma = int cos(alpha) G(alpha) dalpha
             = n [ e^{-beta U_n^2} / (2 sqrt(pi beta)) + (U_n / 2) erfc(-sqrt(beta) U_n) ]

   For U = 0: G = n / (4 sqrt(pi beta)) is constant (cosine law) and gamma = n vbar / 4.
   Both formulas checked numerically against brute-force integration (1e-10).

4. "Adapted view factor". Cumulative angular emission distribution of a gate (sum over components):

       H(alpha) = sum_k int_{-pi/2}^{alpha} cos(a') G_k(a') da' / sum_k gamma_k

   Cosine law: H = (1 + sin alpha)/2; integrating it along the gate gives exactly the
   crossed-string rule. For drift H is tabulated once (depends on the Maxwellians, not on
   the geometry). Numerically, H is normalised by its own numerical total so that
   H(pi/2) = 1 exactly; then sum_i Ftilde_gi = 1 and the model conserves Gamma_g exactly
   (user decision 2026-12-03). With alpha_1(s), alpha_2(s) the directions from gate point s to the two
   end points of panel i (0 for panels on the gate's own line):

       Ftilde_gi = (1 / L_g) int_g |H(alpha_2(s)) - H(alpha_1(s))| ds
       Y_i = sum_g Gamma_g Ftilde_gi,     Gamma_g = L_g sum_k gamma_k

   Total gate flux times the ordinary view factor is exact only without in-plane drift: a
   sideways drift at speed ratio 0.3 already splits the flux 66/34 instead of 50/50.

   Names (particle-transport terms; radiometry counterpart in brackets):

       G(alpha)            angular particle flux [m^-2 s^-1 rad^-1]   (radiance; constant = diffuse)
       cos(alpha) G(alpha) angular current through the gate            (intensity per unit length)
       gamma               inward partial current, all angles [m^-2 s^-1]
       cos(alpha) G/gamma  angular emission probability density [rad^-1]
       H(alpha)            cumulative angular emission distribution (CDF of the emission angle) [-]
       Gamma_g             gate inflow rate per metre depth [s^-1 m^-1]

   Why H. From one gate point s, gas flies in straight lines; in the convex box every
   direction between alpha_1(s) (towards p0 of panel i) and alpha_2(s) (towards p1) hits
   panel i first, and no other direction does. The fraction of the gas from s landing on
   panel i is the window integral

       int_{alpha_1}^{alpha_2} cos G dalpha / gamma = H(alpha_2) - H(alpha_1)

   (both integrals start at -pi/2; |.| because alpha_2 < alpha_1 depending on orientation).
   H is a point-source result: the window moves with s, so Ftilde is the INTEGRAL of the
   window fraction over the gate, not one point times L_g. Only the amount emitted
   (gamma per metre) is the same along the gate, hence Gamma_g = L_g gamma. Ignoring this
   is badly wrong next to the gate's ends (gate 1 to the left-wall panel at its corner:
   midpoint only 0.0037, integral 0.0284). The code uses 16 Gauss points per gate panel;
   converged from 8 on; without drift Ftilde matches crossed-string to 2.6e-8 (floor set
   by linear interpolation in the 4001-point H table).
   Cosine law: |H(alpha_2) - H(alpha_1)| = |sin alpha_2 - sin alpha_1| / 2, and along the
   emitting panel d|q - s|/ds = -sin(alpha_q), so the s-integral reduces to distances: the
   crossed-string rule is Ftilde for H = (1 + sin alpha)/2. With drift there is no such
   reduction, so the s-integral is done numerically.
- Density/moments in 2D: see "Moments in 2D" below (Araki's 3D density formula does not
  carry over directly).

### Moments in 2D: density, flow, temperature, pressure (derived and approved 2026-12-03)

Decisions: pressure is the familiar p = n k T with T the kinetic temperature
(p = tr(P)/3). All walls and the pump at one uniform T_w = 300 K. Moments are evaluated at
the nodes of a gmsh triangle mesh of the interior (same mesh size as the panels,
conforming to them). Note for later: a sub-divertor gauge does not measure p = n k T;
when comparing with gauge readings, model the gauge the way it actually measures (e.g.
the normal momentum or particle flux on its sensing surface).

1. Velocity v = (w e_phi, v_z): in-plane speed w >= 0, in-plane direction of motion
   e_phi = (cos phi, sin phi), out-of-plane v_z; d^3v = w dw dphi dv_z. Free streaming:
   f(x, v) = f(y(phi), v), with y(phi) the boundary point found by tracing back from x
   against e_phi; y depends only on phi, and in the convex box each phi hits one point:

       <psi>(x) = int_0^{2 pi} dphi int_0^inf w dw int dv_z psi(w e_phi, v_z) f_{y(phi)}(w e_phi, v_z)

2. Every source is (a sum of) Maxwellians restricted to directions leaving the boundary:
   a gate component (n, beta = m/(2kT), drift V = (U, V_z)); a wall/pump panel with
   emitted flux J at T_w is the same with U = 0, V_z = 0 and n_w = 2 sqrt(pi beta_w) J.
   With a = U . e_phi, x = sqrt(beta) a:

       A(phi) = n (beta/pi) exp(-beta (U^2 - a^2))
       K_1 = [ exp(-x^2) + sqrt(pi) x erfc(-x) ] / (2 beta)
       K_2 = a exp(-x^2) / (2 beta) + (sqrt(pi)/(2 sqrt(beta))) (a^2 + 1/(2 beta)) erfc(-x)
       K_3 = (a^2 + 1/beta) exp(-x^2) / (2 beta) + (sqrt(pi) a/(2 sqrt(beta))) (a^2 + 3/(2 beta)) erfc(-x)

   Moment densities per radian:
       density A K_1;  particle flux in-plane A K_2 e_phi, z A K_1 V_z;
       momentum flux (m <v v>) in-plane m A K_3 e_phi e_phi, zz m A K_1 (V_z^2 + 1/(2 beta)),
       in-plane/z m A K_2 V_z e_phi.
   (A K_2 = G of the gate source.) Checked against brute-force integration to 1e-10.

3. Wall/pump panel i (U = 0): A K_1 = sqrt(beta_i/pi) J_i, A K_2 = J_i/2,
   A K_3 = J_i/sqrt(pi beta_i), zz: J_i/(2 sqrt(pi beta_i)). With J constant per panel and
   [phi_1, phi_2] the directions of motion from the panel's end points to x
   (theta_i = phi_2 - phi_1, the angle the panel subtends at x):

       E_i = (sin phi_2 - sin phi_1, cos phi_1 - cos phi_2)
       Q_i: xx = theta_i/2 + (sin 2phi_2 - sin 2phi_1)/4, yy = theta_i/2 - (sin 2phi_2 - sin 2phi_1)/4,
            xy = (cos 2phi_1 - cos 2phi_2)/4
       n += sqrt(beta_i/pi) J_i theta_i;   n u += (J_i/2) E_i;
       M_ip += m J_i/sqrt(pi beta_i) Q_i;  M_zz += m J_i/(2 sqrt(pi beta_i)) theta_i

   The wall temperature enters here for the first time.

4. Gates: sum the item-2 densities over the components and integrate over the directions
   under which the gate is seen from x (Gauss-Legendre). Zero drift reduces to item 3
   with J = n vbar / 4.

5. u = (n u)/n;  P = M - m n u u;  T = tr(P)/(3 n k);  p = n k T = tr(P)/3.
   P is anisotropic and T is a kinetic temperature (Step 7).

6. Checks: (1) closed box at T_w with uniform J: n = 4 J / vbar, u = 0, P isotropic,
   T = T_w; (2) no pump, gates at rest with T_g = T_w: uniform Maxwellian n = n_g,
   u = 0, T = T_g; (3) net downward particle flux through any horizontal line = pumped
   rate; (4) gate at rest = wall panel with J = n vbar / 4; (5) TPMC track-length
   estimator per cell. Checks 2 and 3 already verified with a prototype (n/n_g = 1 to
   2e-8; flux/pumped = 1 to 2e-4 at mesh 0.02 m, exact at 0.005 m).

7. Limits: J constant per panel, so the error is O(panel size), largest near the
   boundary and in corners. On the boundary itself the containing panel subtends
   theta = pi (limit from inside).

## Checks for the code

1. Reciprocity: A_i F_ij = A_j F_ji.
2. Closure: sum_i F_ji = 1 over all panels including gates.
3. Conservation: gate inflow = pumped + flux leaving back through the gates.
4. Equilibrium: closed box at uniform T_w (no pump, gates closed as walls) gives uniform
   J and n = 4J/vbar.
5. Benchmark: 2D channel/slit transmission probability vs Clausing-type reference values.
6. Mesh convergence: results converge as panels are refined.

## Open items

- ~~Exact 2D gate source term Phi_dir for a drifting Maxwellian~~ (resolved, see "Gate
  source in 2D for drifting Maxwellians").
- ~~2D formulas for density/pressure/temperature at interior points~~ (resolved, see
  "Moments in 2D").
- Gauge model: what a sub-divertor gauge actually reads (later; see "Moments in 2D").
- Comparison with EIRENE: undecided.
