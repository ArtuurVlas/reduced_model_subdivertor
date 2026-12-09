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
- Gates: open boundaries; inflow is prescribed, e.g. a drifting Maxwellian whose drift
  may point in any 3D direction. Of the gas arriving at a gate a fraction alpha (the
  absorbance, default 1) leaves; the rest is diffusely re-emitted (see Step 2).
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

Gates: zeta = alpha, the gate's absorbance (default 1, so J = 0); the prescribed emission
f_gate is carried separately as a source term (Phi_dir below). With alpha < 1 the gate
re-emits J = (1 - alpha) Phi diffusely, like a wall, at

    T_gate = sum_k gamma_k T_k / sum_k gamma_k     (gamma_k: inflow per area of component k)

or at a given T_reflect. The leaving rate of a gate is alpha times its arriving rate.
alpha < 1 assumes the prescribed inflow is fresh gas only: gas that left and came back
is the re-emitted part. An inflow that already contains returning gas (SOLPS's total
inward flux through the gate line) pairs with alpha = 1.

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
- View factors in the 2D box (the convex special case of "Arbitrary polygon geometry",
  part 3): the box is convex with no obstructions, so V = 1 between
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
   theta = pi (limit from inside). Where two panels meet (a mesh node on a side, or a
   corner) the limit depends on the direction from which x approaches: the code comes in
   along the inward normal (at a corner along the sum of the two normals), so at a node
   on a straight side each of the two panels subtends pi/2.

## Arbitrary polygon geometry (written 2026-12-09)

The boundary is now any closed simple polygon (a geometry file, see radiosity/geometry.py),
e.g. the JT-60SA sub-divertor. It is not convex: the dome and the pump pocket hide parts
of the wall from each other. Worked example throughout: the step shape
(geometries/step.toml), an L with one inward corner r = (0.2, 0.2), taken with ONE panel
per edge so every number can be checked by hand:

    pump    (0, 0)     -> (0.4, 0)        gate2   (0.2, 0.4) -> (0, 0.4)
    gate1   (0.4, 0)   -> (0.4, 0.2)      left    (0, 0.4)   -> (0, 0)
    step_h  (0.4, 0.2) -> (0.2, 0.2)      step_v  (0.2, 0.2) -> (0.2, 0.4)

(counter-clockwise, gas on the left; the region x > 0.2, y > 0.2 is outside the gas).

### 1. What changes and what does not

Nothing in the physics. The kernel of Step 4, the wall emission (Step 2), the gate source
G(alpha) and H(alpha), and the moment integrals of "Moments in 2D" are unchanged. What
changes is the visibility V(x, y) of Step 4, which in the box was always 1 between
panels on different walls. Every formula of the model can be read as an integral over
directions from a point x, where each direction lands on the FIRST boundary point the
straight line meets:

    <anything>(x) = int over directions psi of  (what the first hit y(psi) sends to x)

In the box the first hit in the directions between the two end points of panel i is
always panel i. In a non-convex polygon only part of panel i may be first, or nothing.
So the one new question is: from x, which part of each panel is seen first?

Notation: psi is a LOOKING direction from x towards the boundary; the direction of
motion of the gas arriving at x is phi = psi + pi (the "Moments in 2D" section uses phi).
Angles subtended are the same in both.

### 2. Visible pieces from a point

Definition. The visible pieces of panel i from x are the parts [q_a, q_b] of panel i
(q_a, q_b points on the panel, q_a nearer to p0) such that every looking direction from
x towards a point of [q_a, q_b] meets panel i before anything else. A panel has no piece
(fully hidden) or one. Two pieces would need an obstacle in front of the panel's middle
with both sides visible; the obstacle is part of the wall, so it must connect to the rest
of the boundary, and every way out crosses a line of sight to a visible point or the
panel itself. That cannot happen in a polygon without islands. (The code would handle
several pieces anyway.)

Why only the directions to panel END POINTS matter. Turn the looking direction psi slowly.
Along the ray the distance to each panel that the ray crosses changes continuously. The
panel seen first can only change when
  (a) a panel starts or stops being crossed by the ray: the ray passes through one of
      its end points, or
  (b) two panels are crossed at the same distance: they would meet at that point, which
      in a simple polygon happens only at a shared end point, so (b) is (a) again.
So the critical directions are the directions from x to all panel end points (these
include all polygon corners). Between two neighbouring critical directions the panel
seen first is the same for every psi; ONE ray in the middle of the interval tells which.

Recipe at a point x strictly inside the gas:
  1. psi_k = direction from x to every panel end point; sort.
  2. For each interval (psi_k, psi_k+1), around the full circle, cast a ray at the middle
     direction; its first hit (part 5) is the panel seen in the whole interval.
  3. The piece of that panel is cut out by the two bounding rays: where the ray psi_k
     meets the panel's line. If psi_k is the direction to an end point of that same
     panel, that end point is taken exactly (not recomputed).
  4. Neighbouring intervals with the same panel are joined. A panel that is fully
     visible then gives exactly [p0, p1].
The pieces of all panels cover every direction exactly once: the angles they subtend
add up to 2 pi. From a point ON a straight piece of boundary (a gate point, part 4) only
the half circle on the gas side is used (pi), and panels on that same line are never seen.

Worked example, x = (0.1, 0.35) in the upper arm of the step. Step 1, critical directions
(degrees, from the +x axis):

    (0, 0)  -105.95     r = (0.2, 0.2)  -56.31     (0.4, 0)  -49.40
    (0.4, 0.2)  -26.57  (0.2, 0.4)  26.57          (0, 0.4)  153.43

Step 2, middle rays:

    (-105.95, -56.31)  middle  -81.13  ->  pump    at (0.155, 0)
    ( -56.31, -49.40)  middle  -52.85  ->  step_v  at (0.2, 0.218)
    ( -49.40, -26.57)  middle  -37.98  ->  step_v  at (0.2, 0.272)
    ( -26.57,  26.57)  middle    0.00  ->  step_v  at (0.2, 0.35)
    (  26.57, 153.43)  middle   90.00  ->  gate2   at (0.1, 0.4)
    ( 153.43, 254.05)  middle  203.74  ->  left    at (0, 0.306)

The corners (0.4, 0) and (0.4, 0.2) give critical directions, but both are hidden behind
step_v: they only split step_v's interval, and step 4 joins it again.
Step 3, pump: from -105.95 (its own end point (0, 0)) to -56.31, the ray through r. That
ray meets y = 0 at x = 0.1 + 0.1 * 0.35/0.15 = 1/3. Visible piece of the pump:
(0, 0) -> (1/3, 0); the part from 1/3 to 0.4 is in the shadow of r. gate1 and step_h
have no piece (step_h is also seen from behind: its normal (0, -1) points away from x).
Step 4, angles subtended: pump 49.635, step_v 82.875, gate2 126.870, left 100.620;
sum 360.000 degrees.

### 3. Wall-wall view factors: crossed strings with taut strings

Result (Hottel's crossed strings with obstructions): with a, b the ends of panel i and
c, d the ends of panel j, both counter-clockwise (as in viewfactors.py),

    F_ij = [ g(a, c) + g(b, d) - g(b, c) - g(a, d) ] / (2 L_i)

where g(p, q) is the length of a string from p to q pulled TIGHT INSIDE THE GAS: the
straight distance |pq| if p sees q, otherwise the shortest path around the corners in
between. Same formula as the box, only the distance changes.

Derivation. It uses the step the box derivation already has ("Gate source", item 4, last
paragraph): for a cosine emitter H(alpha) = (1 + sin alpha)/2, and along the emitting
panel d|q - s|/ds = -sin alpha_q.

  A. From a point s on panel i, the fraction of its (cosine-law) emission that lands on
     panel j is the window over the visible piece of j (part 4 with H = (1 + sin)/2):

         w(s) = | sin alpha_2(s) - sin alpha_1(s) | / 2

     alpha_1, alpha_2 = the two bounding directions of the visible piece, measured from
     n_i toward t_i (s increases along t_i).
  B. Each bounding direction is the FIRST SEGMENT of a taut string from s to an end of j.
     If c is visible, the string s -> c is straight and the piece ends at c. If c is
     hidden behind a corner r, the piece ends where the ray from s through r (the shadow
     edge) meets j, and the taut string s -> c is s -> r -> ... -> c: its first segment
     points along that same ray.
  C. Moving s along t_i, only the first segment of the taut string changes length (the
     corners it wraps stay put), so

         d g(s, q)/ds = -sin beta_q(s)      beta_q = direction of the first segment

     exactly the box rule with |q - s| replaced by g(s, q).
  D. So w(s) = | d g(s, c)/ds - d g(s, d)/ds | / 2, and integrating along panel i from
     a to b:

         L_i F_ij = int_a^b w ds = [ g(a, c) - g(b, c) + g(b, d) - g(a, d) ] / 2

     which is the result.

Fully hidden pair gives exactly 0. If j is hidden from all of panel i behind one corner
r, all four strings run through r: g(p, q) = |pr| + |rq|. Then
g(a,c) + g(b,d) - g(b,c) - g(a,d) = (|ar| + |rc|) + (|br| + |rd|) - (|br| + |rc|) - (|ar| + |rd|)
= 0, term by term. No separate visibility test is needed.

Row sums are 1. Fix panel i and add F_ij over all other panels j. Going around the
boundary from b back to a, the end d of one panel is the start c of the next, so
sum_j [g(a, c_j) - g(a, d_j)] telescopes to g(a, b) - g(a, a) = L_i, and
sum_j [g(b, d_j) - g(b, c_j)] to g(b, a) - g(b, b) = L_i. Total 2 L_i: sum_j F_ij = 1,
exactly, shadows or not. (Panels on panel i's own straight line give 0 by the formula;
the code sets them, and the diagonal, to 0 as before.)

Reciprocity is built in: swapping i and j swaps (a, b) with (c, d), and g is symmetric,
so L_i F_ij = L_j F_ji exactly.

Why shortest paths bend only at inward (reflex) corners. A taut string is straight
except where it touches the wall. It can only rest against a corner that pokes into the
gas (interior angle > 180 degrees); at an outward corner (< 180 degrees) the string
would just cut across, shorter. So:

    1. reflex corners r_k: panel junctions where the boundary turns right (clockwise)
    2. D(r_k, r_l) = shortest path between reflex corners (straight if they see each
       other; then Floyd-Warshall over all of them)
    3. g(p, q) = |pq| if p sees q, else min over r_k seen from p and r_l seen from q of
       |p r_k| + D(r_k, r_l) + |r_l q|

In a convex shape there are no reflex corners, every pair sees each other, and g = |pq|:
the box is unchanged.
"p sees q" for two boundary points: no panel properly crosses the segment pq, and the
segment stays in the gas (touching the wall or running along it is allowed; a segment
through a corner is checked on both sides of the corner).

Worked example, pump -> gate2 in the step (a = (0, 0), b = (0.4, 0), c = (0.2, 0.4),
d = (0, 0.4); r = (0.2, 0.2)):

    g(a, c) = sqrt(0.2)            = 0.447214   straight (passes r at x = 0.1 < 0.2)
    g(b, d) = sqrt(0.32)           = 0.565685   straight, grazes r exactly
    g(b, c) = |br| + |rc| = sqrt(0.08) + 0.2 = 0.482843   bends at r
    g(a, d) = 0.4                               along the left wall

    F = (0.447214 + 0.565685 - 0.482843 - 0.4) / 0.8 = 0.1625704
    (all straight, as if there were no corner: 0.2071068)

Check of A-D: integrating the window w(s) of part 4 directly along the pump (40 000
points, visible pieces from radiosity/visibility.py) gives 0.1625703850, the formula
0.1625703850. At s = (0.3, 0) the visible part of gate2 is from (0.1, 0.4) (the ray from s
through r) to (0, 0.4); there d g(s, c)/ds = 0.4472136 = -sin of the direction s -> r.

Hidden example, gate1 -> gate2 (a = (0.4, 0), b = (0.4, 0.2)): all four strings pass r
(a -> d grazes it: |ad| = |ar| + |rd| = 0.565685), and F = 0 exactly.

### 4. Gate view factors and moments over visible pieces

Every existing formula takes a panel's two end points and turns them into the two
directions under which the panel is seen from x. With visible pieces, the SAME formula is
used with q_a, q_b in place of p0, p1, summed over the pieces: "use the part of the panel
you can see instead of the whole panel". For a convex shape every piece is the whole
panel, so nothing changes there.

Wall moments ("Moments in 2D", item 3): phi_1, phi_2 now come from q_a, q_b; the closed
form needs only these two angles, so per piece

    n += sqrt(beta_i/pi) J_i theta,   theta = angle the piece subtends at x,  etc.

summed over all pieces of all wall and pump panels.

Gate moments (item 4): Gauss-Legendre over the directions under which the VISIBLE part of
the gate is seen. Pieces of one gate that touch (end point of one = start of the next)
are joined first, so a fully visible gate is one range, as before.

Gate view factors ("Gate source", item 4). From gate point s the directions that hit
panel i first are exactly the directions to its visible pieces, so the window fraction is

    sum over pieces of i:  |H(alpha(q_b)) - H(alpha(q_a))|

with alpha(q) the gate angle of the direction from s to q (from the inward normal n_g
toward t_g). The pieces seen from s cover the half circle alpha in (-pi/2, pi/2) exactly
once, so summed over ALL panels the windows give H(pi/2) - H(-pi/2) = 1 at every gate
point. Hence sum_i Ftilde_gi = 1 stays exact and the model still conserves each gate's
inflow exactly, shadows or not.
What does change: as s moves along the gate, a shadow edge (the ray through r) sweeps
over panel i, and the window fraction has a kink there. Gauss-Legendre in s converges
more slowly across a kink. On the step the kinks fall on panel ends and 16 points per
gate panel stay exact; on JT-60SA they do not, and in the no-pump test (gates at rest at
T_w, which should give a uniform J) J is uniform to 1.6e-4 at mesh 0.02 m and 7.9e-5 at
0.01 m instead of to round-off. Splitting the Gauss rule at the kinks would remove this.
A gate point lies on the boundary: only the half circle on the gas side counts, and the
panels on the gate's own line are skipped (a point 1e-16 m off a diagonal gate would
otherwise see its own gate along grazing rays). A sliver narrower than 1e-9 rad at the
edge of the half circle whose middle ray meets nothing (a ray grazing along a diagonal
gate, past the next corner) is dropped: its weight in H is ~cos(alpha) ~ 0.

Worked example, gate2 at rest (cosine law, H = (1 + sin alpha)/2), gate point
s = (0.1, 0.4), n_g = (0, -1), t_g = (-1, 0). The ray from s through r meets the pump at
x = 0.3, so from s the pump is visible from (0, 0) to (0.3, 0):

    alpha to (0, 0)    =  14.04 deg  (sin  0.2425)
    alpha to (0.3, 0)  = -26.57 deg  (sin -0.4472)
    window = (0.2425 + 0.4472)/2 = 0.3449      (unobstructed, to (0.4, 0): 0.4213)

### 5. Monte Carlo: first hit on a polygon

A particle at pos moving along unit direction d. For panel i (from p0 to p1, e = p1 - p0)
solve pos + t d = p0 + u e (two equations, two unknowns; cross(a, b) = a_x b_y - a_y b_x):

    t = cross(p0 - pos, e) / cross(d, e),     u = cross(p0 - pos, d) / cross(d, e)

The ray crosses the panel if 0 <= u <= 1 and t > 0; the first hit is the smallest such t
over all panels. A particle leaving panel i sits on panel i's own line, where round-off
can give t ~ 1e-17 > 0. So a panel is not a candidate when the particle sits on its line
(within 1e-9 m) and moves to its gas side (d . n >= 0): moving away from a line it cannot
cross it. Every other panel counts for any t > 0, so a particle starting within 1e-9 m of
a convex corner still hits the panel just across that corner (a fixed eps on t would let
it slip out of the polygon there).
Panels parallel to d (cross(d, e) = 0) are never hit. The arc coordinate of the hit is
s = s0_i + u L_i, so the rest of the Monte Carlo (which panel, pump or gate, re-emission)
is unchanged. The same ray cast is step 2 of part 2.

Worked example: from x = (0.1, 0.35) along d = (1, -1)/sqrt(2):

    pump line    t = 0.4950, u = 1.125   (beyond (0.4, 0): not crossed)
    step_h line  t = 0.2121, u = 0.75    (crossed, but farther)
    step_v line  t = 0.1414, u = 0.25    first hit: (0.2, 0.25), s = 0.4+0.2+0.2+0.05 = 0.85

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
