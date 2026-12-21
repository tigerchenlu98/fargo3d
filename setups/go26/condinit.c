#include "fargo3d.h"

/* GO26 pilot: initial conditions.

   Disc of Greenfield & Owen (2026, MNRAS 546, stag171), Sec. 2.1:
     Sigma_bg(R) = SIGMA0 (R/R0)^(-SIGMASLOPE)        (SIGMASLOPE = 1)
     h(R)        = ASPECTRATIO (R/R0)^FLARINGINDEX   (0.02, 0.25)
   Locally isothermal, c_s = h v_K, alpha viscosity, so nu ~ R and the
   disc is in viscous steady state with v_R = -3 nu/(2R) = constant.

   Gap seeds (if GAPSEED is non-zero): Duffell (2020), eqs. 9, 10, 13,
   16, 23 and 24, one depletion factor f_i(R) per planet, computed with
   that planet's mass ratio q_i = m_i/MSTAR, the run's ALPHA and the
   local aspect ratio h(a_i), centred on the planet's initial orbital
   radius a_i. The factors are combined with the pilot's overlap rule
       Sigma = max(DENSITYFLOOR, Sigma_bg * min(1, f_1, ..., f_N)).
   GAPDEPTHCAP = 1 additionally bounds each factor from below by
   Duffell's eq. 14 depth for the unstable regime, 0.015 exp(-600 q).
   The pilot uses it: our planets have q/q_w = 5-156, far beyond the
   q/q_w <~ 1 where Duffell calibrated the (q/q_w)^3 depth term, and the
   uncapped seeds are ~1e3 times deeper than the Sigma_gap/Sigma_0 ~ 1e-2
   that GO26 (Sec. 4.3) obtained for 1-2 MJ in this disc.

   Velocities: v_phi from radial force balance with the pressure
   gradient of the gapped, locally isothermal gas (inertial frame, then
   shifted to the frame rotating at OMEGAFRAME); v_R = -3 nu/(2R)
   evaluated at the staggered radial faces.

   On a fresh start the master process writes the profiles to
   ic_profiles.dat in the output directory (one line per radius of the
   global mesh): r, Sigma_bg, f_1..f_N, Sigma_init, v_phi, v_R, c_s.
   The Python reference implementation is go26_pilot/go26_ic.py. */

#define GO26_MAXPL 16

static int  gap_np = 0;
static real gap_a[GO26_MAXPL];
static real gap_q[GO26_MAXPL];

static real go26_h(real r) {
  return ASPECTRATIO*pow(r/R0, FLARINGINDEX);
}

/* Duffell (2020) depletion factor Sigma/Sigma_0 of planet n at radius r. */
static real duffell_factor(real r, int n) {
  real a = gap_a[n];
  real q = gap_q[n];
  real mach = 1.0/go26_h(a);
  real q_nl = 1.04*pow(mach, -3.0);                        /* eq. 10 */
  real q_w  = 34.0*q_nl*sqrt(ALPHA*mach);                  /* eq. 13 */
  real d    = 7.0*pow(mach, 1.5)/pow(ALPHA, 0.25);         /* eq. 16 */
  real x    = pow(r/a, 1.0/6.0) - 1.0;
  real x6   = x*x*x*x*x*x;
  real qt   = q/cbrt(1.0 + d*d*d*x6);                      /* eq. 23 */
  real delta;
  real f;
  if (qt < q_nl)                                           /* eq. 9  */
    delta = 1.0;
  else
    delta = 1.0/sqrt(qt/q_nl) + pow(qt/q_w, 3.0);
  f = 1.0/(1.0 + (0.45/(3.0*M_PI))*qt*qt*pow(mach, 5.0)/ALPHA*delta); /* eq. 24 */
  if (GAPDEPTHCAP) {
    real fcap = 0.015*exp(-600.0*q);                       /* eq. 14 */
    if (f < fcap) f = fcap;
  }
  return f;
}

static real go26_sigma_bg(real r) {
  return SIGMA0*pow(r/R0, -SIGMASLOPE);
}

static real go26_fmin(real r) {
  int n;
  real f, fmin = 1.0;
  for (n = 0; n < gap_np; n++) {
    f = duffell_factor(r, n);
    if (f < fmin) fmin = f;
  }
  return fmin;
}

static real go26_sigma(real r) {
  real s = go26_sigma_bg(r);
  if (GAPSEED) s *= go26_fmin(r);
  if (s < DENSITYFLOOR) s = DENSITYFLOOR;
  return s;
}

/* Complete elliptic integral of the first kind K(m), parameter m = k^2,
   by the arithmetic-geometric mean. */
static real ellipk(real m) {
  real a = 1.0, b = sqrt(1.0 - m), c;
  int n;
  for (n = 0; n < 60; n++) {
    c = 0.5*(a + b);
    b = sqrt(a*b);
    a = c;
    if (fabs(a - b) < 1e-15*a) break;
  }
  return M_PI/(2.0*a);
}

/* Azimuthal average of the planets' potential at radius r, with the
   softening that FARGO3D uses for the gas (ThicknessSmoothing times H
   at the planet's distance to the star):
   <-G m / sqrt(r^2 + a^2 - 2 a r cos(phi) + eps^2)>_phi
     = -(2 G m / pi) K(m) / sqrt((r+a)^2 + eps^2),
   m = 4 a r / ((r+a)^2 + eps^2). The indirect terms average to zero. */
static real planets_pot_m0(real r) {
  int n;
  real a, eps, s2, pot = 0.0;
  for (n = 0; n < gap_np; n++) {
    a   = gap_a[n];
    eps = THICKNESSSMOOTHING*go26_h(a)*a;
    s2  = (r + a)*(r + a) + eps*eps;
    pot -= 2.0*G*gap_q[n]*MSTAR/M_PI*ellipk(4.0*a*r/s2)/sqrt(s2);
  }
  return pot;
}

/* Azimuthal velocity in the inertial frame, from the radial force
   balance of the gas: gravity of the star and axisymmetric part of the
   planets' gravity, and the pressure gradient of the gapped locally
   isothermal gas. The logarithmic derivative of Sigma uses a centred
   difference over one radial cell (DLNR), the scale the hydro solver
   resolves. */
static real go26_vphi(real r, real dlnr, int *bad) {
  real sp = go26_sigma(r*exp(0.5*dlnr));
  real sm = go26_sigma(r*exp(-0.5*dlnr));
  real dlnsig = (log(sp) - log(sm))/dlnr;
  real h = go26_h(r);
  real dr = 1e-5*r;
  real v2 = G*MSTAR/r*(1.0 + h*h*(dlnsig + 2.0*FLARINGINDEX - 1.0));
  if (PLANETGRAVITYINIT)
    v2 += r*(planets_pot_m0(r + dr) - planets_pot_m0(r - dr))/(2.0*dr);
  if (v2 <= 0.0) {
    *bad += 1;
    v2 = G*MSTAR/r;           /* should never happen: flagged in the log */
  }
  return sqrt(v2);
}

static real go26_vr(real r) {
  real h = go26_h(r);
  return -1.5*ALPHA*h*h*sqrt(G*MSTAR/r);     /* -3 nu/(2R), nu = alpha h^2 R^2 Omega_K */
}

static void go26_setup_gaps() {
  int n;
  gap_np = 0;
  if (Sys == NULL) return;
  if (Sys->nb > GO26_MAXPL) prs_error("GO26: too many planets for the gap seeds.");
  for (n = 0; n < Sys->nb; n++) {
    /* Initial orbital radius: the planets start on circular orbits */
    gap_a[n] = sqrt(Sys->x[n]*Sys->x[n] + Sys->y[n]*Sys->y[n] + Sys->z[n]*Sys->z[n]);
    gap_q[n] = Sys->mass[n]/MSTAR;
  }
  gap_np = Sys->nb;
}

static void go26_write_profiles(real dlnr) {
  FILE *f;
  char name[MAXLINELENGTH];
  int j, n, bad = 0;
  real r, smooth_mass = 0.0, init_mass = 0.0, rin, rout;
  if (!CPU_Master) return;
  sprintf(name, "%sic_profiles.dat", OUTPUTDIR);
  f = fopen_prs(name, "w");
  fprintf(f, "# GO26 pilot initial profiles on the global mesh (cell centres)\n");
  fprintf(f, "# Sigma0=%.12g alpha=%.6g h0=%.6g flaring=%.6g floor=%.6g gapseed=%d gapdepthcap=%d\n",
	  SIGMA0, ALPHA, ASPECTRATIO, FLARINGINDEX, DENSITYFLOOR, (int)GAPSEED, (int)GAPDEPTHCAP);
  for (n = 0; n < gap_np; n++)
    fprintf(f, "# planet %d: a=%.12g q=%.12g h(a)=%.8g\n", n, gap_a[n], gap_q[n], go26_h(gap_a[n]));
  fprintf(f, "# r Sigma_bg");
  for (n = 0; n < gap_np; n++) fprintf(f, " f_%d", n);
  fprintf(f, " Sigma_init v_phi v_R c_s\n");
  for (j = 0; j < NY; j++) {
    rin  = YMIN*exp(j*dlnr);
    rout = YMIN*exp((j+1)*dlnr);
    r = 0.5*(rin + rout);
    fprintf(f, "%.12g %.12g", r, go26_sigma_bg(r));
    for (n = 0; n < gap_np; n++) fprintf(f, " %.12g", duffell_factor(r, n));
    fprintf(f, " %.12g %.12g %.12g %.12g\n", go26_sigma(r), go26_vphi(r, dlnr, &bad),
	    go26_vr(r), go26_h(r)*sqrt(G*MSTAR/r));
    smooth_mass += go26_sigma_bg(r)*M_PI*(rout*rout - rin*rin);
    init_mass   += go26_sigma(r)*M_PI*(rout*rout - rin*rin);
  }
  fclose(f);
  masterprint("GO26: smooth gas mass on the mesh %.12g, initial gas mass %.12g (Msun)\n",
	      smooth_mass, init_mass);
  if (bad) masterprint("GO26: WARNING: v_phi^2 <= 0 at %d radii (set to Keplerian)\n", bad);
}

void Init() {

  OUTPUT(Density);
  OUTPUT(Energy);
  OUTPUT(Vx);
  OUTPUT(Vy);

  int i, j, k;
  int bad = 0;
  real r, rface, sig, vphi, vr, cs;
  real dlnr = log(YMAX/YMIN)/(real)NY;     /* uniform logarithmic spacing */

  real *rho  = Density->field_cpu;
  real *vx   = Vx->field_cpu;
  real *vy   = Vy->field_cpu;
  real *csf  = Energy->field_cpu;

  if (*SPACING != 'L' && *SPACING != 'l')
    prs_error("GO26: the setup assumes a logarithmic radial mesh (Spacing Log).");

  go26_setup_gaps();

  i = j = k = 0;
  for (j = 0; j < Ny+2*NGHY; j++) {
    r     = Ymed(j);
    rface = Ymin(j);
    sig   = go26_sigma(r);
    vphi  = go26_vphi(r, dlnr, &bad) - OMEGAFRAME*r;
    vr    = go26_vr(rface);
    cs    = go26_h(r)*sqrt(G*MSTAR/r);
    for (i = 0; i < Nx+2*NGHX; i++) {
      rho[l] = sig;
      vx[l]  = vphi;
      vy[l]  = vr;
      csf[l] = cs;
    }
  }
  if (bad) masterprint("GO26: WARNING: v_phi^2 <= 0 in %d local rings (set to Keplerian)\n", bad);

  if ((Restart == NO) && (Restart_Full == NO))
    go26_write_profiles(dlnr);
}

void CondInit() {
  Fluids[0] = CreateFluid("gas", GAS);
  SelectFluid(0);
  Init();
}
