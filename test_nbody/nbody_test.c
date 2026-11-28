/* nbody_test.c

   Known-answer tests for the N-body integrators of FARGO3D, run
   without hydrodynamics.

   The driver is linked against FARGO3D's own src/integrator_ias15.c
   (AdvanceSystemIAS15, which calls REBOUND's IAS15 through librebound)
   and src/runge_kutta.c (AdvanceSystemRK5), so the code under test is
   exactly the code used in production. It feeds
   them the same sequence of timesteps that FARGO3D's main loop
   produces: a CFL timestep dt, with the last step of each output
   interval DT shortened so that the interval ends exactly on DT (see
   main.c). RK5 is called with the same sub-cycling as in
   compute_potential() (potential.c).

   Systems (heliocentric coordinates, code units G = MSTAR = 1, so that
   with R0 = 1 AU one year is 2*pi time units):

     kepler : one planet of mass m on an orbit with semi-major axis a
              and eccentricity e, started at pericenter. Compared to
              the exact Kepler solution by plot_tests.py.
     oss    : the outer solar system (Jupiter, Saturn, Uranus,
              Neptune), initial conditions from REBOUND's
              examples/outer_solar_system, with the mass of the Sun set
              to 1.

   With IndirectTerm = YES and FeelOthers = YES the heliocentric FARGO3D
   equations of motion are exactly the Newtonian (N+1)-body problem, so
   the barycentric energy and angular momentum are conserved.

   Usage:
     nbody_test -i <ias15|rk5> -s <kepler|oss> [options]
   Options (defaults in brackets):
     -n   <nDT>   number of output intervals DT to integrate  [1000000]
     -dt  <dt>    CFL ("hydro") timestep                       [0.038]
     -DT  <DT>    output interval                              [6.28318]
     -a   <a>     kepler: semi-major axis                      [3.0]
     -e   <e>     kepler: eccentricity                         [0.05]
     -m   <m>     kepler: planet mass                          [9.5511e-4]
     -eps <eps>   IAS15 epsilon                                [1e-9]
     -sub <n>     RK5 sub-cycles per hydro step                [5]

   Output (stdout): '#' header lines with the run parameters, then one
   line per checkpoint (log-spaced in the number of intervals DT):
     iDT  t_hi  t_lo  dE/E  |dL|/|L|  then x y z vx vy vz for each body
   t_hi + t_lo is the exact elapsed time (compensated TwoSum), which
   differs from a naive running sum by up to ~1e-8 after 1e8 steps.
   A final '#' line gives the CPU time per hydro step.
*/
#define __LOCAL
#include "fargo3d.h"
#undef __LOCAL
#include <time.h>

#ifdef REBOUND
/* Version information, defined in REBOUND (librebound). */
extern const char* reb_version_str;
extern const char* reb_githash_str;
#endif

/* FARGO3D helpers used by the integrators (normally in LowTasks.c). */
void masterprint(const char *t, ...) { va_list ap; va_start(ap, t); vfprintf(stderr, t, ap); va_end(ap); }
void mastererr(const char *t, ...)   { va_list ap; va_start(ap, t); vfprintf(stderr, t, ap); va_end(ap); }
void prs_error(char *s) { fprintf(stderr, "%s\n", s); exit(1); }

static double thi = 0.0, tlo = 0.0;
static void time_add(double dt) { /* TwoSum: thi + tlo is the exact sum of all dt */
  double s = thi + dt, bp = s - thi;
  tlo += (thi - (s - bp)) + (dt - bp);
  thi = s;
}

static void alloc_sys(int n) {
  int i;
  Sys = (PlanetarySystem *)calloc(1, sizeof(PlanetarySystem));
  Sys->nb = n;
  Sys->x  = calloc(n+1, sizeof(real)); Sys->y  = calloc(n+1, sizeof(real)); Sys->z  = calloc(n+1, sizeof(real));
  Sys->vx = calloc(n+1, sizeof(real)); Sys->vy = calloc(n+1, sizeof(real)); Sys->vz = calloc(n+1, sizeof(real));
  Sys->mass = calloc(n+1, sizeof(real));
  Sys->FeelOthers = calloc(n+1, sizeof(boolean));
  Sys->FeelDisk   = calloc(n+1, sizeof(boolean));
  for (i = 0; i < n; i++) Sys->FeelOthers[i] = YES;
}

/* Barycentric energy and angular momentum of star + planets, computed
   from the heliocentric positions and velocities. */
static void energy_L(double *E, double L[3]) {
  int n = Sys->nb, i, j;
  double M = MSTAR, Xs[3] = {0,0,0}, Vs[3] = {0,0,0}, ke, pe = 0.0;
  for (i = 0; i < n; i++) {
    double m = Sys->mass[i];
    M += m;
    Xs[0] -= m*Sys->x[i];  Xs[1] -= m*Sys->y[i];  Xs[2] -= m*Sys->z[i];
    Vs[0] -= m*Sys->vx[i]; Vs[1] -= m*Sys->vy[i]; Vs[2] -= m*Sys->vz[i];
  }
  for (i = 0; i < 3; i++) { Xs[i] /= M; Vs[i] /= M; }
  ke = 0.5*MSTAR*(Vs[0]*Vs[0]+Vs[1]*Vs[1]+Vs[2]*Vs[2]);
  L[0] = MSTAR*(Xs[1]*Vs[2]-Xs[2]*Vs[1]);
  L[1] = MSTAR*(Xs[2]*Vs[0]-Xs[0]*Vs[2]);
  L[2] = MSTAR*(Xs[0]*Vs[1]-Xs[1]*Vs[0]);
  for (i = 0; i < n; i++) {
    double m = Sys->mass[i];
    double Xb[3] = {Sys->x[i]+Xs[0], Sys->y[i]+Xs[1], Sys->z[i]+Xs[2]};
    double Vb[3] = {Sys->vx[i]+Vs[0], Sys->vy[i]+Vs[1], Sys->vz[i]+Vs[2]};
    ke += 0.5*m*(Vb[0]*Vb[0]+Vb[1]*Vb[1]+Vb[2]*Vb[2]);
    L[0] += m*(Xb[1]*Vb[2]-Xb[2]*Vb[1]);
    L[1] += m*(Xb[2]*Vb[0]-Xb[0]*Vb[2]);
    L[2] += m*(Xb[0]*Vb[1]-Xb[1]*Vb[0]);
    pe -= G*MSTAR*m/sqrt(Sys->x[i]*Sys->x[i]+Sys->y[i]*Sys->y[i]+Sys->z[i]*Sys->z[i]);
    for (j = i+1; j < n; j++) {
      double dx = Sys->x[i]-Sys->x[j], dy = Sys->y[i]-Sys->y[j], dz = Sys->z[i]-Sys->z[j];
      pe -= G*m*Sys->mass[j]/sqrt(dx*dx+dy*dy+dz*dz);
    }
  }
  *E = ke + pe;
}

static void print_state(void) {
  int i;
  for (i = 0; i < Sys->nb; i++)
    printf(" %.17g %.17g %.17g %.17g %.17g %.17g", Sys->x[i], Sys->y[i], Sys->z[i], Sys->vx[i], Sys->vy[i], Sys->vz[i]);
  printf("\n");
}

static void usage(void) {
  fprintf(stderr, "usage: nbody_test -i <ias15|rk5> -s <kepler|oss> [-n nDT] [-dt dt] [-DT DT] [-a a] [-e e] [-m m] [-eps eps] [-sub n]\n");
  exit(1);
}

int main(int argc, char **argv) {
  const char *integ = NULL, *system = NULL;
  double DT = 6.28318, dtcfl = 0.038, a = 3.0, e = 0.05, m = 9.5511e-4, eps = 1e-9;
  long nDT = 1000000, iDT, next_out = 1, ncalls = 0;
  int sub = 5, use_ias15, i, s;
  double E0, L0[3], E, L[3], L0n;
  clock_t c0;

  for (i = 1; i < argc; i++) {
    if (i+1 >= argc) usage();
    if      (!strcmp(argv[i], "-i"))   integ  = argv[++i];
    else if (!strcmp(argv[i], "-s"))   system = argv[++i];
    else if (!strcmp(argv[i], "-n"))   nDT    = atol(argv[++i]);
    else if (!strcmp(argv[i], "-dt"))  dtcfl  = atof(argv[++i]);
    else if (!strcmp(argv[i], "-DT"))  DT     = atof(argv[++i]);
    else if (!strcmp(argv[i], "-a"))   a      = atof(argv[++i]);
    else if (!strcmp(argv[i], "-e"))   e      = atof(argv[++i]);
    else if (!strcmp(argv[i], "-m"))   m      = atof(argv[++i]);
    else if (!strcmp(argv[i], "-eps")) eps    = atof(argv[++i]);
    else if (!strcmp(argv[i], "-sub")) sub    = atoi(argv[++i]);
    else usage();
  }
  if (!integ || !system) usage();
  if (strcmp(integ, "ias15") && strcmp(integ, "rk5")) usage();
  if (strcmp(system, "kepler") && strcmp(system, "oss")) usage();
  use_ias15 = !strcmp(integ, "ias15");

  /* FARGO3D parameters used by the N-body code (std/stdpar.par defaults,
     with IndirectTerm = YES). */
  strcpy(NBODYINTEGRATOR, use_ias15 ? "IAS15" : "RK5");
  strcpy(IAS15ADAPTIVEMODE, "PRS23");
  IAS15EPSILON = eps;
  IAS15MINDT   = 0.0;
  INDIRECTTERM = YES;
  RELEASEDATE  = 0.0;
  PhysicalTime = 0.0;

  if (!strcmp(system, "kepler")) {
    alloc_sys(1);
    Sys->mass[0] = m;
    Sys->x[0]  = a*(1.0-e);  /* pericenter: r.v = 0 exactly */
    Sys->vy[0] = sqrt(G*(MSTAR+m)*(1.0+e)/(a*(1.0-e)));
  } else {
    /* REBOUND examples/outer_solar_system: barycentric positions [AU]
       and velocities [AU/day] with G = k^2. Converted to heliocentric
       coordinates in FARGO3D units (G = MSTAR = 1, time unit 1/k days). */
    const double k = 0.01720209895;
    const double pos[5][3] = {
      {-4.06428567034226e-3, -6.08813756435987e-3, -1.66162304225834e-6},  /* Sun */
      {+3.40546614227466e+0, +3.62978190075864e+0, +3.42386261766577e-2},  /* Jupiter */
      {+6.60801554403466e+0, +6.38084674585064e+0, -1.36145963724542e-1},  /* Saturn */
      {+1.11636331405597e+1, +1.60373479057256e+1, +3.61783279369958e-1},  /* Uranus */
      {-3.01777243405203e+1, +1.91155314998064e+0, -1.53887595621042e-1}}; /* Neptune */
    const double vel[5][3] = {
      {+6.69048890636161e-6, -6.33922479583593e-6, -3.13202145590767e-9},
      {-5.59797969310664e-3, +5.51815399480116e-3, -2.66711392865591e-6},
      {-4.17354020307064e-3, +3.99723751748116e-3, +1.67206320571441e-5},
      {-3.25884806151064e-3, +2.06438412905916e-3, -2.17699042180559e-5},
      {-2.17471785045538e-4, -3.11361111025884e-3, +3.58344705491441e-5}};
    const double mass[4] = {1./1047.355, 1./3501.6, 1./22869., 1./19314.};
    alloc_sys(4);
    for (i = 0; i < 4; i++) {
      Sys->mass[i] = mass[i];
      Sys->x[i]  = pos[i+1][0]-pos[0][0];
      Sys->y[i]  = pos[i+1][1]-pos[0][1];
      Sys->z[i]  = pos[i+1][2]-pos[0][2];
      Sys->vx[i] = (vel[i+1][0]-vel[0][0])/k;
      Sys->vy[i] = (vel[i+1][1]-vel[0][1])/k;
      Sys->vz[i] = (vel[i+1][2]-vel[0][2])/k;
    }
  }

  printf("# integrator=%s system=%s nbodies=%d nDT=%ld dt=%.17g DT=%.17g a=%.17g e=%.17g m=%.17g epsilon=%.17g rk5_substeps=%d\n",
	 integ, system, Sys->nb, nDT, dtcfl, DT, a, e, m, eps, sub);
#ifdef REBOUND
  if (use_ias15) printf("# rebound_version=%s rebound_githash=%s\n", reb_version_str, reb_githash_str);
#endif
  printf("# columns: iDT t_hi t_lo dE/E |dL|/|L0| then (x y z vx vy vz) per body, heliocentric, G=MSTAR=1\n");

  energy_L(&E0, L0);
  L0n = sqrt(L0[0]*L0[0]+L0[1]*L0[1]+L0[2]*L0[2]);
  printf("0 0 0 0 0");
  print_state();

  c0 = clock();
  for (iDT = 1; iDT <= nDT; iDT++) {
    double dtemp = 0.0, dt;
    while (dtemp < DT) {              /* same logic as the DT loop in main.c */
      dt = dtcfl;
      dtemp += dt;
      if (dtemp > DT) dt = DT - (dtemp-dt);
      if (use_ias15) {
	AdvanceSystemIAS15(dt);
      } else {
	for (s = 0; s < sub; s++)       /* same sub-cycling as compute_potential() */
	  AdvanceSystemRK5(1.0/((double)(sub))*dt);
      }
      PhysicalTime += dt;
      time_add(dt);
      ncalls++;
    }
    if (iDT == next_out || iDT == nDT) {
      double dLn;
      long nn;
      energy_L(&E, L);
      dLn = sqrt((L[0]-L0[0])*(L[0]-L0[0])+(L[1]-L0[1])*(L[1]-L0[1])+(L[2]-L0[2])*(L[2]-L0[2]));
      printf("%ld %.17g %.17g %.6e %.6e", iDT, thi, tlo, (E-E0)/E0, dLn/L0n);
      print_state();
      fflush(stdout);
      nn = (long)(next_out*1.1);      /* ~25 checkpoints per decade */
      next_out = (nn > next_out) ? nn : next_out+1;
    }
  }
  printf("# hydro_steps=%ld cpu_seconds=%.3f us_per_hydro_step=%.4f\n", ncalls,
	 (double)(clock()-c0)/CLOCKS_PER_SEC, 1e6*(double)(clock()-c0)/CLOCKS_PER_SEC/ncalls);
  return 0;
}
