/** \file integrator_ias15.c

IAS15 N-body integration of the planets, using the REBOUND library.

The planets can be integrated either with FARGO3D's fifth-order
Runge-Kutta integrator (runge_kutta.c; NbodyIntegrator RK5, the
default) or with IAS15, the 15th-order adaptive integrator of REBOUND
(NbodyIntegrator IAS15). For IAS15, FARGO3D calls REBOUND as a library
(librebound); no REBOUND source code is included in FARGO3D. Please
cite REBOUND (Rein & Liu 2012, A&A 537, A128), IAS15 (Rein & Spiegel
2015, MNRAS 446, 1424) and its timestep criterion (Pham, Rein &
Spiegel 2024, OJAp 7, 1).

Building. Set REBOUND_DIR, in the environment or on the make command
line, to a REBOUND source tree (version 5) in which the library has
been built ('make' in REBOUND_DIR/src produces librebound.so). For
example:
    export REBOUND_DIR=$HOME/rebound
    make clean; make SETUP=fargo
Without REBOUND_DIR, FARGO3D is built without REBOUND and stops with an
error message if NbodyIntegrator IAS15 is requested. Run 'make clean'
after setting or unsetting REBOUND_DIR.

How the coupling works.

- One REBOUND simulation holds the planets (not the star) in FARGO3D's
  heliocentric coordinates. REBOUND's own gravity is switched off
  (REB_GRAVITY_NONE). The accelerations come from FARGO3D's force law,
  given to REBOUND as its additional_forces callback. It is identical
  to the one in DerivMotionRK5() (runge_kutta.c): central star,
  indirect term (IndirectTerm) and planet-planet forces (FeelOthers).

- At each hydrodynamical timestep, AdvanceSystemIAS15(dt) copies the
  planets into REBOUND, calls reb_simulation_integrate() to go from
  t = 0 to t = dt, and copies the result back. With exact_finish_time
  = 1, REBOUND lands exactly on dt, taking as many IAS15 steps as
  needed. REBOUND keeps the IAS15 state (predictor and compensated
  summation terms) between calls. The disk forces are applied
  separately, before this call, by AdvanceSystemFromDisk().

- Two choices are specific to this coupling. The clock is reset to 0
  at each call, so that REBOUND's tolerance on the end time (1e-12 of
  the end time) is relative to dt rather than to the total simulated
  time. And each call starts by attempting one step of the full dt.
  The hydrodynamical timestep is normally much smaller than the step
  IAS15 would choose, so every step is shortened to end on the
  requested time, and REBOUND then keeps r->dt at its value before the
  call: it would stay at the first hydrodynamical timestep, and every
  later call with a larger dt would take two steps (a full one and a
  short remainder). If dt is too large for the requested accuracy,
  IAS15 rejects the step and sub-steps as usual.

- After the integration, the prescribed migration of planet 0 before
  ReleaseDate and the binary barycenter correction are applied exactly
  as in AdvanceSystemRK5().
*/

#ifdef REBOUND
/* rebound.h must come before fargo3d.h, which defines a macro G that
   clashes with the field G of struct reb_simulation. */
#include "rebound.h"
#include <signal.h>
#endif
#include "fargo3d.h"
#include <strings.h> /* strcasecmp() */

/* Returns YES if the N-body integrator selected with the parameter
   NbodyIntegrator is IAS15, NO if it is RK5. Any other value is an
   error. */
boolean NbodyIntegratorIsIAS15 (void) {
  static boolean checked = NO;
  static boolean is_ias15 = NO;
  char msg[1024];
  if (!checked) {
    if (strcasecmp(NBODYINTEGRATOR, "IAS15") == 0) {
      is_ias15 = YES;
    } else if (strcasecmp(NBODYINTEGRATOR, "RK5") == 0) {
      is_ias15 = NO;
    } else {
      snprintf (msg, sizeof(msg), "Unknown value of NbodyIntegrator: %s. Valid values are RK5 and IAS15.", NBODYINTEGRATOR);
      prs_error (msg);
    }
    checked = YES;
  }
  return is_ias15;
}

#ifdef REBOUND

/* Version information, defined in REBOUND's rebound.c. */
extern const char* reb_version_str;
extern const char* reb_githash_str;

static struct reb_simulation* ias15_sim = NULL;
static double* ias15_dist = NULL;   /* Work array: distance of each planet to the star */

/* FARGO3D's force law, as REBOUND's additional_forces callback. Same
   as DerivMotionRK5() in runge_kutta.c. REBOUND has set all
   accelerations to 0 (REB_GRAVITY_NONE) before calling this. */
static void fargo_forces (struct reb_simulation* const r) {
  struct reb_particle* const p = r->particles;
  double* const Dist = ias15_dist;
  const boolean* const feelothers = Sys->FeelOthers;
  const int n = (int)r->N;
  double dist, coef, ax, ay, az;
  int i, j;

  for (i = 0; i < n; i++)
    Dist[i] = sqrt(p[i].x*p[i].x+p[i].y*p[i].y+p[i].z*p[i].z);

  for (i = 0; i < n; i++) {
#ifdef NODEFAULTSTAR
    coef = 0.0;
#else
    coef = -G*MSTAR/Dist[i]/Dist[i]/Dist[i];
#endif
    ax = coef*p[i].x;
    ay = coef*p[i].y;
    az = coef*p[i].z;
    for (j = 0; j < n; j++) {
#ifndef NODEFAULTSTAR
      if (INDIRECTTERM) {
	coef = G*p[j].m/Dist[j]/Dist[j]/Dist[j];
	ax -= coef*p[j].x;
	ay -= coef*p[j].y;
	az -= coef*p[j].z;
      }
#endif
      if ((j != i) && (feelothers[i] == YES)) {
	dist = (p[i].x-p[j].x)*(p[i].x-p[j].x)+(p[i].y-p[j].y)*(p[i].y-p[j].y)+\
	  (p[i].z-p[j].z)*(p[i].z-p[j].z);
	dist = sqrt(dist);
	coef = G*p[j].m/dist/dist/dist;
	if (ThereIsACentralBinary &&\
	    ((i == BinaryStar1) || (i == BinaryStar2)) &&\
	    (j != BinaryStar1) && (j != BinaryStar2))
	  /* Binary stars do not feel the planet(s) */
	  coef = 0.0;
	ax += coef*(p[j].x-p[i].x);
	ay += coef*(p[j].y-p[i].y);
	az += coef*(p[j].z-p[i].z);
      }
    }
    p[i].ax += ax;
    p[i].ay += ay;
    p[i].az += az;
  }
}

#ifdef GO26
/* Setup go26: running minima of the planet-planet and planet-star
   distances at every IAS15 step, so that close encounters inside a
   hydrodynamical timestep are not missed (see setups/go26/go26.c).
   The absolute time is the time at the start of the hydrodynamical
   step plus REBOUND's local clock. */
#define GO26_HB_MAX 16
static void go26_heartbeat (struct reb_simulation* const r) {
  real x[GO26_HB_MAX], y[GO26_HB_MAX], z[GO26_HB_MAX];
  int i, n = (int)r->N;
  if (n > GO26_HB_MAX) n = GO26_HB_MAX;
  for (i = 0; i < n; i++) {
    x[i] = r->particles[i].x;
    y[i] = r->particles[i].y;
    z[i] = r->particles[i].z;
  }
  Go26EncounterSample (n, x, y, z, PhysicalTime + r->t);
}
#endif

/* Creates the REBOUND simulation. The IAS15 parameters come from the
   parameter file (defaults in std/stdpar.par, the same as REBOUND's). */
static void ias15_init (void) {
  struct reb_integrator_ias15_state* ias15;
  struct reb_particle p = {0};
  char msg[1024];
  int i;

  ias15_sim = reb_simulation_create();
  reb_simulation_set_integrator (ias15_sim, "ias15");
  ias15_sim->gravity = REB_GRAVITY_NONE;
  ias15_sim->additional_forces = fargo_forces;
  ias15_sim->force_is_velocity_dependent = 0;
  ias15_sim->exact_finish_time = 1;
#ifdef GO26
  ias15_sim->heartbeat = go26_heartbeat;
#endif

  ias15 = (struct reb_integrator_ias15_state*)ias15_sim->integrator.state;
  ias15->epsilon = IAS15EPSILON;
  ias15->min_dt  = IAS15MINDT;
  if (strcasecmp(IAS15ADAPTIVEMODE, "INDIVIDUAL") == 0) {
    ias15->adaptive_mode = REB_IAS15_ADAPTIVEMODE_INDIVIDUAL;
  } else if (strcasecmp(IAS15ADAPTIVEMODE, "GLOBAL") == 0) {
    ias15->adaptive_mode = REB_IAS15_ADAPTIVEMODE_GLOBAL;
  } else if (strcasecmp(IAS15ADAPTIVEMODE, "PRS23") == 0) {
    ias15->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PRS23;
  } else if (strcasecmp(IAS15ADAPTIVEMODE, "AARSETH85") == 0) {
    ias15->adaptive_mode = REB_IAS15_ADAPTIVEMODE_AARSETH85;
  } else {
    snprintf (msg, sizeof(msg), "Unknown value of IAS15AdaptiveMode: %s. Valid values are INDIVIDUAL, GLOBAL, PRS23 and AARSETH85.", IAS15ADAPTIVEMODE);
    prs_error (msg);
  }

  for (i = 0; i < Sys->nb; i++)
    reb_simulation_add (ias15_sim, p);   /* State and masses are set before each integration */
  ias15_dist = (double*)malloc(sizeof(double)*Sys->nb);
  if (ias15_dist == NULL)
    prs_error ("Not enough memory for the IAS15 work array.");

  masterprint ("N-body integrator: IAS15 from REBOUND %s (git %s), epsilon = %g, min_dt = %g, adaptive mode = %s\n",
	       reb_version_str, reb_githash_str, ias15->epsilon, ias15->min_dt, IAS15ADAPTIVEMODE);
}

/* Advances the planetary system by dt with IAS15. Replaces the loop of
   sub-cycled calls to AdvanceSystemRK5() in compute_potential(). */
void AdvanceSystemIAS15 (real dt) {

  struct reb_simulation* sim;
  struct reb_particle* p;
  enum REB_STATUS status;
  void (*prev_handler)(int);
  char msg[256];
  int i, n;
  real theta, rdot, r, new_r, omega, x, y;
  real dtheta, vx, vy, denom;
  real xc, yc, zc;

  n = Sys->nb;

  if (n > 0) {
    if (ias15_sim == NULL) ias15_init ();
    sim = ias15_sim;
    if ((int)sim->N != n)
      prs_error ("IAS15: the number of planets has changed, which is not supported.");

    p = sim->particles;
    for (i = 0; i < n; i++) {
      p[i].x  = Sys->x[i];
      p[i].y  = Sys->y[i];
      p[i].z  = Sys->z[i];
      p[i].vx = Sys->vx[i];
      p[i].vy = Sys->vy[i];
      p[i].vz = Sys->vz[i];
      p[i].m  = Sys->mass[i];
    }

    sim->t  = 0.0;  /* Local clock, see the header of this file. */
    sim->dt = dt;   /* Attempt one step of the full dt, see the header of this file. */

    /* reb_simulation_integrate() installs its own SIGINT handler, to
       stop an integration cleanly. Restore the previous one after. */
    prev_handler = signal (SIGINT, SIG_DFL);
    status = reb_simulation_integrate (sim, (double)dt);
    if (prev_handler != SIG_ERR) signal (SIGINT, prev_handler);
    if (status == REB_STATUS_SIGINT) raise (SIGINT);
    if (status != REB_STATUS_SUCCESS) {
      snprintf (msg, sizeof(msg), "IAS15: the REBOUND integration failed (status %d).", (int)status);
      prs_error (msg);
    }

    for (i = 1-(PhysicalTime >= RELEASEDATE); i < n; i++) {
      Sys->x[i]  = p[i].x;
      Sys->y[i]  = p[i].y;
      Sys->z[i]  = p[i].z;
      Sys->vx[i] = p[i].vx;
      Sys->vy[i] = p[i].vy;
      Sys->vz[i] = p[i].vz;
    }
  }

  /* Everything below is as in AdvanceSystemRK5() (runge_kutta.c). */
  if (PhysicalTime < RELEASEDATE) { //We hereafter assume the planet to be in the plane.
    x = Sys->x[0];
    y = Sys->y[0];
    r = sqrt(x*x+y*y);
    theta = atan2(y,x);
    rdot = (RELEASERADIUS-r)/(RELEASEDATE-PhysicalTime);
    omega = sqrt((1.+Sys->mass[0])/r/r/r);
    new_r = r + rdot*dt;
    denom = r-new_r;
    if (denom != 0.0) {
      dtheta = 2.*dt*r*omega/denom*(sqrt(r/new_r)-1.);
    } else {
      dtheta = omega*dt;
    }
    vx = rdot;
    vy = new_r*sqrt((1.+Sys->mass[0])/new_r/new_r/new_r);
    Sys->x[0] = new_r*cos(dtheta+theta);
    Sys->y[0] = new_r*sin(dtheta+theta);
    Sys->z[0] = 0.0;
    Sys->vx[0]= vx*cos(dtheta+theta)-vy*sin(dtheta+theta);
    Sys->vy[0]= vx*sin(dtheta+theta)+vy*cos(dtheta+theta);
    Sys->vz[0] = 0.0;
  }

  /* Final residual correction for the binary barycenter (in order
     to avoid a long term spurious drift) */
  if (ThereIsACentralBinary) {
    xc = (Sys->mass[BinaryStar1]*(Sys->x[BinaryStar1]) + Sys->mass[BinaryStar2]*(Sys->x[BinaryStar2]))/	\
      (Sys->mass[BinaryStar1]+Sys->mass[BinaryStar2]);
    yc = (Sys->mass[BinaryStar1]*(Sys->y[BinaryStar1]) + Sys->mass[BinaryStar2]*(Sys->y[BinaryStar2]))/	\
      (Sys->mass[BinaryStar1]+Sys->mass[BinaryStar2]);
    zc = (Sys->mass[BinaryStar1]*(Sys->z[BinaryStar1]) + Sys->mass[BinaryStar2]*(Sys->z[BinaryStar2]))/	\
      (Sys->mass[BinaryStar1]+Sys->mass[BinaryStar2]);
    for (i = 0; i < 3; i++) {
      Sys->x[i] -= xc;
      Sys->y[i] -= yc;
      Sys->z[i] -= zc;
    }
  }
}

#else /* FARGO3D built without REBOUND */

void AdvanceSystemIAS15 (real dt) {
  prs_error ("NbodyIntegrator IAS15 needs the REBOUND library, but FARGO3D was built without it. "
	     "Set REBOUND_DIR to a REBOUND source tree in which librebound.so has been built, "
	     "then rebuild with 'make clean; make'.");
}

#endif
