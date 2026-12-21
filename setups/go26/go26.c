#include "fargo3d.h"

/* GO26 pilot: host-side routines of setup go26.

   - ComputeRhoMed(): azimuthal mean of the density in every ring, into
     the 2D field DensMed. It is the target of the density damping.
   - Go26Damping(dt): ring means, then the damping kernel
     (src/stockholm.c, GO26 branch). Called instead of
     StockholmBoundary(dt) in the main loop.
   - Go26EncounterSample(): running minima of the planet-planet and
     planet-star distances, and first-occurrence events. Called after
     every hydrodynamical step (Go26SampleSystem) and at every IAS15
     step (heartbeat in src/integrator_ias15.c).
   - Go26Init() and Go26Diagnostics(i): records written by the master
     process in the output directory:

     go26diag.dat  every Go26DiagEvery DT (and at t = 0 on a fresh start):
         t, M_gas (active mesh), Mdot at the inner and outer boundary
         faces, mass added by the floor since the previous record, then
         for each planet pair (01, 02, 12, ...) the minimum distance
         since the previous record and its time, then for each planet
         the minimum and maximum distance to the star since the
         previous record and their times.
     go26prof.bin  every Go26ProfileEvery DT (and at t = 0): one record
         of 3*NY+2 float64: t, ring-mean Sigma (NY), rms(Sigma-mean)/mean
         (NY), Mdot at the NY+1 radial faces of the active mesh.
     go26events.dat  first occurrence of: distance to the star below
         2.5 au (GO26's limit), planet in the inner or outer damping
         zone, planet off the mesh, pair closer than one mutual Hill
         radius (computed with the current distances to the star).

     Mdot is inward-positive, Mdot = -sum over the face of Sigma v_R dl
     (-2 pi R Sigma v_R if axisymmetric), with the upwind density of
     the face (first-order estimate of the transport flux). Positive at
     the inner face: accretion out of the mesh. Positive at the outer
     face: inflow into the mesh.

   On a restart, the time series are expected to end at the restart
   time (go26_pilot/restart_prep.py truncates them). The event flags
   are restored from go26events.dat. */

#define GO26_MAXPL   16
#define GO26_MAXPAIR (GO26_MAXPL*(GO26_MAXPL-1)/2)
#define GO26_RLIM    2.5   /* GO26's effective inner limit for the planets (au) */

enum {EV_RLIM, EV_DAMPIN, EV_DAMPOUT, EV_OFFIN, EV_OFFOUT, EV_NPL};
static const char *ev_name[EV_NPL] = {"R_LT_2.5AU", "IN_INNER_DAMPING_ZONE",
				      "IN_OUTER_DAMPING_ZONE", "OFF_MESH_INNER",
				      "OFF_MESH_OUTER"};
static const char *ev_hill_name = "PAIR_WITHIN_1_MUTUAL_HILL";

static int  g_np = 0, g_npair = 0;
static int  pa[GO26_MAXPAIR], pb[GO26_MAXPAIR];
static real pair_dmin[GO26_MAXPAIR], pair_tmin[GO26_MAXPAIR];
static real star_dmin[GO26_MAXPL], star_tmin[GO26_MAXPL];
static real star_dmax[GO26_MAXPL], star_tmax[GO26_MAXPL];
static int  ev_pl[GO26_MAXPL][EV_NPL];
static int  ev_hill[GO26_MAXPAIR];
static int  go26_ready = 0;
static real y_inf, y_sup;

/* ---------------------------------------------------------------- */

void ComputeRhoMed() {
  int j, k;
  int ll2D;

  FARGO_SAFE(ComputeVweight(Density, Qs));
  reduction_SUM(Qs, 0, Ny+2*NGHY, 0, Nz+2*NGHZ);

  INPUT2D(Reduction2D);
  OUTPUT2D(DensMed);

  k = j = 0;
#ifdef Z
  for (k = 0; k < Nz+2*NGHZ; k++) {
#endif
    for (j = 0; j < Ny+2*NGHY; j++) {
      ll2D = l2D;
      DensMed->field_cpu[ll2D] = Reduction2D->field_cpu[ll2D]/(XMAX-XMIN);
    }
#ifdef Z
  }
#endif
}

/* Edge radial velocities for the boundary conditions GO26VRIN and
   GO26VROUT (std/boundaries.txt): min(<v_R>, 0) at the first active
   radial face (j = NGHY+1, inner) and at the last one (j = Ny+NGHY-1,
   outer) of the local mesh. Called after the damping, before the
   ghosts are filled, and once before the first filling at start-up
   (so that a restart sees the same values as the continuous run). */
void Go26EdgeMeans() {
  real *red;
  real vin, vout;
  int j, k = 0;
  FARGO_SAFE(ComputeVweight(Vy, Qs));
  reduction_SUM(Qs, 0, Ny+2*NGHY, 0, Nz+2*NGHZ);
  INPUT2D(Reduction2D);
  red = Reduction2D->field_cpu;
  j = NGHY+1;
  vin = red[l2D]/(XMAX-XMIN);
  j = Ny+NGHY-1;
  vout = red[l2D]/(XMAX-XMIN);
  GO26VRMEANIN  = (vin  < 0.0 ? vin  : 0.0);
  GO26VRMEANOUT = (vout < 0.0 ? vout : 0.0);
}

void Go26Damping(real dt) {
  ComputeRhoMed();
  FARGO_SAFE(StockholmBoundary(dt));
  Go26EdgeMeans();
}

/* ---------------------------------------------------------------- */

static void allsum(real *loc, real *glob, int n) {
#ifdef FLOAT
  MPI_Allreduce(loc, glob, n, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
#else
  MPI_Allreduce(loc, glob, n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
}

static FILE *go26_open(const char *base, const char *mode) {
  char name[MAXLINELENGTH];
  sprintf(name, "%s%s", OUTPUTDIR, base);
  return fopen_prs(name, (char *)mode);
}

static void reset_minima(void) {
  int n;
  for (n = 0; n < g_npair; n++) {
    pair_dmin[n] = 1e300;
    pair_tmin[n] = -1.0;
  }
  for (n = 0; n < g_np; n++) {
    star_dmin[n] = 1e300;
    star_tmin[n] = -1.0;
    star_dmax[n] = -1.0;
    star_tmax[n] = -1.0;
  }
}

static void write_event(real t, const char *name, int a, int b, real value) {
  FILE *f;
  if (!CPU_Master) return;
  f = go26_open("go26events.dat", "a");
  fprintf(f, "%.17g\t%s\t%d\t%d\t%.10g\n", t, name, a, b, value);
  fclose(f);
  printf("\nGO26 EVENT at t = %.6g (%.6g yr): %s planets %d %d value %.6g\n",
	 t, t/(2.0*M_PI), name, a, b, value);
  fflush(stdout);
}

/* Restore the event flags from go26events.dat (restart) */
static void restore_events(void) {
  FILE *f;
  char name[MAXLINELENGTH], line[1024], ev[256];
  double t, v;
  int a, b, n, e;
  sprintf(name, "%sgo26events.dat", OUTPUTDIR);
  f = fopen(name, "r");
  if (f == NULL) return;
  while (fgets(line, 1023, f) != NULL) {
    if (sscanf(line, "%lf %255s %d %d %lf", &t, ev, &a, &b, &v) != 5) continue;
    for (e = 0; e < EV_NPL; e++)
      if ((strcmp(ev, ev_name[e]) == 0) && (a >= 0) && (a < g_np)) ev_pl[a][e] = 1;
    if (strcmp(ev, ev_hill_name) == 0)
      for (n = 0; n < g_npair; n++)
	if ((pa[n] == a) && (pb[n] == b)) ev_hill[n] = 1;
  }
  fclose(f);
}

void Go26EncounterSample(int n, real *x, real *y, real *z, real t) {
  int i, p;
  real d, dx, dy, dz, rh;
  real r[GO26_MAXPL];
  if (!go26_ready) return;
  if (n > g_np) n = g_np;
  for (i = 0; i < n; i++) {
    r[i] = sqrt(x[i]*x[i] + y[i]*y[i] + z[i]*z[i]);
    if (r[i] < star_dmin[i]) {star_dmin[i] = r[i]; star_tmin[i] = t;}
    if (r[i] > star_dmax[i]) {star_dmax[i] = r[i]; star_tmax[i] = t;}
    if ((r[i] < GO26_RLIM) && !ev_pl[i][EV_RLIM]) {
      ev_pl[i][EV_RLIM] = 1; write_event(t, ev_name[EV_RLIM], i, -1, r[i]);
    }
    if ((r[i] < y_inf) && !ev_pl[i][EV_DAMPIN]) {
      ev_pl[i][EV_DAMPIN] = 1; write_event(t, ev_name[EV_DAMPIN], i, -1, r[i]);
    }
    if ((r[i] > y_sup) && !ev_pl[i][EV_DAMPOUT]) {
      ev_pl[i][EV_DAMPOUT] = 1; write_event(t, ev_name[EV_DAMPOUT], i, -1, r[i]);
    }
    if ((r[i] < YMIN) && !ev_pl[i][EV_OFFIN]) {
      ev_pl[i][EV_OFFIN] = 1; write_event(t, ev_name[EV_OFFIN], i, -1, r[i]);
    }
    if ((r[i] > YMAX) && !ev_pl[i][EV_OFFOUT]) {
      ev_pl[i][EV_OFFOUT] = 1; write_event(t, ev_name[EV_OFFOUT], i, -1, r[i]);
    }
  }
  for (p = 0; p < g_npair; p++) {
    if ((pa[p] >= n) || (pb[p] >= n)) continue;
    dx = x[pa[p]] - x[pb[p]];
    dy = y[pa[p]] - y[pb[p]];
    dz = z[pa[p]] - z[pb[p]];
    d = sqrt(dx*dx + dy*dy + dz*dz);
    if (d < pair_dmin[p]) {pair_dmin[p] = d; pair_tmin[p] = t;}
    rh = pow((Sys->mass[pa[p]] + Sys->mass[pb[p]])/(3.0*MSTAR), 1.0/3.0)*0.5*(r[pa[p]] + r[pb[p]]);
    if ((d < rh) && !ev_hill[p]) {
      ev_hill[p] = 1; write_event(t, ev_hill_name, pa[p], pb[p], d/rh);
    }
  }
}

void Go26SampleSystem(void) {
  if (Sys == NULL) return;
  Go26EncounterSample(Sys->nb, Sys->x, Sys->y, Sys->z, PhysicalTime);
}

/* ---------------------------------------------------------------- */

/* Mass flux through the radial face j (local index) of the active
   mesh, inward positive, upwind density (local process only). */
static real face_mdot(real *rho, real *vy, int j) {
  int i, k = 0;
  real sum = 0.0, v, s;
  for (i = NGHX; i < Nx+NGHX; i++) {
    v = vy[l];
    if (v > 0.0) {
      j--; s = rho[l]; j++;
    } else {
      s = rho[l];
    }
    sum -= s*v*Ymin(j)*(Xmin(i+1)-Xmin(i));
  }
  return sum;
}

static void write_diag(void) {
  real loc[4] = {0.0, 0.0, 0.0, 0.0}, glob[4];
  real *rho, *vy;
  int i, j, k = 0, n;
  FILE *f;

  INPUT(Density);
  INPUT(Vy);
  rho = Density->field_cpu;
  vy  = Vy->field_cpu;

  for (j = NGHY; j < Ny+NGHY; j++)
    for (i = NGHX; i < Nx+NGHX; i++)
      loc[0] += rho[l]*Vol(i,j,k);
  if (Gridd.J == 0) loc[1] = face_mdot(rho, vy, NGHY);
  if (Gridd.J == Gridd.NJ-1) loc[2] = face_mdot(rho, vy, Ny+NGHY);
#ifdef FLOOR
  loc[3] = reduction_full_SUM(FloorAcc, NGHY, Ny+NGHY, NGHZ, Nz+NGHZ);
  FARGO_SAFE(Reset_field(FloorAcc));
#endif
  allsum(loc, glob, 4);

  if (CPU_Master) {
    f = go26_open("go26diag.dat", "a");
    fprintf(f, "%.17g\t%.17g\t%.10g\t%.10g\t%.10g", PhysicalTime, glob[0], glob[1], glob[2], glob[3]);
    for (n = 0; n < g_npair; n++) fprintf(f, "\t%.12g\t%.17g", pair_dmin[n], pair_tmin[n]);
    for (n = 0; n < g_np; n++)
      fprintf(f, "\t%.12g\t%.17g\t%.12g\t%.17g", star_dmin[n], star_tmin[n], star_dmax[n], star_tmax[n]);
    fprintf(f, "\n");
    fclose(f);
  }
  reset_minima();
  Go26SampleSystem(); /* the next interval starts at the current state */
}

static void write_profile(void) {
  real *rho, *vy;
  real *loc, *glob;
  real mean, var, d;
  double *rec;
  int i, j, k = 0, jg, n, size;
  FILE *f;

  size = 3*NY+1;   /* mean (NY), rms (NY), Mdot (NY+1) */
  loc  = (real *)calloc(size, sizeof(real));
  glob = (real *)calloc(size, sizeof(real));
  rec  = (double *)calloc(size+1, sizeof(double));
  if ((loc == NULL) || (glob == NULL) || (rec == NULL))
    prs_error("GO26: not enough memory for the profile record.");

  INPUT(Density);
  INPUT(Vy);
  rho = Density->field_cpu;
  vy  = Vy->field_cpu;

  for (j = NGHY; j < Ny+NGHY; j++) {
    jg = j - NGHY + y0cell;
    mean = 0.0;
    for (i = NGHX; i < Nx+NGHX; i++) mean += rho[l]*(Xmin(i+1)-Xmin(i));
    mean /= (XMAX-XMIN);
    var = 0.0;
    for (i = NGHX; i < Nx+NGHX; i++) {
      d = rho[l]-mean;
      var += d*d*(Xmin(i+1)-Xmin(i));
    }
    var /= (XMAX-XMIN);
    loc[jg]      = mean;
    loc[NY+jg]   = sqrt(var)/mean;
    loc[2*NY+jg] = face_mdot(rho, vy, j);
  }
  if (Gridd.J == Gridd.NJ-1) loc[3*NY] = face_mdot(rho, vy, Ny+NGHY);
  allsum(loc, glob, size);

  if (CPU_Master) {
    rec[0] = (double)PhysicalTime;
    for (n = 0; n < size; n++) rec[n+1] = (double)glob[n];
    f = go26_open("go26prof.bin", "ab");
    fwrite(rec, sizeof(double), size+1, f);
    fclose(f);
  }
  free(loc); free(glob); free(rec);
}

void Go26Init(void) {
  int a, b, n;
  FILE *f;
  boolean fresh = ((Restart == NO) && (Restart_Full == NO));

  g_np = (Sys == NULL ? 0 : Sys->nb);
  if (g_np > GO26_MAXPL) prs_error("GO26: too many planets for the diagnostics.");
  g_npair = 0;
  for (a = 0; a < g_np; a++)
    for (b = a+1; b < g_np; b++) {
      pa[g_npair] = a;
      pb[g_npair] = b;
      g_npair++;
    }
  for (a = 0; a < g_np; a++) for (n = 0; n < EV_NPL; n++) ev_pl[a][n] = 0;
  for (n = 0; n < g_npair; n++) ev_hill[n] = 0;
  y_inf = YMIN*pow(DAMPINGZONE, 2.0/3.0);
  y_sup = YMAX*pow(DAMPINGZONE, -2.0/3.0);
  reset_minima();
#ifdef FLOOR
  FARGO_SAFE(Reset_field(FloorAcc));
#endif

  if (CPU_Master) {
    f = go26_open("go26prof.txt", "w");
    fprintf(f, "go26prof.bin: records of %d float64 (little-endian on x86): t, then\n", 3*NY+2);
    fprintf(f, "ring-mean Sigma (NY=%d rings, inner to outer), rms(Sigma-mean)/mean (NY),\n", NY);
    fprintf(f, "Mdot at the NY+1 radial faces of the active mesh (inward positive,\n");
    fprintf(f, "upwind density). Face radii: domain_y.dat without its %d ghost faces\n", NGHY);
    fprintf(f, "on each side. One record every %d DT (DT = %.17g) and at t = 0.\n", (int)GO26PROFILEEVERY, DT);
    fclose(f);
    if (fresh) {
      f = go26_open("go26diag.dat", "w");
      fprintf(f, "# t\tM_gas\tMdot_inner_face\tMdot_outer_face\tM_floor_added");
      for (n = 0; n < g_npair; n++)
	fprintf(f, "\tdmin_%d%d\tt_dmin_%d%d", pa[n], pb[n], pa[n], pb[n]);
      for (n = 0; n < g_np; n++)
	fprintf(f, "\trmin_%d\tt_rmin_%d\trmax_%d\tt_rmax_%d", n, n, n, n);
      fprintf(f, "\n");
      fclose(f);
      f = go26_open("go26events.dat", "w");
      fprintf(f, "# t\tevent\tplanet_a\tplanet_b\tvalue (distance to star in au, or d/R_H,mut)\n");
      fclose(f);
      f = go26_open("go26prof.bin", "wb");
      fclose(f);
    }
  }
  MPI_Barrier(MPI_COMM_WORLD);

  if (!fresh) restore_events();
  go26_ready = 1;
  Go26SampleSystem();
  if (fresh) {
    write_diag();
    write_profile();
  }
  masterprint("GO26 diagnostics: every %d DT (go26diag.dat), profiles every %d DT (go26prof.bin)\n",
	      (int)GO26DIAGEVERY, (int)GO26PROFILEEVERY);
}

void Go26Diagnostics(int i) {
  if (((i+1) % GO26DIAGEVERY) == 0) write_diag();
  if (((i+1) % GO26PROFILEEVERY) == 0) write_profile();
}
