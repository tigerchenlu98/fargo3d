//<FLAGS>
//#define __GPU
//#define __NOPROTO
//<\FLAGS>

//<INCLUDES>
#include "fargo3d.h"
//<\INCLUDES>

void StockholmBoundary_cpu(real dt) {

//<USER_DEFINED>
  INPUT(Density);
  INPUT2D(Density0);
  OUTPUT(Density);
#ifdef GO26
  INPUT2D(DensMed);
#endif
#ifdef ADIABATIC
  INPUT(Energy);
  INPUT2D(Energy0);
  OUTPUT(Energy);
#endif
#ifdef X
  INPUT(Vx);
  INPUT2D(Vx0);
  OUTPUT(Vx);
#endif
#ifdef Y
  INPUT(Vy);
  INPUT2D(Vy0);
  OUTPUT(Vy);
#endif
#ifdef Z
  INPUT(Vz);
  INPUT2D(Vz0);
  OUTPUT(Vz);
#endif
//<\USER_DEFINED>

// Keep conditional (#ifdef) arguments away from the end of the next
// section: c2cuda.py drops the last character of the kernel argument
// list (a comma), which turns a final #endif into #endi.
//<EXTERNAL>
  real* rho  = Density->field_cpu;
  real* rho0 = Density0->field_cpu;
#ifdef X
  real* vx  = Vx->field_cpu;
  real* vx0 = Vx0->field_cpu;
#endif
#ifdef Y
  real* vy  = Vy->field_cpu;
  real* vy0 = Vy0->field_cpu;
#endif
#ifdef Z
  real* vz  = Vz->field_cpu;
  real* vz0 = Vz0->field_cpu;
#endif
#ifdef ADIABATIC
  real* e    = Energy->field_cpu;
  real* e0   = Energy0->field_cpu;
#endif
#ifdef GO26
  real* rhom = DensMed->field_cpu;
#endif
  int pitch   = Pitch_cpu;
  int stride  = Stride_cpu;
  int size_x  = Nx+2*NGHX;
  int size_y  = Ny+2*NGHY;
  int size_z  = Nz+2*NGHZ;
  int pitch2d = Pitch2D;
  real y_min = YMIN;
  real y_max = YMAX;
  real z_min = ZMIN;
  real z_max = ZMAX;
  real dampingzone = DAMPINGZONE;
  real kbcol = KILLINGBCCOLATITUDE;
  real of    = OMEGAFRAME;
  real of0   = OMEGAFRAME0;
  real r0 = R0;
  real ds = TAUDAMP;
  int periodic_z = PERIODICZ;
  real alpha = ALPHA;
  real h0    = ASPECTRATIO;
  real flaringindex = FLARINGINDEX;
//<\EXTERNAL>

//<INTERNAL>
  int i;
  int j;
  int k;
  //  Similar to Benitez-Llambay et al. (2016), Eq. 7.
  real Y_inf = y_min*pow(dampingzone, 2.0/3.0);
  real Y_sup = y_max*pow(dampingzone,-2.0/3.0);
  real Z_inf = z_min - (z_max-z_min); // Here we push Z_inf & Z_sup
  real Z_sup = z_max + (z_max-z_min); // out of the mesh
#ifdef CYLINDRICAL
  Z_inf = z_min + (z_max-z_min)*0.1;
  Z_sup = z_max - (z_max-z_min)*0.1;
  if (periodic_z) { // Push Z_inf & Z_sup out of mesh if periodic in Z
    Z_inf = z_min-r0;
    Z_sup = z_max+r0;
  }
#endif
#ifdef SPHERICAL
  Z_inf = M_PI/2.0-(M_PI/2.0-z_min)*(1.0-kbcol);
  Z_sup = M_PI/2.0+(M_PI/2.0-z_min)*(1.0-kbcol); // Avoid damping in ghost zones
  // if only half upper disk is covered by the mesh
#endif
  real radius;
  real vx0_target;
  real rampy;
  real rampz;
  real rampzz;
  real rampi;
  real ramp;
  real tau;
  real taud;
  real rampy_in;
  real vy_visc;
  real rhot;
  real hloc;
//<\INTERNAL>

//<CONSTANT>
// real xmin(Nx+1);
// real ymin(Ny+2*NGHY+1);
// real zmin(Nz+2*NGHZ+1);
//<\CONSTANT>

//<MAIN_LOOP>

  i = j = k = 0;

#ifdef Z
  for (k=0; k<size_z; k++) {
#endif
#ifdef Y
    for (j=0; j<size_y; j++) {
#endif
#ifdef X
      for (i=0; i<size_x; i++) {
#endif
//<#>
#ifdef GO26
	/* GO26 pilot (Greenfield & Owen 2026, Sec. 2.4). Inner zone
	   y_min..Y_inf and outer zone Y_sup..y_max, quadratic ramp w,
	   tau = TauDamp/Omega_K. Exact relaxation at fixed target,
	   X <- X_t + (X - X_t) exp(-w dt/tau), so perturbations decay.
	   Sigma (cell centres) relaxes toward the current ring mean
	   (DensMed, computed just before by ComputeRhoMed), which keeps
	   the ring mean. v_R (faces ymin(j)) relaxes toward the viscous
	   inflow -3 nu/(2R) = -1.5 alpha h^2 v_K. v_phi is not damped. */
	rampy = 0.0;
	if (ymed(j) < Y_inf) rampy = (Y_inf-ymed(j))/(Y_inf-y_min);
	if (ymed(j) > Y_sup) rampy = (ymed(j)-Y_sup)/(y_max-Y_sup);
	rampy *= rampy;
	if (rampy > 0.0) {
	  tau  = ds*sqrt(ymed(j)*ymed(j)*ymed(j)/G/MSTAR);
	  rhot = rhom[l2D];
	  rho[l] = rhot + (rho[l]-rhot)*exp(-rampy*dt/tau);
	}
#ifdef Y
	rampi = 0.0;
	if (ymin(j) < Y_inf) rampi = (Y_inf-ymin(j))/(Y_inf-y_min);
	if (ymin(j) > Y_sup) rampi = (ymin(j)-Y_sup)/(y_max-Y_sup);
	rampi *= rampi;
	if (rampi > 0.0) {
	  tau  = ds*sqrt(ymin(j)*ymin(j)*ymin(j)/G/MSTAR);
	  hloc = h0*pow(ymin(j)/r0, flaringindex);
	  vy_visc = -1.5*alpha*hloc*hloc*sqrt(G*MSTAR/ymin(j));
	  vy[l] = vy_visc + (vy[l]-vy_visc)*exp(-rampi*dt/tau);
	}
#endif
#else
	rampy = 0.0;
	rampy_in = 0.0;
	rampz = 0.0;
	rampzz = 0.0;
#ifdef Y
	if(ymed(j) > Y_sup) {
	  rampy   = (ymed(j)-Y_sup)/(y_max-Y_sup);
	}
	/* Inner zone gets its own ramp: only v_r is damped there (see below) */
	if(ymed(j) < Y_inf) {
	  rampy_in = (Y_inf-ymed(j))/(Y_inf-y_min);
	}
	rampy *= rampy;		/* Parabolic ramp as in De Val Borro et al (2006) */
	rampy_in *= rampy_in;
#endif
#ifdef Z
	if(zmed(k) > Z_sup) {
	  rampz   = (zmed(k)-Z_sup)/(z_max-Z_sup);
	}
	if(zmed(k) < Z_inf) {
	  rampz   = (Z_inf-zmed(k))/(Z_inf-z_min);
	}
	rampz = rampz * rampz;		/* vertical ramp in X^2 */
	if(zmin(k) > Z_sup) {
	  rampzz  = (zmin(k)-Z_sup)/(z_max-Z_sup);
	}
	if(zmin(k) < Z_inf) {
	  rampzz  = (Z_inf-zmin(k))/(Z_inf-z_min);
	}
	rampzz= rampzz * rampzz;		/* vertical ramp in X^2 */
#endif
	if (periodic_z) {
	  rampz = 0.0;
	  rampzz = 0.0;
	}
	ramp = rampy+rampz;
	rampi= rampy+rampzz;
	tau = ds*sqrt(ymed(j)*ymed(j)*ymed(j)/G/MSTAR);
	if(ramp>0.0) {
	  taud = tau/ramp;
	  rho[l] = (rho[l]*taud+rho0[l2D]*dt)/(dt+taud);
#ifdef X
	  vx0_target = vx0[l2D];
	  radius = ymed(j);
#ifdef SPHERICAL
	  radius *= sin(zmed(k));
#endif
	  vx0_target -= (of-of0)*radius;
	  vx[l] = (vx[l]*taud+vx0_target*dt)/(dt+taud);
#endif
#ifdef Y
	  vy[l] = (vy[l]*taud+vy0[l2D]*dt)/(dt+taud);
#endif
	}
#ifdef Y
	/* Inner zone: no damping of density or v_phi. Damp only v_r, toward
	   the steady viscous inflow speed -3nu/(2r) = -1.5 alpha h^2 sqrt(GM/r)
	   (flat aspect ratio), evaluated at the staggered v_r position ymin(j). */
	if(rampy_in>0.0) {
	  taud = tau/rampy_in;
	  vy_visc = -1.5*alpha*h0*h0*sqrt(G*MSTAR/ymin(j));
	  vy[l] = (vy[l]*taud+vy_visc*dt)/(dt+taud);
	}
#endif
#ifdef Z
	if(rampi>0.0) {
	  taud = tau/rampi;
	  vz[l] = (vz[l]*taud+vz0[l2D]*dt)/(dt+taud);
	}
#endif
#endif /* GO26 */
//<\#>
#ifdef X
      }
#endif
#ifdef Y
    }
#endif
#ifdef Z
  }
#endif
//<\MAIN_LOOP>
}
