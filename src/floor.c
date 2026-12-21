//<FLAGS>
//#define __GPU
//#define __NOPROTO
//<\FLAGS>

//<INCLUDES>
#include "fargo3d.h"
//<\INCLUDES>

/* Density floor. The floor value is the parameter DensityFloor
   (default 1e-11, the value that was hard-coded here before). With
   GO26, the mass added in the active cells is accumulated in FloorAcc,
   which go26.c sums and resets at each diagnostic record. */

void Floor_cpu() {

//<USER_DEFINED>
  INPUT(Density);
  OUTPUT(Density);
#ifdef GO26
  INPUT(FloorAcc);
  OUTPUT(FloorAcc);
#endif
//<\USER_DEFINED>


//<EXTERNAL>
  real* dens = Density->field_cpu;
#ifdef GO26
  real* facc = FloorAcc->field_cpu;
#endif
  int pitch  = Pitch_cpu;
  int stride = Stride_cpu;
  int size_x = Nx+2*NGHX;
  int size_y = Ny+2*NGHY;
  int size_z = Nz+2*NGHZ;
  real dfloor = DENSITYFLOOR;
//<\EXTERNAL>

//<INTERNAL>
  int i;
  int j;
  int k;
  int ll;
//<\INTERNAL>

//<CONSTANT>
// real Sxi(Nx);
// real Syk(Nz+2*NGHZ);
// real InvVj(Ny+2*NGHY);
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
      for (i=0; i<size_x; i++ ) {
#endif
//<#>
	ll = l;
	if (dens[ll]<dfloor) {
#ifdef GO26
	  if ((j >= NGHY) && (j < size_y-NGHY))
	    facc[ll] += (dfloor-dens[ll])*Vol(i,j,k);
#endif
	  dens[ll] = dfloor;
	}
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
