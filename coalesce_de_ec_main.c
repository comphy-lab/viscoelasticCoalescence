#include <time.h>
#include "grid/tree-common.h"
#include "navier-stokes/centered.h"
#include "vof.h"
#include "two-phase.h"
#include "tension.h"
#include "log-conform-ViscoElastic.h" // from https://github.com/comphy-lab/Viscoelastic-Worthington-jets-and-droplets-produced-by-bursting-bubbles
#include "tag.h"
#include "navier-stokes/perfs.h"
#include "profiling.h"
// #include "reduced.h"
// #include "fene-p.h"
// #include "log-conform.h"


// DIMENSIONLESS PARAMETERS
#define Oh 0.01      // Ohnesorge number
#define theta_f 1.1  // theta
#define Deb 0.001    // Deborah number
#define Ec 10.0      // Ec = GH/gamma
#define END 0.05     // end time of simulation

//maximum grid refinement
int MAXLEVEL = 11;

scalar Gd[], lam[];

//The top and bottom boundary conditions.

u.t[bottom] = dirichlet(0.);
u.n[bottom] = dirichlet(0.);

u.t[top] = dirichlet(0.);
p[top] = dirichlet(0.);

// f[left] = dirichlet(1.);

double femax = 1.0e-2;
double uemax = 1.0e-4;

int main() {
  L0 = 2;
  size (L0);
  origin (0. , 0.);

  srand(time(NULL));
//We set the viscosities, densities, surface tension and visco-elastic parameters according to the analysis above.
  // L2 = 2;
  mu1 = Oh;
  mu2 = mu1/100000.;
  rho1 = 1;
  rho2 = rho1/1000.;
  f.sigma = 1;
  lambda = lam;
  Gp = Gd;

  #if TREE  
    N = 128; // If coarsened or not
  #else
    N = 1 << LEVEL;
  #endif

  TOLERANCE = 5e-5;
  DT = 1.0e-3;
  NITERMAX = 1000;

  run();
}


double geometry (double x, double y) {
// To keep the box size the same for various values of theta_f, we rescale here by the base radius of the drop.
// Data from the simulations are post-processed to be rescaled by the height at the center of the spherical cap H.

  if (x < L0/2) {
    return -y + (pow((1 - pow(sin(theta_f)*x, 2)),0.5) - cos(theta_f))/(sin(theta_f))+0.005; 
  }
  else {
    return -y + (pow((1 - pow(sin(theta_f)*(x-L0), 2)),0.5) - cos(theta_f))/(sin(theta_f))+0.005;
  }


}


event init (i = 0) {

  refine(y < 1.1 && x > 0.7 && x < 1.3 && level < MAXLEVEL);
  fraction(f, geometry(x,y));

}


event properties (i++) {
  foreach () {
    lam[] = Deb*clamp(f[],0,1);
    Gd[] = Ec*clamp(f[],0,1);
  }
}
// The mesh is adapted according to the errors on volume fraction and velocity.

event adapt (i++) {
  // if (t>0.0015){
  //   MAXLEVEL = 10;
  // }
  // if (t>0.005){
  //   MAXLEVEL = 9;
  // }
  if (i>5){
  // uemax = 0.05*statsf(u.y).max;

  adapt_wavelet ({f, u}, (double[]){femax, uemax, uemax, uemax}, MAXLEVEL, 8);
  // refine(y < 0.1 && x > 0.8 && x < 1.2 && level < 13);
  fprintf(stderr,"t = %f \n",t); // prints the time to out file
  }
}


//As outputs we plot the shape of the interface a t instant t = 10 and the time evolution of the deformation parameter.

event outputData (t += 0.0005) { //0.00005 for high resolution

    scalar Sxx[]; scalar Syy[];
    scalar Sxy[];
    foreach() {
        double dudx = (u.x[1]     - u.x[-1]    )/(2.*Delta);
        double dudy = (u.x[0,1]   - u.x[0,-1]  )/(2.*Delta);

        double dvdx = (u.y[1]     - u.y[-1]    )/(2.*Delta);
        double dvdy = (u.y[0,1]   - u.y[0,-1]  )/(2.*Delta);

        Sxx[] = mu.x[]*(dudx+dudx); 
        Syy[] = mu.x[]*(dvdy+dvdy);
        Sxy[] = mu.x[]*(dudy+dvdx);

    }

    char inter[80];
    sprintf(inter, "interface-t-%g-%d", t, pid());
    FILE * fp = fopen(inter, "w");
    output_facets(f, fp);
    fclose(fp);

    char interp[80];
    sprintf(interp, "out-t-%g-%d", t, pid());
    FILE * fp2 = fopen(interp, "w");
    foreach(){
      fprintf(fp2,"%g\t%g\t%g\t%g\t%g\t%g\t%g\t%g\t%g\t%g\t%g\n", x, y, tau_p.x.x[], tau_p.x.y[], tau_p.y.y[], Sxx[], Sxy[], Syy[], u.x[], u.y[], p[]);
    }
    fclose(fp2);
  
}

event end(t=END){
  fprintf(stderr,"it's over");
}


