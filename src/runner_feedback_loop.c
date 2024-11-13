/* JETS */

#include <math.h>
#include "hydro.h"
#include "runner.h"
#include "engine.h"
#include "timestep_sync_part.h"

/* function driving the feedback loop density */
void runner_iact_feedback_loop_density(struct runner *r, struct part *pi, struct part *pj, struct xpart *xpi, struct xpart *xpj){

  pi->feedback_loop.ncount ++;
  pi->feedback_loop.nmass += pj->mass;

}

/* function driving the feedback loop feedback */
void runner_iact_feedback_loop_feedback(struct runner *r, struct part *pi, struct part *pj, struct xpart *xpi, struct xpart *xpj){
  
  struct engine *e = r->e;
  struct cosmology *cosmo = e->cosmology;
  const struct unit_system *us = e->internal_units;

  double m, p0, p1, dm, dE, E0, K0, U0, u0;
  double E, K, U, u, kick_vector[3];
  double Vj = 15 * pow(10,8)*us->UnitTime_in_cgs/us->UnitLength_in_cgs; 
  double Mj = e->mjet;
  double Fkin = 1./2. * Mj * Vj * Vj; 

  m = pj->mass;
  
#ifdef WITH_MPI
  if(pi->x[2] > e->s->dim[2]/2) {
    dm = Mj * m/e->nmass[0];
    dE =  Fkin * m/e->nmass[0];
  }
  else {
    dm = Mj * m/e->nmass[1];
    dE =  Fkin * m/e->nmass[1];
  }
#else
  dm = Mj * m/pi->feedback_loop.nmass;
  dE =  Fkin * m/pi->feedback_loop.nmass; 
#endif
  
  pj->mass += dm;
      
  kick_vector[0] = xpi->v_full[0] / Vj;
  kick_vector[1] = xpi->v_full[1] / Vj;
  kick_vector[2] = xpi->v_full[2] / Vj;

  p0 = sqrt(pow(xpj->v_full[0]*m, 2) + pow(xpj->v_full[1]*m, 2) + pow(xpj->v_full[2]*m, 2));
  K0 = p0*p0 / (2*m);
     
  p1 = sqrt(2 * pj->mass * (K0 + dE)) - p0;

  /* Add kinetic energy */
  
  xpj->v_full[0] = (xpj->v_full[0] * m + kick_vector[0] * p1) / pj->mass;
  xpj->v_full[1] = (xpj->v_full[1] * m + kick_vector[1] * p1) / pj->mass;
  xpj->v_full[2] = (xpj->v_full[2] * m + kick_vector[2] * p1) / pj->mass;
 
  K = (pow(xpj->v_full[0]*pj->mass, 2) + pow(xpj->v_full[1]*pj->mass, 2) + pow(xpj->v_full[2]*pj->mass, 2))/(2*pj->mass);

  /* Add thermal energy*/

  u0 = hydro_get_physical_internal_energy(pj, xpj, cosmo);
  U0 = u0 * m;
  E0 = U0 + K0;
  E = E0 + dE;
  U = E - K;
  u = U / pj->mass; 
     
  hydro_set_physical_internal_energy(pj, xpj, cosmo, u);
  hydro_set_drifted_physical_internal_energy(pj, cosmo, NULL, u);

  atomic_add_d(&e->mass, dm);
  atomic_add_d(&e->energy, dE);

  /* Impose maximal viscosity */
  hydro_diffusive_feedback_reset(pj);
  /* Update the signal velocity */
  //hydro_set_v_sig_based_on_velocity_kick(pj, cosmo, p1 / pj->mass);
  /* Synchronize particle on the time-line */
  //timestep_sync_part(pj);
}