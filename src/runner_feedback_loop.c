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
  
  const struct engine *e = r->e;
  const struct unit_system *us = e->internal_units;

  double m, p0, p1, pfull, dm, dE, K0, kick_vector[3];
  double Vj = 15 * pow(10,8)*us->UnitTime_in_cgs/us->UnitLength_in_cgs; 
  double Mj = e->mjet;
  double Fkin = 1./2. * Mj * Vj * Vj; 

  m = pj->mass;
  dm = Mj * m/pi->feedback_loop.nmass;
  dE =  Fkin * m/pi->feedback_loop.nmass; 
  
  pj->mass += dm;
      
  kick_vector[0] = xpi->v_full[0] / Vj;
  kick_vector[1] = xpi->v_full[1] / Vj;
  kick_vector[2] = xpi->v_full[2] / Vj;

  p0 = sqrt(pow(xpj->v_full[0]*m, 2) + pow(xpj->v_full[1]*m, 2) + pow(xpj->v_full[2]*m, 2));
  K0 = p0*p0 / (2*m);
     
  p1 = sqrt(2 * m * (K0 + dE)) - p0;

  xpj->v_full[0] += kick_vector[0] * p1 / pj->mass;
  xpj->v_full[1] += kick_vector[1] * p1 / pj->mass;
  xpj->v_full[2] += kick_vector[2] * p1 / pj->mass;

  pfull = (pow(xpj->v_full[0]*m,2) + pow(xpj->v_full[1]*m,2) + pow(xpj->v_full[2]*m,2))/2/m;

  atomic_add_d(&e->mass, dm);
  atomic_add_d(&e->energy, pfull);

  /* Impose maximal viscosity */
  //hydro_diffusive_feedback_reset(pj);

  /* Update the signal velocity */
  //hydro_set_v_sig_based_on_velocity_kick(pj, cosmo, sqrtf(2. * delta_u_jet));

  /* Synchronize particle on the time-line */
  //timestep_sync_part(pj);
}