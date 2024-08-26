/* JETS */

/* function driving the feedback loop density */
void runner_iact_feedback_loop_density(const float r2, const float dx, const float hi, const float hj, const struct part pi, const struct part pj){

  pi->feedback_loop.ncount ++;
  pi->feedback_loop.nmass += pj->mass;

}

/* function driving the feedback loop feedback */
void runner_iact_feedback_loop_feedback(const float r2, const float dx, const float hi, const float hj, const struct part pi, const struct part pj){

  double p0, pj, dE, kick_vector[3];
  double Vj = 15 * pow(10,8)*us->UnitTime_in_cgs/us->UnitLength_in_cgs; 
  double Mj = e->mjet;
  double Fkin = 1./2. * Mj * Vj * Vj; 

  dE =  Fkin * pj->mass/pi->feedback_loop.nmass; 
       
  kick_vector[0] = xpi->v_full[0] / Vj;
  kick_vector[1] = xpi->v_full[1] / Vj;
  kick_vector[2] = xpi->v_full[2] / Vj;

  p0 = sqrt(pow(xpj->v_full[0]*pj->mass, 2) + pow(xpj->v_full[1]*pj->mass, 2) + pow(xpj->v_full[2]*pj->mass, 2));
     
  pj = sqrt(2 * P[i].Mass * (SphP[i].Energy - (P[i].Mass-SphP[i].FMass)*SphP[i].Utherm /*- SphP[i].FMass * u*/)) - p0;

      bh_momentum_kick[0] = kick_vector[0] * pj / sqrt(pow(kick_vector[0], 2) + pow(kick_vector[1], 2) + pow(kick_vector[2], 2));
      bh_momentum_kick[1] = kick_vector[1] * pj / sqrt(pow(kick_vector[0], 2) + pow(kick_vector[1], 2) + pow(kick_vector[2], 2));
      bh_momentum_kick[2] = kick_vector[2] * pj / sqrt(pow(kick_vector[0], 2) + pow(kick_vector[1], 2) + pow(kick_vector[2], 2)); 
      
      All.EnergyExchange[0] += SphP[i].FMass;
      All.EnergyExchange[1] += SphP[i].Fkin;
      /*update momentum*/
      SphP[i].Momentum[0] += bh_momentum_kick[0];
      SphP[i].Momentum[1] += bh_momentum_kick[1];
      SphP[i].Momentum[2] += bh_momentum_kick[2];
      /*update velocities*/
      update_primitive_variables_single(P, SphP, i, &pvd);
      /*update internal energy*/
      update_internal_energy(P, SphP, i, &pvd);
      /*update pressure*/
      set_pressure_of_cell_internal(P, SphP, i);
}