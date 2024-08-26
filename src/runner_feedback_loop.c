/* JETS */

/* function driving the feedback loop density */
void runner_iact_feedback_loop_density(const float r2, const float dx, const float hi, const float hj, const struct part pi, const struct part pj){

  pi->feedback_loop.ncount ++;
  pi->feedback_loop.nmass += pj->mass;

}

/* function driving the feedback loop feedback */
void runner_iact_feedback_loop_feedback(const float r2, const float dx, const float hi, const float hj, const struct part pi, const struct part pj){

  double p0, pj, dE, K0, kick_vector[3];
  double Vj = 15 * pow(10,8)*us->UnitTime_in_cgs/us->UnitLength_in_cgs; 
  double Mj = e->mjet;
  double Fkin = 1./2. * Mj * Vj * Vj; 

  dE =  Fkin * pj->mass/pi->feedback_loop.nmass; 
       
  kick_vector[0] = xpi->v_full[0] / Vj;
  kick_vector[1] = xpi->v_full[1] / Vj;
  kick_vector[2] = xpi->v_full[2] / Vj;

  p0 = sqrt(pow(xpj->v_full[0]*pj->mass, 2) + pow(xpj->v_full[1]*pj->mass, 2) + pow(xpj->v_full[2]*pj->mass, 2));
  K0 = p0*p0 / (2*pj->mass);
     
  pj = sqrt(2 * P[i].Mass * (K0 + Fkin)) - p0;

  xpj->v_full[0] += kick_vector[0] * pj;
  xpj->v_full[1] += kick_vector[1] * pj;
  xpj->v_full[2] += kick_vector[2] * pj;
}