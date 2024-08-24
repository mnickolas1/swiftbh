/* JETS */

/* function driving the feedback loop density */
void runner_iact_feedback_loop_density(const float r2, const float dx, const float hi, const float hj, const struct part pi, const struct part pj){

  pi->feedback_loop.ncount ++;
  pi->feedback_loop.nmass += pj->mass;

}

/* function driving the feedback loop feedback */
void runner_iact_feedback_loop_feedback(){}