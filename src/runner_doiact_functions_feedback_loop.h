/* JETS */

/* define functions for the feedback loop */

#include "runner_doiact_feedback_loop.h"

void DOSELF1_NEW(struct runner *r, struct cell *ci, int timer) {

}

void DOPAIR1_NEW(struct runner *r, struct cell *ci, struct cell *cj, int timer) {
  
  const struct engine *restrict e = r->e;

  /* Get some useful values. */
  const int count_i = ci->hydro.count;
  const int count_j = cj->hydro.count;
  struct part *restrict parts_i = ci->hydro.parts;
  struct part *restrict parts_j = cj->hydro.parts;

  if (CELL_IS_ACTIVE(ci, e)) {

    /* Loop over the parts in ci. */
    for (int pid = 0; pid < count_i; pid++) {

      /* Get a pointer to the ith particle. */
      struct part *restrict pi = &parts_i[pid];
      const float hi = pi->h;
      
      /* Skip inactive particles */
      if (!PART_IS_ACTIVE(pi, e)) continue;
      
      /* get jet particles */
      if(pi->flag == 1e6) {

        /* Get some additional information about pi */
        const float hig2 = hi * hi * kernel_gamma2;
        const float pix = pi->x[0];
        const float piy = pi->x[1];
        const float piz = pi->x[2];

        /* Loop over the parts in cj. */
        for (int pjd = 0; pjd < count_j; pjd++) {

          /* Recover pj */
          struct part *pj = &parts_j[pjd];

          /* skip jet particles */
          if(pj->flag) continue;

          /* Skip inhibited particles. */
          if (part_is_inhibited(pj, e)) continue;

          const float hj = pj->h;
          const float pjx = pj->x[0];
          const float pjy = pj->x[1];
          const float pjz = pj->x[2];

          /* Compute the pairwise distance. */
          float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
          const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
          /* Hit or miss? */
          if (r2 < hig2) {

            FEEDBACK_LOOP(r2, dx, hi, hj, pi, pj);
          }
        } /* loop over the parts in cj. */
      }   /* get jet particles */
    }     /* loop over the parts in ci. */
  }       /* Cell ci is active */

  if (CELL_IS_ACTIVE(cj, e)) {

    /* Loop over the parts in cj. */
    for (int pjd = 0; pjd < count_j; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts_j[pjd];
      const float hj = pj->h;
      
      /* Skip inactive particles */
      if (!PART_IS_ACTIVE(pj, e)) continue;
      
      /* get jet particles */
      if(pj->flag == 1e6) {

        /* Get some additional information about pj */
        const float hjg2 = hj * hj * kernel_gamma2;
        const float pjx = pj->x[0];
        const float pjy = pj->x[1];
        const float pjz = pj->x[2];

        /* Loop over the parts in ci. */
        for (int pid = 0; pid < count_i; pid++) {

          /* Recover pi */
          struct part *pi = &parts_i[pid];

          /* skip jet particles */
          if(pi->flag) continue;

          /* Skip inhibited particles. */
          if (part_is_inhibited(pi, e)) continue;

          const float hi = pi->h;
          const float pix = pi->x[0];
          const float piy = pi->x[1];
          const float piz = pi->x[2];

          /* Compute the pairwise distance. */
          float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
          const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
          /* Hit or miss? */
          if (r2 < hjg2) {

            FEEDBACK_LOOP(r2, dx, hj, hi, pj, pi);
          }
        } /* loop over the parts in ci. */
      }   /* get jet particles */
    }     /* loop over the parts in cj. */
  }       /* Cell cj is active */
}

void DOSUB_SELF1_NEW(struct runner *r, struct cell *ci, int timer) {
   
  /* Should we even bother? */
  if (ci->hydro.count == 0 || !CELL_IS_ACTIVE(ci, r->e)) return;

  /* Recurse? */
  if (cell_can_recurse_in_self_hydro_task(ci)) {

    /* Loop over all progeny. */
    for (int k = 0; k < 8; k++)
      if (ci->progeny[k] != NULL) {
        DOSUB_SELF1_NEW(r, ci->progeny[k], 0);
        for (int j = k + 1; j < 8; j++)
          if (ci->progeny[j] != NULL)
            DOSUB_PAIR1_NEW(r, ci->progeny[k], ci->progeny[j], 0);
      }
  }

  /* Otherwise, compute self-interaction. */
  else {

    /* Drift the cell to the current timestep if needed. */
    if (!CELL_ARE_PART_DRIFTED(ci, r->e)) error("Interacting undrifted cell.");

    DOSELF1_NEW(r, ci);
  }

}

void DOSUB_PAIR1_NEW(struct runner *r, struct cell *ci, struct cell *cj, int timer) {

}