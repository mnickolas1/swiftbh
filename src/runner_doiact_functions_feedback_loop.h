/* JETS */

/* define functions for the feedback loop */

#include "runner_doiact_feedback_loop.h"

void DOSELF1_NEW(struct runner *r, struct cell *ci, int timer) {

  const struct engine *e = r->e;
  struct part *restrict parts = ci->hydro.parts;
  struct xpart *restrict xparts = ci->hydro.xparts;
  const int count = ci->hydro.count;

  /* Loop over the particles in the cell. */
  for (int pid = 0; pid < count; pid++) {

    /* Get a pointer to the ith particle. */
    struct part *restrict pi = &parts[pid];
    struct xpart *restrict xpi = &xparts[pid];
      
    /* get jet particles */
    if(pi->flag == 1e6) {

      /* Get the particle position and radius. */
      double pix[3];
      for (int k = 0; k < 3; k++) pix[k] = pi->x[k];
      const float hi = pi->h;
      const float hig2 = hi * hi * kernel_gamma2;

      /* Loop over the other particles .*/
      for (int pjd = 0; pjd < count; pjd++) {

        /* Get a pointer to the jth particle. */
        struct part *restrict pj = &parts[pjd];
        struct xpart *restrict xpj = &xparts[pjd];
        const float hj = pj->h;
        
        /* skip jet particles */
        if(pj->flag) continue;

        /* Compute the pairwise distance. */
        float r2 = 0.0f;
        float dx[3];
        for (int k = 0; k < 3; k++) {
          dx[k] = pj->x[k] - pix[k];
          r2 += dx[k] * dx[k];
        }

        /* Hit or miss? */
        if (r2 < hig2) {
          FEEDBACK_LOOP(pi, pj, xpi, xpj);
        }
      } /* loop over all other particles. */
    }   /* get jet particles */
  }     /* loop over all particles. */
}

void DOPAIR1_NEW(struct runner *r, struct cell *ci, struct cell *cj, int timer) {
  
  const struct engine *restrict e = r->e;

  /* Get some useful values. */
  const int count_i = ci->hydro.count;
  const int count_j = cj->hydro.count;
  struct part *restrict parts_i = ci->hydro.parts;
  struct xpart *restrict xparts_i = ci->hydro.xparts;
  struct part *restrict parts_j = cj->hydro.parts;
  struct xpart *restrict xparts_j = cj->hydro.xparts;

  /* Loop over the parts in ci. */
  for (int pid = 0; pid < count_i; pid++) {

    /* Get a pointer to the ith particle. */
    struct part *restrict pi = &parts_i[pid];
    struct part *restrict xpi = &xparts_i[pid];
    const float hi = pi->h;
  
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
        struct part *restrict pj = &parts_j[pjd];
        struct part *restrict xpj = &xparts_j[pjd];

        /* skip jet particles */
        if(pj->flag) continue;

        const float hj = pj->h;
        const float pjx = pj->x[0];
        const float pjy = pj->x[1];
        const float pjz = pj->x[2];

        /* Compute the pairwise distance. */
        float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        /* Hit or miss? */
        if (r2 < hig2) {
          FEEDBACK_LOOP(pi, pj, xpi, xpj);
        }
      } /* loop over the parts in cj. */
    }   /* get jet particles */
  }     /* loop over the parts in ci. */
   
  /* Loop over the parts in cj. */
  for (int pjd = 0; pjd < count_j; pjd++) {

    /* Get a pointer to the jth particle. */
    struct part *restrict pj = &parts_j[pjd];
    struct part *restrict xpj = &xparts_j[pjd];
    const float hj = pj->h;
          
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
        struct part *restrict pi = &parts_i[pid];
        struct part *restrict xpi = &xparts_i[pid];

        /* skip jet particles */
        if(pi->flag) continue;

        const float hi = pi->h;
        const float pix = pi->x[0];
        const float piy = pi->x[1];
        const float piz = pi->x[2];

        /* Compute the pairwise distance. */
        float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        /* Hit or miss? */
        if (r2 < hjg2) {
            FEEDBACK_LOOP(pj, pi, xpj, xpi);
        }
      } /* loop over the parts in ci. */
    }   /* get jet particles */
  }     /* loop over the parts in cj. */
}

void DOSUB_SELF1_NEW(struct runner *r, struct cell *ci, int timer) {
   
  /* Should we even bother? */
  if (ci->hydro.count == 0) return;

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
  
  struct space *s = r->e->s;
  const struct engine *e = r->e;

  /* Should we even bother? */
  if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

  /* Get the type of pair and flip ci/cj if needed. */
  double shift[3];
  const int sid = space_getsid(s, &ci, &cj, shift);

  /* Recurse? */
  if (cell_can_recurse_in_pair_hydro_task(ci) &&
      cell_can_recurse_in_pair_hydro_task(cj)) {
    struct cell_split_pair *csp = &cell_split_pairs[sid];
    for (int k = 0; k < csp->count; k++) {
      const int pid = csp->pairs[k].pid;
      const int pjd = csp->pairs[k].pjd;
      if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
        DOSUB_PAIR1_NEW(r, ci->progeny[pid], cj->progeny[pjd], 0);
    }
  }

  /* Otherwise, compute the pair directly. */
  else {

    /* Make sure both cells are drifted to the current timestep. */
    if (!CELL_ARE_PART_DRIFTED(ci, e) || !CELL_ARE_PART_DRIFTED(cj, e))
      error("Interacting undrifted cells.");

    /* Do any of the cells need to be sorted first? */
    if (!(ci->hydro.sorted & (1 << sid)) ||
        ci->hydro.dx_max_sort_old > ci->dmin * space_maxreldx)
      error(
          "Interacting unsorted cell. ci->hydro.dx_max_sort_old=%e ci->dmin=%e "
          "ci->sorted=%d sid=%d",
          ci->hydro.dx_max_sort_old, ci->dmin, ci->hydro.sorted, sid);
    if (!(cj->hydro.sorted & (1 << sid)) ||
        cj->hydro.dx_max_sort_old > cj->dmin * space_maxreldx)
      error(
          "Interacting unsorted cell. cj->hydro.dx_max_sort_old=%e cj->dmin=%e "
          "cj->sorted=%d sid=%d",
          cj->hydro.dx_max_sort_old, cj->dmin, cj->hydro.sorted, sid);

    /* Compute the interactions. */
    DOPAIR1_NEW(r, ci, cj);
  }
}