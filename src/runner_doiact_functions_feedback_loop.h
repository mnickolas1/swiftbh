/* JETS */

/* define functions for the feedback loop */

#include "runner_doiact_feedback_loop.h"

void DOSELF1_NEW(struct runner *r, struct cell *ci, int timer) {

  const struct engine *e = r->e;
  struct part *restrict parts = ci->hydro.parts;
  const int count = ci->hydro.count;

  /* Set up indt. */
  int *indt = NULL;
  int countdt = 0, firstdt = 0;
  if (posix_memalign((void **)&indt, VEC_SIZE * sizeof(int),
                     count * sizeof(int)) != 0)
    error("Failed to allocate indt.");
  for (int k = 0; k < count; k++)
    if (PART_IS_ACTIVE(&parts[k], e)) {
      indt[countdt] = k;
      countdt += 1;
    }

  /* Loop over the particles in the cell. */
  for (int pid = 0; pid < count; pid++) {

    /* Get a pointer to the ith particle. */
    struct part *restrict pi = &parts[pid];
    /* skip jet particles */
    if(pi->flag) continue;

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    /* Get the particle position and radius. */
    double pix[3];
    for (int k = 0; k < 3; k++) pix[k] = pi->x[k];
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;

    /* Is the ith particle inactive? */
    if (!PART_IS_ACTIVE(pi, e)) {

      /* Loop over the other particles .*/
      for (int pjd = firstdt; pjd < countdt; pjd++) {

        /* Get a pointer to the jth particle. */
        struct part *restrict pj = &parts[indt[pjd]];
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
        if (r2 < hj * hj * kernel_gamma2) {

          IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
        }
      } /* loop over all other particles. */
    }

    /* Otherwise, interact with all candidates. */
    else {

      /* We caught a live one! */
      firstdt += 1;

      /* Loop over the other particles .*/
      for (int pjd = pid + 1; pjd < count; pjd++) {

        /* Get a pointer to the jth particle. */
        struct part *restrict pj = &parts[pjd];
        /* skip jet particles */
        if(pj->flag) continue;

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        const float hj = pj->h;

        /* Compute the pairwise distance. */
        float r2 = 0.0f;
        float dx[3];
        for (int k = 0; k < 3; k++) {
          dx[k] = pix[k] - pj->x[k];
          r2 += dx[k] * dx[k];
        }
        const int doj =
            (PART_IS_ACTIVE(pj, e)) && (r2 < hj * hj * kernel_gamma2);

        const int doi = (r2 < hig2);

        /* Hit or miss? */
        if (doi || doj) {

          /* Which parts need to be updated? */
          if (doi && doj) {

            IACT(r2, dx, hi, hj, pi, pj, a, H);
         
          } else if (doi) {
          
            IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
         
          } else if (doj) {

            dx[0] = -dx[0];
            dx[1] = -dx[1];
            dx[2] = -dx[2];
            IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
          }
        }
      } /* loop over all other particles. */
    }
  } /* loop over all particles. */

  free(indt);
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
  
  struct space *s = r->e->s;
  const struct engine *e = r->e;

  /* Should we even bother? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;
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
  else if (CELL_IS_ACTIVE(ci, e) || CELL_IS_ACTIVE(cj, e)) {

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