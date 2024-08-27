/* JETS */

#include <math.h>

/* function to kick virtual particles */
void runner_do_kick_virtual_parts(struct runner *r, struct cell *c){
  
  const struct engine *e = r->e;
  const struct unit_system *us = e->internal_units;
  struct part *restrict parts = c->hydro.parts;
  struct xpart *restrict xparts = c->hydro.xparts;
  const int count = c->hydro.count;

  double Vj = 15 * pow(10,8)*us->UnitTime_in_cgs/us->UnitLength_in_cgs;
  //double dx, dy, dz;

  //double BH_pos[3];
  //BH_pos[0] = 150;
  //BH_pos[1] = 150;
  //BH_pos[2] = 300;

  if(e->feedback_flag > 0) {  
    if (c->split) {
      for (int k = 0; k < 8; k++)
        if (c->progeny[k] != NULL) runner_do_kick_virtual_parts(r, c->progeny[k]);
    }   else {
     
        /* Loop over the parts in this cell. */
        for (int i = 0; i < count; i++) {

          /* Get a direct pointer on the part. */
          struct part *restrict p = &parts[i];
          struct xpart *restrict xp = &xparts[i];

          if (p->flag == e->count || p->flag == -e->count)
            {  
              if(p->flag == e->count) printf("\nKicking Particles -> FeedbackCount:%d, Count:%d\n", e->feedback_count, e->count);

              double x = e->xyz[0];
              double y = e->xyz[1];
              double z = e->xyz[2];

              if (p->flag == e->count)
                {
                  xp->v_full[0] +=  Vj * x;
                  xp->v_full[1] +=  Vj * y;
                  xp->v_full[2] +=  Vj * z;
                }
                            
              else if (p->flag == -e->count)
                {
                  xp->v_full[0] +=  -Vj * x;
                  xp->v_full[1] +=  -Vj * y;
                  xp->v_full[2] +=  -Vj * z;
                }

              /*
              dx = p->x[0] - BH_pos[0];
              dy = p->x[1] - BH_pos[1];
              dz = p->x[2] - BH_pos[2];
            
              xp->v_full[0] +=  Vj * dx / sqrt(dx*dx + dy*dy + dz*dz);
              xp->v_full[1] +=  Vj * dy / sqrt(dx*dx + dy*dy + dz*dz);
              xp->v_full[2] +=  Vj * dz / sqrt(dx*dx + dy*dy + dz*dz);
              */

            }
        }
     }   
  }
  return;
}
/* function to let virtual particles interact */
void runner_do_let_interact(struct runner *r, struct cell *c){

  struct part *restrict parts = c->hydro.parts;
  const int count = c->hydro.count;

  double BH_pos[3];
  BH_pos[0] = 150;
  BH_pos[1] = 150;
  BH_pos[2] = 300;

  if (c->split) {
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL) runner_do_let_interact(r, c->progeny[k]);
  } else {

    /* Loop over the parts in this cell. */
      for (int i = 0; i < count; i++) {

        /* Get a direct pointer on the part. */
        struct part *restrict p = &parts[i];
        double radius = sqrt(pow(p->x[0] - BH_pos[0], 2) + pow(p->x[1] - BH_pos[1], 2) + pow(p->x[2] - BH_pos[2], 2));

        if(p->flag == -1e6)
          continue;

        if(p->flag == 1e6)
          {
            p->flag = -1e6;
            continue;
          }

        if(p->flag && radius>10)
          {
            printf("\nDestroying Particles -> Count:%d\n", abs(p->flag));
            p->flag = 1e6;
            //p->gpart->flag = 1e6;
          }
      }
  }      
}
