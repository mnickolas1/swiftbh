void runner_do_kick_virtual_parts(struct runner *r, struct cell *c){

  if (c->split) {
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL) runner_do_kick_virtual_parts(r, c->progeny[k]);
  } else {
    printf("\n\n ,%f %f %f\n\n", c->loc[0], c->loc[1], c->loc[2]);
  }
  return;
}