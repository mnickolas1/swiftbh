/* JETS */

/* declare macros for the feedback loop */

#define PASTE(x, y) x##_##y

#define _DOSELF1_NEW(f) PASTE(runner_doself_feedback_loop, f)
#define DOSELF1_NEW _DOSELF1_NEW(FUNCTION)

#define _DOPAIR1_NEW(f) PASTE(runner_dopair_feedback_loop, f)
#define DOPAIR1_NEW _DOPAIR1_NEW(FUNCTION)

#define _DOSUB_PAIR1_NEW(f) PASTE(runner_dosub_pair_feedback_loop, f)
#define DOSUB_PAIR1_NEW _DOSUB_PAIR1_NEW(FUNCTION)

#define _DOSUB_SELF1_NEW(f) PASTE(runner_dosub_self_feedback_loop, f)
#define DOSUB_SELF1_NEW _DOSUB_SELF1_NEW(FUNCTION)

#define _FEEDBACK_LOOP(f) PASTE(runner_iact_feedback_loop, f)
#define FEEDBACK_LOOP _FEEDBACK_LOOP(FUNCTION)

void DOSELF1_NEW(struct runner *r, struct cell *ci, int timer);
void DOPAIR1_NEW(struct runner *r, struct cell *ci, struct cell *cj,
                       int timer);

void DOSUB_SELF1_NEW(struct runner *r, struct cell *ci, int timer);
void DOSUB_PAIR1_NEW(struct runner *r, struct cell *ci, struct cell *cj,
                       int timer);