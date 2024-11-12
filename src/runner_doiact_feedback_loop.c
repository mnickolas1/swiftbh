/* JETS */

#include <config.h>
#include "hydro.h"
#include "runner.h"
#include "engine.h"
#include "space_getsid.h"
#include "runner_feedback_loop.c"

/* import the feedback loop functions */
#define FUNCTION density
#define FUNCTION_TASK_LOOP TASK_LOOP_FEEDBACK_LOOP_DENSITY
#include "runner_doiact_functions_feedback_loop.h"
#include "runner_doiact_undef.h"

#define FUNCTION feedback
#define FUNCTION_TASK_LOOP TASK_LOOP_FEEDBACK_LOOP_FEEDBACK
#include "runner_doiact_functions_feedback_loop.h"
#include "runner_doiact_undef.h"
