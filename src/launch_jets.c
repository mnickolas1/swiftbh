/* JETS */

#include <config.h>

#if defined(JETS_NONE)
#include "./JETS/Default/launch_jets.c"
#elif defined(JETS_1)
#include "./JETS/1/launch_jets.c"
#else
#error "Invalid choice of JETS model"
#endif