#ifndef __INLA_GET_HOME_H__
#       define __INLA_GET_HOME_H__
#       undef __BEGIN_DECLS
#       undef __END_DECLS
#       ifdef __cplusplus
#              define __BEGIN_DECLS extern "C" {
#              define __END_DECLS }
#       else
#              define __BEGIN_DECLS			       /* empty */
#              define __END_DECLS			       /* empty */
#       endif

__BEGIN_DECLS

/*
 *
 */
const char *inla_get_home_dir(void);

__END_DECLS
#endif
