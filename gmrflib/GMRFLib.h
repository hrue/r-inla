#ifndef __GMRFLib_H__
#       define __GMRFLib_H__

#       undef __BEGIN_DECLS
#       undef __END_DECLS
#       ifdef __cplusplus
#              define __BEGIN_DECLS extern "C" {
#              define __END_DECLS }
#       else
#              define __BEGIN_DECLS			       /* empty */
#              define __END_DECLS			       /* empty */
#       endif

#       if !defined(_GNU_SOURCE)
#              define _GNU_SOURCE 1
#       endif

#       if !defined(_DEFAULT_SOURCE)
#              define _DEFAULT_SOURCE
#       endif

#       include <math.h>
#       include <stddef.h>
#       include <stdint.h>
#       include <stdio.h>
#       include <stdlib.h>
#       include <string.h>

#       include <assert.h>
#       include <ctype.h>
#       include <errno.h>
#       include <fcntl.h>
#       include <inttypes.h>
#       include <ltdl.h>
#       include <omp.h>
#       include <signal.h>
#       include <stdalign.h>
#       include <stdarg.h>
#       include <stdbool.h>
#       include <stddef.h>
#       include <sys/stat.h>
#       if defined(__linux__)
#              include <features.h>
#       endif
#       if !defined(_WIN32)
#              include <sys/resource.h>
#       endif
#       if defined(_WIN32)
#              include <windows.h>
#       endif
#       if defined(__APPLE__)
#              include <sys/types.h>
#              include <sys/sysctl.h>
#       endif

/* ... */
#       if defined(INLA_WITH_SIMDE)
#              if !defined(_WIN32)
#                     define SIMDE_ENABLE_NATIVE_ALIASES
#              endif
#              define SIMDE_FAST_MATH
#              if !defined(_OPENMP)
#                     define SIMDE_ENABLE_OPENMP
#              endif
#              
#              include <simde/simde-common.h>
#              include <simde/x86/sse2.h>
#              
#              if defined(__AVX2__)
#                     define INLA_WITH_SIMDE_AVX2_
#                     include <simde/x86/avx2.h>
#                     include <simde/x86/fma.h>
#              elif defined(_WIN32)
#                     undef INLA_WITH_SIMDE_AVX2_
#              else
#                     define INLA_WITH_SIMDE_AVX2_
#                     include <simde/x86/avx2.h>
#                     include <simde/x86/fma.h>
#              endif
#              
#              if defined(__AVX512F__)
#                     define INLA_WITH_SIMDE_AVX512F_
#                     include <simde/x86/avx512.h>
#                     include <simde/x86/fma.h>
#              elif defined(_WIN32)
#                     undef INLA_WITH_SIMDE_AVX512F_
#              else
#                     undef INLA_WITH_SIMDE_AVX512F_
#              endif
#       endif

#       if defined(__cplusplus) || defined(__GNUC__) || defined(_MSC_VER)
    // Use the compiler-extended version for C++ or flexible C compilers
#              define RESTRICT __restrict__
#              define RESTRICT_UNUSED(x) __restrict__ x __attribute__((__unused__))
#       elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
    // Use the standard keyword for C99+ compliant C compilers
#              define RESTRICT restrict
#              define RESTRICT_UNUSED(x) restrict x
#       else
    // Fall back to nothing for ancient compilers
#              define RESTRICT
#              define RESTRICT_UNUSED(x) x
#       endif

#       if defined(__GNUC__) || defined(__clang__)
    // Works on all versions of GCC/Clang and all standard levels (C89, C99, etc.)
#              define NOINLINE __attribute__((noinline))
#       elif defined(_MSC_VER)
    // Works on all versions of MSVC
#              define NOINLINE __declspec(noinline)
#       else
#              define NOINLINE
#       endif

/* ... */
#       if defined(INLA_WITH_CLONE_TARGETS) && defined(__linux__)
#              undef INLA_CLONE_TARGETS
#              if defined(__x86_64__)
#                     define INLA_CLONE_TARGETS "sse2", "avx2", "avx512f",
#              elif defined(__aarch64__)
#                     define INLA_CLONE_TARGETS "sve", "sve2",
#              else
#                     define INLA_CLONE_TARGETS ""
#              endif
#       elif defined(INLA_CLONE_TARGETS) && defined(__APPLE) && defined(__aarch64__)
#              undef INLA_CLONE_TARGETS
#              define INLA_CLONE_TARGETS "sve", "sve2", "cpu=apple-m1", "cpu=apple-m2",  "cpu=apple-m3",
#       elif defined(INLA_CLONE_TARGETS) && defined(__APPLE) && defined(__x86_64__)
#              undef INLA_CLONE_TARGETS
#              define INLA_CLONE_TARGETS "sse2", "avx2", "avx512f",
#       else
#              undef INLA_WITH_CLONE_TARGETS
#              undef INLA_CLONE_TARGETS
#              define INLA_CLONE_TARGETS ""
#       endif

/* ... */
#       define GSL_RANGE_CHECK_OFF
#       define HAVE_INLINE
#       include <gsl/gsl_inline.h>
#       include <gsl/gsl_math.h>
#       include <gsl/gsl_blas.h>
#       include <gsl/gsl_blas_types.h>
#       include <gsl/gsl_cdf.h>
#       include <gsl/gsl_eigen.h>
#       include <gsl/gsl_errno.h>
#       include <gsl/gsl_integration.h>
#       include <gsl/gsl_interp.h>
#       include <gsl/gsl_linalg.h>
#       include <gsl/gsl_machine.h>
#       include <gsl/gsl_matrix.h>
#       include <gsl/gsl_multifit.h>
#       include <gsl/gsl_multifit_nlin.h>
#       include <gsl/gsl_multimin.h>
#       include <gsl/gsl_poly.h>
#       include <gsl/gsl_pow_int.h>
#       include <gsl/gsl_randist.h>
#       include <gsl/gsl_rng.h>
#       include <gsl/gsl_roots.h>
#       include <gsl/gsl_sf.h>
#       include <gsl/gsl_sf_psi.h>
#       include <gsl/gsl_sort.h>
#       include <gsl/gsl_sort_vector.h>
#       include <gsl/gsl_spline.h>
#       include <gsl/gsl_statistics.h>
#       include <gsl/gsl_sys.h>
#       include <gsl/gsl_types.h>
#       include <gsl/gsl_vector.h>

#       include "GMRFLib/GMRFLibP.h"
#       include "GMRFLib/alloc.h"
#       include "GMRFLib/color.h"
#       include "GMRFLib/sha.h"
#       include "GMRFLib/init.h"
#       include "GMRFLib/fsort.h"
#       include "GMRFLib/error-handler.h"
#       include "GMRFLib/utils.h"
#       include "GMRFLib/fast-math/fm.h"
#       include "GMRFLib/idxval.h"
#       include "GMRFLib/lapack-interface.h"
#       include "GMRFLib/dot.h"
#       include "GMRFLib/timer.h"
#       include "GMRFLib/io.h"
#       include "GMRFLib/taucsP.h"
#       include "GMRFLib/random.h"
#       include "GMRFLib/graph.h"
#       include "GMRFLib/seasonal.h"
#       include "GMRFLib/rw.h"
#       include "GMRFLib/tabulate-Qfunc.h"
#       include "GMRFLib/remap-cache.h"
#       include "GMRFLib/sparse-interface.h"
#       include "GMRFLib/problem-setup.h"
#       include "GMRFLib/openmp.h"
#       include "GMRFLib/fmesher-io.h"
#       include "GMRFLib/interpol.h"
#       include "GMRFLib/density.h"
#       include "GMRFLib/globals.h"
#       include "GMRFLib/hash.h"
#       include "GMRFLib/hashP.h"
#       include "GMRFLib/optimize.h"
#       include "GMRFLib/blockupdate.h"
#       include "GMRFLib/distributions.h"
#       include "GMRFLib/smtp-band.h"
#       include "GMRFLib/smtp-taucs.h"
#       include "GMRFLib/smtp-stiles.h"
#       include "GMRFLib/bitmap.h"			       /* needs both graph and problem and sparse */
#       include "GMRFLib/ghq.h"
#       include "GMRFLib/design.h"
#       include "GMRFLib/approx-inference.h"
#       include "GMRFLib/pre-opt.h"
#       include "GMRFLib/graph-edit.h"
#       include "GMRFLib/domin-interface.h"
#       include "GMRFLib/integrator.h"
#       include "GMRFLib/version.h"
#       include "GMRFLib/hgmrfm.h"
#       include "GMRFLib/matern.h"
#       include "GMRFLib/moments.h"
#       include "GMRFLib/sn-g.h"
#       include "GMRFLib/my-numa.h"
#       include "GMRFLib/fit-sn.h"

__BEGIN_DECLS
#       if defined(INLA_WITH_MKL)
void vdPowx(int n, const double *x, const double a, double *y);
void vdAbs(int, const double *, double *);
void vdExp(int, const double *, double *);
void vdExpI(int, const double *, int, double *, int);
void vdLog1p(int, const double *, double *);
void vsAdd(int n, const double *a, const double *b, double *y);
void vdLn(int, const double *, double *);
void vdLog1p(int, const double *, double *);
void vdLinearFrac(int n, double *a, double *b, double scalea, double shifta, double scaleb, double shiftb, double *y);
void vdSqr(int, double *, double *);
void vdSqrt(int, double *, double *);
void vdMul(int, double *, double *, double *);
void vdAdd(int, double *, double *, double *);
void vdPackV(int n, double *a, int *ia, double *y);
void vdUnpackV(int n, double *a, double *y, int *iy);

void mkl_dcsrmv(const char *transa, const int *m, const int *k, const double *alpha,
		const char *matdescra, const double *val, const int *indx,
		const int *pntrb, const int *pntre, const double *x, const double *beta, double *y);
double cblas_ddoti(const int nz, const double *x, const int *indx, const double *y);
#       endif

#       if defined(INLA_WITH_FRAMEWORK_ACCELERATE)
void vvsqrt(double *, const double *, const int *);
void vvexp(double *, const double *, const int *);
void vvfabs(double *, const double *, const int *);
void vvexpm1(double *, const double *, const int *);
void vvlog(double *, const double *, const int *);
void vvlog1p(double *, const double *, const int *);
void vvpow(double *, const double *, const double *, const int *);
#       endif

__END_DECLS
#endif
