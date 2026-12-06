#ifndef __GMRFLib_LAPACK_INTERFACE_H__
#       define __GMRFLib_LAPACK_INTERFACE_H__

#       include <stdlib.h>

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
//
    typedef struct {
	gsl_matrix *U;
	gsl_matrix *D;
	gsl_vector *S;
	gsl_eigen_symmv_workspace *work;
} GMRFLib_gsl_low_rank_store_tp;

typedef struct {
	gsl_matrix *U;
	gsl_matrix *M1;
	gsl_matrix *M2;
	gsl_matrix *AA;
	gsl_vector *S;
	gsl_eigen_symmv_workspace *work;
} GMRFLib_gsl_ensure_spd_store_tp;

typedef struct {
	gsl_matrix *L;
	gsl_vector *S;
} GMRFLib_gsl_spd_solve_store_tp;

typedef struct {
	gsl_matrix *L;
	gsl_vector *xx;
} GMRFLib_gsl_ldnorm_store_tp;

#       define BLAS_LEVEL2 2
#       define BLAS_LEVEL3 3

extern int GMRFLib_daxpy_cutoff;
extern int GMRFLib_ddot_cutoff;
extern int GMRFLib_dscale_cutoff;

GMRFLib_gsl_ensure_spd_store_tp *GMRFLib_gsl_ensure_spd_store_alloc(int n);
GMRFLib_gsl_ldnorm_store_tp *GMRFLib_gsl_ldnorm_store_alloc(int n);
GMRFLib_gsl_low_rank_store_tp *GMRFLib_gsl_low_rank_store_alloc(int n);
GMRFLib_gsl_spd_solve_store_tp *GMRFLib_gsl_spd_solve_store_alloc(int n);
double GMRFLib_ddot(int n, double *RESTRICT x, double *RESTRICT y);
double GMRFLib_dssqr(int n, double *x);
double GMRFLib_gsl_kld(gsl_vector * m_base, gsl_matrix * Q_base, gsl_vector * m, gsl_matrix * Q, double tol, int *rankdef);
double GMRFLib_gsl_ldnorm(gsl_vector * x, gsl_vector * mean, gsl_matrix * Q, gsl_matrix * S, int identity);
double GMRFLib_gsl_ldnorm_x(gsl_vector * x, gsl_vector * mean, gsl_matrix * Q, gsl_matrix * S, int identity, GMRFLib_gsl_ldnorm_store_tp * store);
double GMRFLib_gsl_rms(gsl_vector * a, gsl_vector * b);
double GMRFLib_gsl_spd_logdet(gsl_matrix * A);
double GMRFLib_gsl_xQx(gsl_vector * x, gsl_matrix * Q);
double dasum_(int *n, double *x, int *inc);
double ddot_(int *len, double *x, int *incx, double *y, int *incy);
double dnrm2_(int *n, double *x, int *inc);
double erfi_(double *);
gsl_matrix *GMRFLib_gsl_duplicate_matrix(gsl_matrix * A);
gsl_matrix *GMRFLib_gsl_low_rank(gsl_matrix * Cov, double tol, gsl_matrix * B);
gsl_matrix *GMRFLib_gsl_low_rank_x(gsl_matrix * Cov, double tol, gsl_matrix * B, GMRFLib_gsl_low_rank_store_tp * store);
gsl_matrix *GMRFLib_gsl_transpose_matrix(gsl_matrix * A);
gsl_matrix *GMRFLib_gsl_transpose_matrix_x(gsl_matrix * A, gsl_matrix * At);
gsl_vector *GMRFLib_gsl_duplicate_vector(gsl_vector * a);
int GMRFLib_comp_chol_general(double **chol, double *matrix, int dim, double *logdet, int ecode);
int GMRFLib_comp_chol_semidef(double **chol, int **map, int *rank, double *matrix, int dim, double *logdet, double eps);
int GMRFLib_comp_posdef_inverse(double *matrix, int dim);
int GMRFLib_daxpy_tune(FILE * fp);
int GMRFLib_ddot_tune(FILE * fp);
int GMRFLib_dscale_tune(FILE * fp);
int GMRFLib_ensure_spd(double *A, int dim, double tol, char **msg);
int GMRFLib_ensure_spd_x(double *A, int dim, double tol, char **msg, GMRFLib_gsl_ensure_spd_store_tp * store);
int GMRFLib_gsl_add_diag(gsl_matrix * A, double value);
int GMRFLib_gsl_ensure_spd(gsl_matrix * A, double tol, char **msg);
int GMRFLib_gsl_ensure_spd_core(gsl_matrix * A, double tol, int method, char **msg, GMRFLib_gsl_ensure_spd_store_tp * store);
int GMRFLib_gsl_ensure_spd_inverse(gsl_matrix * A, double tol, char **msg);
int GMRFLib_gsl_ensure_spd_inverse_x(gsl_matrix * A, double tol, char **msg, GMRFLib_gsl_ensure_spd_store_tp * store);
int GMRFLib_gsl_ensure_spd_store_free(GMRFLib_gsl_ensure_spd_store_tp * S);
int GMRFLib_gsl_ensure_spd_x(gsl_matrix * A, double tol, char **mgs, GMRFLib_gsl_ensure_spd_store_tp * store);
int GMRFLib_gsl_force_symmetric(gsl_matrix * A);
int GMRFLib_gsl_gcpo_singular_fix(int *idx_map, size_t idx_node, gsl_matrix * S, double epsilon);
int GMRFLib_gsl_ginv(gsl_matrix * A, double tol, int rankdef);
int GMRFLib_gsl_ldnorm_store_free(GMRFLib_gsl_ldnorm_store_tp * store);
int GMRFLib_gsl_low_rank_store_free(GMRFLib_gsl_low_rank_store_tp * S);
int GMRFLib_gsl_mgs(gsl_matrix * A);
int GMRFLib_gsl_mm(gsl_matrix * A, gsl_matrix * B, gsl_matrix * C);
int GMRFLib_gsl_mmm(gsl_matrix * A, gsl_matrix * B, gsl_matrix * C, gsl_matrix * D);
int GMRFLib_gsl_mmt(gsl_matrix * A, gsl_matrix * B, gsl_matrix * C);
int GMRFLib_gsl_mv(gsl_matrix * A, gsl_vector * x, gsl_vector * b);
int GMRFLib_gsl_safe_spd_solve(gsl_matrix * A, gsl_vector * b, gsl_vector * x, double tol, int *try_first);
int GMRFLib_gsl_spd_inv(gsl_matrix * A, double tol, int *try_first);
int GMRFLib_gsl_spd_inverse(gsl_matrix * A);
int GMRFLib_gsl_spd_solve(gsl_matrix * A, gsl_vector * b, gsl_vector * x);
int GMRFLib_gsl_spd_solve_store_free(GMRFLib_gsl_spd_solve_store_tp * store);
int GMRFLib_gsl_spd_solve_x(gsl_matrix * A, gsl_vector * b, gsl_vector * x, GMRFLib_gsl_spd_solve_store_tp * store);
int GMRFLib_safe_spd_inv(double *A, int dim, double tol, int *try_first);
int GMRFLib_solveAxb_posdef(double *sol, double *chol, double *b, int dim, int nrhs);
int gsl_blas_dgemm_omp(CBLAS_TRANSPOSE_t TransA, CBLAS_TRANSPOSE_t TransB, double alpha, gsl_matrix * A, gsl_matrix * B, double beta,
		       gsl_matrix * C, int nt);
int idamax_(int *, double *, int *);
void GMRFLib_bfill(int n, bool a, bool *RESTRICT x);
void GMRFLib_daxpb(int n, double a, double *x, double b, double *y);
void GMRFLib_daxpby(int n, double a, double *x, double b, double *y);
void GMRFLib_daxpbypcz(int n, double a, double *x, double b, double *y, double c, double *z);
void GMRFLib_daxpbyz(int n, double a, double *x, double b, double *y, double *z);
void GMRFLib_daxpy(int n, double a, double *x, double *y);
void GMRFLib_ddot2(double *RESTRICT a, double *RESTRICT b, int n, double *RESTRICT x, double *RESTRICT y, double *RESTRICT z);
void GMRFLib_dfill(int n, double a, double *RESTRICT x);
void GMRFLib_dscale(int n, double a, double *x);
void GMRFLib_dscale2(int n, double a, double *RESTRICT x, double *RESTRICT y);
void GMRFLib_gsl_dgemm_sym(gsl_matrix * A, gsl_matrix * B, gsl_matrix * C, int num_threads);
void GMRFLib_ifill(int n, int ia, int *RESTRICT ix);
void GMRFLib_pack(int n, double *RESTRICT a, int *RESTRICT ia, int *RESTRICT iainv, double *RESTRICT y);
void GMRFLib_powx(int n, double *x, double a, double *y);
void GMRFLib_unpack(int n, double *RESTRICT a, double *RESTRICT y, int *RESTRICT iy);
void cblas_dgemm_omp(enum CBLAS_ORDER Order, enum CBLAS_TRANSPOSE TransA, enum CBLAS_TRANSPOSE TransB, int M, int N, int K, double alpha, double *A,
		     int lda, double *B, int ldb, double beta, double *C, int ldc, int nt);
void daxpby_(int *n, double *a, double *x, int *incx, double *b, double *y, int *incy);
void daxpy_(int *n, double *alpha, double *x, int *incx, double *y, int *incy);
void daxpyi_(int *, double *, double *, int *, double *);
void dchdc_(double *, int *, int *, double *, int *, int *, int *, double *);
void dcopy_(int *n, double *x, int *incx, double *y, int *incy);
void dgemm_(const char *, const char *, int *, int *, int *, double *, double *, int *, double *, int *, double *, double *, int *,
	    FORTRAN_CHARLEN_T, FORTRAN_CHARLEN_T);
void dgemv_(const char *, int *, int *, double *, double *, int *, double *, int *, double *, double *, int *, FORTRAN_CHARLEN_T);
void dgemv_failsafe_(const char *, int *, int *, double *, double *, int *, double *, int *, double *, double *, int *, FORTRAN_CHARLEN_T);
void dpbtf2_(const char *, int *, int *, double *, int *, int *, FORTRAN_CHARLEN_T);
void dpbtrf_(const char *, int *, int *, double *, int *, int *, FORTRAN_CHARLEN_T);
void dpotf2_(const char *, int *, double *, int *, int *, FORTRAN_CHARLEN_T);
void dpotrf_(const char *, int *, double *, int *, int *, FORTRAN_CHARLEN_T);
void dpotri_(const char *, int *, double *, int *, int *, FORTRAN_CHARLEN_T);
void dpotrs_(const char *, int *, int *, double *, int *, double *, int *, int *, FORTRAN_CHARLEN_T);
void dscal_(int *n, double *a, double *x, int *incx);
void dscal_(int *n, double *alpha, double *x, int *inc);
void dtbsv_(const char *, const char *, const char *, int *, int *, double *, int *, double *, int *, FORTRAN_CHARLEN_T, FORTRAN_CHARLEN_T,
	    FORTRAN_CHARLEN_T);
void dtrmv_(const char *, const char *, const char *, int *, double *, int *, double *, int *, FORTRAN_CHARLEN_T, FORTRAN_CHARLEN_T,
	    FORTRAN_CHARLEN_T);
void dwaxpby_(int *, double *, double *, int *, double *, double *, int *, double *, int *);

//

static FORCEINLINE void GMRFLib_dscale_INLINE(int n, double a, double *x)
{
	// x[i] *= a
	if (n <= GMRFLib_dscale_cutoff) {
#       pragma omp simd
		for (int i = 0; i < n; i++) {
			x[i] *= a;
		}
	} else {
		int one = 1;
		dscal_(&n, &a, x, &one);
	}
}

#       define DAXPY_CORE()					\
	if (n <= GMRFLib_daxpy_cutoff) {		\
		_Pragma("omp simd")			\
			for (int i = 0; i < n; i++) {	\
				y[i] += a * x[i];	\
			}				\
	} else {					\
		int inc = 1;				\
		daxpy_(&n, &a, x, &inc, y, &inc);	\
	}

static FORCEINLINE void GMRFLib_daxpy_INLINE(int n, double a, double *x, double *y)
{
	DAXPY_CORE();
}

#       define DDOT_CORE(cutoff_)						\
	if (n <= GMRFLib_ddot_cutoff) {					\
		double res = 0.0;					\
		_Pragma("omp simd reduction(+: res)")			\
			for (int i = 0; i < n; i++) {			\
				res += x[i] * y[i];			\
			}						\
		return res;						\
	} else {							\
		int one = 1;						\
		return ddot_(&n, x, &one, y, &one);			\
	}

static FORCEINLINE double GMRFLib_ddot_INLINE(int n, double *RESTRICT x, double *RESTRICT y)
{
	DDOT_CORE();
}

__END_DECLS
#endif
