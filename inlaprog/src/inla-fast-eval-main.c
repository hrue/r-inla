#define FE_BLOCK_SIZE 512
#define FE_OMP_LIMIT 65536
#define FE_CHUNK_SIZE GMRFLib_OPENMP_DEFAULT_CHUNK_SIZE_STATIC

void inla_zero_if_true(int n, double *RESTRICT x, const bool *RESTRICT b)
{
	// set x[i] to 0 if b[i] is TRUE
#pragma omp simd
	for (int i = 0; i < n; i++) {
		x[i] *= !b[i];
	}
}

GMRFLib_idx_tp *inla_loglikelihood_fast_eval(int thread_id, int nt, void *arg, double *RESTRICT x,
					     double *RESTRICT aa, double *RESTRICT bb, double *RESTRICT cc)
{
	GMRFLib_ENTER_FUNCTION;
	inla_tp *a = (inla_tp *) arg;

	int m = a->ds_fast_eval->n;
	if (m > 0) {
		// need to distribute the threads
		int nt_overall = IMIN(m, nt);
		int ntt[m];
		GMRFLib_ifill(m, 1, ntt);

		int j = 0;
		while (1) {
			int nt_tot = GMRFLib_isum(m, ntt);
			if (nt_tot < nt) {
				ntt[j]++;
				j = (j + 1) % m;
			} else {
				break;
			}
		}

#pragma omp parallel for num_threads(nt_overall) schedule(static, 1) if(nt_overall > 1)
		for (int k = 0; k < m; k++) {
			Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
			// could be nested parallel below here
			ds->fast_eval->func(thread_id, ntt[k], (void *) ds, x, aa, bb, cc);
		}
	}

	GMRFLib_LEAVE_FUNCTION;
	// return the ptr to whatever is left
	return (a->d_idx_regular);
}

// this is the optimized one
#include "inla-fast-eval-likelihood-opt.c"
// this is more readable, still pretty good. does not include parallel pragma's
// #include "inla-fast-eval-likelihood.c"
