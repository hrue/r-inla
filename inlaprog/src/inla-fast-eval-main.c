GMRFLib_idx_tp *loglikelihood_fast_eval(int thread_id, int nt, void *arg, double *RESTRICT(x),
					double *RESTRICT(aa), double *RESTRICT(bb), double *RESTRICT(cc))
{
	GMRFLib_ENTER_FUNCTION;
	inla_tp *a = (inla_tp *) arg;
	int do_parallel[IMAX(1, a->ds_fast_eval->n)];
	int some_do_parallel = 0;
	int timing = GMRFLib_DEBUG_IF_TRUE();
	GMRFLib_ifill(IMAX(1, a->ds_fast_eval->n), 0, do_parallel);

	for (int k = 0; k < a->ds_fast_eval->n; k++) {
		Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
		do_parallel[k] = ds->fast_eval->do_parallel;
		some_do_parallel += do_parallel[k];
	}

	int m = a->ds_fast_eval->n;
	if (m > 0) {
		// need to distribute the threads. some fast_eval likelihoods can do parallel and those are marked with
		// 'do_parallel=1'
		int nt_overall = IMIN(m, nt);
		int ntt[m];
		int j = 0;
		GMRFLib_ifill(m, 1, ntt);
		while (some_do_parallel) {
			int nt_tot = GMRFLib_isum(m, ntt);
			if (nt_tot < nt) {
				if (do_parallel[j]) {
					ntt[j]++;
				}
				j = (j + 1) % m;
			} else {
				break;
			}
		}

		if (timing) {
			// same code as below, but with timing
			double tref[m];
			double tref_all = -GMRFLib_timer();
#pragma omp parallel for num_threads(nt_overall) schedule(static)
			for (int k = 0; k < m; k++) {
				tref[k] -= GMRFLib_timer();
				Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
				ds->fast_eval->func(thread_id, ntt[k], (void *) ds, x, aa, bb, cc);
				tref[k] += GMRFLib_timer();
			}
			tref_all += GMRFLib_timer();
#pragma omp critical (Name_bac8f6c3473d5a775d77b2894e30b8e5c1909974)
			{
				printf("\t[%1d]%s: overall %.4g ms\n", omp_get_thread_num(), __GMRFLib_FuncName, tref_all * 1.0E3);
				for (int k = 0; k < m; k++) {
					Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
					printf("\t\t%s: section[%1d][%s] %.4g ms\n", __GMRFLib_FuncName, k, ds->data_likelihood, tref[k] * 1.0E03);
				}
			}
		} else {
#pragma omp parallel for num_threads(nt_overall) schedule(static)
			for (int k = 0; k < m; k++) {
				Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
				ds->fast_eval->func(thread_id, ntt[k], (void *) ds, x, aa, bb, cc);
			}
		}
	}

	GMRFLib_LEAVE_FUNCTION;
	// return the ptr to whatever is left
	return (a->d_idx_regular);
}

// this is the optimized one
#include "inla-fast-eval-likelihood-opt.c"
// this is more readable, still pretty good
//#include "inla-fast-eval-likelihood.c"
