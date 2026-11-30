// the the optimized version of this file is inla-fast_eval-likelihood-opt.c

GMRFLib_idx_tp *loglikelihood_fast_eval(int thread_id, int nt, void *arg, double *RESTRICT(x),
					double *RESTRICT(aa), double *RESTRICT(bb), double *RESTRICT(cc))
{
	inla_tp *a = (inla_tp *) arg;
	int do_parallel[IMAX(1, a->ds_fast_eval->n)];
	int some_do_parallel = 0;
	GMRFLib_ifill(IMAX(1, a->ds_fast_eval->n), 0, do_parallel);

	for (int k = 0; k < a->ds_fast_eval->n; k++) {
		Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
		do_parallel[k] = ds->fast_eval->do_parallel;
		some_do_parallel += do_parallel[k];
	}
	if (nt <= 1) {
		for (int k = 0; k < a->ds_fast_eval->n; k++) {
			Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
			ds->fast_eval->func(thread_id, 1, (void *) ds, x, aa, bb, cc);
		}
	} else {
		// need to distribute the threads. some fast_eval likelihoods can do parallel and those are marked with
		// 'do_parallel=1'
		int m = a->ds_fast_eval->n;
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
#pragma omp parallel for num_threads(nt_overall) if (nt_overall > 1)
		for (int k = 0; k < m; k++) {
			Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
			ds->fast_eval->func(thread_id, ntt[k], (void *) ds, x, aa, bb, cc);
		}
	}

	// return the ptr to whatever is left
	return (a->d_idx_regular);
}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_stdgaussian_identity_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
						       double *RESTRICT(x), double *RESTRICT(acoof),
						       double *RESTRICT(bcoof), double *RESTRICT(ccoof))
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	if (!(e->store0)) {
#pragma omp critical (Name_3a8b8bcdf6a84d240ac73277a9e066b38003fcc9)
		if (!(e->store0)) {
			double *tmp = Malloc(n, double);
			double *tmp2 = Malloc(n, double);
			GMRFLib_log(n, e->w, tmp);
#pragma omp simd
			for (int i = 0; i < n; i++) {
				tmp2[i] = e->y[i] - e->offset[i];
			}
			e->store1 = tmp2;		       /* y-offset */
			e->store0 = tmp;		       /* log(w) */
		}
	}

	const double *RESTRICT(y) = e->store1;
	const double *RESTRICT(w) = e->w;
	const double *RESTRICT(logw) = e->store0;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT(x_j0) = x + j0;
		double *RESTRICT(acoof_j0) = acoof + j0;
		double *RESTRICT(bcoof_j0) = bcoof + j0;
		double *RESTRICT(ccoof_j0) = ccoof + j0;

		if (likely(e->w1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double a = -0.5;
				double b = LOG_NORMC_GAUSSIAN;
				double res = y[i] - x_j0[i];
				acoof_j0[i] = b + a * SQR(res);
				bcoof_j0[i] = res;
				ccoof_j0[i] = -1.0;
			}
		} else {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double tau = w[i];
				double ltau = logw[i];
				double a = -0.5 * tau;
				double b = LOG_NORMC_GAUSSIAN + 0.5 * ltau;
				double res = y[i] - x_j0[i];
				acoof_j0[i] = b + a * SQR(res);
				bcoof_j0[i] = tau * res;
				ccoof_j0[i] = -tau;
			}
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = aa;
				bcoof_j0[i] = bb;
				ccoof_j0[i] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = d[i] * aa;
				bcoof_j0[i] = d[i] * bb;
				ccoof_j0[i] = -d[i] * cc;
			}
		}
	} else {

		if (likely(e->w1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double res = y[i] - x[j];
				double a = -0.5;
				double b = LOG_NORMC_GAUSSIAN;
				acoof[j] = b + a * SQR(res);
				bcoof[j] = res;
				ccoof[j] = -1.0;
			}
		} else {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double res = y[i] - x[j];
				double tau = w[i];
				double ltau = logw[i];
				double a = -0.5 * tau;
				double b = LOG_NORMC_GAUSSIAN + 0.5 * ltau;
				acoof[j] = b + a * SQR(res);
				bcoof[j] = tau * res;
				ccoof[j] = -tau;
			}
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = aa;
				bcoof[j] = bb;
				ccoof[j] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = d[i] * aa;
				bcoof[j] = d[i] * bb;
				ccoof[j] = -d[i] * cc;
			}
		}
	}
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_gaussian_identity_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
						    double *RESTRICT(x), double *RESTRICT(acoof), double *RESTRICT(bcoof), double *RESTRICT(ccoof))
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	double log_prec_limit = -log(INLA_REAL_SMALL);
	int n = e->d_idx->n;
	double lprec, prec;

	if (!(e->store0)) {
#pragma omp critical (Name_715b96fb6f8b0746275475dacc1f218fc2a5c661)
		if (!(e->store0)) {
			double *tmp = Malloc(n, double);
			double *tmp2 = Malloc(n, double);
			GMRFLib_log(n, e->w, tmp);
#pragma omp simd
			for (int i = 0; i < n; i++) {
				tmp2[i] = e->y[i] - e->offset[i];
			}
			e->store1 = tmp2;		       /* y-offset */
			e->store0 = tmp;		       /* log(w) */
		}
	}
	// both are without 'w'
	if (likely(ds->data_observations.log_prec_gaussian_offset[thread_id][0] > log_prec_limit)) {
		lprec = ds->data_observations.log_prec_gaussian[thread_id][0];
		prec = exp(lprec);
	} else {
		double prec_offset = map_precision_forward(ds->data_observations.log_prec_gaussian_offset[thread_id][0], MAP_FORWARD, NULL);
		double prec_var = map_precision_forward(ds->data_observations.log_prec_gaussian[thread_id][0], MAP_FORWARD, NULL);
		double prec_tmp = 1.0 / (1.0 / prec_offset + 1.0 / prec_var);
		prec = prec_tmp;
		lprec = log(prec);
	}

	const double *RESTRICT(y) = e->store1;		       /* y = y.orig - offset */
	const double *RESTRICT(w) = e->w;
	const double *RESTRICT(logw) = e->store0;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT(x_j0) = x + j0;
		double *RESTRICT(acoof_j0) = acoof + j0;
		double *RESTRICT(bcoof_j0) = bcoof + j0;
		double *RESTRICT(ccoof_j0) = ccoof + j0;

		if (likely(e->w1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double tau = prec;
				double ltau = lprec;
				double a = -0.5 * tau;
				double b = LOG_NORMC_GAUSSIAN + 0.5 * ltau;
				double res = y[i] - x_j0[i];
				acoof_j0[i] = b + a * SQR(res);
				bcoof_j0[i] = tau * res;
				ccoof_j0[i] = -tau;
			}
		} else {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double tau = prec * w[i];
				double ltau = lprec + logw[i];
				double a = -0.5 * tau;
				double b = LOG_NORMC_GAUSSIAN + 0.5 * ltau;
				double res = y[i] - x_j0[i];
				acoof_j0[i] = b + a * SQR(res);
				bcoof_j0[i] = tau * res;
				ccoof_j0[i] = -tau;
			}
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = aa;
				bcoof_j0[i] = bb;
				ccoof_j0[i] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = d[i] * aa;
				bcoof_j0[i] = d[i] * bb;
				ccoof_j0[i] = -d[i] * cc;
			}
		}

	} else {

		if (likely(e->w1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double res = y[i] - x[j];
				double tau = prec;
				double ltau = lprec;
				double a = -0.5 * tau;
				double b = LOG_NORMC_GAUSSIAN + 0.5 * ltau;
				acoof[j] = b + a * SQR(res);
				bcoof[j] = tau * res;
				ccoof[j] = -tau;
			}
		} else {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double res = y[i] - x[j];
				double tau = prec * w[i];
				double ltau = lprec + logw[i];
				double a = -0.5 * tau;
				double b = LOG_NORMC_GAUSSIAN + 0.5 * ltau;
				acoof[j] = b + a * SQR(res);
				bcoof[j] = tau * res;
				ccoof[j] = -tau;
			}
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = aa;
				bcoof[j] = bb;
				ccoof[j] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = d[i] * aa;
				bcoof[j] = d[i] * bb;
				ccoof[j] = -d[i] * cc;
			}
		}
	}
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_poisson_log_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
					      double *RESTRICT(x), double *RESTRICT(acoof), double *RESTRICT(bcoof), double *RESTRICT(ccoof))
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	if (!(e->store1)) {
#pragma omp critical (Name_aaab16d4d530d920a8e4b175a86ae6fdb937969f)
		if (!(e->store1)) {
			double *tmp = Malloc(n, double);
			double *tmpp = Malloc(n, double);
			GMRFLib_log(n, e->E, tmp);
			// need to handle the case E=0, as we have defined log(E)=0 for the Poisson...
			GMRFLib_idx_create(&e->zeroE);
			for (int i = 0; i < n; i++) {
				if (ISZERO(e->E[i])) {
					GMRFLib_idx_add(&e->zeroE, i);
					tmp[i] = 0.0;	       /* set log(E[i])=0 */
				}
			}
#pragma omp simd
			for (int i = 0; i < n; i++) {
				tmp[i] += e->offset[i];
			}
			for (int i = 0; i < n; i++) {
				tmpp[i] = my_gsl_sf_lnfact((int) e->y[i]);
			}
			e->store0 = tmp;		       /* logE + offset */
			e->store1 = tmpp;		       /* log_y! */
		}
	}
	// need this to vectorize better
	double *xx = Malloc(n, double);
	double *exx = Malloc(n, double);

	const double *RESTRICT(logE) = e->store0;
	const double *RESTRICT(log_yfact) = e->store1;
	const double *RESTRICT(y) = e->y;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		const double *RESTRICT(x_j0) = x + j0;
		double *RESTRICT(acoof_j0) = acoof + j0;
		double *RESTRICT(bcoof_j0) = bcoof + j0;
		double *RESTRICT(ccoof_j0) = ccoof + j0;

#pragma omp simd
		for (int i = 0; i < n; i++) {
			xx[i] = x_j0[i] + logE[i];
		}
		GMRFLib_exp(n, xx, exx);

#pragma omp simd
		for (int i = 0; i < e->zeroE->n; i++) {
			int j = e->zeroE->idx[i];
			exx[j] = 0.0;
		}

#pragma omp simd
		for (int i = 0; i < n; i++) {
			acoof_j0[i] = y[i] * xx[i] - exx[i] - log_yfact[i];
			bcoof_j0[i] = y[i] - exx[i];
			ccoof_j0[i] = -exx[i];
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = aa;
				bcoof_j0[i] = bb;
				ccoof_j0[i] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = d[i] * aa;
				bcoof_j0[i] = d[i] * bb;
				ccoof_j0[i] = -d[i] * cc;
			}
		}
	} else {

#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = e->d_idx->idx[i];
			xx[i] = x[j] + logE[i];
		}
		GMRFLib_exp(n, xx, exx);

#pragma omp simd
		for (int i = 0; i < e->zeroE->n; i++) {
			int j = e->zeroE->idx[i];
			exx[j] = 0.0;
		}

#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = e->d_idx->idx[i];
			acoof[j] = y[i] * xx[i] - exx[i] - log_yfact[i];
			bcoof[j] = y[i] - exx[i];
			ccoof[j] = -exx[i];
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = aa;
				bcoof[j] = bb;
				ccoof[j] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = d[i] * aa;
				bcoof[j] = d[i] * bb;
				ccoof[j] = -d[i] * cc;
			}
		}
	}

	Free(exx);
	Free(xx);
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_nbinomial_log_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
						double *RESTRICT(x), double *RESTRICT(acoof), double *RESTRICT(bcoof), double *RESTRICT(ccoof))
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	const double *RESTRICT(y) = e->y;
	const double *RESTRICT(E) = e->E;
	const double *RESTRICT(S) = e->S;

	if (!(e->store0)) {
#pragma omp critical (Name_4a6ff8f1e880df0284478deb75aefa66c60debcb)
		if (!(e->store0)) {
			double *tmp = Malloc(n, double);
			double *tmpp = Malloc(n, double);
			GMRFLib_log(n, (double *) E, tmp);
#pragma omp simd
			for (int i = 0; i < n; i++) {
				tmp[i] += e->offset[i];
			}
			for (int i = 0; i < n; i++) {
				tmpp[i] = my_gsl_sf_lnfact((int) y[i]);
			}
			e->store1 = tmpp;		       /* log(y!) */
			e->store0 = tmp;		       /* log(E) + offset */
		}
	}

	const double *RESTRICT(logE) = e->store0;
	const double *RESTRICT(log_yfact) = e->store1;

	double exp_theta = exp(ds->data_observations.log_size[thread_id][0]);
	double *nn = Malloc(n, double);
	switch (ds->variant) {
	case 0:
		GMRFLib_dfill(n, exp_theta, nn);
		break;
	case 1:
#pragma omp simd
		for (int i = 0; i < n; i++) {
			nn[i] = E[i] * exp_theta;
		}
		break;
	case 2:
#pragma omp simd
		for (int i = 0; i < n; i++) {
			nn[i] = S[i] * exp_theta;
		}
		break;
	default:
		Assert("This should not happen" && 0);
	}

	double *xarg = Malloc(2 * n, double);
	double *lgam = Malloc(2 * n, double);

#pragma omp simd
	for (int i = 0; i < 2 * n; i += 2) {
		unsigned int k = i / 2;
		xarg[i] = y[k] + nn[k];
		xarg[i + 1] = nn[k];
	}

	if (nt > 1) {
#pragma omp parallel for num_threads(2) schedule(static)
		for (int k = 0; k < 2; k++) {
			if (k == 0) {
				LGAMMAfn_m(n, xarg, lgam);
			} else if (k == 1) {
				LGAMMAfn_m(n, xarg + n, lgam + n);
			}
		}
	} else {
		LGAMMAfn_m(2 * n, xarg, lgam);
	}
	// these are the ones we need
	double *lgam_diff = Malloc(n, double);
#pragma omp simd
	for (int i = 0; i < n; i++) {
		int k = 2 * i;
		lgam_diff[i] = lgam[k] - lgam[k + 1];
	}
	Free(xarg);
	Free(lgam);

	double *mu = Malloc(n, double);
	double *p = Malloc(n, double);
	double *lp = Malloc(n, double);
	double *onemp = Malloc(n, double);
	double *lonemp = Malloc(n, double);

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT(acoof_j0) = acoof + j0;
		double *RESTRICT(bcoof_j0) = bcoof + j0;
		double *RESTRICT(ccoof_j0) = ccoof + j0;
		const double *RESTRICT(x_j0) = x + j0;
		double *xx = Malloc(n, double);
#pragma omp simd
		for (int i = 0; i < n; i++) {
			xx[i] = x_j0[i] + logE[i];
		}
		GMRFLib_exp(n, xx, mu);
		Free(xx);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			p[i] = nn[i] / (mu[i] + nn[i]);
			onemp[i] = 1.0 - p[i];
		}
		GMRFLib_log(n, p, lp);
		GMRFLib_log(n, onemp, lonemp);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			acoof_j0[i] = lgam_diff[i] - log_yfact[i] + nn[i] * lp[i] + y[i] * lonemp[i];
			bcoof_j0[i] = -nn[i] * onemp[i] + y[i] * p[i];
			ccoof_j0[i] = -(nn[i] + y[i]) * SQR(p[i]) * mu[i] / nn[i];
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = aa;
				bcoof_j0[i] = bb;
				ccoof_j0[i] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double aa = acoof_j0[i] + x0 * (-bcoof_j0[i] + 0.5 * x0 * ccoof_j0[i]);
				double bb = bcoof_j0[i] - x0 * ccoof_j0[i];
				double cc = ccoof_j0[i];
				acoof_j0[i] = d[i] * aa;
				bcoof_j0[i] = d[i] * bb;
				ccoof_j0[i] = -d[i] * cc;
			}
		}
	} else {
		double *xx = Malloc(n, double);
#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = e->d_idx->idx[i];
			xx[i] = x[j] + logE[i];
		}
		GMRFLib_exp(n, xx, mu);
		Free(xx);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			p[i] = nn[i] / (mu[i] + nn[i]);
			onemp[i] = 1.0 - p[i];
		}
		GMRFLib_log(n, p, lp);
		GMRFLib_log(n, onemp, lonemp);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = e->d_idx->idx[i];
			acoof[j] = lgam_diff[i] - log_yfact[i] + nn[i] * lp[i] + y[i] * lonemp[i];
			bcoof[j] = -nn[i] * onemp[i] + y[i] * p[i];
			ccoof[j] = -(nn[i] + y[i]) * SQR(p[i]) * mu[i] / nn[i];
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = aa;
				bcoof[j] = bb;
				ccoof[j] = -cc;
			}
		} else {
			const double *RESTRICT(d) = e->d_idx->val;
#pragma omp simd
			for (int i = 0; i < n; i++) {
				int j = e->d_idx->idx[i];
				double x0 = x[j];
				double aa = acoof[j] + x0 * (-bcoof[j] + 0.5 * x0 * ccoof[j]);
				double bb = bcoof[j] - x0 * ccoof[j];
				double cc = ccoof[j];
				acoof[j] = d[i] * aa;
				bcoof[j] = d[i] * bb;
				ccoof[j] = -d[i] * cc;
			}
		}
	}

	Free(lgam_diff);
	Free(lonemp);
	Free(lp);
	Free(mu);
	Free(nn);
	Free(onemp);
	Free(p);
}

#pragma GCC diagnostic pop
