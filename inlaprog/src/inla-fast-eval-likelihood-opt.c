// this is the optimized version of the inla-fast_eval-likelihood.c

GMRFLib_idx_tp *loglikelihood_fast_eval(int thread_id, int nt, void *arg, double *RESTRICT(x),
					double *RESTRICT(aa), double *RESTRICT(bb), double *RESTRICT(cc))
{
	inla_tp *a = (inla_tp *) arg;
	int m = a->ds_fast_eval->n;
	int do_parallel[IMAX(1, m)];
	int some_do_parallel = 0;

	for (int k = 0; k < m; k++) {
		Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
		do_parallel[k] = ds->fast_eval->do_parallel;
		some_do_parallel += do_parallel[k];
	}

	if (nt <= 1 || m == 1) {
		for (int k = 0; k < m; k++) {
			Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
			ds->fast_eval->func(thread_id, nt, (void *) ds, x, aa, bb, cc);
		}
	} else {
		int nt_overall = IMIN(m, nt);
		int ntt[m];
		GMRFLib_ifill(m, 1, ntt);
		if (some_do_parallel) {
			int extra = nt - m;
			int base = extra / some_do_parallel;
			int rem = extra % some_do_parallel;
			for (int k = 0; k < m; k++) {
				if (do_parallel[k]) {
					ntt[k] += base + (rem-- > 0 ? 1 : 0);
				}
			}
		}
#pragma omp parallel for num_threads(nt_overall) if (nt_overall > 1)
		for (int k = 0; k < m; k++) {
			Data_section_tp *ds = a->data_sections + a->ds_fast_eval->idx[k];
			ds->fast_eval->func(thread_id, ntt[k], (void *) ds, x, aa, bb, cc);
		}
	}

	return (a->d_idx_regular);
}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_stdgaussian_identity_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
						       double *RESTRICT(x), double *RESTRICT(acoof),
						       double *RESTRICT(bcoof), double *RESTRICT(ccoof))
{
	(void) x;
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	if (!(e->store0)) {
#pragma omp critical (Name_3a8b8bcdf6a84d240ac73277a9e066b38003fcc9)
		if (!(e->store0)) {
			double *mem = Malloc(3 * n, double);
			double *pre_a = mem;
			double *pre_b = mem + n;
			double *pre_c = mem + 2 * n;
			double *logw = NULL;
			if (!e->w1) {
				logw = Malloc(n, double);
				GMRFLib_log(n, e->w, logw);
			}

			const double *RESTRICT(d) = e->d_idx->val;
			for (int i = 0; i < n; i++) {
				double yi = e->y[i] - e->offset[i];
				double tau = e->w1 ? 1.0 : e->w[i];
				double ltau = e->w1 ? 0.0 : logw[i];
				double di = e->d1 ? 1.0 : d[i];
				double a_val = fma(-0.5 * tau, yi * yi, LOG_NORMC_GAUSSIAN + 0.5 * ltau);
				pre_a[i] = di * a_val;
				pre_b[i] = di * (tau * yi);
				pre_c[i] = di * tau;
			}
			Free(logw);
#pragma omp flush
			e->store0 = mem;
		}
	}

	const double *RESTRICT(pre_a) = e->store0;
	const double *RESTRICT(pre_b) = e->store0 + n;
	const double *RESTRICT(pre_c) = e->store0 + 2 * n;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		Memcpy(acoof + j0, pre_a, n * sizeof(double));
		Memcpy(bcoof + j0, pre_b, n * sizeof(double));
		Memcpy(ccoof + j0, pre_c, n * sizeof(double));
	} else {
		const int *RESTRICT(idx) = e->d_idx->idx;
#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = idx[i];
			acoof[j] = pre_a[i];
			bcoof[j] = pre_b[i];
			ccoof[j] = pre_c[i];
		}
	}
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_gaussian_identity_link(int thread_id, int POSSIBLY_UNUSED(nt), void *arg,
						    double *RESTRICT(x), double *RESTRICT(acoof), double *RESTRICT(bcoof), double *RESTRICT(ccoof))
{
	(void) x;
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	double log_prec_limit = -log(INLA_REAL_SMALL);
	int n = e->d_idx->n;
	double lprec, prec;

	if (!(e->store0)) {
#pragma omp critical (Name_715b96fb6f8b0746275475dacc1f218fc2a5c661)
		if (!(e->store0)) {
			double *mem = Malloc(3 * n, double);
			double *logw = mem;
			double *y_adj = mem + n;
			double *half_y2 = mem + 2 * n;
			if (!e->w1) {
				GMRFLib_log(n, e->w, logw);
			}
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double yi = e->y[i] - e->offset[i];
				y_adj[i] = yi;
				half_y2[i] = 0.5 * yi * yi;
			}
#pragma omp flush
			e->store0 = mem;
		}
	}

	if (likely(ds->data_observations.log_prec_gaussian_offset[thread_id][0] > log_prec_limit)) {
		lprec = ds->data_observations.log_prec_gaussian[thread_id][0];
		prec = exp(lprec);
	} else {
		double prec_offset = map_precision_forward(ds->data_observations.log_prec_gaussian_offset[thread_id][0], MAP_FORWARD, NULL);
		double prec_var = map_precision_forward(ds->data_observations.log_prec_gaussian[thread_id][0], MAP_FORWARD, NULL);
		prec = 1.0 / (1.0 / prec_offset + 1.0 / prec_var);
		lprec = log(prec);
	}

	const double *RESTRICT(logw) = e->store0;
	const double *RESTRICT(y) = e->store0 + n;
	const double *RESTRICT(half_y2) = e->store0 + 2 * n;
	const double *RESTRICT(w) = e->w;
	const double *RESTRICT(d) = e->d_idx->val;
	const double b_base = LOG_NORMC_GAUSSIAN + 0.5 * lprec;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT(a0) = acoof + j0;
		double *RESTRICT(b0) = bcoof + j0;
		double *RESTRICT(c0) = ccoof + j0;

		if (likely(e->w1 && e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				a0[i] = fma(-prec, half_y2[i], b_base);
				b0[i] = prec * y[i];
				c0[i] = prec;
			}
		} else {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double wi = e->w1 ? 1.0 : w[i];
				double lwi = e->w1 ? 0.0 : logw[i];
				double di = e->d1 ? 1.0 : d[i];
				double tau = prec * wi;
				double a_val = fma(-tau, half_y2[i], b_base + 0.5 * lwi);
				a0[i] = di * a_val;
				b0[i] = di * (tau * y[i]);
				c0[i] = di * tau;
			}
		}
	} else {
		const int *RESTRICT(idx) = e->d_idx->idx;
#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = idx[i];
			double wi = e->w1 ? 1.0 : w[i];
			double lwi = e->w1 ? 0.0 : logw[i];
			double di = e->d1 ? 1.0 : d[i];
			double tau = prec * wi;
			double a_val = fma(-tau, half_y2[i], b_base + 0.5 * lwi);
			acoof[j] = di * a_val;
			bcoof[j] = di * (tau * y[i]);
			ccoof[j] = di * tau;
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

	if (!(e->store0)) {
#pragma omp critical (Name_aaab16d4d530d920a8e4b175a86ae6fdb937969f)
		if (!(e->store0)) {
			double *mem = Malloc(2 * n, double);
			double *tmp = mem;
			double *tmpp = mem + n;
			GMRFLib_log(n, e->E, tmp);
			GMRFLib_idx_create(&e->zeroE);
			for (int i = 0; i < n; i++) {
				if (ISZERO(e->E[i])) {
					GMRFLib_idx_add(&e->zeroE, i);
					tmp[i] = 0.0;
				}
				tmp[i] += e->offset[i];
				tmpp[i] = my_gsl_sf_lnfact((int) e->y[i]);
			}
#pragma omp flush
			e->store0 = mem;
		}
	}

	const double *RESTRICT(logE) = e->store0;
	const double *RESTRICT(log_yfact) = e->store0 + n;
	const double *RESTRICT(y) = e->y;
	const double *RESTRICT(d) = e->d_idx->val;

	double *work = Malloc(2 * n, double);
	double *xx = work;
	double *exx = work + n;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		const double *RESTRICT(x_j0) = x + j0;
		double *RESTRICT(a0) = acoof + j0;
		double *RESTRICT(b0) = bcoof + j0;
		double *RESTRICT(c0) = ccoof + j0;

#pragma omp simd
		for (int i = 0; i < n; i++) {
			xx[i] = x_j0[i] + logE[i];
		}
		GMRFLib_exp(n, xx, exx);

		for (int i = 0; i < e->zeroE->n; i++) {
			exx[e->zeroE->idx[i]] = 0.0;
		}

		if (likely(e->d1)) {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double ex = exx[i];
				double yi = y[i];
				double a_i = fma(yi, xx[i], -ex - log_yfact[i]);
				double b_i = yi - ex;
				a0[i] = a_i - x0 * fma(0.5 * x0, ex, b_i);
				b0[i] = fma(x0, ex, b_i);
				c0[i] = ex;
			}
		} else {
#pragma omp simd
			for (int i = 0; i < n; i++) {
				double x0 = x_j0[i];
				double ex = exx[i];
				double yi = y[i];
				double di = d[i];
				double a_i = fma(yi, xx[i], -ex - log_yfact[i]);
				double b_i = yi - ex;
				a0[i] = di * (a_i - x0 * fma(0.5 * x0, ex, b_i));
				b0[i] = di * fma(x0, ex, b_i);
				c0[i] = di * ex;
			}
		}
	} else {
		const int *RESTRICT(idx) = e->d_idx->idx;
#pragma omp simd
		for (int i = 0; i < n; i++) {
			xx[i] = x[idx[i]] + logE[i];
		}
		GMRFLib_exp(n, xx, exx);

		for (int i = 0; i < e->zeroE->n; i++) {
			exx[e->zeroE->idx[i]] = 0.0;
		}

#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = idx[i];
			double x0 = x[j];
			double ex = exx[i];
			double yi = y[i];
			double di = e->d1 ? 1.0 : d[i];
			double a_i = fma(yi, xx[i], -ex - log_yfact[i]);
			double b_i = yi - ex;
			acoof[j] = di * (a_i - x0 * fma(0.5 * x0, ex, b_i));
			bcoof[j] = di * fma(x0, ex, b_i);
			ccoof[j] = di * ex;
		}
	}

	Free(work);
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_nbinomial_log_link(int thread_id, int nt, void *arg,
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
			double *mem = Malloc(3 * n, double);
			double *logE = mem;
			double *log_yfact = mem + n;
			double *log_ES = mem + 2 * n;

			GMRFLib_log(n, (double *) E, logE);
			if (ds->variant == 1) {
				Memcpy(log_ES, logE, n * sizeof(double));
			} else if (ds->variant == 2) {
				GMRFLib_log(n, (double *) S, log_ES);
			}
#pragma omp simd
			for (int i = 0; i < n; i++) {
				logE[i] += e->offset[i];
			}
			for (int i = 0; i < n; i++) {
				log_yfact[i] = my_gsl_sf_lnfact((int) y[i]);
			}
#pragma omp flush
			e->store0 = mem;
		}
	}

	const double *RESTRICT(logE) = e->store0;
	const double *RESTRICT(log_yfact) = e->store0 + n;
	const double *RESTRICT(log_ES) = e->store0 + 2 * n;

	double *work = Malloc(6 * n, double);
	double *nn = work;
	double *const_term = work + n;
	double *xarg = work + 2 * n;
	double *lgam = work + 4 * n;

	double log_theta = ds->data_observations.log_size[thread_id][0];
	double exp_theta = exp(log_theta);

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

#pragma omp simd
	for (int i = 0; i < n; i++) {
		xarg[i] = y[i] + nn[i];
		xarg[n + i] = nn[i];
	}

	if (nt > 1) {
#pragma omp parallel for num_threads(2) schedule(static)
		for (int k = 0; k < 2; k++) {
			LGAMMAfn_m(n, xarg + k * n, lgam + k * n);
		}
	} else {
		LGAMMAfn_m(2 * n, xarg, lgam);
	}

	if (ds->variant == 0) {
#pragma omp simd
		for (int i = 0; i < n; i++) {
			const_term[i] = fma(nn[i], log_theta, (lgam[i] - lgam[n + i]) - log_yfact[i]);
		}
	} else {
#pragma omp simd
		for (int i = 0; i < n; i++) {
			double log_nni = log_ES[i] + log_theta;
			const_term[i] = fma(nn[i], log_nni, (lgam[i] - lgam[n + i]) - log_yfact[i]);
		}
	}

	double *eta = work + 2 * n;
	double *mu = work + 3 * n;
	double *mu_plus_n = work + 4 * n;
	double *log_mu_plus_n = work + 5 * n;
	const double *RESTRICT(d) = e->d_idx->val;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT(a0) = acoof + j0;
		double *RESTRICT(b0) = bcoof + j0;
		double *RESTRICT(c0) = ccoof + j0;
		const double *RESTRICT(x_j0) = x + j0;

#pragma omp simd
		for (int i = 0; i < n; i++) {
			eta[i] = x_j0[i] + logE[i];
		}
		GMRFLib_exp(n, eta, mu);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			mu_plus_n[i] = mu[i] + nn[i];
		}
		GMRFLib_log(n, mu_plus_n, log_mu_plus_n);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			double x0 = x_j0[i];
			double nni = nn[i];
			double mui = mu[i];
			double yi = y[i];
			double inv_mpn = 1.0 / mu_plus_n[i];
			double p_i = nni * inv_mpn;
			double onemp_i = mui * inv_mpn;
			double di = e->d1 ? 1.0 : d[i];

			double a_i = fma(yi, eta[i], const_term[i]) - (nni + yi) * log_mu_plus_n[i];
			double b_i = fma(yi, p_i, -nni * onemp_i);
			double c_neg = (nni + yi) * p_i * onemp_i;

			a0[i] = di * (a_i - x0 * fma(0.5 * x0, c_neg, b_i));
			b0[i] = di * fma(x0, c_neg, b_i);
			c0[i] = di * c_neg;
		}
	} else {
		const int *RESTRICT(idx) = e->d_idx->idx;
#pragma omp simd
		for (int i = 0; i < n; i++) {
			eta[i] = x[idx[i]] + logE[i];
		}
		GMRFLib_exp(n, eta, mu);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			mu_plus_n[i] = mu[i] + nn[i];
		}
		GMRFLib_log(n, mu_plus_n, log_mu_plus_n);

#pragma omp simd
		for (int i = 0; i < n; i++) {
			int j = idx[i];
			double x0 = x[j];
			double nni = nn[i];
			double mui = mu[i];
			double yi = y[i];
			double inv_mpn = 1.0 / mu_plus_n[i];
			double p_i = nni * inv_mpn;
			double onemp_i = mui * inv_mpn;
			double di = e->d1 ? 1.0 : d[i];

			double a_i = fma(yi, eta[i], const_term[i]) - (nni + yi) * log_mu_plus_n[i];
			double b_i = fma(yi, p_i, -nni * onemp_i);
			double c_neg = (nni + yi) * p_i * onemp_i;

			acoof[j] = di * (a_i - x0 * fma(0.5 * x0, c_neg, b_i));
			bcoof[j] = di * fma(x0, c_neg, b_i);
			ccoof[j] = di * c_neg;
		}
	}

	Free(work);
}

#pragma GCC diagnostic pop
