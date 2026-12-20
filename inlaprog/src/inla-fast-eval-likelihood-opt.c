// this is the optimized version of the inla-fast-eval-likelihood.c

#define FE_BLOCK_SIZE 512
#define FE_GUIDED_MIN_CHUNK 8
#define FE_OMP_LIMIT 65536

void inla_zero_if_true(int n, double *RESTRICT x, const bool *RESTRICT b)
{
	// set x[i] to 0 if b[i] is TRUE
#pragma omp simd
	for (int i = 0; i < n; i++) {
		x[i] *= !b[i];
	}
}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_stdgaussian_identity_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
						       double *RESTRICT x, double *RESTRICT acoof, double *RESTRICT bcoof, double *RESTRICT ccoof)
{
	(void) x;
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	double *store0_ptr;
#pragma omp atomic read
	store0_ptr = e->store0;

	if (!store0_ptr) {
#pragma omp critical (Name_2bae132659e97e9352c315c08ae915f04249a991)
		{
#pragma omp atomic read
			store0_ptr = e->store0;
			if (!store0_ptr) {
				double *mem = Malloc(3 * n, double);
				double *pre_a = mem;
				double *pre_b = mem + n;
				double *pre_c = mem + 2 * n;
				double *logw = NULL;
				if (!e->w1) {
					logw = Malloc(n, double);
					GMRFLib_log(n, e->w, logw);
				}

				const double *RESTRICT y = e->y;
				const double *RESTRICT offset = e->offset;
				const double *RESTRICT w = e->w;
				const bool w1 = e->w1;
				const bool d1 = e->d1;

				if (likely(w1 && d1)) {
#pragma omp parallel for simd schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT)
					for (int i = 0; i < n; i++) {
						double yi = y[i] - offset[i];
						pre_a[i] = fma(-0.5, yi * yi, LOG_NORMC_GAUSSIAN);
						pre_b[i] = yi;
						pre_c[i] = 1.0;
					}
				} else {
					const double *RESTRICT d = e->d_idx->val;
#pragma omp parallel for simd schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT)
					for (int i = 0; i < n; i++) {
						double yi = y[i] - offset[i];
						double tau = w1 ? 1.0 : w[i];
						double ltau = w1 ? 0.0 : logw[i];
						double di = d1 ? 1.0 : d[i];
						double a_val = fma(-0.5 * tau, yi * yi, LOG_NORMC_GAUSSIAN + 0.5 * ltau);
						pre_a[i] = di * a_val;
						pre_b[i] = di * (tau * yi);
						pre_c[i] = di * tau;
					}
				}
#pragma omp atomic write
				e->store0 = mem;
				store0_ptr = mem;
			}
		}
	}

	const double *RESTRICT pre_a = store0_ptr;
	const double *RESTRICT pre_b = store0_ptr + n;
	const double *RESTRICT pre_c = store0_ptr + 2 * n;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		Memcpy(acoof + j0, pre_a, n * sizeof(double));
		Memcpy(bcoof + j0, pre_b, n * sizeof(double));
		Memcpy(ccoof + j0, pre_c, n * sizeof(double));
	} else {
		const int *RESTRICT idx = e->d_idx->idx;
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
						    double *RESTRICT x, double *RESTRICT acoof, double *RESTRICT bcoof, double *RESTRICT ccoof)
{
	(void) x;
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	double log_prec_limit = -log(INLA_REAL_SMALL);
	int n = e->d_idx->n;
	double lprec, prec;

	double *store0_ptr;
#pragma omp atomic read
	store0_ptr = e->store0;

	if (!store0_ptr) {
#pragma omp critical (Name_f29d11438ebc09b2d2fcbd1b59de7b0f1638b365)
		{
#pragma omp atomic read
			store0_ptr = e->store0;
			if (!store0_ptr) {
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
#pragma omp atomic write
				e->store0 = mem;
				store0_ptr = mem;
			}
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

	const double *RESTRICT logw = store0_ptr;
	const double *RESTRICT y = store0_ptr + n;
	const double *RESTRICT half_y2 = store0_ptr + 2 * n;
	const double *RESTRICT w = e->w;
	const double *RESTRICT d = e->d_idx->val;
	const double b_base = LOG_NORMC_GAUSSIAN + 0.5 * lprec;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT a0 = acoof + j0;
		double *RESTRICT b0 = bcoof + j0;
		double *RESTRICT c0 = ccoof + j0;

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
		const int *RESTRICT idx = e->d_idx->idx;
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
					      double *RESTRICT x, double *RESTRICT acoof, double *RESTRICT bcoof, double *RESTRICT ccoof)
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	double *store1_ptr;
#pragma omp atomic read
	store1_ptr = e->store1;

	if (!store1_ptr) {
#pragma omp critical (Name_aaab16d4d530d920a8e4b175a86ae6fdb937969f)
		{
#pragma omp atomic read
			store1_ptr = e->store1;
			if (!store1_ptr) {
				double *tmp = Malloc(n, double);
				double *tmpp = Malloc(n, double);
				e->zeroE = Calloc(n, bool);
				GMRFLib_log(n, e->E, tmp);
				// need to handle the case E=0, as we have defined log(E)=0 for the Poisson...
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
				for (int i = 0; i < n; i++) {
					if (ISZERO(e->E[i])) {
						e->zeroE[i] = 1;
						tmp[i] = 0.0;  /* set log(E[i])=0 */
					}
					tmpp[i] = my_gsl_sf_lnfact((int) e->y[i]);
				}
#pragma omp simd
				for (int i = 0; i < n; i++) {
					tmp[i] += e->offset[i];
				}
				e->store0 = tmp;	       /* logE + offset */
#pragma omp atomic write
				e->store1 = tmpp;	       /* log_y! */
				store1_ptr = tmpp;
			}
		}
	}

	/*
	 * 2 * 512 * 8 bytes = 8 KB -> fits entirely in L1 Data Cache 
	 */
	const double *RESTRICT logE = e->store0;
	const double *RESTRICT log_yfact = store1_ptr;
	const double *RESTRICT y = e->y;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		const double *RESTRICT x_j0 = x + j0;
		double *RESTRICT acoof_j0 = acoof + j0;
		double *RESTRICT bcoof_j0 = bcoof + j0;
		double *RESTRICT ccoof_j0 = ccoof + j0;

		if (likely(e->d1)) {
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
			for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

				double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				double exx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;
#pragma omp simd
				for (int k = 0; k < len; k++) {
					xx[k] = x_j0[i0 + k] + logE[i0 + k];
				}
				GMRFLib_exp(len, xx, exx);
				inla_zero_if_true(len, exx, e->zeroE + i0);
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					double ex = exx[k];
					double yi = y[idx_i];
					double x0 = x_j0[idx_i];
					double ac = yi * xx[k] - ex - log_yfact[idx_i];
					double bc = yi - ex;
					double cc = -ex;
					acoof_j0[idx_i] = ac + x0 * (-bc + 0.5 * x0 * cc);
					bcoof_j0[idx_i] = bc - x0 * cc;
					ccoof_j0[idx_i] = -cc;
				}
			}
		} else {
			const double *RESTRICT d = e->d_idx->val;
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
			for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

				double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				double exx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;
#pragma omp simd
				for (int k = 0; k < len; k++) {
					xx[k] = x_j0[i0 + k] + logE[i0 + k];
				}
				GMRFLib_exp(len, xx, exx);
				inla_zero_if_true(len, exx, e->zeroE + i0);
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					double ex = exx[k];
					double yi = y[idx_i];
					double x0 = x_j0[idx_i];
					double di = d[idx_i];
					double ac = yi * xx[k] - ex - log_yfact[idx_i];
					double bc = yi - ex;
					double cc = -ex;
					acoof_j0[idx_i] = di * (ac + x0 * (-bc + 0.5 * x0 * cc));
					bcoof_j0[idx_i] = di * (bc - x0 * cc);
					ccoof_j0[idx_i] = -di * cc;
				}
			}
		}
	} else {
		const int *RESTRICT idx = e->d_idx->idx;

		if (likely(e->d1)) {
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
			for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

				double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				double exx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;
#pragma omp simd
				for (int k = 0; k < len; k++) {
					xx[k] = x[idx[i0 + k]] + logE[i0 + k];
				}
				GMRFLib_exp(len, xx, exx);
				inla_zero_if_true(len, exx, e->zeroE + i0);
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					int j = idx[idx_i];
					double ex = exx[k];
					double yi = y[idx_i];
					double x0 = x[j];
					double ac = yi * xx[k] - ex - log_yfact[idx_i];
					double bc = yi - ex;
					double cc = -ex;
					acoof[j] = ac + x0 * (-bc + 0.5 * x0 * cc);
					bcoof[j] = bc - x0 * cc;
					ccoof[j] = -cc;
				}
			}
		} else {
			const double *RESTRICT d = e->d_idx->val;
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
			for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

				double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				double exx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
				int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;
#pragma omp simd
				for (int k = 0; k < len; k++) {
					xx[k] = x[idx[i0 + k]] + logE[i0 + k];
				}
				GMRFLib_exp(len, xx, exx);
				inla_zero_if_true(len, exx, e->zeroE + i0);
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					int j = idx[idx_i];
					double ex = exx[k];
					double yi = y[idx_i];
					double x0 = x[j];
					double di = d[idx_i];
					double ac = yi * xx[k] - ex - log_yfact[idx_i];
					double bc = yi - ex;
					double cc = -ex;
					acoof[j] = di * (ac + x0 * (-bc + 0.5 * x0 * cc));
					bcoof[j] = di * (bc - x0 * cc);
					ccoof[j] = -di * cc;
				}
			}
		}
	}
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_binomial_logit_link(int POSSIBLY_UNUSED(thread_id), int POSSIBLY_UNUSED(nt), void *arg,
						 double *RESTRICT x, double *RESTRICT acoof, double *RESTRICT bcoof, double *RESTRICT ccoof)
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	double *store0_ptr;
#pragma omp atomic read
	store0_ptr = e->store0;

	if (!store0_ptr) {
#pragma omp critical (Name_d524d7d00cff3e0d3400009dc9b3187c4b84fa49)
		{
#pragma omp atomic read
			store0_ptr = e->store0;
			if (!store0_ptr) {
				double *tmp = Malloc(n, double);
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
				for (int i = 0; i < n; i++) {
					gsl_sf_result res = { 0, 0 };
					gsl_sf_lnchoose_e((unsigned int) e->nb[i], (unsigned int) e->y[i], &res);
					tmp[i] = res.val;
				}
#pragma omp atomic write
				e->store0 = tmp;	       /* log(n choose y) */
				store0_ptr = tmp;
			}
		}
	}

	/*
	 * 3 * 512 * 8 bytes = 12 KB -> fits entirely in L1 Data Cache 
	 */
	const double *RESTRICT offset = e->offset;
	const double *RESTRICT store0 = store0_ptr;
	const double *RESTRICT y = e->y;
	const double *RESTRICT nb = e->nb;
	const double *RESTRICT d = e->d_idx->val;

	if (e->seq) {
		int j0 = e->d_idx->idx[0];
		const double *RESTRICT x_seq = x + j0;
		double *RESTRICT acoof_seq = acoof + j0;
		double *RESTRICT bcoof_seq = bcoof + j0;
		double *RESTRICT ccoof_seq = ccoof + j0;

#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
		for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

			double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double exx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double l1p[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;
#pragma omp simd
			for (int k = 0; k < len; k++) {
				xx[k] = x_seq[i0 + k] + offset[i0 + k];
			}
			GMRFLib_exp(len, xx, exx);	       /* exx = exp(xx) */
			GMRFLib_log1p(len, exx, l1p);	       /* l1p = log(1+exp(xx)) */

#pragma omp simd
			for (int k = 0; k < len; k++) {
				int idx_i = i0 + k;
				double a = 1.0 / (1.0 + exx[k]);
				double ac = store0[idx_i] + y[idx_i] * xx[k] - nb[idx_i] * l1p[k];
				double bc = (y[idx_i] - (nb[idx_i] - y[idx_i]) * exx[k]) * a;
				double cc = -nb[idx_i] * exx[k] * SQR(a);
				double x0 = x_seq[idx_i];
				double aa = ac + x0 * (-bc + 0.5 * x0 * cc);
				double bb = bc - x0 * cc;
				acoof_seq[idx_i] = d[idx_i] * aa;
				bcoof_seq[idx_i] = d[idx_i] * bb;
				ccoof_seq[idx_i] = -d[idx_i] * cc;
			}
		}

	} else {
		const int *RESTRICT idx = e->d_idx->idx;

#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
		for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

			double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double exx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double l1p[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;
#pragma omp simd
			for (int k = 0; k < len; k++) {
				xx[k] = x[idx[i0 + k]] + offset[i0 + k];
			}
			GMRFLib_exp(len, xx, exx);	       /* exx = exp(xx) */
			GMRFLib_log1p(len, exx, l1p);	       /* l1p = log(1+exp(xx)) */
#pragma omp simd
			for (int k = 0; k < len; k++) {
				int idx_i = i0 + k;
				int j = idx[idx_i];
				double a = 1.0 / (1.0 + exx[k]);
				double ac = store0[idx_i] + y[idx_i] * xx[k] - nb[idx_i] * l1p[k];
				double bc = (y[idx_i] - (nb[idx_i] - y[idx_i]) * exx[k]) * a;
				double cc = -nb[idx_i] * exx[k] * SQR(a);
				double x0 = x[j];
				double aa = ac + x0 * (-bc + 0.5 * x0 * cc);
				double bb = bc - x0 * cc;
				acoof[j] = d[idx_i] * aa;
				bcoof[j] = d[idx_i] * bb;
				ccoof[j] = -d[idx_i] * cc;
			}
		}
	}
}

#pragma GCC diagnostic pop

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
void loglikelihood_fast_eval_nbinomial_log_link(int thread_id, int POSSIBLY_UNUSED(nt), void *arg,
						double *RESTRICT x, double *RESTRICT acoof, double *RESTRICT bcoof, double *RESTRICT ccoof)
{
	Data_section_tp *ds = (Data_section_tp *) arg;
	inla_fast_eval_tp *e = ds->fast_eval;
	int n = e->d_idx->n;

	const double *RESTRICT y = e->y;
	const double *RESTRICT E = e->E;
	const double *RESTRICT S = e->S;

	double *store0_ptr;
#pragma omp atomic read
	store0_ptr = e->store0;

	if (!store0_ptr) {
#pragma omp critical (Name_4a6ff8f1e880df0284478deb75aefa66c60debcb)
		{
#pragma omp atomic read
			store0_ptr = e->store0;
			if (!store0_ptr) {
				double *tmp = Malloc(n, double);
				double *tmpp = Malloc(n, double);
				GMRFLib_log(n, (double *) E, tmp);
#pragma omp simd
				for (int i = 0; i < n; i++) {
					tmp[i] += e->offset[i];
				}
#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
				for (int i = 0; i < n; i++) {
					tmpp[i] = my_gsl_sf_lnfact((int) y[i]);
				}
				e->store1 = tmpp;	       /* log(y!) */
#pragma omp atomic write
				e->store0 = tmp;	       /* log(E) + offset */
				store0_ptr = tmp;
			}
		}
	}

	const double *RESTRICT logE = store0_ptr;
	const double *RESTRICT log_yfact = e->store1;
	const double exp_theta = exp(ds->data_observations.log_size[thread_id][0]);
	const int variant = ds->variant;
	Assert(variant >= 0 && variant <= 2);

	/*
	 * Precompute scalar lgamma(exp_theta) once for the default variant == 0 path 
	 */
	const double lgam_exp_theta = likely(variant == 0) ? lgamma(exp_theta) : 0.0;

	if (likely(e->seq)) {
		int j0 = e->d_idx->idx[0];
		double *RESTRICT acoof_j0 = acoof + j0;
		double *RESTRICT bcoof_j0 = bcoof + j0;
		double *RESTRICT ccoof_j0 = ccoof + j0;
		const double *RESTRICT x_j0 = x + j0;
		const double *RESTRICT d = e->d_idx->val;
		const int is_d1 = e->d1;

#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
		for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

			double nn[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double xarg0[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lgam0[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lgam1[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double mu[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double p[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double onemp[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lp[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lonemp[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;

			if (likely(variant == 0)) {
#pragma omp simd
				for (int k = 0; k < len; k++) {
					nn[k] = exp_theta;
					xarg0[k] = y[i0 + k] + exp_theta;
					xx[k] = x_j0[i0 + k] + logE[i0 + k];
				}
				LGAMMAfn_m(len, xarg0, lgam0);
			} else {
				if (variant == 1) {
#pragma omp simd
					for (int k = 0; k < len; k++) {
						nn[k] = E[i0 + k] * exp_theta;
					}
				} else {
#pragma omp simd
					for (int k = 0; k < len; k++) {
						nn[k] = S[i0 + k] * exp_theta;
					}
				}
#pragma omp simd
				for (int k = 0; k < len; k++) {
					xarg0[k] = y[i0 + k] + nn[k];
					xx[k] = x_j0[i0 + k] + logE[i0 + k];
				}
				LGAMMAfn_m(len, xarg0, lgam0);
				LGAMMAfn_m(len, nn, lgam1);
			}

			GMRFLib_exp(len, xx, mu);

#pragma omp simd
			for (int k = 0; k < len; k++) {
				double pk = nn[k] / (mu[k] + nn[k]);
				p[k] = pk;
				onemp[k] = 1.0 - pk;
			}
			GMRFLib_log(len, p, lp);
			GMRFLib_log(len, onemp, lonemp);

			if (likely(is_d1)) {
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					double n_k = nn[k];
					double y_k = y[idx_i];
					double p_k = p[k];
					double op_k = onemp[k];
					double x0 = x_j0[idx_i];
					double l1 = (variant == 0) ? lgam_exp_theta : lgam1[k];

					double ac = (lgam0[k] - l1) - log_yfact[idx_i] + n_k * lp[k] + y_k * lonemp[k];
					double bc = -n_k * op_k + y_k * p_k;
					double cc = -(n_k + y_k) * p_k * op_k;

					acoof_j0[idx_i] = ac + x0 * (-bc + 0.5 * x0 * cc);
					bcoof_j0[idx_i] = bc - x0 * cc;
					ccoof_j0[idx_i] = -cc;
				}
			} else {
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					double n_k = nn[k];
					double y_k = y[idx_i];
					double p_k = p[k];
					double op_k = onemp[k];
					double x0 = x_j0[idx_i];
					double di = d[idx_i];
					double l1 = (variant == 0) ? lgam_exp_theta : lgam1[k];

					double ac = (lgam0[k] - l1) - log_yfact[idx_i] + n_k * lp[k] + y_k * lonemp[k];
					double bc = -n_k * op_k + y_k * p_k;
					double cc = -(n_k + y_k) * p_k * op_k;

					acoof_j0[idx_i] = di * (ac + x0 * (-bc + 0.5 * x0 * cc));
					bcoof_j0[idx_i] = di * (bc - x0 * cc);
					ccoof_j0[idx_i] = -di * cc;
				}
			}
		}
	} else {
		const int *RESTRICT idx = e->d_idx->idx;
		const double *RESTRICT d = e->d_idx->val;
		const int is_d1 = e->d1;

#pragma omp parallel for num_threads(nt) schedule(guided, FE_GUIDED_MIN_CHUNK) if(parallel: n > FE_OMP_LIMIT && nt > 1)
		for (int i0 = 0; i0 < n; i0 += FE_BLOCK_SIZE) {

			double nn[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double xarg0[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lgam0[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lgam1[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double xx[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double mu[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double p[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double onemp[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lp[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			double lonemp[FE_BLOCK_SIZE] __attribute__((aligned(64)));
			int len = (n - i0 < FE_BLOCK_SIZE) ? (n - i0) : FE_BLOCK_SIZE;

			if (likely(variant == 0)) {
#pragma omp simd
				for (int k = 0; k < len; k++) {
					nn[k] = exp_theta;
					xarg0[k] = y[i0 + k] + exp_theta;
					xx[k] = x[idx[i0 + k]] + logE[i0 + k];
				}
				LGAMMAfn_m(len, xarg0, lgam0);
			} else {
				if (variant == 1) {
#pragma omp simd
					for (int k = 0; k < len; k++) {
						nn[k] = E[i0 + k] * exp_theta;
					}
				} else {
#pragma omp simd
					for (int k = 0; k < len; k++) {
						nn[k] = S[i0 + k] * exp_theta;
					}
				}
#pragma omp simd
				for (int k = 0; k < len; k++) {
					xarg0[k] = y[i0 + k] + nn[k];
					xx[k] = x[idx[i0 + k]] + logE[i0 + k];
				}
				LGAMMAfn_m(len, xarg0, lgam0);
				LGAMMAfn_m(len, nn, lgam1);
			}
			GMRFLib_exp(len, xx, mu);
#pragma omp simd
			for (int k = 0; k < len; k++) {
				double pk = nn[k] / (mu[k] + nn[k]);
				p[k] = pk;
				onemp[k] = 1.0 - pk;
			}
			GMRFLib_log(len, p, lp);
			GMRFLib_log(len, onemp, lonemp);

			if (likely(is_d1)) {
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					int j = idx[idx_i];
					double n_k = nn[k];
					double y_k = y[idx_i];
					double p_k = p[k];
					double op_k = onemp[k];
					double x0 = x[j];
					double l1 = (variant == 0) ? lgam_exp_theta : lgam1[k];
					double ac = (lgam0[k] - l1) - log_yfact[idx_i] + n_k * lp[k] + y_k * lonemp[k];
					double bc = -n_k * op_k + y_k * p_k;
					double cc = -(n_k + y_k) * p_k * op_k;
					acoof[j] = ac + x0 * (-bc + 0.5 * x0 * cc);
					bcoof[j] = bc - x0 * cc;
					ccoof[j] = -cc;
				}
			} else {
#pragma omp simd
				for (int k = 0; k < len; k++) {
					int idx_i = i0 + k;
					int j = idx[idx_i];
					double n_k = nn[k];
					double y_k = y[idx_i];
					double p_k = p[k];
					double op_k = onemp[k];
					double x0 = x[j];
					double di = d[idx_i];
					double l1 = (variant == 0) ? lgam_exp_theta : lgam1[k];
					double ac = (lgam0[k] - l1) - log_yfact[idx_i] + n_k * lp[k] + y_k * lonemp[k];
					double bc = -n_k * op_k + y_k * p_k;
					double cc = -(n_k + y_k) * p_k * op_k;
					acoof[j] = di * (ac + x0 * (-bc + 0.5 * x0 * cc));
					bcoof[j] = di * (bc - x0 * cc);
					ccoof[j] = -di * cc;
				}
			}
		}
	}
}

#pragma GCC diagnostic pop
