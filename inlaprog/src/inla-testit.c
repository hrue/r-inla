#if !defined(INLA_WITH_DEVEL)

int testit(int UNUSED(argc), char **UNUSED(argv))
{
	LOG_ERROR("No testing-functions are included in this build");
	return 0;
}

#else

int loglikelihood_testit(int UNUSED(thread_id), int *UNUSED(lcache_idx), double *logll, double *x, int m, int UNUSED(idx), double *x_vec,
			 double *UNUSED(y_cdf), void *UNUSED(arg))
{
	if (m == 0) {
		return GMRFLib_LOGL_COMPUTE_CDF;
	}

	int i;
	double a = 1.0, b = 2.0, c = 3.0, d = 4.0, x0;

	x0 = x_vec[0];

	if (m > 0) {
		for (i = 0; i < m; i++) {
			double xx = x[i] - x0;

			logll[i] = a + b * xx - c / 2.0 * SQR(xx) + d / 6.0 * POW3(xx);
		}
	} else {
		abort();
	}
	return GMRFLib_SUCCESS;
}

int loglikelihood_testit1(int UNUSED(thread_id), int *UNUSED(lcache_idx), double *logll, double *x, int m, int UNUSED(idx), double *UNUSED(x_vec),
			  double *UNUSED(y_cdf), void *arg)
{
	if (m == 0) {
		return GMRFLib_LOGL_COMPUTE_CDF;
	}

	int i;
	double y = *((double *) arg);

	if (m > 0) {
		for (i = 0; i < m; i++) {
			logll[i] = y * x[i] - exp(x[i]);
		}
	} else {
		abort();
	}
	return GMRFLib_SUCCESS;
}

int loglikelihood_testit2(int UNUSED(thread_id), int *UNUSED(lcache_idx), double *logll, double *x, int m, int UNUSED(idx), double *UNUSED(x_vec),
			  double *UNUSED(y_cdf), void *arg)
{
	if (m == 0) {
		return GMRFLib_LOGL_COMPUTE_CDF;
	}

	int i;
	double y = *((double *) arg);

	if (m > 0) {
		for (i = 0; i < m; i++) {
			logll[i] = -0.5 * SQR(y - x[i]);
		}
	} else {
		abort();
	}
	return GMRFLib_SUCCESS;
}

int loglikelihood_testit3(int UNUSED(thread_id), int *UNUSED(lcache_idx), double *logll, double *x, int m, int UNUSED(idx), double *UNUSED(x_vec),
			  double *UNUSED(y_cdf), void *UNUSED(arg))
{
	if (m == 0) {
		return GMRFLib_SUCCESS;
	}

	if (m > 0) {
		for (int i = 0; i < m; i++) {
			logll[i] = exp(x[i]);
		}
	} else {
		abort();
	}
	return GMRFLib_SUCCESS;
}

int inla_testit_timer(void)
{
	GMRFLib_ENTER_FUNCTION;
	int ret = system("sleep 1");

	if (ret != 0)
		exit(1);
	GMRFLib_LEAVE_FUNCTION;
	return 0;
}

double testit_Qfunc(int UNUSED(thread_id), int i, int j, double *UNUSED(values), void *arg)
{
	if (j < 0) {
		return NAN;
	}

	GMRFLib_graph_tp *g = (GMRFLib_graph_tp *) arg;

	return (i == j ? 2 * g->n : -1.0);
}

#       if !defined(__cplusplus)
// Force the compiler to keep this symbol even with aggressive LTO enabled
__attribute__((used)) __attribute__((visibility("default")))
#       endif
#       if defined(__cplusplus)
extern "C"
#       endif
double sin_intern(double x)
{
	double ans = sin(x);

	printf("call sin_intern(%f) = %f\n", x, ans);
	return ans;
}

int testit(int argc, char **argv)
{
	int test_no = -1;
	char **args = NULL;
	int nargs = 0;

	// enable this global variable
	GMRFLib_testit_mode = 1;

	if (argc > 0) {
		test_no = atoi(argv[0]);
		nargs = argc - 1;
		args = &(argv[1]);
	}
	printf("test_no = %1d  nargs = %1d\n", test_no, nargs);
	for (int i = 0; i < nargs; i++) {
		printf("\targs[%d] = %s\n", i, args[i]);
	}

	switch (test_no) {
	case -1:
	case 0:
	{
		double s, phi, mu, yyy, shape, rate, q, mmu, scale, alpha;

		s = 1.2;
		phi = 2.3;
		mu = 3.4;
		yyy = 4.5;
		shape = s * phi;
		rate = s * phi / mu;
		scale = 1.0 / rate;
		alpha = 0.5;
		alpha = MATHLIB_FUN(pgamma) (yyy, shape, scale, 1, 0);
		q = MATHLIB_FUN(qgamma) (alpha, shape, 1.0, 1, 0);
		mmu = yyy * s * phi / q;
		printf("alpha %f q %f mu %f mmu %f diff %f\n", alpha, q, mu, mmu, mu - mmu);

		P(MATHLIB_FUN(pgamma) (yyy, shape, scale, 1, 0));
		P(MATHLIB_FUN(qgamma) (alpha, shape, 1.0, 1, 0));
		P(gsl_cdf_gamma_P(yyy, shape, scale));
		P(gsl_cdf_gamma_Pinv(alpha, shape, 1.0));

		if (nargs) {
			int n = atoi(args[0]);
			double *x = Calloc(n, double);
			double *y = Calloc(n, double);
			double *yy = Calloc(n, double);

			for (int i = 0; i < n; i++) {
				x[i] = GMRFLib_uniform();
			}

			double tref[2] = { 0.0 };
			tref[0] -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				y[i] = MATHLIB_FUN(qgamma) (x[i], exp(x[i]), 1.0, 1, 0);
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				yy[i] = gsl_cdf_gamma_Pinv(x[i], exp(x[i]), 1.0);
			}
			tref[1] += GMRFLib_timer();

			P(y[0] - yy[0]);
			printf("MATHLIB %f GSL %f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));

			Free(x);
			Free(y);
			Free(yy);
		}
	}
		break;

	case 1:
	{
		for (int i = 0; i < 10; i++) {
			P(GMRFLib_rng_uniform());
		}
	}
		break;

	case 2:
	{
		double par[2] = { 0.8, 0.5 };
		double theta = 1.234;

		P(priorfunc_pc_cor1(&theta, par));
		exit(0);
	}
		break;

	case 3:
	{
		double x;
		double lambda = 1.2345;

		P(lambda);
		for (x = 0.1; x < 10; x += 0.1) {
			printf("F(%g) = %.12g\n", x, gsl_sf_gamma_inc_Q(x, lambda));
			printf("F(%g) = %.12g\n", x, gsl_sf_gamma_inc(x, lambda) / gsl_sf_gamma(x));
			printf("F(%g) = %.12g\n", x, gsl_sf_gamma_inc(x, lambda) / exp(gsl_sf_lngamma(x)));
		}
		exit(0);
	}
		break;

	case 4:
	{
		double lambda = 1.234;
		double x;

		for (x = -5; x < 5; x += 0.1) {
			printf("%f %f\n", x, priorfunc_pc_gammacount(&x, &lambda));
		}
		exit(0);
	}
		break;

	case 5:
	{
		// this force a race-condition
#       define NN 10
		int x[NN];

		GMRFLib_ifill(NN, 0, x);
#       pragma omp parallel for
		for (int i = 0; i < NN; i++) {
			*(x + i) = i;
		}
		P((double) x[0]);
		P((double) x[NN - 1]);
#       undef NN
	}
		break;

	case 6:
	{
		double y, lambda;

		for (lambda = 1.1; lambda < 5.1; lambda++) {
			for (y = 2.2; y < 8.3; y++) {
				printf("y %f lambda %f cdf cdf.deriv = %f %f\n",
				       y, lambda, inla_pcontpois(y, lambda), inla_pcontpois_deriv(y, lambda));
			}
		}

		double quantile, alpha;

		for (quantile = 1.1; quantile < 10; quantile++) {
			for (alpha = 0.1; alpha < 0.99; alpha += 0.1) {
				printf("quantile=%f alpha=%f eta=%f\n", quantile, alpha, inla_qcontpois_eta(quantile, alpha, NULL));
			}
		}

		exit(0);
	}
		break;

	case 7:
	{

		inla_fgn_arg_tp *arg = Calloc(1, inla_fgn_arg_tp);

		arg->n = 10;
		arg->k = 3;
		arg->N = arg->n * (arg->k + 1);
		arg->prec_eps = 100;

		GMRFLib_graph_tp *g = NULL;

		inla_make_fgn_graph(&g, arg);
		GMRFLib_printf_graph(stdout, g);
		exit(0);
	}
		break;

	case 8:
	{
#       pragma omp critical (Name_5f0e63e7e6c4127b4e2e50c9002880440da56212)
		{
#       define _MODEL "rgeneric.model"
			printf("test rgeneric\n");
			inla_R_library("INLA");
			inla_R_load("rgeneric.RData");
			inla_R_source("/home/hrue/p/inla/r-inla/rinla/R/rgeneric.R");

			double theta[2] = { 1.0, 2.0 };
			int ntheta = sizeof(theta) / sizeof(double);
			int i;

			int n_out;
			double *x_out = NULL;

#       define _PPP(cmd)							\
			printf("\ncmd [%s] n_out [%1d]\n", cmd, n_out);	\
			for(i=0; i<n_out; i++) {			\
				printf("x[ %1d ] = %g\n", i, x_out[i]);	\
			};						\
			Free(x_out)

			inla_R_rgeneric(&n_out, &x_out, "graph", _MODEL, &ntheta, theta);
			_PPP("graph");

			inla_R_rgeneric(&n_out, &x_out, "Q", _MODEL, &ntheta, theta);
			_PPP("Q");

			inla_R_rgeneric(&n_out, &x_out, "initial", _MODEL, &ntheta, theta);
			_PPP("initial");

			inla_R_rgeneric(&n_out, &x_out, "log.norm.const", _MODEL, &ntheta, theta);
			_PPP("log.norm.const");

			inla_R_rgeneric(&n_out, &x_out, "log.prior", _MODEL, &ntheta, theta);
			_PPP("log.prior");

			inla_R_rgeneric(&n_out, &x_out, "quit", _MODEL, &ntheta, theta);
			_PPP("quit");
		}

#       undef _MODEL
#       undef _PPP
	}
		break;

	case 9:
	{
		printf("test R, source %s\n", argv[0]);
		inla_R_source(argv[0]);

		double x[3] = { 1.123, 2.234, 3.345 };
		int nx = sizeof(x) / sizeof(x[1]);

		double *xx = NULL;
		int nxx;
		int i;

		inla_R_assign("x", &nx, x);
		inla_R_get(&nxx, &xx, "x");
		for (i = 0; i < nxx; i++) {
			printf("xx[%1d] = %f\n", i, xx[i]);
		}

		exit(0);
	}
		break;

	case 10:
	{
		// checking the expression and the jacobian for this prior
		double x, xx, xxx, dx = 0.01, sum = 0.0, parameters[2], low = -4.001, high = 4.0;
		int i;

		parameters[0] = 2.123;			       /* lambda */
		parameters[1] = 1;			       /* p */
		sum = 0;
#       pragma omp parallel for private(i, x, xx) reduction(+: sum)
		for (i = 0; i < (int) ((high - low) / dx + 1); i++) {
			x = low + dx * i;
			double x2[1];

			x2[0] = x;
			sum += exp(priorfunc_pc_ar(x2, parameters));
		}
		P(sum * pow(dx, 1.0));

		parameters[0] = 2.123;			       /* lambda */
		parameters[1] = 2;			       /* p */
		sum = 0;
#       pragma omp parallel for private(i, x, xx) reduction(+: sum)
		for (i = 0; i < (int) ((high - low) / dx + 1); i++) {
			x = low + dx * i;
			for (xx = low; xx < high; xx += dx) {
				double x2[2];

				x2[0] = x;
				x2[1] = xx;
				sum += exp(priorfunc_pc_ar(x2, parameters));
			}
		}
		P(sum * pow(dx, 2.0));

		parameters[0] = 3.123;			       /* lambda */
		parameters[1] = 3;			       /* p */
		sum = 0;
#       pragma omp parallel for private(i, x, xx, xxx) reduction(+: sum)
		for (i = 0; i < (int) ((high - low) / dx + 1); i++) {
			x = low + dx * i;
			for (xx = low; xx < high; xx += dx) {
				for (xxx = low; xxx < high; xxx += dx) {
					double x2[3];

					x2[0] = x;
					x2[1] = xx;
					x2[2] = xxx;
					sum += exp(priorfunc_pc_ar(x2, parameters));
				}
			}
		}
		P(sum * pow(dx, 3.0));
	}
		break;

	case 11:
	{
		// test the new R-interface

		printf("TESTIT!\n");
		inla_R_source("example-code.R");
		double x[3] = { 1, 2, 3 };
		int nx = sizeof(x) / sizeof(x[1]);

		double *xx = NULL;
		int nxx;

#       pragma omp parallel for
		for (int i = 0; i < 10; i++) {
			inla_R_funcall2(&nxx, &xx, "lprior2", "ThisIsTheTag", &nx, x);
		}
		inla_R_funcall2(&nxx, &xx, "lprior2", NULL, &nx, x);

		for (int i = 0; i < nxx; i++) {
			printf("lprior2[%1d] = %f\n", i, xx[i]);
		}

		exit(0);
	}
		break;

	case 12:
	{
		// testing spde3

		inla_spde3_tp *smodel = NULL;
		int i, j, jj, n, t, p;
		int thread_id = 0;

		inla_spde3_build_model(thread_id, &smodel, "./", "identity");
		n = smodel->graph->n;
		p = smodel->ntheta;

		GMRFLib_matrix_tp *theta = GMRFLib_read_fmesher_file("theta", 0, -1);

		for (i = 0; i < p; i++) {
			printf("theta[%1d] = %g\n", i, GMRFLib_matrix_get(i, 0, theta));
			for (t = 0; t < GMRFLib_MAX_THREADS(); t++) {
				smodel->theta[i][t][0] = GMRFLib_matrix_get(i, 0, theta);
			}
		}

		GMRFLib_matrix_tp *Q = Calloc(1, GMRFLib_matrix_tp);

		Q->nrow = Q->ncol = n;
		Q->elems = ISQR(n);
		Q->A = Calloc(ISQR(n), double);

		int ntimes = 10, itim;

		for (itim = 0; itim < ntimes; itim++) {
#       pragma omp parallel for private(i, jj, j, thread_id)
			for (i = 0; i < n; i++) {
				thread_id = omp_get_thread_num();
				Q->A[i + i * n] = inla_spde3_Qfunction(thread_id, i, i, NULL, (void *) smodel);
				for (jj = 0; jj < smodel->graph->nnbs[i]; jj++) {
					j = smodel->graph->nbs[i][jj];
					Q->A[i + j * n] = Q->A[j + i * n] = inla_spde3_Qfunction(thread_id, i, j, NULL, (void *) smodel);
				}
			}
		}
		GMRFLib_write_fmesher_file(Q, "Q", 0, -1);
	}
		break;

	case 13:
	{
		int n = 100;

		if (nargs) {
			n = atoi(args[0]);
		}

		printf("Build matrix with dim = %1d\n", n);
		double *A = Calloc(SQR(n), double);

		for (int i = 0; i < n; i++) {
			for (int j = i + 1; j < n; j++) {
				int k = i + j * n;
				int kk = j + i * n;

				A[k] = A[kk] = GMRFLib_uniform();
			}
		}
		for (int i = 0; i < n; i++) {
			int k = i + i * n;

			A[k] = n + 1.0;
		}

		printf("Call ...ensure_spd ");
		double tref = GMRFLib_timer();

		GMRFLib_ensure_spd(A, n, FLT_EPSILON, NULL);
		printf("%f seconds\n", GMRFLib_timer() - tref);

		printf("Call ...chol ");
		tref = GMRFLib_timer();
		double *chol = NULL;

		GMRFLib_comp_chol_general(&chol, A, n, NULL, 1);
		printf("%f seconds\n", GMRFLib_timer() - tref);

		Free(A);
		Free(chol);
	}
		break;

	case 14:
	{
		double a_data[] = { 0.18, 0.41, 0.14, 0.51,
			0.60, 0.24, 0.30, 0.13,
			0.57, 0.99, 0.97, 0.19,
			0.96, 0.58, 0.66, 0.85
		};

		gsl_matrix_view m = gsl_matrix_view_array(a_data, 4, 4);
		gsl_matrix *A = GMRFLib_gsl_duplicate_matrix(&m.matrix);

		GMRFLib_printf_gsl_matrix(stdout, A, " %.12f");
		printf("\n");
		GMRFLib_gsl_ginv(A, GSL_SQRT_DBL_EPSILON, -1);
		GMRFLib_printf_gsl_matrix(stdout, A, " %.12f");

		exit(EXIT_SUCCESS);
	}
		break;

	case 15:
	{
		P(sizeof(void *));
		P(sizeof(double));
		P(sizeof(double *));
		P(sizeof(int *));
	}
		break;

	case 16:
	{
		ar_test1();
		exit(EXIT_SUCCESS);
	}
		break;

	case 17:
	{
		double xi = GMRFLib_uniform() / 2.0;
		const double vec[3] = { -log(0.5), -log(1.0 - 0.5 / 2.0), -log(0.5 / 2.0) };
		double l_xi[5];

		GMRFLib_powx(3, (double *) vec, -xi, l_xi);
		l_xi[3] = l_xi[1] - l_xi[2];
		l_xi[4] = 1.0 / l_xi[3];

		for (double y = -2.0; y < 4.0; y += 0.1) {
			printf("y %.15f xi %.15f pbgev %.25f\n", y, xi, inla_pgev(y, xi, l_xi));
		}
	}
		break;

	case 18:
	{
		double x[] = { -2, -1, 0, 1, 2 };
		double ld[] = { -2.0, -0.5, 0.0, -0.5, -2.0 };
		double m = 0.0, sd = 0.0;

		GMRFLib_vb_fit_gaussian(5, x, ld, &m, &sd);
		P(m);
		P(sd);
	}
		break;

	case 19:
	{
		printf("physical= %1d logical= %1d\n", UTIL_countPhysicalCores(), UTIL_countLogicalCores());
	}
		break;

	case 20:
	{
		inla_file_contents_tp *fc = NULL;

		fc = inla_read_file_contents("aa.dat");
		inla_write_file_contents("bb.dat", fc);
		exit(EXIT_SUCCESS);
	}
		break;

	case 21:
	{
		GMRFLib_matrix_tp *M = NULL;

		int i, j, k, kk;

		printf("read file %s\n", argv[3]);
		M = GMRFLib_read_fmesher_file(argv[3], 0L, -1);

		if (1)
			if (M->i)
				for (k = 0; k < M->elems; k++)
					printf("k %d %d %d %g\n", k, M->i[k], M->j[k], M->values[k]);

		if (M->graph) {
			printf("n %d\n", M->graph->n);
			for (k = 0; k < M->graph->n; k++) {
				printf("%d nnbs %d:\n", k, M->graph->nnbs[k]);
				for (kk = 0; kk < M->graph->nnbs[k]; kk++)
					printf("\t\t%d\n", M->graph->nbs[k][kk]);
			}
		}

		for (i = 0; i < M->nrow; i++)
			for (j = 0; j < M->ncol; j++)
				printf("%d %d %g\n", i, j, GMRFLib_matrix_get(i, j, M));

		printf("\n\ntranspose...\n\n\n");
		GMRFLib_matrix_tp *N = GMRFLib_matrix_transpose(M);

		if (1)
			if (N->i)
				for (k = 0; k < N->elems; k++)
					printf("k %d %d %d %g\n", k, N->i[k], N->j[k], N->values[k]);

		if (1)
			for (i = 0; i < N->nrow; i++)
				for (j = 0; j < N->ncol; j++)
					printf("%d %d %g\n", i, j, GMRFLib_matrix_get(i, j, N));

		if (N->graph) {
			printf("n %d\n", N->graph->n);
			for (k = 0; k < N->graph->n; k++) {
				printf("%d nnbs %d:\n", k, N->graph->nnbs[k]);
				for (kk = 0; kk < N->graph->nnbs[k]; kk++)
					printf("\t\t%d\n", N->graph->nbs[k][kk]);
			}
		}
		GMRFLib_matrix_free(M);
		GMRFLib_matrix_free(N);
	}
		break;

	case 22:
	{
		double x;

		for (x = -100.0; x < 100.0; x = x + 0.1) {
			printf("x %.12g log(Phi(x)) %.12g %.12g\n", x, inla_logcdf_normal_fast(x), inla_logcdf_normal(x));
		}
		exit(0);
	}
		break;

	case 23:
	{
		// test ghq
#       define FUN0(x) (1)
#       define FUN1(x) (x)
#       define FUN2(x) SQR(x)
#       define FUN3(x) (SQR(x)*(x))
#       define FUN4(x) SQR(SQR(x))

		double *xp = NULL, *wp = NULL, integral0 = 0, integral1 = 0, integral2 = 0, integral3 = 0, integral4 = 0.0;
		int np = GMRFLib_INT_GHQ_POINTS, i;

		if (nargs) {
			np = atoi(args[0]);
		}
		GMRFLib_ghq(&xp, &wp, np);
		for (i = 0; i < np; i++) {
			integral0 += wp[i] * FUN0(xp[i]);
			integral1 += wp[i] * FUN1(xp[i]);
			integral2 += wp[i] * FUN2(xp[i]);
			integral3 += wp[i] * FUN3(xp[i]);
			integral4 += wp[i] * FUN4(xp[i]);
			printf("x[%1d]= %.12f  w[%1d] = %.12f\n", i, xp[i], i, wp[i]);
		}
		printf("integral of x^0 = 1 ?  %.12f\n", integral0);
		printf("integral of x^1 = 0 ?  %.12f\n", integral1);
		printf("integral of x^2 = 1 ?  %.12f\n", integral2);
		printf("integral of x^3 = 0 ?  %.12f\n", integral3);
		printf("integral of x^4 = 3 ?  %.12f\n", integral4);

		double mean = GMRFLib_uniform();
		double stdev = exp(GMRFLib_uniform());

		GMRFLib_ghq_ms(&xp, &wp, np, mean, stdev);
		integral0 = 0;
		integral1 = 0;
		integral2 = 0;
		integral3 = 0;
		integral4 = 0;
		for (i = 0; i < np; i++) {
			double xx = (xp[i] - mean) / stdev;

			integral0 += wp[i] * FUN0(xx);
			integral1 += wp[i] * FUN1(xx);
			integral2 += wp[i] * FUN2(xx);
			integral3 += wp[i] * FUN3(xx);
			integral4 += wp[i] * FUN4(xx);
			printf("x[%1d]= %.12f  w[%1d] = %.12f\n", i, xp[i], i, wp[i]);
		}
		printf("integral of z^0 = %.12f ?  %.12f\n", 1.0, integral0);
		printf("integral of z^1 = %.12f ?  %.12f\n", 0.0, integral1);
		printf("integral of z^2 = %.12f ?  %.12f\n", 1.0, integral2);
		printf("integral of z^3 = %.12f ?  %.12f\n", 0.0, integral3);
		printf("integral of z^4 = %.12f ?  %.12f\n", 3.0, integral4);

		double xx = 2 * (GMRFLib_uniform() - 0.5);

		printf("compute CDF xx=%f true = %.12f\n", xx, inla_cdf_normal(xx));

		integral0 = 0.0;
		for (i = 0; i < np; i++) {
			if (xp[i] < xx) {
				integral0 += wp[i];
			} else {
				integral0 += wp[i] * (1.0 - (xx - xp[i - 1]) / (xp[i] - xp[i - 1]));
				break;
			}
		}
		printf("estimate %.12f\n", integral0);

		exit(0);
#       undef FUN2
#       undef FUN4
	}
		break;

	case 24:
	{
		int n = 1024 * 1024 * 32;
		double *xx = Calloc(n, double);
		double *yy = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			xx[i] = GMRFLib_uniform();
			yy[i] = GMRFLib_uniform();
		}

		int one = 1;
		double sum1 = 0.0, sum2 = 0.0;
		double tref1 = 0.0, tref2 = 0.0;

		for (int k = 0; k < 10; k++) {
			sum1 = sum2 = 0.0;
			tref1 -= GMRFLib_timer();
#       pragma GCC ivdep
			for (int i = 0; i < n; i++) {
				sum1 += xx[i] * yy[i];
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			sum2 += ddot_(&n, xx, &one, yy, &one);
			tref2 += GMRFLib_timer();
			if (k == 0)
				P(sum1 - sum2);
		}
		printf("loop %.3f ddot %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
		Free(xx);
		Free(yy);
	}
		break;

	case 26:
	{
		int nrow = 10;
		GMRFLib_vmatrix_tp *m = NULL;

		GMRFLib_vmatrix_init(&m, nrow, NULL);

		for (int i = 0; i < nrow; i++) {
			for (int j = i; j < nrow; j++) {
				double *val = Calloc(1, double);

				*val = (double) j;
				GMRFLib_vmatrix_set(m, i, j, val);
			}
		}
		for (int i = 0; i < nrow; i++) {
			for (int j = i; j < nrow; j++) {
				double *val = GMRFLib_vmatrix_get(m, i, j);

				printf("i %d j %d val %g\n", i, j, *val);
			}
		}
		GMRFLib_vmatrix_free(m, 1);
	}
		break;

	case 27:
	{
		double eps = atof(args[0]);

		for (double val = 0.99; val < 1.0; val += eps / 1000.0) {
			int eq = ISEQUAL_x(val, 1.0, eps);

			if (eq) {
				printf("eps %.12f val %.12f %d\n", eps, val, ISEQUAL_x(val, 1.0, eps));
				break;
			}
		}
	}
		break;

	case 28:
	{
		double range = 1.9;
		double nu = 0.94;
		double kappa = sqrt(8.0 * nu) / range;
		double d, dd;
		double corf;

		for (d = 0.0; d < 3.0 * range; d += range / 10.0) {
			dd = kappa * d;
			corf = (dd <= 0.0 ? 1.0 : 1.0 / pow(2.0, nu - 1.0) / MATHLIB_FUN(gammafn) (nu) *
				pow(dd, nu) * MATHLIB_FUN(bessel_k) (dd, nu, 1.0));
			printf("dmatern nu %.3f range %.3f dist %.3f dd %.5f corf %.5f\n", nu, range, d, dd, corf);
		}
	}
		break;

	case 29:
	{
		GMRFLib_idx_tp *h = NULL;
		int i;

		for (i = 0; i < 10; i++)
			GMRFLib_idx_add(&h, i);
		GMRFLib_idx_prune(h);
		GMRFLib_idx_printf(stdout, h, "IDX-test");
		GMRFLib_idx_free(h);

		GMRFLib_idx2_tp *h2 = NULL;

		GMRFLib_idx2_create(&h2);
		for (i = 0; i < 10; i++)
			GMRFLib_idx2_add(&h2, i, -i);
		GMRFLib_idx2_prune(h2);
		GMRFLib_idx2_printf(stdout, h2, "IDX2-test");
		GMRFLib_idx2_free(h2);

		GMRFLib_val_tp *hh = NULL;

		for (i = 0; i < 10; i++)
			GMRFLib_val_add(&hh, (double) i);
		GMRFLib_val_prune(hh);
		GMRFLib_val_printf(stdout, hh, "VAL-test");
		GMRFLib_val_free(hh);

		GMRFLib_idxval_tp *h3 = NULL;

		for (i = 0; i < 10; i++)
			GMRFLib_idxval_add(&h3, i, (double) i);
		GMRFLib_idxval_prune(h3);
		GMRFLib_idxval_printf(stdout, h3, "VAL-test");
		GMRFLib_idxval_free(h3);
	}
		break;

	case 30:
	{
		double ta[] = {
			2.8457954755, -0.4965452301, -1.645446141, -1.128319792, 1.262602638,
			-0.4965452301, 9.5273534221, 6.998890429, 4.924730852, -2.979131713,
			-1.6454461413, 6.9988904291, 6.648388858, 3.208607495, -2.034296532,
			-1.1283197920, 4.9247308523, 3.208607495, 3.515410801, -2.453892405,
			1.2626026384, -2.9791317133, -2.034296532, -2.453892405, 1.833029623
		};

		gsl_matrix_view m = gsl_matrix_view_array(ta, 5, 5);
		gsl_matrix *A = GMRFLib_gsl_duplicate_matrix(&m.matrix);

		GMRFLib_printf_gsl_matrix(stdout, A, " %.12f");
		printf("\n");
		gsl_matrix *B = GMRFLib_gsl_low_rank(A, 1.0E-8, NULL);

		GMRFLib_printf_gsl_matrix(stdout, B, " %.12f");
		gsl_matrix_free(A);
		gsl_matrix_free(B);
	}
		break;

	case 31:
	{
		double xx, df;
		Link_param_tp *param = Calloc(1, Link_param_tp);
		int thread_id = 0;

		Assert(omp_get_thread_num() == 0);

		for (df = 4.0; df <= 125; df += 60.0) {
			printf("df = %.4g\n", df);
			for (xx = 0.01; xx <= 0.99; xx += 0.1) {
				double cdf = MATHLIB_FUN(pt) (xx, df, 1, 0);
				double icdf = MATHLIB_FUN(qt) (cdf, df, 1, 0);
				double ldens = MATHLIB_FUN(dt) (xx, df, 1);

				printf("\txx= %.6f  cdf= %.6f icdf= %.6f ldens = %.6f\n", xx, cdf, icdf, ldens);
			}
		}
		for (df = 4.0; df <= 125; df += 60.0) {
			double scale = sqrt(df / (df - 2.0));

			printf("Normalized df = %.4g\n", df);
			for (xx = 0.01; xx <= 0.99; xx += 0.1) {
				double cdf = MATHLIB_FUN(pt) (xx / scale, df, 1, 0);
				double icdf = MATHLIB_FUN(qt) (cdf, df, 1, 0) * scale;
				double ldens = MATHLIB_FUN(dt) (xx / scale, df, 1) - log(scale);

				printf("\txx= %.6f  cdf= %.6f icdf= %.6f ldens = %.6f\n", xx, cdf, icdf, ldens);
			}
		}

		for (df = 4.0; df <= 125; df += 60.0) {
			printf("Link probit\n");
			HYPER_NEW(param->dof_intern, log(df - 2.0));

			for (xx = 0.01; xx <= 0.99; xx += 0.1) {
				double back, forw, dforw;

				back = link_probit(thread_id, xx, MAP_BACKWARD, (void *) param, NULL);
				forw = link_probit(thread_id, back, MAP_FORWARD, (void *) param, NULL);
				dforw = link_probit(thread_id, back, MAP_DFORWARD, (void *) param, NULL);
				printf("\txx= %.6f  back= %.6f forw= %.6f dforw = %.6f\n", xx, back, forw, dforw);
			}

			printf("Link df = %.4g\n", df);
			for (xx = 0.01; xx <= 0.99; xx += 0.1) {
				double back, forw, dforw;

				back = link_robit(thread_id, xx, MAP_BACKWARD, (void *) param, NULL);
				forw = link_robit(thread_id, back, MAP_FORWARD, (void *) param, NULL);
				dforw = link_robit(thread_id, back, MAP_DFORWARD, (void *) param, NULL);
				printf("\txx= %.6f  back= %.6f forw= %.6f dforw = %.6f\n", xx, back, forw, dforw);
			}
		}
	}
		break;

	case 32:
	{
		double xx, skew, intercept;

		skew = (!args[0] ? 0.25 : atof(args[0]));
		intercept = (!args[1] ? 0.5 : atof(args[1]));
		printf("skew = %g\n", skew);
		printf("intercept = %g\n", intercept);
		double range = 9.0, dx = 0.1;
		double *arg[2];

		arg[0] = &skew;
		arg[1] = &intercept;

		for (int i = 0; i < (int) (2.0 * range / dx); i++) {
			xx = -range + i * dx;
			double a, b, c, d, h = 1e-6;

			a = map_invsn(xx, MAP_FORWARD, (void *) arg);
			b = map_invsn(a, MAP_BACKWARD, (void *) arg);
			c = map_invsn(xx, MAP_DFORWARD, (void *) arg);
			d = (map_invsn(xx + h, MAP_FORWARD, (void *) arg) - map_invsn(xx - h, MAP_FORWARD, (void *) arg)) / (2.0 * h);
			printf("xx = %.8g forw=%.8g backw=%.8g dforw=%.8g fdiff=%.8g (derr=%.8g)\n", xx, a, b, c, d, c - d);

		}
	}
		break;

	case 33:
	{
		double xx, yy, h = 1.0e-4, range = 1.123;

		for (xx = 1.2; xx < 3.0; xx += 0.35) {
			yy = map_phi(xx, MAP_FORWARD, NULL);
			printf("xx %g yy %g  xx.inv %g deriv %g dderiv %g\n",
			       xx, yy,
			       map_phi(yy, MAP_BACKWARD, NULL),
			       map_phi(xx, MAP_DFORWARD, NULL),
			       (map_phi(xx + h, MAP_FORWARD, NULL) - map_phi(xx - h, MAP_FORWARD, NULL)) / 2.0 / h);
		}
		for (xx = 1.2; xx < 3.0; xx += 0.35) {
			yy = map_phi(xx, MAP_FORWARD, (void *) &range);
			printf("xx %g yy %g  xx.inv %g deriv %g dderiv %g\n",
			       xx, yy,
			       map_phi(yy, MAP_BACKWARD, (void *) &range),
			       map_phi(xx, MAP_DFORWARD, (void *) &range),
			       (map_phi(xx + h, MAP_FORWARD, (void *) &range) - map_phi(xx - h, MAP_FORWARD, (void *) &range)) / 2.0 / h);
		}
	}
		break;

	case 34:
	{
		double theta, lambda = 40;

		for (theta = -5; theta <= 5; theta += 0.01) {
			printf("theta %g logprior %g\n", theta, priorfunc_pc_sn(&theta, &lambda));
		}
	}
		break;

	case 35:
	{
		double y, lambda = 1.234;

		for (y = 0.0; y <= 3.0; y += 0.1) {
			printf("y=%g  eval_log_contpoisson= %g\n", y, eval_log_contpoisson(y + 1, lambda));
		}
	}
		break;

	case 36:
	{
		GMRFLib_design_tp *design = Calloc(1, GMRFLib_design_tp);
		int nf = atoi(args[0]);

		GMRFLib_design_ccd(&design, nf);
		GMRFLib_design_print(stdout, design);

		GMRFLib_design_eb(&design, nf);
		GMRFLib_design_print(stdout, design);
	}
		break;

	case 37:
	{
		double xx, aa;

		aa = (!args[0] ? 1.0 : atof(args[0]));
		printf("aa = %g\n", aa);
		double range = 23.0, dx = 0.1;
		Link_param_tp *arg = Calloc(1, Link_param_tp);

		arg->a = aa;
		// paralle for must have int as loop-index
		// #pragma omp parallel for private(xx)
		for (int i = 0; i < (int) (2.0 * range / dx); i++) {
			int thread_id = 0;

			xx = -range + i * dx;
			double a, b, c, d, h = 1e-6;

			a = link_loga(thread_id, xx, MAP_FORWARD, (void *) arg, NULL);
			b = link_loga(thread_id, a, MAP_BACKWARD, (void *) arg, NULL);
			c = link_loga(thread_id, xx, MAP_DFORWARD, (void *) arg, NULL);
			d = (link_loga(thread_id, xx + h, MAP_FORWARD, (void *) arg, NULL) -
			     link_loga(thread_id, xx - h, MAP_FORWARD, (void *) arg, NULL)) / (2.0 * h);
			printf("xx = %.8f forw=%.12f backw=%.8f dforw=%.12f fdiff=%.12f (derr=%.12f)\n", xx, a, b, c, d, c - d);
		}
	}
		break;

	case 38:
		break;

	case 39:
	{
		double a, b, c, dd, x0 = 2.0;
		int stencil;
		int thread_id = 0;
		int cache_idx = -1;			       /* then it will be set at first call */

		stencil = 3;
		GMRFLib_2order_taylor(thread_id, &cache_idx, &a, &b, &c, &dd, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil);
		printf("taylor: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);
		stencil = 5;
		GMRFLib_2order_taylor(thread_id, &cache_idx, &a, &b, &c, &dd, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil);
		printf("taylor: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);
		stencil = 7;
		GMRFLib_2order_taylor(thread_id, &cache_idx, &a, &b, &c, &dd, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil);
		printf("taylor: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);

		printf("\n");
		stencil = 5;
		GMRFLib_2order_approx(thread_id, &cache_idx, &a, &b, &c, &dd, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil, NULL);
		printf("approx: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);
		stencil = 7;
		GMRFLib_2order_approx(thread_id, &cache_idx, &a, &b, &c, &dd, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil, NULL);
		printf("approx: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);

		printf("\n");
		dd = 0.0;
		stencil = 3;
		GMRFLib_2order_approx(thread_id, &cache_idx, &a, &b, &c, NULL, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil, NULL);
		printf("approx: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);
		stencil = 5;
		GMRFLib_2order_approx(thread_id, &cache_idx, &a, &b, &c, NULL, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil, NULL);
		printf("approx: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);
		stencil = 7;
		GMRFLib_2order_approx(thread_id, &cache_idx, &a, &b, &c, NULL, 1.0, x0, 0, &x0, loglikelihood_testit, NULL, NULL, &stencil, NULL);
		printf("approx: stencil= %d a= %.12g b= %.12g c= %.12g dd= %.12g\n", stencil, a, b, c, dd);
	}
		break;

	case 40:
	{
		printf("eps= %.12g\n", GSL_DBL_EPSILON);
	}
		break;

	case 41:
	{
		inla_sn_intercept(0.43, 0.123);
		inla_sn_intercept(0.823, -0.123);
	}
		break;

	case 42:
		break;

	case 43:
	{
		gsl_matrix *A = NULL;

		A = gsl_matrix_alloc(3, 3);
		gsl_matrix_set(A, 0, 0, 1.0);
		gsl_matrix_set(A, 1, 0, 2.0);
		gsl_matrix_set(A, 2, 0, 2.0);

		gsl_matrix_set(A, 0, 1, -1.0);
		gsl_matrix_set(A, 1, 1, 0.0);
		gsl_matrix_set(A, 2, 1, 2.0);

		gsl_matrix_set(A, 0, 2, 0.0);
		gsl_matrix_set(A, 1, 2, 0.0);
		gsl_matrix_set(A, 2, 2, 1.0);

		GMRFLib_printf_gsl_matrix(stdout, A, " %.4f");
		GMRFLib_gsl_mgs(A);
		printf("\n");
		GMRFLib_printf_gsl_matrix(stdout, A, " %.4f");
	}
		break;

	case 44:
	{
		double a, b, y;
		int i;

		for (i = 0; i < 10; i++) {

			a = 2.0 * GMRFLib_uniform();
			b = 2.0 * GMRFLib_uniform();
			y = GMRFLib_uniform();

			printf("a %f b %f y %f", a, b, y);
			printf("  pbeta %f ", MATHLIB_FUN(pbeta) (y, a, b, 1, 0));
			printf("  GSL pbeta %f ", gsl_cdf_beta_P(y, a, b));
			printf("  1-pbeta %f ", MATHLIB_FUN(pbeta) (y, a, b, 0, 0));
			printf("  GSL qbeta %f\n", gsl_cdf_beta_Q(y, a, b));
		}
	}
		break;

	case 45:
	{
		int n = 10;
		GMRFLib_idxval_tp *h = NULL;

		for (int i = 0, j = 0; i < n; i++) {
			j = (i < n / 2 ? 0 : 1);
			GMRFLib_idxval_add(&h, j, (double) j);
		}
		GMRFLib_idxval_sort(h);
		GMRFLib_idxval_printf(stdout, h, "case 45");
	}
		break;

	case 46:
	{
		GMRFLib_crwdef_tp *rw = Calloc(1, GMRFLib_crwdef_tp);
		GMRFLib_graph_tp *g = NULL;
		int n = 10, i, j;
		int thread_id = 0;

		Assert(omp_get_thread_num() == 0);

		rw->n = n;
		rw->order = 2;
		rw->layout = GMRFLib_CRW_LAYOUT_SIMPLE;
		rw->position = Calloc(n, double);

		rw->position[0] = 0;
		for (i = 1; i < n; i++) {
			rw->position[i] = rw->position[i - 1] + i;
		}

		GMRFLib_make_crw_graph(&g, rw);

		double *len = Calloc(n, double);
		double *null = Calloc(n, double);
		double *res = Calloc(n, double);

		null[0] = 1.0;
		null[n - 1] = 1.0;
		len[0] = (rw->position[1] - rw->position[0]) / 1.0;
		len[n - 1] = (rw->position[n - 1] - rw->position[n - 2]) / 1.0;
		for (i = 1; i < n - 1; i++) {
			null[i] = 1.0;
			len[i] = (rw->position[i + 1] - rw->position[i]);
		}
		GMRFLib_Qx(thread_id, res, null, g, GMRFLib_crw, (void *) rw);
		for (i = 0; i < n; i++)
			printf("constr i %1d  x %f null %f Qnull %f\n", i, rw->position[i], null[i], res[i]);
		if (rw->order > 1) {
			Memcpy(null, rw->position, n * sizeof(double));
			GMRFLib_Qx(thread_id, res, null, g, GMRFLib_crw, (void *) rw);
			for (i = 0; i < n; i++)
				printf("linear i %1d  x %f null %f Qnull %f\n", i, rw->position[i], null[i], res[i]);
		}

		if (0) {
			gsl_matrix *Q = gsl_matrix_calloc(n, n);

			for (i = 0; i < n; i++)
				for (j = 0; j < n; j++) {
					if (i == j || GMRFLib_graph_is_nb(i, j, g)) {
						gsl_matrix_set(Q, i, j, GMRFLib_crw(thread_id, i, j, rw->position, rw));
					} else {
						gsl_matrix_set(Q, i, j, 0.0);
					}
				}

			gsl_matrix *vec = gsl_matrix_calloc(n, n);
			gsl_vector *val = gsl_vector_calloc(n);
			gsl_eigen_symmv_workspace *work = gsl_eigen_symmv_alloc(n);

			gsl_eigen_symmv(Q, val, vec, work);

			GMRFLib_printf_gsl_matrix(stdout, Q, " %8.4f");
			printf("\n");
			GMRFLib_printf_gsl_matrix(stdout, vec, " %8.4f");
			printf("\n");
			GMRFLib_printf_gsl_vector(stdout, val, " %8.4f");
		}
	}
		break;

	case 47:
	{
		GMRFLib_idxval_tp *h = NULL;

		GMRFLib_idxval_add(&h, 23, 1.000000);
		GMRFLib_idxval_add(&h, 61, 1.000000);
		GMRFLib_idxval_add(&h, 67, 1.000000);
		GMRFLib_idxval_add(&h, 127, 1.000000);
		GMRFLib_idxval_add(&h, 128, 1.000000);
		GMRFLib_idxval_add(&h, 162, 1.000000);
		GMRFLib_idxval_add(&h, 177, 1.000000);
		if (1) {
			GMRFLib_idxval_add(&h, 189, 1.000000);
			GMRFLib_idxval_add(&h, 223, 1.000000);
			GMRFLib_idxval_add(&h, 235, 1.000000);
			GMRFLib_idxval_add(&h, 360, 1.000000);
			GMRFLib_idxval_add(&h, 423, 1.000000);
			GMRFLib_idxval_add(&h, 432, 1.000000);
			GMRFLib_idxval_add(&h, 433, 1.000000);
			GMRFLib_idxval_add(&h, 443, 1.000000);
			GMRFLib_idxval_add(&h, 455, 1.000000);
			GMRFLib_idxval_add(&h, 492, 1.000000);
			GMRFLib_idxval_add(&h, 581, 1.000000);
			GMRFLib_idxval_add(&h, 620, 1.000000);
			GMRFLib_idxval_add(&h, 646, 1.000000);
			GMRFLib_idxval_add(&h, 675, 1.000000);
			GMRFLib_idxval_add(&h, 694, 1.000000);
			GMRFLib_idxval_add(&h, 730, 1.000000);
			GMRFLib_idxval_add(&h, 734, 1.000000);
			GMRFLib_idxval_add(&h, 754, 1.000000);
			GMRFLib_idxval_add(&h, 769, 1.000000);
			GMRFLib_idxval_add(&h, 781, 1.000000);
			GMRFLib_idxval_add(&h, 792, 1.000000);
			GMRFLib_idxval_add(&h, 822, 1.000000);
			GMRFLib_idxval_add(&h, 826, 1.000000);
			GMRFLib_idxval_add(&h, 896, 1.000000);
			GMRFLib_idxval_add(&h, 947, 1.000000);
			GMRFLib_idxval_add(&h, 966, 1.000000);
			GMRFLib_idxval_add(&h, 998, 1.000000);
			GMRFLib_idxval_add(&h, 1013, 1.000000);
		}

		GMRFLib_idxval_sort(h);
		GMRFLib_idxval_printf(stdout, h, "test47");
	}
		break;

	case 48:
	{
		for (double x = 1.0;; x *= 10.0) {
			printf("x= %f log(gsl_sf_psi_1(x)= %f  -log(x)= %f diff= %f\n",
			       x, log(gsl_sf_psi_1(x)), -log(x), log(gsl_sf_psi_1(x)) + log(x));
		}
	}
		break;

	case 49:
	{
#       define SPECIAL(x) ((x > 0 ?						\
		     -2.0 * log(x) - log(2.0) + 1.0/(3.0*(x)) - 1.0/(18.0*SQR(x)) : \
		     log(gsl_sf_psi_1(x) - 1.0/(x))))

		for (double x = 1.0;; x *= 10.0) {
			printf("x= %f log(gsl_sf_psi_1(x)-1/x)= %f  %f %f\n",
			       x, log(gsl_sf_psi_1(x) - 1 / x), SPECIAL(x), log(gsl_sf_psi_1(x) - 1 / x) - SPECIAL(x));
		}
	}
#       undef SPECIAL
		break;

	case 50:
	{
		if (nargs != 3) {
			printf("X DF NCP\n");
			exit(1);
		}
		double x = atof(args[0]);
		double df = atof(args[1]);
		double ncp = atof(args[2]);

		printf("R --vanilla --quiet -e 'df=%.8f; x= %.8f; ncp= %.8f; dchisq(x,df,ncp,log=TRUE); pchisq(x,df,ncp)'\n", df, x, ncp);
		printf("log.density= %.8f\n", MATHLIB_FUN(dnchisq) (x, df, ncp, 1));
		printf("CDF(%.8f)= %.8f\n", x, MATHLIB_FUN(pnchisq) (x, df, ncp, 1, 0));
		printf("iCDF(CDF(%.8f))= %.8f\n", x, MATHLIB_FUN(qnchisq) (MATHLIB_FUN(pnchisq) (x, df, ncp, 1, 0), df, ncp, 1, 0));

	}
		break;

	case 51:
	{
		dtweedie_init_cache();

		if (1) {
			double phi = 1.0 + GMRFLib_uniform();
			double xi = 1.0 + GMRFLib_uniform();
			double mu = exp(GMRFLib_uniform());
			double y = exp(1 + GMRFLib_uniform());
			double ldens;

			printf("R --vanilla --quiet -e 'library(tweedie);phi=%f;xi=%f;mu=%f;y=%f;dtweedie(y,xi,mu,phi);ptweedie(y,xi,mu,phi)'",
			       phi, xi, mu, y);
			dtweedie(1, y, &mu, phi, xi, &ldens);
			P(exp(ldens));
			P(ptweedie(y, mu, phi, xi));

			break;
		}

		double mu = 7.986;
		double phi = 1.717755;
		double p = 1.476;
		double ldens;
		double y, dy = 0.001, sum = 0.0;
		int iy;

#       pragma omp parallel for private(iy, y, ldens) reduction(+:sum)
		for (iy = 0; iy < 100000; iy++) {
			y = SQR(dy) + iy * dy;
			dtweedie(1, y, &mu, phi, p, &ldens);
			printf("LDENS %f %f\n", y, ldens);
			sum += dy * exp(ldens);
		}
		y = 0.0;
		dtweedie(1, y, &mu, phi, p, &ldens);
		P(sum);
		P(exp(ldens));
		P(sum + exp(ldens));

		double lmu;

		y = 1;
		p = 1.51;
		for (lmu = -10; lmu < 10; lmu += 0.01) {
			mu = exp(lmu);
			dtweedie(1, y, &mu, phi, p, &ldens);
			printf("LMU %f %f\n", lmu, ldens);
		}

	}
		break;

	case 52:
	{
		for (double x = -0.5; x < 20; x += 0.1) {
			printf("x %f gsl.lgamma %f lgamma %f diff %f lgamma.fast %f diff %f\n",
			       x,
			       gsl_sf_lngamma(x), lgamma(x), gsl_sf_lngamma(x) - lgamma(x), inla_lgamma_fast(x), inla_lgamma_fast(x) - lgamma(x));
		}
	}
		break;

	case 53:
	{
		double mu = 17.986;
		double phi = 1.717755;
		double p = 1.476;
		double ldens;
		int iy;

		for (iy = 10; iy < 100; iy += 10) {
			double pphi = phi / iy;
			double y = (double) iy;

			dtweedie(1, y, &mu, pphi, p, &ldens);
			printf("LDENS %f %f %f\n", y, pphi, ldens);
		}

	}
		break;

	case 54:
	{

		double x0 = 0, v;

		for (v = 0.0; v <= 1.0; v += 0.1) {
			printf("x %f exp %.12f exp_taylor %.12f %.12f\n", v, exp(v), exp_taylor(v, x0, 6), exp_taylor(v, x0, 12));
		}

	}
		break;

	case 55:
	{
		// require linking with '-rdynamic'
		lt_dlhandle handle;
		typedef double fun_tp(double);
		fun_tp *fun = NULL;
		double x = 1.12312;

		lt_dlinit();
		handle = lt_dlopen(NULL);
		fun = (fun_tp *) (intptr_t) lt_dlsym(handle, "sin_intern");
		if (!fun)
			FIXME("sin_intern not found using ltdl");
#       if defined(_WIN32)
		if (!fun) {
			HMODULE hModule = GetModuleHandle(NULL);

			if (hModule) {
				fun = (fun_tp *) ((void *) GetProcAddress(hModule, "sin_intern"));
			}
		}
#       endif
		const char *error = NULL;

		if (!fun && (error = lt_dlerror()) != NULL) {
			fprintf(stderr, "%s\n", error);
			exit(1);
		}
		printf("Using sin_intern()\n");
		P(fun(x));

		fun = (fun_tp *) (intptr_t) lt_dlsym(handle, "sin");
		if (!fun)
			FIXME("sin not found using ltdl");
#       if defined(_WIN32)
		if (!fun) {
			HMODULE hModule = GetModuleHandle(NULL);

			if (hModule) {
				fun = (fun_tp *) ((void *) GetProcAddress(hModule, "sin"));
			}
		}
#       endif
		if (!fun && (error = lt_dlerror()) != NULL) {
			fprintf(stderr, "%s\n", error);
			exit(1);
		}
		printf("Using sin()\n");
		P(fun(x));
		lt_dlclose(handle);
	}
		break;

	case 56:
	{
		for (int i = 0, j = 1; i < 10; i++, j = j + 2) {
			double lambda = exp(-1 + GMRFLib_uniform());
			double nnew = inla_poisson_interval(lambda, i, j);
			double gsl = (gsl_cdf_poisson_P((unsigned) j, lambda) - (i <= 0 ? 0.0 : gsl_cdf_poisson_P((unsigned) (i - 1), lambda)));

			printf("lambda %f from= %d to= %d: nnew %f gsl %f diff %.12f\n", lambda, i, j, nnew, gsl, nnew - gsl);
		}
		// j < 0 <==> j=INF
		for (int i = 0, j = -1; i < 10; i++) {
			double lambda = exp(-1 + GMRFLib_uniform());
			double nnew = inla_poisson_interval(lambda, i, j);
			double gsl = (gsl_cdf_poisson_P((unsigned) 1000, lambda) - (i <= 0 ? 0.0 : gsl_cdf_poisson_P((unsigned) (i - 1), lambda)));

			printf("lambda %f from= %d to= %d: nnew %f gsl %f diff %.12f\n", lambda, i, j, nnew, gsl, nnew - gsl);
		}
	}
		break;

	case 57:
	{
		// testing qpoisson

		double eta, shape;
		Link_param_tp *lparam = Calloc(1, Link_param_tp);

		lparam->quantile = 0.87;
		int thread_id = 0;

		Assert(omp_get_thread_num() == 0);

		P(lparam->quantile);
		for (eta = 1.0; eta < 10.0; eta += 0.5) {
			shape = exp(eta) + 1;
			printf("eta %f shape %f qpoisson %f qgamma %f\n", eta, shape,
			       link_qpoisson(thread_id, eta, INVLINK, lparam, NULL), MATHLIB_FUN(qgamma) (lparam->quantile, shape, 1.0, 0, 0));
		}
	}
		break;

	case 58:
	{
		double df = 3.0;
		double x = SQR(50);
		double ncp, ncp_sqrt;

		for (ncp_sqrt = 0.0; ncp_sqrt < 2 * sqrt(x); ncp_sqrt += 2.0 * sqrt(x) / 1.0E4) {
			ncp = SQR(ncp_sqrt);
			printf("sqrt(ncp) inla_dnchisq %f %f\n", sqrt(ncp), inla_dnchisq(x, df, ncp));
		}
	}
		break;

	case 59:
	{
		double x = GMRFLib_uniform();

		printf("x= %.12f\n", x);
		printf("Phi= %.12f\n", GMRFLib_cdfnorm(x));
		printf("Phi_inv = %.12f\n", GMRFLib_cdfnorm_inv(x));
		printf("erf = %.12f\n", GMRFLib_erf(x));
		printf("erfinv = %.12f\n", GMRFLib_erf_inv(x));
		printf("erfc = %.12f\n", GMRFLib_erfc(x));
		printf("erfcinv = %.12f\n", GMRFLib_erfc_inv(x));

		printf("%s%.12f%s%s\n", "R --vanilla --quiet -e 'library(pracma);x=",
		       x, ";print(x); print(pnorm(x)); print(qnorm(x)); print(erf(x));", "print(erfinv(x)); print(erfc(x)); print(erfcinv(x))'\n");
	}
		break;

	case 60:
	{
		for (int i = 0; i < 10; i++) {
			double p = GMRFLib_uniform();
			double a = GMRFLib_uniform() - 0.5;

			printf("p= %.12f\n", p);
			printf("a= %.12f\n", a);
			printf("sn_inv= %.12f\n", GMRFLib_sn_Pinv(p, a));

			printf("%s%.12f%s%.12f%s\n", "R --vanilla --quiet -e 'library(sn);p=", p, "; a=", a, "; print(qsn(p,alpha=a))'\n");
		}
	}
		break;

	case 61:
	{
		Assert(GMRFLib_smtp != GMRFLib_SMTP_STILES);
		GMRFLib_problem_tp *problem = NULL;
		GMRFLib_graph_tp *g = NULL;

		GMRFLib_graph_mk_linear(&g, 5, 5, 0);
		int thread_id = 0;

		Assert(omp_get_thread_num() == 0);
		GMRFLib_init_problem(thread_id, &problem, NULL, NULL, NULL, NULL, g, testit_Qfunc, NULL, NULL, NULL, NULL);
		GMRFLib_evaluate(problem);
		GMRFLib_Qinv(problem);

		for (int i = 0; i < g->n; i++) {
			printf("Qinv[%1d]=  %f\n", i, *GMRFLib_Qinv_get(problem, i, i));
		}
	}
		break;

	case 62:
	{
		double mom[3] = { 1.123, 0.123, -0.213 };
		GMRFLib_sn_param_tp p;

		printf("mom %f %f %f\n", mom[0], mom[1], mom[2]);
		GMRFLib_sn_moments2par(&p, mom, mom + 1, mom + 2);
		GMRFLib_sn_par2moments(mom, mom + 1, mom + 2, &p);
		printf("sn  %f %f %f\n", p.xi, p.omega, p.alpha);
		printf("mom %f %f %f\n", mom[0], mom[1], mom[2]);
	}
		break;

	case 63:
	{
		int n = atoi(args[0]);

		P(n);
		double *x = Calloc(n, double);
		double tref;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		tref = GMRFLib_timer();
		FILE *fp = fopen("REMOVE_ME_1.dat", "wb");

		fwrite((void *) x, sizeof(double), (size_t) n, fp);
		fclose(fp);
		printf("Optimal %f\n", (GMRFLib_timer() - tref));

		tref = GMRFLib_timer();
		fp = fopen("REMOVE_ME_2.dat", "wb");
		for (int i = 0; i < n; i++)
			fwrite((void *) &x[i], sizeof(double), (size_t) 1, fp);
		fclose(fp);
		printf("One-by-one %f\n", (GMRFLib_timer() - tref));

		tref = GMRFLib_timer();
		{
			Dinit("REMOVE_ME_3.dat");
			for (int i = 0; i < n; i++) {
				D1W(x[i]);
			}
			Dclose();
			printf("D-cache %f\n", (GMRFLib_timer() - tref));
		}

		tref = GMRFLib_timer();
		{
			Dinit_s("REMOVE_ME_4.dat");
			for (int i = 0; i < n; i++) {
				D1W(x[i]);
			}
			Dclose();
			printf("D-cache short %f\n", (GMRFLib_timer() - tref));
		}

		tref = GMRFLib_timer();
		{
			fp = fopen("REMOVE_ME_5.dat", "wb");
			char *buff = (char *) Calloc(16777216L, double);

			setvbuf(stdout, buff, _IOFBF, 16777216L * sizeof(double));
			for (int i = 0; i < n; i++) {
				fwrite(x + i, sizeof(double), (size_t) 1, fp);
			}
			fclose(fp);
			printf("setvbuf %f\n", (GMRFLib_timer() - tref));
		}
	}
		break;

	case 64:
	{
		int n = atoi(args[0]);

		gsl_bfgs4_test1((size_t) n);
	}
		break;

	case 65:
	{
		double x[] = { -0.200, -0.075, 0.000, 0.040, 0.160, 0.360, 0.640, 1.000 };
		double y[] = { 14960.675457, 14934.327851, 14927.976542, 14943.616530, 14945.530949, 15000.597367, 15140.861227, 15412.165108 };
		int n = sizeof(y) / sizeof(double);

		double xmin;
		double ymin;

		for (int order = 2; order <= 4; order += 2) {
			bfgs4_robust_minimize(&xmin, &ymin, n, x, y, 0, NULL, NULL, order);
			printf("xmin = %f ymin= %f when order = %d\n", xmin, ymin, order);
		}
	}
		break;

	case 66:
	{
		double power, power_intern;
		double intercept, intercept_intern;
		double **param = NULL;
		param = Calloc(2, double *);

		power = 1.5;
		power_intern = map_exp(power, MAP_BACKWARD, NULL);
		intercept = 0.75;
		intercept_intern = map_probability(intercept, MAP_BACKWARD, NULL);

		param[0] = &power_intern;
		param[1] = &intercept_intern;

		map_inv_powerlink_core(0.0, MAP_FORWARD, (void *) param, NULL);
	}
		break;

	case 67:
	{
		double xx, power, intercept;

		power = (!args[0] ? 0.01 : atof(args[0]));
		intercept = (!args[1] ? 0.01 : atof(args[1]));
		printf("power = %g\n", power);
		printf("intercept = %g\n", intercept);
		double range = 2.0, dx = 0.2;
		double *arg[2];

		arg[0] = &power;
		arg[1] = &intercept;

		for (int i = 0; i < (int) (2.0 * range / dx); i++) {
			xx = -range + i * dx;
			double a, b, c, d, h = 1e-6;

			a = map_inv_powerlink_core(xx, MAP_FORWARD, (void *) arg, NULL);
			b = map_inv_powerlink_core(a, MAP_BACKWARD, (void *) arg, NULL);
			c = map_inv_powerlink_core(xx, MAP_DFORWARD, (void *) arg, NULL);
			d = (map_inv_powerlink_core(xx + h, MAP_FORWARD, (void *) arg, NULL)
			     - map_inv_powerlink_core(xx - h, MAP_FORWARD, (void *) arg, NULL)) / (2.0 * h);
			printf("xx = %.8g forw=%.8g backw=%.8g dforw=%.8g fdiff=%.8g (derr=%.8g)\n", xx, a, b, c, d, c - d);

		}
	}
		break;

	case 68:
	{
		Assert(nargs == 3);
		printf("Call 'double (*fun)(double)' function [%s] in [%s] with argument [%s]\n", args[0], args[1], args[2]);
		lt_dlhandle handle;
		typedef double fun_tp(double);
		fun_tp *fun = NULL;
		const char *error = NULL;

		lt_dlinit();
		handle = lt_dlopen(args[1]);
		if (!handle) {
			fprintf(stderr, "%s\n", lt_dlerror());
			exit(1);
		}
		lt_dlerror();

		fun = (fun_tp *) (intptr_t) lt_dlsym(handle, args[0]);
		if ((error = lt_dlerror()) != NULL) {
			fprintf(stderr, "%s\n", error);
			exit(1);
		}
		lt_dlerror();

		double x = atof(args[2]);

		printf("fun(%g) = %g\n", x, fun(x));
		lt_dlclose(handle);
	}
		break;

	case 69:
	{
		int n = 10;

		printf("\n\n");
		FIXME("run with 4 threads");
#       pragma omp parallel for num_threads(4)
		for (int i = 0; i < n; i++) {
			P(GMRFLib_OPENMP_IN_SERIAL());
			P(GMRFLib_OPENMP_IN_PARALLEL());
			P(GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			P(GMRFLib_OPENMP_IN_PARALLEL());
		}

		printf("\n\n");
		FIXME("run with 1 threads");
#       pragma omp parallel for num_threads(1)
		for (int i = 0; i < n; i++) {
			P(GMRFLib_OPENMP_IN_SERIAL());
			P(GMRFLib_OPENMP_IN_PARALLEL());
			P(GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			P(GMRFLib_OPENMP_IN_PARALLEL());
		}

		printf("\n\n");
		FIXME("run serial");
		for (int i = 0; i < n; i++) {
			P(GMRFLib_OPENMP_IN_SERIAL());
			P(GMRFLib_OPENMP_IN_PARALLEL());
			P(GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			P(GMRFLib_OPENMP_IN_PARALLEL());
		}
	}
		break;

	case 70:
	{
		GMRFLib_design_tp *design = Calloc(1, GMRFLib_design_tp);
		int nf = atoi(args[0]);

		GMRFLib_design_grid(&design, nf);
		GMRFLib_design_print(stdout, design);
	}
		break;

	case 71:
	{
		const int n = 51;
		double x[n];
		double ld[n];

		for (int i = 0; i < n; i++) {
			x[i] = -5 + (double) i / (n - 1.0) * 10;
			ld[i] = (-0.5 * SQR(x[i]));
		}

		GMRFLib_density_tp *dens = NULL;

		GMRFLib_density_create(&dens, GMRFLib_DENSITY_TYPE_SCGAUSSIAN, n, x, ld, 0.0, 1.0, 1);
		GMRFLib_density_printf(stdout, dens);
	}
		break;

	case 72:
	{
		P(omp_get_num_threads());
		P(omp_get_max_threads());
		P(omp_get_thread_num());
		P(GMRFLib_OPENMP_IN_SERIAL());
	}
		break;

	case 73:
	{
		const int n = 51;
		double x[n];
		double ld[n];

		for (int i = 0; i < n; i++) {
			x[i] = (double) i / (n - 1.0) * 10;
			ld[i] = -0.5 * SQR(x[i]);
		}

		GMRFLib_density_tp *dens = NULL;
		GMRFLib_density_tp *dens_dup = NULL;
		GMRFLib_sn_param_tp sn_par = { 0., 1.0, 0.4 };

		GMRFLib_density_create_sn(&dens, sn_par, 1.1, 2.2, 1);
		FIXME("SN");
		GMRFLib_density_printf(stdout, dens);
		GMRFLib_density_duplicate(&dens_dup, dens);
		FIXME("SN dup");
		GMRFLib_density_printf(stdout, dens_dup);

		GMRFLib_free_density(dens);
		GMRFLib_free_density(dens_dup);

		GMRFLib_density_create(&dens, GMRFLib_DENSITY_TYPE_SCGAUSSIAN, n, x, ld, 0.0, 1.0, 1);
		FIXME("SC Gaussian");
		GMRFLib_density_duplicate(&dens_dup, dens);
		GMRFLib_density_printf(stdout, dens);
		FIXME("SC Gaussian dup");
		GMRFLib_density_printf(stdout, dens_dup);

		GMRFLib_free_density(dens);
		GMRFLib_free_density(dens_dup);
	}
		break;

	case 74:
	{
		double x[100];
		double *p = NULL, *pp = NULL;

		p = &x[0];
		pp = &x[10];
		P(OVERLAP(p, pp, 5));
		P(OVERLAP(p, pp, 9));
		P(OVERLAP(p, pp, 10));
		P(OVERLAP(p, pp, 11));
		P(OVERLAP(p, pp, 15));

		P(OVERLAP(pp, p, 5));
		P(OVERLAP(pp, p, 9));
		P(OVERLAP(pp, p, 10));
		P(OVERLAP(pp, p, 11));
		P(OVERLAP(pp, p, 15));
	}
		break;

	case 75:
	{
		int n = 100, i;
		double *x = Calloc(n, double);
		double *pp = Calloc(n, double);
		double xx, dx;
		double xmax = 5;

		dx = 2.0 * xmax / (n - 1);

		for (i = 0; i < n; i++) {
			xx = -xmax + dx * i;
			x[i] = xx;
			pp[i] = inla_cdf_normal(xx);
			// printf("%d %.20f %.20f\n", i, x[i], pp[i]); 
		}

		GMRFLib_spline_tp *P = NULL, *Pinv = NULL;

		P = GMRFLib_spline_create_x(x, pp, n, GMRFLib_INTPOL_TRANS_P, GMRFLib_INTPOL_CACHE_LEVEL12, 0);
		Pinv = GMRFLib_spline_create_x(pp, x, n, GMRFLib_INTPOL_TRANS_Pinv, GMRFLib_INTPOL_CACHE_LEVEL12, 0);

		for (xx = -(xmax + 2); xx <= (xmax + 2); xx += 0.5) {
			double p1 = inla_cdf_normal(xx);
			double p2 = GMRFLib_spline_eval(xx, P);
			double xx2 = GMRFLib_spline_eval(p2, Pinv);

			printf("XX %.20f %.20f %.20f %.20f\n", xx, p1, p2, xx2);
		}
	}
		break;

	case 76:
	{
		for (int i = 0; i < 10; i++) {
			printf("%d %f %f\n", i, gsl_sf_lnfact((unsigned int) i), my_gsl_sf_lnfact(i));
		}
	}
		break;

	case 77:
	{
		int n = 111;
		double dx = 12.0 / (n - 1);

		Calloc_init(2 * n, 2);
		double *x = Calloc_get(n);
		double *y = Calloc_get(n);

		double z = 0.0;

		for (int i = 0; i < n; i++) {
			x[i] = -6.0 + i * dx;
			// this one is normalized
			y[i] = log(2.0) + log(1.0 / sqrt(2.0 * M_PI)) - 0.5 * SQR(x[i]) + inla_logcdf_normal(1.0 * x[i]);
			z += dx * exp(y[i]);
		}
		P(z);					       /* should be 1 */
		GMRFLib_density_tp *density = NULL;

		GMRFLib_density_create(&density, GMRFLib_DENSITY_TYPE_SCGAUSSIAN, n, x, y, 0.0, 1.0, 1);
		GMRFLib_density_printf(stdout, density);

		for (int i = 0; i < n; i++) {
			x[i] = -6.0 + i * dx;
			double yy;

			GMRFLib_evaluate_logdensity(&yy, x[i], density);
			printf("Evaluate x %f true %f scg %f\n", x[i], y[i], yy);
		}
	}
		break;

	case 78:
	{
		/*
		 * 
		 * library(mvtnorm) Q <- matrix(c(17, -1, -2, -1, 15, -3, -2, -3, 14), 3, 3) S <- solve(Q) x <- c(0.55, 1.55, 2.55) m <- c(2.05,
		 * 3.45, 1.25) zero <- rep(0, length(x)) print(dmvnorm(x = x, mean = m, sigma = S, log = TRUE)) print(dmvnorm(x = x, mean = zero,
		 * sigma = S, log = TRUE)) print(dmvnorm(x = zero, mean = m, sigma = S, log = TRUE)) print(dmvnorm(x = zero, mean = zero, sigma =
		 * S, log = TRUE))
		 * 
		 */

		gsl_matrix *Q = gsl_matrix_alloc(3, 3);

		gsl_matrix_set(Q, 0, 0, 17);
		gsl_matrix_set(Q, 1, 1, 15);
		gsl_matrix_set(Q, 2, 2, 14);
		gsl_matrix_set(Q, 0, 1, -1);
		gsl_matrix_set(Q, 1, 0, -1);
		gsl_matrix_set(Q, 0, 2, -2);
		gsl_matrix_set(Q, 2, 0, -2);
		gsl_matrix_set(Q, 1, 2, -3);
		gsl_matrix_set(Q, 2, 1, -3);

		gsl_matrix *S = GMRFLib_gsl_duplicate_matrix(Q);

		GMRFLib_gsl_spd_inverse(S);

		gsl_vector *x = gsl_vector_alloc(3);

		gsl_vector_set(x, 0, 0.55);
		gsl_vector_set(x, 1, 1.55);
		gsl_vector_set(x, 2, 2.55);

		gsl_vector *mean = gsl_vector_alloc(3);

		gsl_vector_set(mean, 0, 2.05);
		gsl_vector_set(mean, 1, 3.45);
		gsl_vector_set(mean, 2, 1.25);

		P(GMRFLib_gsl_ldnorm(x, mean, NULL, S, 0));
		P(GMRFLib_gsl_ldnorm(x, mean, Q, NULL, 0));

		P(GMRFLib_gsl_ldnorm(x, NULL, NULL, S, 0));
		P(GMRFLib_gsl_ldnorm(x, NULL, Q, NULL, 0));

		P(GMRFLib_gsl_ldnorm(NULL, mean, NULL, S, 0));
		P(GMRFLib_gsl_ldnorm(NULL, mean, Q, NULL, 0));

		P(GMRFLib_gsl_ldnorm(NULL, NULL, NULL, S, 0));
		P(GMRFLib_gsl_ldnorm(NULL, NULL, Q, NULL, 0));
	}
		break;

	case 79:
	{
		/*
		 * Q <- matrix(c(0.1, -1, -2, -1, 15, -3, -2, -3, 14), 3, 3) 
		 */

		gsl_matrix *Q = gsl_matrix_alloc(3, 3);

		gsl_matrix_set(Q, 0, 0, .1);
		gsl_matrix_set(Q, 1, 1, 15);
		gsl_matrix_set(Q, 2, 2, 14);
		gsl_matrix_set(Q, 0, 1, -1);
		gsl_matrix_set(Q, 1, 0, -1);
		gsl_matrix_set(Q, 0, 2, -2);
		gsl_matrix_set(Q, 2, 0, -2);
		gsl_matrix_set(Q, 1, 2, -3);
		gsl_matrix_set(Q, 2, 1, -3);

		gsl_matrix *S = GMRFLib_gsl_duplicate_matrix(Q);

		GMRFLib_gsl_ensure_spd_inverse(S, GSL_SQRT_DBL_EPSILON, NULL);
		GMRFLib_printf_gsl_matrix(stdout, Q, " %.8f");
		GMRFLib_printf_gsl_matrix(stdout, S, " %.8f");
		GMRFLib_gsl_ensure_spd_inverse(S, GSL_SQRT_DBL_EPSILON, NULL);
		GMRFLib_printf_gsl_matrix(stdout, S, " %.8f");
	}
		break;

	case 80:
	{
		/*
		 * fun = function(x) -x^2 + (x-1)^3 - 0.5 * (x+1)^4 plot(xx, fun(xx)) xx[which.max(fun(xx))] [1] 0.07507507508 
		 */

		double xx1[] = { 0, 1, 2 };
		double yy1[] = { -1.5, -9.0, -43.5 };
		double xm;

		xm = inla_interpolate_mode(xx1, yy1);
		P(xm);

		double xx2[] = { -1, 0, 0.5 };
		double yy2[] = { -9.00000, -1.50000, -2.90625 };

		xm = inla_interpolate_mode(xx2, yy2);
		P(xm);

		double xx3[] = { 0, 0.1, 0.12 };
		double yy3[] = { -1.50000000, -1.47105000, -1.48263168 };

		xm = inla_interpolate_mode(xx3, yy3);
		P(xm);

		double xx4[] = { 0.12, 0.0, 0.1 };
		double yy4[] = { -1.48263168, -1.50000000, -1.47105000 };

		xm = inla_interpolate_mode(xx4, yy4);
		P(xm);
	}
		break;

	case 81:
	{
		GMRFLib_idxval_tp *h = NULL;

		GMRFLib_idxval_add(&h, 22830, 1);
		GMRFLib_idxval_add(&h, 22832, 1);
		GMRFLib_idxval_add(&h, 22847, 1);
		GMRFLib_idxval_add(&h, 22850, 1);
		GMRFLib_idxval_add(&h, 22856, 1);
		GMRFLib_idxval_add(&h, 22861, 1);
		GMRFLib_idxval_add(&h, 22869, 1);
		GMRFLib_idxval_add(&h, 22877, 1);
		GMRFLib_idxval_add(&h, 22885, 1);
		GMRFLib_idxval_add(&h, 22892, 1);
		GMRFLib_idxval_add(&h, 22893, 1);
		GMRFLib_idxval_add(&h, 22904, 1);
		GMRFLib_idxval_add(&h, 22905, 1);
		GMRFLib_idxval_add(&h, 22918, 1);
		GMRFLib_idxval_add(&h, 22922, 1);
		GMRFLib_idxval_add(&h, 22933, 1);
		GMRFLib_idxval_add(&h, 22946, 1);
		GMRFLib_idxval_add(&h, 22949, 1);
		GMRFLib_idxval_add(&h, 22950, 1);
		GMRFLib_idxval_add(&h, 22965, 1);
		GMRFLib_idxval_add(&h, 22969, 1);
		GMRFLib_idxval_add(&h, 22980, 1);
		GMRFLib_idxval_add(&h, 22982, 1);
		GMRFLib_idxval_add(&h, 22983, 1);
		GMRFLib_idxval_add(&h, 22995, 1);
		GMRFLib_idxval_add(&h, 23009, 1);
		GMRFLib_idxval_add(&h, 23014, 1);
		GMRFLib_idxval_add(&h, 23015, 1);
		GMRFLib_idxval_add(&h, 23017, 1);
		GMRFLib_idxval_add(&h, 23032, 1);
		GMRFLib_idxval_add(&h, 23033, 1);
		GMRFLib_idxval_add(&h, 23045, 1);
		GMRFLib_idxval_add(&h, 23060, 1);
		GMRFLib_idxval_add(&h, 23070, 1);
		GMRFLib_idxval_add(&h, 23084, 1);
		GMRFLib_idxval_add(&h, 23093, 1);
		GMRFLib_idxval_add(&h, 23106, 1);
		GMRFLib_idxval_add(&h, 23107, 1);
		GMRFLib_idxval_add(&h, 23117, 1);
		GMRFLib_idxval_add(&h, 23124, 1);
		GMRFLib_idxval_add(&h, 23139, 1);
		GMRFLib_idxval_add(&h, 23143, 1);
		GMRFLib_idxval_add(&h, 23158, 1);
		GMRFLib_idxval_add(&h, 23173, 1);
		GMRFLib_idxval_add(&h, 23183, 1);
		GMRFLib_idxval_add(&h, 23197, 1);
		GMRFLib_idxval_add(&h, 23204, 1);
		GMRFLib_idxval_add(&h, 23214, 1);
		GMRFLib_idxval_add(&h, 23229, 1);
		GMRFLib_idxval_add(&h, 23232, 1);
		GMRFLib_idxval_add(&h, 23240, 1);
		GMRFLib_idxval_add(&h, 23252, 1);
		GMRFLib_idxval_add(&h, 23259, 1);
		GMRFLib_idxval_add(&h, 23262, 1);
		GMRFLib_idxval_add(&h, 23267, 1);
		GMRFLib_idxval_add(&h, 23271, 1);
		GMRFLib_idxval_add(&h, 23277, 1);
		GMRFLib_idxval_add(&h, 23287, 1);
		GMRFLib_idxval_add(&h, 23302, 1);
		GMRFLib_idxval_add(&h, 23309, 1);
		GMRFLib_idxval_add(&h, 23324, 1);
		GMRFLib_idxval_add(&h, 23339, 1);
		GMRFLib_idxval_add(&h, 23348, 1);
		GMRFLib_idxval_add(&h, 23351, 1);
		GMRFLib_idxval_add(&h, 23356, 1);
		GMRFLib_idxval_add(&h, 23370, 1);
		GMRFLib_idxval_add(&h, 23383, 1);
		GMRFLib_idxval_add(&h, 23391, 1);
		GMRFLib_idxval_add(&h, 23405, 1);
		GMRFLib_idxval_add(&h, 23409, 1);
		GMRFLib_idxval_add(&h, 23420, 1);
		GMRFLib_idxval_add(&h, 23434, 1);
		GMRFLib_idxval_add(&h, 23448, 1);
		GMRFLib_idxval_add(&h, 23462, 1);
		GMRFLib_idxval_add(&h, 23468, 1);
		GMRFLib_idxval_add(&h, 23472, 1);
		GMRFLib_idxval_add(&h, 23473, 1);
		GMRFLib_idxval_add(&h, 23474, 1);
		GMRFLib_idxval_add(&h, 23479, 1);
		GMRFLib_idxval_add(&h, 23492, 1);
		GMRFLib_idxval_add(&h, 23495, 1);
		GMRFLib_idxval_add(&h, 23503, 1);
		GMRFLib_idxval_add(&h, 23514, 1);
		GMRFLib_idxval_add(&h, 23528, 1);
		GMRFLib_idxval_add(&h, 23542, 1);
		GMRFLib_idxval_add(&h, 23552, 1);
		GMRFLib_idxval_add(&h, 23557, 1);
		GMRFLib_idxval_add(&h, 23558, 1);
		GMRFLib_idxval_add(&h, 23567, 1);
		GMRFLib_idxval_add(&h, 23572, 1);
		GMRFLib_idxval_add(&h, 23580, 1);
		GMRFLib_idxval_add(&h, 23582, 1);
		GMRFLib_idxval_add(&h, 23584, 1);
		GMRFLib_idxval_add(&h, 23598, 1);
		GMRFLib_idxval_add(&h, 23601, 1);
		GMRFLib_idxval_add(&h, 23602, 1);
		GMRFLib_idxval_add(&h, 23615, 1);
		GMRFLib_idxval_add(&h, 23617, 1);
		GMRFLib_idxval_add(&h, 23630, 1);
		GMRFLib_idxval_add(&h, 23643, 1);
		GMRFLib_idxval_add(&h, 23645, 1);
		GMRFLib_idxval_add(&h, 23658, 1);
		GMRFLib_idxval_add(&h, 23669, 1);
		GMRFLib_idxval_add(&h, 23670, 1);
		GMRFLib_idxval_add(&h, 23679, 1);
		GMRFLib_idxval_add(&h, 23688, 1);
		GMRFLib_idxval_add(&h, 23698, 1);
		GMRFLib_idxval_add(&h, 23710, 1);
		GMRFLib_idxval_add(&h, 23718, 1);
		GMRFLib_idxval_add(&h, 23728, 1);
		GMRFLib_idxval_add(&h, 23734, 1);
		GMRFLib_idxval_add(&h, 23741, 1);
		GMRFLib_idxval_add(&h, 23751, 1);
		GMRFLib_idxval_add(&h, 23754, 1);
		GMRFLib_idxval_add(&h, 23764, 1);
		GMRFLib_idxval_add(&h, 23776, 1);
		GMRFLib_idxval_add(&h, 23788, 1);
		GMRFLib_idxval_add(&h, 23792, 1);
		GMRFLib_idxval_add(&h, 23799, 1);
		GMRFLib_idxval_add(&h, 23801, 1);
		GMRFLib_idxval_add(&h, 23807, 1);
		GMRFLib_idxval_add(&h, 23808, 1);
		GMRFLib_idxval_add(&h, 23820, 1);
		GMRFLib_idxval_add(&h, 23823, 1);
		GMRFLib_idxval_add(&h, 23835, 1);
		GMRFLib_idxval_add(&h, 23843, 1);
		GMRFLib_idxval_add(&h, 23846, 1);
		GMRFLib_idxval_add(&h, 23858, 1);
		GMRFLib_idxval_add(&h, 23861, 1);
		GMRFLib_idxval_add(&h, 23873, 1);
		GMRFLib_idxval_add(&h, 23878, 1);
		GMRFLib_idxval_add(&h, 23881, 1);
		GMRFLib_idxval_add(&h, 23892, 1);
		GMRFLib_idxval_add(&h, 23901, 1);
		GMRFLib_idxval_add(&h, 23912, 1);
		GMRFLib_idxval_add(&h, 23923, 1);
		GMRFLib_idxval_add(&h, 23934, 1);
		GMRFLib_idxval_add(&h, 23945, 1);
		GMRFLib_idxval_add(&h, 23949, 1);
		GMRFLib_idxval_add(&h, 23956, 1);
		GMRFLib_idxval_add(&h, 23967, 1);
		GMRFLib_idxval_add(&h, 23978, 1);
		GMRFLib_idxval_add(&h, 23985, 1);
		GMRFLib_idxval_add(&h, 23988, 1);
		GMRFLib_idxval_add(&h, 23991, 1);
		GMRFLib_idxval_add(&h, 24002, 1);
		GMRFLib_idxval_add(&h, 24011, 1);
		GMRFLib_idxval_add(&h, 24021, 1);
		GMRFLib_idxval_add(&h, 24026, 1);
		GMRFLib_idxval_add(&h, 24029, 1);
		GMRFLib_idxval_add(&h, 24040, 1);
		GMRFLib_idxval_add(&h, 24051, 1);
		GMRFLib_idxval_add(&h, 24055, 1);
		GMRFLib_idxval_add(&h, 24066, 1);
		GMRFLib_idxval_add(&h, 24067, 1);
		GMRFLib_idxval_add(&h, 24078, 1);
		GMRFLib_idxval_add(&h, 24081, 1);
		GMRFLib_idxval_add(&h, 24092, 1);
		GMRFLib_idxval_add(&h, 24100, 1);
		GMRFLib_idxval_add(&h, 24105, 1);
		GMRFLib_idxval_add(&h, 24115, 1);
		GMRFLib_idxval_add(&h, 24125, 1);
		GMRFLib_idxval_add(&h, 24126, 1);
		GMRFLib_idxval_add(&h, 24132, 1);
		GMRFLib_idxval_add(&h, 24133, 1);
		GMRFLib_idxval_add(&h, 24137, 1);
		GMRFLib_idxval_add(&h, 24147, 1);
		GMRFLib_idxval_add(&h, 24152, 1);
		GMRFLib_idxval_add(&h, 24162, 1);
		GMRFLib_idxval_add(&h, 24166, 1);
		GMRFLib_idxval_add(&h, 24176, 1);
		GMRFLib_idxval_add(&h, 24186, 1);
		GMRFLib_idxval_add(&h, 24195, 1);
		GMRFLib_idxval_add(&h, 24205, 1);
		GMRFLib_idxval_add(&h, 24215, 1);
		GMRFLib_idxval_add(&h, 24225, 1);
		GMRFLib_idxval_add(&h, 24230, 1);
		GMRFLib_idxval_add(&h, 24240, 1);
		GMRFLib_idxval_add(&h, 24250, 1);
		GMRFLib_idxval_add(&h, 24260, 1);
		GMRFLib_idxval_add(&h, 24270, 1);
		GMRFLib_idxval_add(&h, 24280, 1);
		GMRFLib_idxval_add(&h, 24290, 1);
		GMRFLib_idxval_add(&h, 24297, 1);
		GMRFLib_idxval_add(&h, 24300, 1);
		GMRFLib_idxval_add(&h, 24309, 1);
		GMRFLib_idxval_add(&h, 24314, 1);
		GMRFLib_idxval_add(&h, 24317, 1);
		GMRFLib_idxval_add(&h, 24325, 1);
		GMRFLib_idxval_add(&h, 24334, 1);
		GMRFLib_idxval_add(&h, 24344, 1);
		GMRFLib_idxval_add(&h, 24345, 1);
		GMRFLib_idxval_add(&h, 24354, 1);
		GMRFLib_idxval_add(&h, 24357, 1);
		GMRFLib_idxval_add(&h, 24366, 1);
		GMRFLib_idxval_add(&h, 24375, 1);
		GMRFLib_idxval_add(&h, 24383, 1);
		GMRFLib_idxval_add(&h, 24392, 1);
		GMRFLib_idxval_add(&h, 24401, 1);
		GMRFLib_idxval_add(&h, 24410, 1);
		GMRFLib_idxval_add(&h, 24419, 1);
		GMRFLib_idxval_add(&h, 24428, 1);
		GMRFLib_idxval_add(&h, 24437, 1);
		GMRFLib_idxval_add(&h, 24446, 1);
		GMRFLib_idxval_add(&h, 24452, 1);
		GMRFLib_idxval_add(&h, 24458, 1);
		GMRFLib_idxval_add(&h, 24467, 1);
		GMRFLib_idxval_add(&h, 24476, 1);
		GMRFLib_idxval_add(&h, 24479, 1);
		GMRFLib_idxval_add(&h, 24488, 1);
		GMRFLib_idxval_add(&h, 24497, 1);
		GMRFLib_idxval_add(&h, 24506, 1);
		GMRFLib_idxval_add(&h, 24515, 1);
		GMRFLib_idxval_add(&h, 24522, 1);
		GMRFLib_idxval_add(&h, 24528, 1);
		GMRFLib_idxval_add(&h, 24532, 1);
		GMRFLib_idxval_add(&h, 24539, 1);
		GMRFLib_idxval_add(&h, 24542, 1);
		GMRFLib_idxval_add(&h, 24551, 1);
		GMRFLib_idxval_add(&h, 24560, 1);
		GMRFLib_idxval_add(&h, 24564, 1);
		GMRFLib_idxval_add(&h, 24572, 1);
		GMRFLib_idxval_add(&h, 24574, 1);
		GMRFLib_idxval_add(&h, 24575, 1);
		GMRFLib_idxval_add(&h, 24583, 1);
		GMRFLib_idxval_add(&h, 24591, 1);
		GMRFLib_idxval_add(&h, 24599, 1);
		GMRFLib_idxval_add(&h, 24602, 1);
		GMRFLib_idxval_add(&h, 24610, 1);
		GMRFLib_idxval_add(&h, 24611, 1);
		GMRFLib_idxval_add(&h, 24619, 1);
		GMRFLib_idxval_add(&h, 24623, 1);
		GMRFLib_idxval_add(&h, 24631, 1);
		GMRFLib_idxval_add(&h, 24639, 1);
		GMRFLib_idxval_add(&h, 24647, 1);
		GMRFLib_idxval_add(&h, 24654, 1);
		GMRFLib_idxval_add(&h, 24662, 1);
		GMRFLib_idxval_add(&h, 24668, 1);
		GMRFLib_idxval_add(&h, 24674, 1);
		GMRFLib_idxval_add(&h, 24676, 1);
		GMRFLib_idxval_add(&h, 24684, 1);
		GMRFLib_idxval_add(&h, 24687, 1);
		GMRFLib_idxval_add(&h, 24694, 1);
		GMRFLib_idxval_add(&h, 24697, 1);
		GMRFLib_idxval_add(&h, 24702, 1);
		GMRFLib_idxval_add(&h, 24710, 1);
		GMRFLib_idxval_add(&h, 24715, 1);
		GMRFLib_idxval_add(&h, 24718, 1);
		GMRFLib_idxval_add(&h, 24726, 1);
		GMRFLib_idxval_add(&h, 24734, 1);
		GMRFLib_idxval_add(&h, 24741, 1);
		GMRFLib_idxval_add(&h, 24748, 1);
		GMRFLib_idxval_add(&h, 24756, 1);
		GMRFLib_idxval_add(&h, 24763, 1);
		GMRFLib_idxval_add(&h, 24766, 1);
		GMRFLib_idxval_add(&h, 24773, 1);
		GMRFLib_idxval_add(&h, 24780, 1);
		GMRFLib_idxval_add(&h, 24787, 1);
		GMRFLib_idxval_add(&h, 24794, 1);
		GMRFLib_idxval_add(&h, 24801, 1);
		GMRFLib_idxval_add(&h, 24806, 1);
		GMRFLib_idxval_add(&h, 24813, 1);
		GMRFLib_idxval_add(&h, 24819, 1);
		GMRFLib_idxval_add(&h, 24823, 1);
		GMRFLib_idxval_add(&h, 24828, 1);
		GMRFLib_idxval_add(&h, 24832, 1);
		GMRFLib_idxval_add(&h, 24839, 1);
		GMRFLib_idxval_add(&h, 24840, 1);
		GMRFLib_idxval_add(&h, 24844, 1);
		GMRFLib_idxval_add(&h, 24850, 1);
		GMRFLib_idxval_add(&h, 24856, 1);
		GMRFLib_idxval_add(&h, 24863, 1);
		GMRFLib_idxval_add(&h, 24870, 1);
		GMRFLib_idxval_add(&h, 24875, 1);
		GMRFLib_idxval_add(&h, 24880, 1);
		GMRFLib_idxval_add(&h, 24886, 1);
		GMRFLib_idxval_add(&h, 24893, 1);
		GMRFLib_idxval_add(&h, 24900, 1);
		GMRFLib_idxval_add(&h, 24906, 1);
		GMRFLib_idxval_add(&h, 24913, 1);
		GMRFLib_idxval_add(&h, 24919, 1);
		GMRFLib_idxval_add(&h, 24920, 1);
		GMRFLib_idxval_add(&h, 24925, 1);
		GMRFLib_idxval_add(&h, 24932, 1);
		GMRFLib_idxval_add(&h, 24938, 1);
		GMRFLib_idxval_add(&h, 24944, 1);
		GMRFLib_idxval_add(&h, 24950, 1);
		GMRFLib_idxval_add(&h, 24955, 1);
		GMRFLib_idxval_add(&h, 24959, 1);
		GMRFLib_idxval_add(&h, 24962, 1);
		GMRFLib_idxval_add(&h, 24968, 1);
		GMRFLib_idxval_add(&h, 24971, 1);
		GMRFLib_idxval_add(&h, 24977, 1);
		GMRFLib_idxval_add(&h, 24983, 1);
		GMRFLib_idxval_add(&h, 24989, 1);
		GMRFLib_idxval_add(&h, 24992, 1);
		GMRFLib_idxval_add(&h, 24998, 1);
		GMRFLib_idxval_add(&h, 25000, 1);
		GMRFLib_idxval_add(&h, 25006, 1);
		GMRFLib_idxval_add(&h, 25012, 1);
		GMRFLib_idxval_add(&h, 25013, 1);
		GMRFLib_idxval_add(&h, 25019, 1);
		GMRFLib_idxval_add(&h, 25025, 1);
		GMRFLib_idxval_add(&h, 25030, 1);
		GMRFLib_idxval_add(&h, 25036, 0);
		GMRFLib_idxval_add(&h, 25037, 0);
		GMRFLib_idxval_add(&h, 25038, 0);
		GMRFLib_idxval_add(&h, 25039, 0);
		GMRFLib_idxval_add(&h, 25040, 0);
		GMRFLib_idxval_add(&h, 25042, 1);
		GMRFLib_idxval_add(&h, 25048, 1);
		GMRFLib_idxval_add(&h, 25054, 1);
		GMRFLib_idxval_add(&h, 25060, 1);
		GMRFLib_idxval_add(&h, 25065, 1);
		GMRFLib_idxval_add(&h, 25070, 1);
		GMRFLib_idxval_add(&h, 25075, 1);

		GMRFLib_idxval_prepare(&h, 1, 1);
	}
		break;

	case 83:
	{
		FIXME("THIS TEST NEEDS REWRITE AFTER THE dot.c CLEANUP");
		exit(1);

		int n = atoi(args[0]);
		int ntimes = atoi(args[1]);
		int debug = 0;				       // atoi(args[2]);
		double *xx = Calloc(n, double);

		GMRFLib_testit_debug = debug;

		for (int i = 0; i < n; i++) {
			xx[i] = (GMRFLib_uniform() < 1.0 / 20.0 ? 1.0 : GMRFLib_uniform());
		}

		GMRFLib_idxval_tp *h = NULL;

		for (int i = 0, j = 0;; i++) {
			if (i >= n) {
				break;
			}
			j += 1 + (GMRFLib_uniform() < 1.0 - 1.0 / 16.0 ? 0 : 1 + (int) (GMRFLib_uniform() * 32));
			GMRFLib_idxval_add(&h, j, xx[i]);
		}
		GMRFLib_idxval_prepare(&h, 1, 1);
		GMRFLib_idxval_info_printf(stdout, h, "INFO");
		GMRFLib_idxval_printf(stdout, h, "INFO");

		Assert(h);
		P(n);
		P(h->g_n);

		double sum1 = 0.0, sum2 = 0.0, sum3 = 0.0, sum4 = 0.0;
		double tref1 = 0.0, tref2 = 0.0, tref3 = 0.0, tref4 = 0.0;

		for (int k = 0; k < ntimes; k++) {
			tref1 -= GMRFLib_timer();
			sum1 = GMRFLib_sparse_ddot_(h, xx);
			tref1 += GMRFLib_timer();

			tref2 -= GMRFLib_timer();
			sum2 = GMRFLib_sparse_ddot_(h, xx);
			tref2 += GMRFLib_timer();

			tref3 -= GMRFLib_timer();
			sum3 = (h->g_n == 0 ? GMRFLib_sparse_ddot_(h, xx) : GMRFLib_sparse_ddot_group_(h, xx));
			tref3 += GMRFLib_timer();

			tref4 -= GMRFLib_timer();
			sum4 = (h->g_n == 0 ? GMRFLib_sparse_ddot_(h, xx) : GMRFLib_sparse_ddot_group_(h, xx));
			tref4 += GMRFLib_timer();

			if (ABS(sum1 - sum2) > 1e-8 || ABS(sum1 - sum3) > 1e-8 || ABS(sum1 - sum4) > 1e-8) {
				P(sum1);
				P(sum2);
				P(sum3);
				P(sum4);
				exit(88);
			}
		}
		printf("mkl %.3f own %.3f mkl.group %.3f own.group %.3f (%.3f, %.3f, %.3f, %.3f)\n",
		       tref1, tref2, tref3, tref4,
		       tref1 / (tref1 + tref2 + tref3 + tref4),
		       tref2 / (tref1 + tref2 + tref3 + tref4), tref3 / (tref1 + tref2 + tref3 + tref4), tref4 / (tref1 + tref2 + tref3 + tref4));

		Free(xx);
		GMRFLib_idxval_free(h);
	}
		break;

	case 84:
	{
		FIXME("FREE in idxval.c needs to disabled for this to run");
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		double *xx = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			xx[i] = GMRFLib_uniform();
		}

		GMRFLib_idxval_tp *h = NULL;

		for (int i = 0, j = 0; i < n; i++) {
			j += 1 + (GMRFLib_uniform() < 0.9 ? 0.0 : 1 + (int) (GMRFLib_uniform() * 31));
			if (j >= n)
				break;
			GMRFLib_idxval_add(&h, j, xx[j]);
		}
		GMRFLib_idxval_prepare(&h, 1, 1);
		P(n);
		P(m);
		P(h->g_n);
		P(h->n / h->g_n);

		double sum1 = 0.0, sum2 = 0.0;
		double tref1 = 0.0, tref2 = 0.0;

		for (int k = 0; k < m; k++) {
			sum1 = sum2 = 0.0;
			tref1 -= GMRFLib_timer();
			sum1 = GMRFLib_sparse_ddot(h->n, h->val, xx, h->idx);
			tref1 += GMRFLib_timer();

			tref2 -= GMRFLib_timer();
			for (int i = 0; i < h->n; i++) {
				sum2 += h->val[i] * xx[h->idx[i]];
			}
			tref2 += GMRFLib_timer();
			if (ABS(sum1 - sum2) > 1e-8) {
				P(sum1);
				P(sum2);
				exit(88);
			}
		}
		printf("dot_idx %.3f serial %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
		Free(xx);
		GMRFLib_idxval_free(h);
		exit(0);
	}
		break;

	case 85:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		double time = -GMRFLib_timer();
		double sum = 0.0;
		int imin, imax;

		for (int k = 0; k < m; k++) {
			for (int i = 0; i < n; i++) {
				int ii = GMRFLib_uniform() * n;

				for (int j = 0; j < n; j++) {
					int jj = GMRFLib_uniform() * n;

					imin = IMIN(ii, jj);
					imax = IMAX(ii, jj);
					sum += imin - imax;
				}
			}
		}
		time += GMRFLib_timer();
		P(sum);
		printf("IMAX/MIN %.12f\n", time);

		sum = 0.0;
		time = -GMRFLib_timer();
		for (int k = 0; k < m; k++) {
			for (int i = 0; i < n; i++) {
				int ii = GMRFLib_uniform() * n;

				for (int j = 0; j < n; j++) {
					int jj = GMRFLib_uniform() * n;

					if (ii <= jj) {
						imin = ii;
						imax = jj;
					} else {
						imin = jj;
						imax = ii;
					}
					sum += imin - imax;
				}
			}
		}
		time += GMRFLib_timer();
		P(sum);
		printf("if/ %.12f\n", time);
	}
		break;

	case 86:
	{
		double x = 0.0;
		double param[] = { 1, 0.001 };
		for (x = 0;; x++) {
			printf("x %f ldens %f\n", x, priorfunc_loggamma(&x, param));
		}
	}
		break;

	case 87:
	{
		int n = atoi(args[0]);
		int ntimes = atoi(args[1]);

		GMRFLib_idxval_tp *h = NULL;

		for (int i = 0, j = 0; i < n; i++) {
			j += 1 + ((int) (GMRFLib_uniform() * 64));
			GMRFLib_idxval_add(&h, j, GMRFLib_uniform());
		}
		GMRFLib_idxval_prepare(&h, 1, 1);
		GMRFLib_idxval_info_printf(stdout, h, "INFO");
		GMRFLib_idxval_printf(stdout, h, "INFO");

		int m = h->idx[h->n - 1];
		double *xx = Calloc(m, double);

		for (int i = 0; i < m; i++) {
			xx[i] = GMRFLib_uniform();
		}

		double sum1 = 0.0, sum2 = 0.0;
		double tref1 = 0.0, tref2 = 0.0;

		for (int k = 0; k < ntimes; k++) {
			sum1 = sum2 = 0.0;
			tref1 -= GMRFLib_timer();
			sum1 = GMRFLib_sparse_ddot_(h, xx);
			tref1 += GMRFLib_timer();

			tref2 -= GMRFLib_timer();
			sum2 = GMRFLib_sparse_ddot_(h, xx);
			tref2 += GMRFLib_timer();
			if (ABS(sum1 - sum2) > 1e-8) {
				P(sum1);
				P(sum2);
				exit(88);
			}
		}
		printf("MKL %.3f INLINE %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
		Free(xx);
		GMRFLib_idxval_free(h);
	}
		break;

	case 88:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		double *xx = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			xx[i] = GMRFLib_uniform();
		}

		P(n);
		P(m);

		double tref1 = 0.0, tref2 = 0.0;

		for (int k = 0; k < m; k++) {
			tref1 -= GMRFLib_timer();
			double s = 0.0;

#       pragma omp simd reduction(+: s)
			for (int i = 0; i < n; i++) {
				s += xx[i];
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			double ss = 0.0;

#       pragma GCC ivdep
			for (int i = 0; i < n; i++) {
				ss += xx[i];
			}
			tref2 += GMRFLib_timer();
			Assert(ABS(s - ss) < FLT_EPSILON);
		}
		printf("simd %.3f opt %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
		Free(xx);
	}
		break;

	case 89:
	{
		FIXME("THIS TEST NEEDS REWRITE AFTER THE dot.c CLEANUP");
		exit(1);

		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		GMRFLib_idxval_tp *h = NULL;
		double *xx = Calloc(n + 1, double);

		for (int i = 0; i < n + 1; i++) {
			xx[i] = GMRFLib_uniform();
		}

		for (int i = 0, j = 0; i < ISQR(n); i++) {
			j += 1 + (GMRFLib_uniform() < 0.8 ? 0 : 1 + (int) (GMRFLib_uniform() * 63));
			GMRFLib_idxval_add(&h, j, GMRFLib_uniform());
			if (h->n >= n)
				break;
		}
		GMRFLib_idxval_nsort_x(&h, 1, 1, 0, 0);
		P(h->n);
		double sum1 = 0.0, sum2 = 0.0, sum3 = 0.0, sum4 = 0.0;
		double tref1 = 0.0, tref2 = 0.0, tref3 = 0.0, tref4 = 0.0;

		for (int k = 0; k < m; k++) {

			sum1 = sum2 = sum3 = sum4 = 0.0;
			tref1 -= GMRFLib_timer();
			sum1 = GMRFLib_sparse_ddot(h->n, h->val, xx, h->idx);
			tref1 += GMRFLib_timer();

			tref2 -= GMRFLib_timer();
			sum2 = GMRFLib_sparse_ddot(h->n, h->val, xx, h->idx);
			tref2 += GMRFLib_timer();

			tref3 -= GMRFLib_timer();
			sum3 = GMRFLib_sparse_ddot(h->n, h->val, xx, h->idx);
			tref3 += GMRFLib_timer();

			tref4 -= GMRFLib_timer();
			sum4 = GMRFLib_sparse_ddot(h->n, h->val, xx, h->idx);
			tref4 += GMRFLib_timer();

			if (ABS(sum1 - sum2) > 1e-8 || ABS(sum1 - sum3) > 1e-8 || ABS(sum1 - sum4) > 1e-8) {
				P(sum1);
				P(sum2);
				P(sum3);
				P(sum4);
				exit(88);
			}
		}
		printf("dot_idx %.3f dot.opt %.3f mkl %.3f mkl %.3f (%.3f, %.3f, %.3f, %.3f)\n",
		       tref1, tref2, tref3, tref4,
		       tref1 / (tref1 + tref2 + tref3 + tref4),
		       tref2 / (tref1 + tref2 + tref3 + tref4), tref3 / (tref1 + tref2 + tref3 + tref4), tref4 / (tref1 + tref2 + tref3 + tref4));
		Free(xx);
	}
		break;

	case 91:
		break;

	case 92:
	{
		double a = 2.0;
		double n = 1.0;

		while (1) {
			n *= 10.0;
			a *= log(n);
			printf("a = %g n = %g log(Beta(a, a/n) = %g\n", a, n, my_gsl_sf_lnbeta(a, a / n));
		}
	}
		break;

	case 93:
		break;

	case 94:
	{
		int n = atoi(args[0]);
		int nt = atoi(args[1]);

		P(n);
		P(nt);
		double *x = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		double tref;

		tref = -GMRFLib_timer();
#       pragma omp parallel for num_threads(nt)
		for (int i = 0; i < nt; i++) {
			char *fnm = NULL;

			GMRFLib_sprintf(&fnm, "REMOVE_ME_%1d.dat", i);
			FILE *fp = fopen(fnm, "wb");

			fwrite((void *) x, sizeof(double), (size_t) n, fp);
			fclose(fp);
			Free(fnm);
		}
		tref += GMRFLib_timer();
		P(tref);

		double tref2;

		tref2 = -GMRFLib_timer();
		for (int i = 0; i < nt; i++) {
			char *fnm = NULL;

			GMRFLib_sprintf(&fnm, "REMOVE_ME_ALSO_%1d.dat", i);
			FILE *fp = fopen(fnm, "wb");

			fwrite((void *) x, sizeof(double), (size_t) n, fp);
			fclose(fp);
			Free(fnm);
		}
		tref2 += GMRFLib_timer();
		P(tref2);
		P(tref2 / tref);
		Free(x);
	}
		break;

	case 95:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		int *ix = Calloc(n, int);
		double *x = Calloc(n, double);

		double tref = 0.0;

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				ix[j] = (int) ((2 * n) * GMRFLib_uniform());
				x[j] = GMRFLib_uniform();
			}

			tref -= GMRFLib_timer();
			my_insertionSort_id(ix, x, n);
			tref += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (ix[j] < ix[j - 1]);
			}
			Assert(errors == 0);
		}

		double tref2 = 0.0;

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				ix[j] = (int) ((2 * n) * GMRFLib_uniform());
				x[j] = GMRFLib_uniform();
			}

			tref2 -= GMRFLib_timer();
			gsl_sort2_id(ix, x, n);
			tref2 += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (ix[j] < ix[j - 1]);
			}
			Assert(errors == 0);
		}

		printf("insert %g sort2 %g  insert/sort2 =  %g\n", tref, tref2, tref / tref2);
	}
		break;

	case 96:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(n, double);
		double *xx = Calloc(n, double);

		double tref = 0.0;

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				xx[j] = GMRFLib_uniform();
				x[j] = GMRFLib_uniform();
			}

			tref -= GMRFLib_timer();
			my_insertionSort_dd(xx, x, n);
			tref += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (xx[j] < xx[j - 1]);
			}
			Assert(errors == 0);
		}

		double tref2 = 0.0;

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				xx[j] = GMRFLib_uniform();
				x[j] = GMRFLib_uniform();
			}

			tref2 -= GMRFLib_timer();
			gsl_sort2_dd(xx, x, n);
			tref2 += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (xx[j] < xx[j - 1]);
			}
			Assert(errors == 0);
		}

		printf("insert %g sort2 %g  insert/sort2 =  %g\n", tref, tref2, tref / tref2);
	}
		break;

	case 97:
	{
		GMRFLib_idxval_tp *v = NULL;
		int idx[] = { 0, 1, 2, 4, 5, 6, 7, 8, 10, 11, 13, 15, 17, 18, 19, 21, 22, 24, 26, 27, 30 };
		// int idx[] = {0, 2, 3, 4, 5, 6, 7, 8, 10}; 

		for (int i = 0; i < (int) (sizeof(idx) / sizeof(int)); i++) {
			// GMRFLib_idxval_add(&v, idx[i], (double) 1.0);
			GMRFLib_idxval_add(&v, idx[i], 1.0 + (double) i + 0 * GMRFLib_uniform());
		}

		GMRFLib_idxval_prepare(&v, 1, 1);
	}
		break;

	case 98:
	{
		FIXME("THIS TEST NEEDS REWRITE AFTER THE dot.c CLEANUP");
		exit(1);

		int n = atoi(args[0]);
		int ntimes = atoi(args[1]);
		double *xx = Calloc(n, double);

		// GMRFLib_rng_init(1);
		for (int i = 0; i < n; i++) {
			xx[i] = GMRFLib_uniform();
		}
		P(xx[0]);

		GMRFLib_idxval_tp *h = NULL;
		GMRFLib_idxval_tp *hh = NULL;

		for (int i = 0, j = 0; i < n; i++) {
			j += 1 + (GMRFLib_uniform() < 0.95 ? 0.0 : 1 + (int) (GMRFLib_uniform() * 31));
			if (j >= n)
				break;
			GMRFLib_idxval_add(&h, j, xx[j]);
			GMRFLib_idxval_add(&hh, j, xx[j]);
			// GMRFLib_idxval_add(&h, j, 1.0);
			// GMRFLib_idxval_add(&hh, j, 1.0);
		}
		if (!h || !hh)
			exit(0);

		double tref1 = 0.0, tref2 = 0.0;

		tref1 -= GMRFLib_timer();
		GMRFLib_idxval_prepare(&h, 1, 1);
		tref1 += GMRFLib_timer();
		tref2 -= GMRFLib_timer();
		GMRFLib_idxval_prepare(&hh, 1, 1);
		tref2 += GMRFLib_timer();

		P(tref1 / (tref1 + tref2));

		P(n);
		P(ntimes);

		double sum1 = 0.0, sum2 = 0.0;

		tref1 = 0.0;
		tref2 = 0.0;
		for (int k = 0; k < ntimes; k++) {
			sum1 = sum2 = 0.0;
			tref1 -= GMRFLib_timer();
			sum1 = GMRFLib_sparse_ddot_(h, xx);
			tref1 += GMRFLib_timer();

			tref2 -= GMRFLib_timer();
			sum2 = GMRFLib_sparse_ddot_(hh, xx);
			tref2 += GMRFLib_timer();
			if (ABS(sum1 - sum2) > 1e-8) {
				P(sum1);
				P(sum2);
				exit(88);
			}
		}
		GMRFLib_idxval_free(h);
		GMRFLib_idxval_free(hh);
		printf("new %.3f old %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
		Free(xx);
	}
		break;

	case 99:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		int nm = n * m;

		double *x = Calloc(nm, double);
		double *xx = Calloc(nm, double);

		for (int i = 0; i < nm; i++) {
			x[i] = xx[i] = GMRFLib_uniform();
		}
		double tref1 = 0.0, tref2 = 0.0;

		for (int nt = 0; nt < 100; nt++) {
			tref1 -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				int offset = (n - i - 1) * m;

				Memcpy(x + offset, xx + offset, m * sizeof(double));
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				int offset = (n - i - 1) * m;

				for (int j = 0; j < m; j++) {
					x[offset + j] = xx[offset + j];
				}
			}
			tref2 += GMRFLib_timer();
		}
		printf("memcpy %.3f plain %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
	}
		break;

	case 100:
	{
		int n = atoi(args[0]);
		double *x = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}
		printf("%s\n", GMRFLib_vec2char(x, n));
	}
		break;

	case 101:
	{
		P(log(0.0));
		P(sqrt(-1.0));
	}
		break;

	case 102:
	{
		double x = GMRFLib_uniform(), y;

		P(x);
		y = map_invcloglog(x, MAP_FORWARD, NULL);
		P(y);
		y = map_invcloglog(y, MAP_BACKWARD, NULL);
		P(x - y);

		P(x);
		y = map_invccloglog(x, MAP_FORWARD, NULL);
		P(y);
		y = map_invccloglog(y, MAP_BACKWARD, NULL);
		P(x - y);

		double h = 1.0e-4;

		y = (map_invcloglog(x + h, MAP_FORWARD, NULL) - map_invcloglog(x - h, MAP_FORWARD, NULL)) / 2.0 / h;
		P(map_invcloglog(x, MAP_DFORWARD, NULL) - y);
		y = (map_invccloglog(x + h, MAP_FORWARD, NULL) - map_invccloglog(x - h, MAP_FORWARD, NULL)) / 2.0 / h;
		P(map_invccloglog(x, MAP_DFORWARD, NULL) - y);

	}
		break;

	case 103:
	{
		char a;
		unsigned char b;
		signed char c;

		a = b = c = 1;
		printf("char %d unsigned %d signed %d\n", (int) a, (int) b, (int) c);
		a = b = c = -1;
		printf("char %d unsigned %d signed %d\n", (int) a, (int) b, (int) c);
	}
		break;

	case 104:
	{
		P(sqrt(-1.0));
		P(log(-1.0));
		P(1.0 / 0.0);
		P(exp(exp(100.0)));
	}
		break;

	case 105:
	{
		P(ISZERO(0));
		P(ISZERO(1));
		P(ISZERO(0.0));
		P(ISZERO(1.0));
		P(ISZERO(0.0f));
		P(ISZERO(1.0f));
	}
		break;

	case 106:
	{
		printf("## check with\nlibrary(VGAM)\nfor(i in 0:200) print(c(i,  log(bell(i)) - lfactorial(i)))\n\n");
#       pragma omp parallel for
		for (int i = -1; i <= 2057; i++) {
#       pragma omp critical (Name_69969525cb4835f6178baf1c8599321a9419c0a8)
			printf("%d %.20g\n", i, my_lbell(i));
		}
	}
		break;

	case 107:
	{
		double tref[2] = { 0, 0 };
		int n = atoi(args[0]);
		double *y = Calloc(2 * n, double);
		double *res = y + n;

		double rel_err = 0.0;

		for (int i = 0; i < n; i++) {
			y[i] = exp(5.0 * GMRFLib_stdnormal());
			double ref = gsl_sf_lambert_W0(y[i]);

			rel_err += ABS((ref - my_lambert_W0(y[i])) / ref);
		}
		P(rel_err / n);

		tref[0] = -GMRFLib_timer();
		double sum = 0.0;

		for (int i = 0; i < n; i++) {
			sum += gsl_sf_lambert_W0(y[i]);
		}
		tref[0] += GMRFLib_timer();

		tref[1] = -GMRFLib_timer();
		my_lambert_W0s(n, y, res);
		tref[1] += GMRFLib_timer();
		printf("random arguments: GSL:  %.4f  Cache:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));

		QSORT_FUN((void *) y, (size_t) n, sizeof(double), GMRFLib_dcmp);
		tref[0] = -GMRFLib_timer();
		for (int i = 0; i < n; i++) {
			sum += gsl_sf_lambert_W0(y[i]);
		}
		tref[0] += GMRFLib_timer();

		tref[1] = -GMRFLib_timer();
		my_lambert_W0s(n, y, res);
		tref[1] += GMRFLib_timer();
		printf("sorted arguments: GSL:  %.4f  Cache:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
		P(sum);
	}
		break;

	case 108:
	{
		int n = atoi(args[0]);

		my_lbell(n);
		for (int y = 0; y <= n; y++) {
			printf("y %d my_lbell %.12g\n", y, my_lbell(y));
		}
	}
		break;

	case 109:
	{
		priorfunc_fgn_priorH_extract();
	}
		break;

	case 110:
	{
		double tref[3] = { 0.0 };
		int n = atoi(args[0]);
		double *y = Calloc(2 * n, double);

		double rel_err = 0.0;

		for (int i = 0; i < n; i++) {
			y[i] = exp(2 * GMRFLib_stdnormal());
			double ref = LGAMMAfn(y[i]);

			rel_err += ABS((ref - lgamma(y[i])));
		}
		P(rel_err / n);

		tref[0] = -GMRFLib_timer();
		double sum = 0.0;

		for (int i = 0; i < n; i++) {
			sum += LGAMMAfn(y[i]);
		}
		tref[0] += GMRFLib_timer();
		P(sum);

		sum = 0.0;
		tref[1] = -GMRFLib_timer();
		for (int i = 0; i < n; i++) {
			sum += lgamma(y[i]);
			// sum += gsl_sf_lngamma(y[i]);
		}
		tref[1] += GMRFLib_timer();
		P(sum);

		printf("LGAMMAfn:  %.4f  libm: %.4f NULL:  %.4f\n", tref[0] / (tref[0] + tref[1] + tref[2]),
		       tref[1] / (tref[0] + tref[1] + tref[2]), tref[2] / (tref[0] + tref[1] + tref[2]));

		P(sum);
	}
		break;

	case 111:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double *x = Calloc(n, double);
		double *xx = Calloc(n, double);
		double tref[2] = { 0 };

		for (int i = 0; i < m; i++) {
			for (int ii = 0; ii < n; ii++) {
				x[ii] = xx[ii] = GMRFLib_uniform();
			}

			tref[0] -= GMRFLib_timer();
			qsort(x, (size_t) n, sizeof(double), GMRFLib_dcmp);
			tref[0] += GMRFLib_timer();
			if (i == 0) {
				for (int j = 0; j < n - 1; j++) {
					Assert(x[i] <= x[i + 1]);
				}
			}

			tref[1] -= GMRFLib_timer();
			fluxsort(xx, (size_t) n, sizeof(double), GMRFLib_dcmp);
			tref[1] += GMRFLib_timer();
			if (i == 0) {
				for (int j = 0; j < n - 1; j++) {
					Assert(xx[i] <= xx[i + 1]);
				}
			}
		}
		printf("sorted doubles: qsort:  %.4f  fluxsort:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));

		int *ix = Calloc(n, int);
		int *ixx = Calloc(n, int);

		tref[0] = tref[1] = 0;
		for (int i = 0; i < m; i++) {
			for (int ii = 0; ii < n; ii++) {
				ix[ii] = ixx[ii] = (int) (1.0 / GMRFLib_uniform());
			}

			tref[0] -= GMRFLib_timer();
			qsort(ix, (size_t) n, sizeof(int), GMRFLib_icmp);
			tref[0] += GMRFLib_timer();
			if (i == 0) {
				for (int j = 0; j < n - 1; j++) {
					Assert(ix[i] <= ix[i + 1]);
				}
			}

			tref[1] -= GMRFLib_timer();
			fluxsort(ixx, (size_t) n, sizeof(int), GMRFLib_icmp);
			tref[1] += GMRFLib_timer();
			if (i == 0) {
				for (int j = 0; j < n - 1; j++) {
					Assert(ixx[i] <= ixx[i + 1]);
				}
			}
		}
		printf("sorted ints: qsort:  %.4f  fluxsort:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 112:
	{
		int n = atoi(args[0]);
		double *x = Calloc(2 * n, double);
		double *y = x + n;

		for (int i = 0; i < n; i++) {
			x[i] = i;
			y[i] = sin(x[i] / n * 6.0 * M_PI);
		}

		GMRFLib_spline_tp *s = GMRFLib_spline_create(x, y, n);

		for (int i = 0; i < n; i++) {
			printf("X:  %g %g\n", x[i], y[i]);
		}
		printf("X:\n");
		for (double xx = -n / 4.0; xx < n + n / 4.0; xx += 0.01) {
			printf("X:  %g %g\n", xx, GMRFLib_spline_eval(xx, s));
		}
	}
		break;

	case 113:
	{
		int n = atoi(args[0]);
		double *x = Calloc(2 * n, double);
		double *y = x + n;

		for (int i = 0; i < n; i++) {
			x[i] = (i > 0 ? x[i - 1] + 2.0 * GMRFLib_uniform() : 0);
			y[i] = i * (GSL_IS_ODD(i) ? 1.0 : -1.0);
		}

		GMRFLib_spline_tp *s = GMRFLib_spline_create(x, y, n);

		for (int i = 0; i < n; i++) {
			printf("X:  %g %g\n", x[i], y[i]);
		}
		printf("X:\n");
		for (double xx = -5; xx < n + 1; xx += 0.01) {
			printf("X:  %.12g %.12g\n", xx, GMRFLib_spline_eval(xx, s));
		}
	}
		break;

	case 114:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(3 * n, double);
		double *y = x + n;
		double *yy = x + 2 * n;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			double a = GMRFLib_uniform();
			double b = GMRFLib_uniform();

			tref[0] -= GMRFLib_timer();
			GMRFLib_daxpb(n, a, x, b, y);
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				yy[j] = a * x[j] + b;
			}
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("mod:  %.4f  plain:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 115:
	{
		P(GMRFLib_CACHE_LEN());
		P(sizeof(gsl_interp_accel *));
	}
		break;

	case 116:
	{
		int n = atoi(args[0]);
		double *x = Calloc(2 * n, double);
		double *y = x + n;

		for (int i = 0; i < n; i++) {
			x[i] = (i > 0 ? x[i - 1] + 2.0 * GMRFLib_uniform() : 0);
			y[i] = i * (GSL_IS_ODD(i) ? 1.0 : -1.0);
		}

		GMRFLib_spline_tp *s = GMRFLib_spline_create(x, y, n);

		for (int i = 0; i < n; i++) {
			printf("X:  %g %g\n", x[i], y[i]);
		}
		printf("X:\n");
#       pragma omp parallel for
		for (int i = 0; i < 100; i++) {
			int t = omp_get_thread_num();

#       pragma omp parallel for
			for (int ii = 0; ii < 100; ii++) {
				int tt = omp_get_thread_num();
				double xx = -5 + ii * 0.1;

				printf("(%1d %1d):  %.12g %.12g\n", t, tt, xx, GMRFLib_spline_eval(xx, s));
			}
		}
	}
		break;

	case 117:
	{
		GMRFLib_sn_param_tp p;
		// mean, stdev, skewness
		double mom[3] = { 1.0, 3.0, 0.3 };

		mom[0] = GMRFLib_uniform();
		mom[1] = GMRFLib_uniform();
		mom[2] = GMRFLib_uniform() / 2.0;

		GMRFLib_sn_moments2par(&p, mom, mom + 1, mom + 2);
		P(p.xi);
		P(p.omega);
		P(p.alpha);

		double xlow = mom[0] - 6 * mom[1];
		double xhigh = mom[0] + 6 * mom[1];
		double dx = mom[1] / 100.0;

		int n = (xhigh - xlow) / dx + 2;
		double *x = Calloc(n, double);
		double *ld = Calloc(n, double);

		int k = 0;
		for (double xx = xlow; xx <= xhigh; xx += dx) {
			x[k] = xx;
			double xs = (xx - p.xi) / p.omega;
			ld[k] = -0.5 * SQR(xs) + inla_logcdf_normal(p.alpha * xs);
			k++;
		}
		n = k;

		double std_mean = mom[0];
		double std_sd = mom[1];

		printf("std mean sd %g %g\n", std_mean, std_sd);
		GMRFLib_density_tp *d1 = NULL, *d2 = NULL;

		GMRFLib_density_create_sn(&d1, p, std_mean, std_sd, 1);
		GMRFLib_density_create(&d2, GMRFLib_DENSITY_TYPE_SCGAUSSIAN, n, x, ld, std_mean, std_sd, 1);

		for (int i = 0; i < 10; i++) {
			double z = xlow + GMRFLib_uniform() * (xhigh - xlow);
			double pp = GMRFLib_uniform();

			double dd1, dd2;
			GMRFLib_evaluate_logdensity(&dd1, z, d1);
			GMRFLib_evaluate_logdensity(&dd2, z, d2);
			printf("\tld z=%g %g %g\n", z, dd1, dd2);

			printf("\tpp %g\n", pp);

			double q1, q2;
			GMRFLib_density_Pinv(&q1, pp, d1);
			GMRFLib_density_Pinv(&q2, pp, d2);
			printf("\tPinv  %g %g\n", q1, q2);

			double p1, p2;
			GMRFLib_density_P(&p1, q1, d1);
			GMRFLib_density_P(&p2, q2, d2);
			printf("\tP  %g %g\n", p1, p2);
		}
	}
		break;

	case 118:
	{
		typedef double fun_tp(double arg);

		typedef struct {
			fun_tp *fun[2];
			const char *name;
		} cmp_tp;

		cmp_tp cmp[] = {
			{ { GMRFLib_erf, gsl_sf_erf}, "erf" },
			{ { GMRFLib_erfc, gsl_sf_erfc}, "erfc" },
			{ { GMRFLib_cdfnorm, gsl_cdf_ugaussian_P}, "cdfnorm" },
			{ { GMRFLib_cdfnorm_inv, gsl_cdf_ugaussian_Pinv}, "cdfnorm_inv" },
		};

		int n = atoi(args[0]);
		double *x = Calloc(3 * n, double);
		double *y[] = { x + n, x + 2 * n };

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		int K = sizeof(cmp) / sizeof(cmp_tp);

		for (int k = 0; k < K; k++) {
			double tref[2] = { 0.0 };
			for (int j = 0; j < 2; j++) {
				tref[j] -= GMRFLib_timer();
				double *yy = y[j];

				for (int i = 0; i < n; i++) {
					yy[i] = cmp[k].fun[j] (x[i]);
				}
				tref[j] += GMRFLib_timer();
			}
			double max_err = 0.0;

			for (int i = 0; i < n; i++) {
				max_err = DMAX(max_err, y[0][i] - y[1][i]);
			}
			printf("%s %.4f %.4f (max.err %g)\n", cmp[k].name, tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]), max_err);
		}
	}
		break;

	case 119:
	{
		double p = GMRFLib_uniform();

		P(p - GMRFLib_erf(GMRFLib_erf_inv(p)));
		P(p - GMRFLib_erfc(GMRFLib_erfc_inv(p)));
		P(p - GMRFLib_cdfnorm(GMRFLib_cdfnorm_inv(p)));

		for (double x = -20.0; x < 20.0; x += 0.5) {
			p = 1.0 / (1.0 + exp(-x));
			printf("%g gsl %g cdfnorm_inv %g\n", p, gsl_cdf_ugaussian_Pinv(p), GMRFLib_cdfnorm_inv(p));
		}
	}
		break;

	case 120:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(3 * n, double);
		double *y = x + n;
		double *yy = x + 2 * n;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
			y[i] = GMRFLib_uniform();
			yy[i] = y[i];
		}

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			tref[0] -= GMRFLib_timer();
			GMRFLib_daddto(n, x, y);	       /* y += x */
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				yy[j] += x[j];
			}
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("mod:  %.4f  plain:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 121:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		int inc = atoi(args[2]);

		P(n);
		P(m);
		P(inc);

		double *x = Calloc(3 * inc * n, double);
		double *y = x + inc * n;
		double *yy = x + 2 * inc * n;

		for (int i = 0; i < inc * n; i++) {
			x[i] = GMRFLib_uniform();
			y[i] = GMRFLib_uniform();
			yy[i] = y[i];
		}

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			tref[0] -= GMRFLib_timer();
			if (inc == 1) {
#       pragma omp simd
				for (int j = 0; j < n; j++) {
					y[j] = x[j] - y[j];
				}
			} else {
#       pragma omp simd
				for (int j = 0; j < n; j++) {
					y[j] = x[j * inc] - y[j];
				}
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			if (inc == 1) {
				for (int j = 0; j < n; j++) {
					yy[j] = x[j] - yy[j];
				}
			} else {
				for (int j = 0; j < n; j++) {
					yy[j] = x[j * inc] - yy[j];
				}
			}
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("mod:  %.4f  plain:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 122:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		int nn = GMRFLib_align_len(n, sizeof(double));
		double *x = Calloc(4 * nn, double);
		double *y = x + nn;
		double *yy = x + 2 * nn;
		double *z = x + 3 * nn;
		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			for (int ii = 0; ii < n; ii++) {
				x[ii] = GMRFLib_uniform();
			}

			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] = x[j] + exp(x[j]);
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_exp(n, x, z);
			GMRFLib_daxpbyz(n, 1.0, x, 1.0, z, yy);
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("plain:  %.4f  MKL:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 123:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double *x = Calloc(3 * n, double);
		double *y = x + n;
		double *yy = x + 2 * n;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] = x[j] * x[j];
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       if defined(INLA_WITH_MKL)
			vdSqr(n, x, yy);
#       else
#              pragma omp simd
			for (int j = 0; j < n; j++) {
				yy[j] = x[j] * x[j];
			}
#       endif
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("plain:  %.4f  MKL:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 124:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double *x = Calloc(3 * n, double);
		double *y = x + n;
		double *yy = x + 2 * n;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] = log1p(x[j]);
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       if defined(INLA_WITH_MKL)
			vdLog1p(n, x, yy);
#       else
#              pragma omp simd
			for (int j = 0; j < n; j++) {
				yy[j] = log1p(x[i]);
			}
#       endif
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("plain:  %.4f  MKL:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 125:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double *x = Calloc(5 * n, double);
		double *xx = x + n;
		double *y = x + 3 * n;
		double *yy = x + 4 * n;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
			xx[i] = GMRFLib_uniform();
		}

		double a = GMRFLib_uniform(), b = GMRFLib_uniform();
		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] = a * x[j] + b;
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_daxpb(n, a, x, b, yy);
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("plain:  %.4f  Unroll:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 126:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double *x = Calloc(5 * n, double);
		double *xx = x + n;
		double *y = x + 3 * n;
		double *yy = x + 4 * n;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
			xx[i] = GMRFLib_uniform();
		}

		double a = GMRFLib_uniform(), b = GMRFLib_uniform();
		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] = a * x[j] + b * xx[j];
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_daxpbyz(n, a, x, b, xx, yy);
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("plain:  %.4f  Unroll:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 127:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		int k = 0;				       // atoi(args[2]);
		int ex = 0;				       // 4;

		P(n);
		P(m);
		P(k);

		double *y = Malloc(n + ex, double);
		double *yy = Malloc(n + ex, double);

		y += k;
		yy += k;

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			volatile double a = GMRFLib_uniform();

			tref[0] -= GMRFLib_timer();
//#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] = a;
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_dfill(n, a, yy);
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - yy[j]));
			}
			Assert(ISZERO(err));
		}
		printf("plain:  %.4f  _dfill:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));

		int *iy = Malloc(n + ex, int);
		int *iyy = Malloc(n + ex, int);

		iy += k;
		iyy += k;

		double treff[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			volatile int ia = (int) (INT_MAX * GMRFLib_uniform());

			treff[0] -= GMRFLib_timer();
//#       pragma omp simd
			for (int j = 0; j < n; j++) {
				iy[j] = ia;
			}
			treff[0] += GMRFLib_timer();

			treff[1] -= GMRFLib_timer();
			GMRFLib_ifill(n, ia, iyy);
			treff[1] += GMRFLib_timer();

			int err = 0;

			for (int j = 0; j < n; j++) {
				err = IMAX(err, IABS(iy[j] - iyy[j]));
			}
			Assert(err == 0);
		}
		printf("plain:  %.4f  _ifill:  %.4f\n", treff[0] / (treff[0] + treff[1]), treff[1] / (treff[0] + treff[1]));

		bool *by = Malloc(n + ex, bool);
		bool *byy = Malloc(n + ex, bool);

		iy += k;
		iyy += k;

		double trefff[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			volatile bool ba = (GMRFLib_uniform() > 0.5 ? true : false);

			trefff[0] -= GMRFLib_timer();
//#       pragma omp simd
			for (int j = 0; j < n; j++) {
				by[j] = ba;
			}
			trefff[0] += GMRFLib_timer();

			trefff[1] -= GMRFLib_timer();
			GMRFLib_bfill(n, ba, byy);
			trefff[1] += GMRFLib_timer();

			int err = 0;

			for (int j = 0; j < n; j++) {
				err = IMAX(err, (by[j] != byy[j]));
			}
			Assert(err == 0);
		}
		printf("plain:  %.4f  _bfill:  %.4f\n", trefff[0] / (trefff[0] + trefff[1]), trefff[1] / (trefff[0] + trefff[1]));
	}
		break;

	case 128:
	{
		Calloc_init(2000, 18);
		for (int i = 0; i <= 17; i++) {
			double *d = Calloc_get(i + 1);

			printf("i = %d offset %zu check %d\n", i, calloc_offset_, GMRFLib_is_aligned(d));
			Assert(d);
		}
		printf("\n");

		iCalloc_init(2000, 18);
		for (int i = 0; i <= 17; i++) {
			int *d = iCalloc_get(i + 1);

			printf("i = %d offset %zu check %d\n", i, icalloc_offset_, GMRFLib_is_aligned(d));
			Assert(d);
		}
	}
		break;

	case 129:
	{
		int NP = 21;
		double x_user[NP], loglik[NP], y = atof(args[0]);

		double pprec = .1, pmean = 0;
		double *xp = NULL, *wtmp = NULL;

		GMRFLib_ghq(&xp, &wtmp, NP);

		double post_prec = pprec + 1.0 / y;
		double post_mean = (pprec * pmean + (1.0 / y) * log(y)) / post_prec;
		double s = sqrt(1.0 / post_prec);
		double s2 = SQR(s);

		for (int i = 0; i < NP; i++) {
			x_user[i] = xp[i] * s + post_mean;
		}
		loglikelihood_testit1(0, NULL, loglik, x_user, NP, 0, NULL, NULL, (void *) &y);

		double tmp[5] = { 0.0 };

		for (int i = 0; i < NP; i++) {
			tmp[0] += -wtmp[i] * loglik[i] * xp[i] / s;	// d mu
			tmp[1] += -wtmp[i] * loglik[i] * (SQR(xp[i]) - 1.0) / s2;	// d mu d mu
			tmp[2] += -wtmp[i] * loglik[i] * (SQR(xp[i]) - 1.0) * 0.5 / s2;	// d sigma^2
			tmp[3] += -wtmp[i] * loglik[i] * (3.0 - 6.0 * SQR(xp[i]) + POW4(xp[i])) * 0.25 / SQR(s2);	// d sigma^2 d sigma^2
			tmp[4] += -wtmp[i] * loglik[i] * (-3.0 * xp[i] + POW3(xp[i])) * 0.5 / POW3(s);	// d sigma^2 d mu
		}

		printf("post mean %.12f prec %.12f\n", post_mean, post_prec);

		GMRFLib_vb_coofs_tp mm;

		GMRFLib_ai_vb_prepare_mean(0, 0, 0, 0, 0, &mm, 0, 1.0, loglikelihood_testit1, (void *) &y, NULL, post_mean, 1.0 / sqrt(post_prec),
					   NULL);

		double ee = exp(post_mean + 0.5 * s2);

		printf("d mu      : numeric1 %.16f  true %.16f  err %.16f\n", tmp[0], -(y - ee), -(y - ee) - tmp[0]);
		printf("d mu      : numeric2 %.16f  true %.16f  err %.16f\n", mm.coofs[1], -(y - ee), -(y - ee) - mm.coofs[1]);

		printf("d mu mu   : numeric1 %.16f  true %.16f  err %.16f\n", tmp[1], ee, ee - tmp[1]);
		printf("d mu mu   : numeric2 %.16f  true %.16f  err %.16f\n", mm.coofs[2], ee, ee - mm.coofs[2]);

		GMRFLib_ai_vb_prepare_variance(0, NULL, &mm, 0, 1.0, loglikelihood_testit1, (void *) &y, NULL, post_mean, 1.0 / sqrt(post_prec),
					       NULL);

		printf("d var     : numeric1 %.16f  true %.16f  err %.16f\n", tmp[2], 0.5 * ee, 0.5 * ee - tmp[2]);
		printf("d var     : numeric2 %.16f  true %.16f  err %.16f\n", mm.coofs[1], 0.5 * ee, 0.5 * ee - mm.coofs[1]);

		printf("d var var : numeric1 %.16f  true %.16f  err %.16f\n", tmp[3], 0.25 * ee, 0.25 * ee - tmp[3]);
		printf("d var var : numeric2 %.16f  true %.16f  err %.16f\n", mm.coofs[2], 0.25 * ee, 0.25 * ee - mm.coofs[2]);

		printf("d var mu  : numericx %.16f  true %.16f  err %.16f\n", tmp[4], 0.5 * ee, 0.5 * ee - tmp[4]);

		printf("\n");
		double xx = log(y);

		for (int i = 0; i < 100; i++) {
			double g = pprec * (pmean - xx) + y - exp(xx);
			double h = pprec + exp(xx);

			xx += g / h;
			printf("iter %d g %.12f h %.12f xx %.12f -log(h) %.12f\n", i, g, h, xx, -log(h));
			if (ABS(g) < 1e-8)
				break;
		}
		printf("\n");

		/*
		 * GMRFLib_ai_vb_fit_gaussian(0, NULL, NULL, NULL, NULL, 0, 1.0, loglikelihood_testit1, (void *) &y, NULL, pmean, 1.0 /
		 * sqrt(pprec)); printf("\n"); P(pmean); P(pprec); P(y); P(-log(pprec + 1.0)); P((pmean * pprec + y * 1.0) / (pprec + 1.0));
		 * GMRFLib_ai_vb_fit_gaussian(0, NULL, NULL, NULL, NULL, 0, 1.0, loglikelihood_testit2, (void *) &y, NULL, pmean, 1.0 /
		 * sqrt(pprec)); 
		 */
	}
		break;

	case 130:
	{
		double inf = INFINITY;
		double ninf = -INFINITY;

		P(ISINF(inf));
		P(ISINF(-inf));
		P(ISINF(ninf));
		P(ISINF(-ninf));
	}
		break;

	case 131:
	{
		const int n = 5;
		double y[] = { 1, 2, 3, 4, 5 };
		double a[] = { 0, 1, 0, 0, 2, 3, 0, 0, 4, 0, 5, 0 };
		int ia[] = { 1, 4, 5, 8, 10 };
		int iainv[] = { 1, 4, 5, 8, 10 };

		const int m = sizeof(a) / sizeof(double);
		double yy[n], aa[m];

		for (int i = 0; i < n; i++) {
			iainv[ia[i]] = i;
		}

		GMRFLib_pack(n, a, ia, iainv, yy);
		for (int i = 0; i < n; i++) {
			printf("pack: i %d y %g yy %g\n", i, y[i], yy[i]);
		}
		printf("\n");
		GMRFLib_unpack(n, y, aa, ia);
		for (int i = 0; i < n; i++) {
			int j = ia[i];

			printf("unpack: i %d j %d a %g aa %g\n", i, j, a[j], aa[j]);
		}
	}
		break;

	case 132:
	{
		for (double x = -30.0; x < 30.0; x += 1.0) {
			printf("x = %f log(p) %.12f log_p %.12f log(1-p) %.12f log_1-p %.12f\n",
			       x,
			       log1p(-exp(-exp(x))),
			       link_log_invcloglog(x), log(1.0 - map_invcloglog(x, MAP_FORWARD, NULL)), link_log_1m_invcloglog(x));
		}
	}
		break;

	case 133:
	{
		for (double x = -30.0; x < 30.0; x += 1.0) {
			printf("x = %f log(p) %.12f log_p %.12f log(1-p) %.12f log_1-p %.12f\n",
			       x,
			       log(map_invccloglog(x, MAP_FORWARD, NULL)),
			       link_log_invccloglog(x), log(1.0 - map_invccloglog(x, MAP_FORWARD, NULL)), link_log_1m_invccloglog(x));
		}
	}
		break;

	case 134:
	{
		int N = atoi(args[0]);
		int M = atoi(args[1]);

		int *iy = Calloc(N, int);
		int *iyy = Calloc(N, int);
		double *y = Calloc(N, double);
		double *yy = Calloc(N, double);

		for (int j = 0; j < N; j++) {
			iy[j] = iyy[j] = IMAX(0, (int) 1.0 / (1.0E-6 + 0.01 * GMRFLib_uniform()));
			y[j] = yy[j] = GMRFLib_uniform();
		}
		QSORT_FUN(iy, N, sizeof(int), GMRFLib_icmp);
		QSORT_FUN(y, N, sizeof(double), GMRFLib_dcmp);

		double tref[4] = { 0.0 };
		for (int n = 4; n < N; n += 4) {
			int res = 0;

			tref[0] -= GMRFLib_timer();
			for (int i = 0; i < M; i++) {
				res += GMRFLib_is_sorted_iinc(n, iy);
			}
			tref[0] += GMRFLib_timer();
			Assert(res == M);

			res = 0;
			tref[1] -= GMRFLib_timer();
			for (int i = 0; i < M; i++) {
				res += GMRFLib_is_sorted_iinc_plain(n, iy);
			}
			tref[1] += GMRFLib_timer();
			Assert(res == M);

			res = 0;
			tref[2] -= GMRFLib_timer();
			for (int i = 0; i < M; i++) {
				res += GMRFLib_is_sorted_dinc(n, y);
			}
			tref[2] += GMRFLib_timer();
			Assert(res == M);

			res = 0;
			tref[3] -= GMRFLib_timer();
			for (int i = 0; i < M; i++) {
				res += GMRFLib_is_sorted_dinc_plain(n, y);
			}
			tref[3] += GMRFLib_timer();
			Assert(res == M);

			double ispeedup = tref[0] / tref[1];
			double dspeedup = tref[2] / tref[3];

			printf("Ratio new/plain n = %1d  int %.3f double %.3f\n", n, ispeedup, dspeedup);
		}
	}
		break;

	case 135:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		int *iy1 = Calloc(n, int);
		int *iy2 = Calloc(n, int);
		int *iy3 = Calloc(n, int);
		int *iy4 = Calloc(n, int);
		double *y1 = Calloc(n, double);
		double *y2 = Calloc(n, double);
		double *y3 = Calloc(n, double);
		double *y4 = Calloc(n, double);

		double tref[4] = { 0.0 };
		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				iy1[j] = iy2[j] = iy3[j] = iy4[j] = IMAX(0, (int) 1.0 / (1.0E-6 + 0.01 * GMRFLib_uniform()));
				y1[j] = y2[j] = y3[j] = y4[j] = GMRFLib_uniform();
			}
			tref[0] -= GMRFLib_timer();
			GMRFLib_qsort2(iy1, n, sizeof(int), iy2, sizeof(int), GMRFLib_icmp);
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			my_sort2_ii(iy3, iy4, n);
			tref[1] += GMRFLib_timer();

			tref[2] -= GMRFLib_timer();
			GMRFLib_qsort2(y1, n, sizeof(double), y2, sizeof(double), GMRFLib_dcmp);
			tref[2] += GMRFLib_timer();

			tref[3] -= GMRFLib_timer();
			my_sort2_dd(y3, y4, n);
			tref[3] += GMRFLib_timer();

			Assert(1 == GMRFLib_is_sorted_iinc(n, iy1));
			Assert(1 == GMRFLib_is_sorted_iinc(n, iy2));
			Assert(1 == GMRFLib_is_sorted_iinc(n, iy3));
			Assert(1 == GMRFLib_is_sorted_iinc(n, iy4));
			Assert(1 == GMRFLib_is_sorted_dinc(n, y1));
			Assert(1 == GMRFLib_is_sorted_dinc(n, y2));
			Assert(1 == GMRFLib_is_sorted_dinc(n, y3));
			Assert(1 == GMRFLib_is_sorted_dinc(n, y4));
		}
		printf("ii qsort2=%.4f sort2=%.4f dd qsorts=%.4f sort2=%.4f\n", tref[0], tref[1], tref[2], tref[3]);
	}
		break;

	case 136:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double *y1 = Calloc(n, double);
		double *y2 = Calloc(n, double);

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				y1[j] = y2[j] = GMRFLib_uniform();
			}
			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y2[j] = map_probability(y1[j], MAP_FORWARD, NULL);
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y2[j] = map_probability_forward(y1[j], MAP_FORWARD, NULL);
			}
			tref[1] += GMRFLib_timer();
		}
		printf("ii plain=%.4f forward=%.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 137:
	{
		int n = atoi(args[0]);
		double tref[3] = { 0.0 };
		tref[2] -= GMRFLib_timer();
		for (int i = 0; i < n; i++) {
			tref[0] -= GMRFLib_timer();
			tref[0] += GMRFLib_timer();
			tref[1] -= omp_get_wtime();
			tref[1] += omp_get_wtime();
		}
		tref[2] += GMRFLib_timer();
		printf("timer=%.4g wtime=%.4g\n", tref[0] / tref[2], tref[1] / tref[2]);
	}
		break;

	case 138:
	{
		int n = atoi(args[0]);

		Assert(n > 0);
		double *x = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			printf("x[%d]:  via adress %d\n", i, (int) ((x + i) - x));
		}
		int *ix = (int *) x;

		for (int i = 0; i < n; i++) {
			printf("x[%d]:  via adress %d\n", i, (int) ((ix + i) - ix));
		}
	}
		break;

	case 139:
	{
		int n = atoi(args[0]);

		Assert(n > 0);
		double *x = Calloc(n, double);

		x[n - 1] = 1;
		int nz_true = 0;
		double tref[2] = { 0.0 };
		tref[0] -= GMRFLib_timer();
		int nz = 0;

		for (int i = 0; i < n; i++) {
			nz += GMRFLib_is_zero(x, n);
		}
		tref[0] += GMRFLib_timer();
		Assert(nz == nz_true);
		nz = 0;
		tref[1] -= GMRFLib_timer();
		for (int k = 0; k < n; k++) {
			int iszero = 1;

			for (int i = 0; i < n; i++) {
				if (ISNONZERO(x[i])) {
					iszero = 0;
					break;
				}
			}
			nz += iszero;
		}
		tref[1] += GMRFLib_timer();
		Assert(nz == nz_true);
		P(tref[0] / (tref[0] + tref[1]));
		P(tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 140:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		Assert(n > 0);
		double *A = Calloc(ISQR(n), double);
		double *b = Calloc(n, double);
		double *x = Calloc(n, double);

		for (int i = 0; i < ISQR(n); i++)
			A[i] = GMRFLib_uniform();
		for (int i = 0; i < n; i++)
			x[i] = GMRFLib_uniform();

		int ione = 1;
		double done = 1.0, beta = 0;
		double tref[2] = { 0.0 };
		for (int k = 0; k < m; k++) {
			tref[0] -= GMRFLib_timer();
			dgemv_("N", &n, &n, &done, A, &n, x, &ione, &beta, b, &ione, F_ONE);
			tref[0] += GMRFLib_timer();
			tref[1] -= GMRFLib_timer();
			dgemv_("T", &n, &n, &done, A, &n, x, &ione, &beta, b, &ione, F_ONE);
			tref[1] += GMRFLib_timer();
		}
		P(tref[0] / (tref[0] + tref[1]));
		P(tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 141:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		Assert(n > 0);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		for (int i = 0; i < n + 1; i++) {
			x[i] = GMRFLib_uniform();
			y[i] = GMRFLib_uniform();
		}

		double tref[4] = { 0.0 };
		double ssum = 0.0;

		for (int k = 0; k < m; k++) {
			double sum = 0.0;

			tref[0] -= GMRFLib_timer();
#       pragma omp simd reduction(+: sum)
			for (int i = 0; i < n; i++) {
				sum += x[i] * y[i];
			}
			tref[0] += GMRFLib_timer();
			ssum += sum / n;

			sum = 0.0;
			tref[1] -= GMRFLib_timer();
#       pragma omp simd reduction(+: sum)
			for (int i = 0; i < n; i++) {
				sum = fma(x[i], y[i], sum);
			}
			tref[1] += GMRFLib_timer();
			ssum -= sum / n;

			tref[2] -= GMRFLib_timer();
			sum = GMRFLib_ddot(n, x, y);
			tref[2] += GMRFLib_timer();
			ssum += sum / n;

			tref[3] -= GMRFLib_timer();
			sum = GMRFLib_ddot(n, x + 1, y);
			tref[3] += GMRFLib_timer();
			ssum -= sum / n;
		}
		P(ssum);
		double dd = 1.0 / GMRFLib_dsum(4, tref);

		printf("A %.4g B %.4g C %.4g D %.4g\n", tref[0] * dd, tref[1] * dd, tref[2] * dd, tref[3] * dd);
	}
		break;

	case 142:
	{
		lt_dlhandle handle;
		double (*fun)(double);
		const char *error;

		lt_dlinit();
		handle = lt_dlopen("./libfun.so");
		if (!handle) {
			fprintf(stderr, "%s [try to open ./libfun.so]\n", lt_dlerror());
			exit(1);
		}
		lt_dlerror();				       /* Clear any existing error */

		fun = (double (*)(double)) (intptr_t) lt_dlsym(handle, "fun");
		if ((error = lt_dlerror()) != NULL) {
			fprintf(stderr, "%s\n", error);
			exit(1);
		}

		double sum = 0.0;

#       pragma omp parallel for reduction(+: sum)
		for (int i = 0; i < 100; i++) {
			printf("call fun(0) in thread.num %d\n", omp_get_thread_num());
			sum += fun(0.0);
		}
		P(sum);
		lt_dlclose(handle);
	}
		break;

	case 143:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		Assert(n > 0);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		for (int i = 0; i < n + 1; i++) {
			x[i] = 10.0 * GMRFLib_uniform();
		}

		double tref[2] = { 0.0 };
		for (int k = 0; k < m; k++) {
			double power = 1.0 + 2.0 * GMRFLib_uniform();

			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = pow(x[i], power);
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_powx(n, x, power, y);
			tref[1] += GMRFLib_timer();
		}
		double dd = 1.0 / GMRFLib_dsum(2, tref);

		printf("simd %.4g mkl %.4g\n", tref[0] * dd, tref[1] * dd);
	}
		break;

	case 144:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		Assert(n > 0);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		for (int i = 0; i < n + 1; i++) {
			x[i] = 10.0 * GMRFLib_uniform();
		}

		double tref[2] = { 0.0 };
		for (int k = 0; k < m; k++) {
			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = lgamma(x[i]);
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = log(x[i]);
			}
			tref[1] += GMRFLib_timer();
		}
		double dd = 1.0 / GMRFLib_dsum(2, tref);

		printf("lgamma %.4g log %.4g\n", tref[0] * dd, tref[1] * dd);
	}
		break;

	case 145:
	{
		int n = atoi(args[0]);

		Assert(n > 0);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);
		double *yy = Calloc(n + 1, double);

		for (int i = 0; i < n + 1; i++) {
			x[i] = GMRFLib_uniform();
		}

		GMRFLib_exp(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = exp(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _exp %.12f exp %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log %.12f log %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log1p(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log1p(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log1p %.12f log1p %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		printf("\n\n");
		int sign = -1;

		for (int i = 0; i < n + 1; i++) {
			sign *= (-1);
			x[i] = sign * INFINITY;
		}

		GMRFLib_exp(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = exp(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _exp %.12f exp %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log %.12f log %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log1p(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log1p(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log1p %.12f log1p %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		printf("\n\n");
		for (int i = 0; i < n + 1; i++) {
			x[i] = NAN;
		}

		GMRFLib_exp(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = exp(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _exp %.12f exp %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log %.12f log %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log1p(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log1p(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log1p %.12f log1p %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		printf("\n\n");
		for (int i = 0; i < n + 1; i++) {
			sign *= (-1);
			x[i] = sign * DBL_MAX;
		}

		GMRFLib_exp(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = exp(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _exp %.12f exp %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log %.12f log %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}

		GMRFLib_log1p(n, x, y);
		for (int i = 0; i < n; i++) {
			yy[i] = log1p(x[i]);
		}
		for (int i = 0; i < n; i++) {
			printf("x %.12f _log1p %.12f log1p %.12f diff %.12f\n", x[i], y[i], yy[i], y[i] - yy[i]);
		}
	}
		break;

	case 146:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		int mkl = (nargs >= 3 ? atoi(args[2]) : 1);

		Assert(n > 0);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

#       if !defined(INLA_WITH_MKL)
		mkl = 0;
#       endif

		P(n);
		P(m);
		P(mkl);

		for (int i = 0; i < n + 1; i++) {
			x[i] = GMRFLib_uniform();
		}

		double tref[2];

		tref[0] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
			GMRFLib_exp(n, x, y);
		}
		tref[0] += GMRFLib_timer();
		tref[1] = -GMRFLib_timer();
		if (mkl) {
#       if defined(INLA_WITH_MKL)
			for (int j = 0; j < m; j++) {
				vdExp(n, x, y);
			}
#       endif
		} else {
			for (int j = 0; j < m; j++) {
				for (int i = 0; i < n; i++) {
					y[i] = exp(x[i]);
				}
			}
		}
		tref[1] += GMRFLib_timer();
		if (mkl) {
			printf("exp MKL %.4f  SIMD/ACCEL %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
		} else {
			printf("exp PLAIN %.4f  SIMD/ACCEL %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
		}

		tref[0] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
			GMRFLib_log(n, x, y);
		}
		tref[0] += GMRFLib_timer();
		tref[1] = -GMRFLib_timer();
		if (mkl) {
#       if defined(INLA_WITH_MKL)
			for (int j = 0; j < m; j++) {
				vdLn(n, x, y);
			}
#       endif
		} else {
			for (int j = 0; j < m; j++) {
				for (int i = 0; i < n; i++) {
					y[i] = log(x[i]);
				}
			}
		}
		tref[1] += GMRFLib_timer();
		if (mkl) {
			printf("log MKL %.4f  SIMD/ACCEL %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
		} else {
			printf("log PLAIN %.4f  SIMD/ACCEL %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
		}

		tref[0] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
			GMRFLib_log1p(n, x, y);
		}
		tref[0] += GMRFLib_timer();
		tref[1] = -GMRFLib_timer();
		if (mkl) {
#       if defined(INLA_WITH_MKL)
			for (int j = 0; j < m; j++) {
				vdLog1p(n, x, y);
			}
#       endif
		} else {
			for (int j = 0; j < m; j++) {
				for (int i = 0; i < n; i++) {
					y[i] = log1p(x[i]);
				}
			}
		}
		tref[1] += GMRFLib_timer();
		if (mkl) {
			printf("log1p MKL %.4f  SIMD/ACCEL %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
		} else {
			printf("log1p PLAIN %.4f  SIMD/ACCEL %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
		}
	}
		break;

	case 147:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		Assert(n > 0);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		for (int i = 0; i < n + 1; i++) {
			x[i] = GMRFLib_uniform();
		}

		double tref[2];

		tref[0] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
			GMRFLib_exp(n, x, y);
		}
		tref[0] += GMRFLib_timer();
		tref[1] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = exp(x[i]);
			}
		}
		tref[1] += GMRFLib_timer();
		printf("exp PLAIN %.4f _exp %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));

		tref[0] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
			GMRFLib_log(n, x, y);
		}
		tref[0] += GMRFLib_timer();
		tref[1] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = log(x[i]);
			}
		}
		tref[1] += GMRFLib_timer();
		printf("log PLAIN %.4f  _log %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));

		tref[0] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
			GMRFLib_log1p(n, x, y);
		}
		tref[0] += GMRFLib_timer();
		tref[1] = -GMRFLib_timer();
		for (int j = 0; j < m; j++) {
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = log1p(x[i]);
			}
		}
		tref[1] += GMRFLib_timer();
		printf("log1p PLAIN %.4f  _log1p %.4f\n", tref[1] / (tref[0] + tref[1]), tref[0] / (tref[0] + tref[1]));
	}
		break;

	case 148:
	{
		double dx = 0.0001;
		double xmin = -20.0;
		double xmax = 20.0;
		double sum, x, param[3];
		double lambda = 1;

		sum = 0.0;
		param[0] = lambda;
		param[1] = -0.35;
		param[2] = 0.45;

		for (x = xmin; x <= xmax; x += dx) {
			sum += exp(priorfunc_pc_egptail(&x, param));
		}
		printf("lambda[%g] interval[%g, %g] integral[%.8g]\n", param[0], param[1], param[2], sum * dx);

		sum = 0.0;
		param[0] = lambda;
		param[1] = 0.1;
		param[2] = 0.5;
		for (x = xmin; x <= xmax; x += dx) {
			sum += exp(priorfunc_pc_egptail(&x, param));
		}
		printf("lambda[%g] interval[%g, %g] integral[%.8g]\n", param[0], param[1], param[2], sum * dx);

		sum = 0.0;
		param[0] = lambda;
		param[1] = -0.5;
		param[2] = 0.1;
		for (x = xmin; x <= xmax; x += dx) {
			sum += exp(priorfunc_pc_egptail(&x, param));
		}
		printf("lambda[%g] interval[%g, %g] integral[%.8g]\n", param[0], param[1], param[2], sum * dx);
	}
		break;

	case 149:
	{
		for (double x = -1.71; x < -1.5; x += 0.0001) {

			GMRFLib_intern_flag = 0;
			double lf_new;

			loglikelihood_egp(0, NULL, &lf_new, &x, 1, 0, NULL, NULL, NULL);

			GMRFLib_intern_flag = 1;
			double lf;

			loglikelihood_egp(0, NULL, &lf, &x, 1, 0, NULL, NULL, NULL);

			printf("x lf lf_new %.12g %.12g %.12g\n", x, lf, lf_new);
		}
	}
		break;

	case 150:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		double *xx = Calloc(n, double);
		int *ixx = Calloc(n, int);

		P(n);
		P(m);

		double tref1 = 0.0, tref2 = 0.0;

		for (int k = 0; k < m; k++) {
			for (int i = 0; i < n; i++) {
				xx[i] = GMRFLib_uniform();
			}
			tref1 -= GMRFLib_timer();
			double xm = xx[0];

			for (int i = 1; i < n; i++) {
				if (xx[i] < xm) {
					xm = xx[i];
				}
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			double xxm = GMRFLib_min_value(xx, n, NULL);

			tref2 += GMRFLib_timer();
			Assert(xm == xxm);
		}
		printf("DBL MAX plain %.3f opt %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));

		tref1 = 0.0;
		tref2 = 0.0;
		for (int k = 0; k < m; k++) {
			for (int i = 0; i < n; i++) {
				xx[i] = GMRFLib_uniform();
			}
			tref1 -= GMRFLib_timer();
			double xm = xx[0];

			for (int i = 1; i < n; i++) {
				if (xx[i] > xm) {
					xm = xx[i];
				}
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			double xxm = GMRFLib_max_value(xx, n, NULL);

			tref2 += GMRFLib_timer();
			Assert(xm == xxm);
		}
		printf("DBL MIN plain %.3f opt %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));

		tref1 = 0.0;
		tref2 = 0.0;
		for (int k = 0; k < m; k++) {
			for (int i = 0; i < n; i++) {
				ixx[i] = (int) (INT_MAX * GMRFLib_uniform());
			}
			tref1 -= GMRFLib_timer();
			int xm = ixx[0];

			for (int i = 1; i < n; i++) {
				if (ixx[i] < xm) {
					xm = ixx[i];
				}
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			int xxm = GMRFLib_imin_value(ixx, n, NULL);

			tref2 += GMRFLib_timer();
			Assert(xm == xxm);
		}
		printf("INT MAX int plain %.3f opt %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));

		tref1 = 0.0;
		tref2 = 0.0;
		for (int k = 0; k < m; k++) {
			for (int i = 0; i < n; i++) {
				ixx[i] = (int) (INT_MAX * GMRFLib_uniform());
			}
			tref1 -= GMRFLib_timer();
			int xm = ixx[0];

			for (int i = 1; i < n; i++) {
				if (ixx[i] > xm) {
					xm = ixx[i];
				}
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			int xxm = GMRFLib_imax_value(ixx, n, NULL);

			tref2 += GMRFLib_timer();
			Assert(xm == xxm);
		}
		printf("INT MIN plain %.3f opt %.3f (%.3f, %.3f)\n", tref1, tref2, tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
	}
		break;

	case 151:
	{
		double aa, bb, cc, dd;

		for (int stencil = 3; stencil <= 7; stencil += 2) {
			GMRFLib_2order_approx(0, 0, &aa, &bb, &cc, &dd, 1.0, 0.0, 0, NULL, loglikelihood_testit3, NULL, NULL, &stencil, NULL);
			printf("stencil %d err0[%.16g] err1[%.16g] err2[%.16g] err3[%.16g]\n", stencil, aa - 1.0, bb - 1.0, cc + 1.0, dd - 1.0);
		}
	}
		break;

	case 152:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		double *xx = Calloc(n, double);
		double *xx2 = Calloc(n, double);

		P(n);
		P(m);

		double tref1 = 0.0, tref2 = 0.0;

		for (int i = 0; i < n; i++) {
			xx[i] = GMRFLib_uniform();
		}
		for (int k = 0; k < m; k++) {
			tref1 -= GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				xx2[i] = xx[i] * xx[i];
			}
			tref1 += GMRFLib_timer();
			tref2 -= GMRFLib_timer();
			GMRFLib_sqr(n, xx, xx2);
			tref2 += GMRFLib_timer();
		}
		printf("plain %.4g mkl %.4g\n", tref1 / (tref1 + tref2), tref2 / (tref1 + tref2));
	}
		break;

	case 153:
	{
		double mi = 0.33, mj = 0.44, Sii = 0.55, Sij = 0.66, Sjj = 0.88;
		int ord = 5;

		for (int i = 1; i <= 2 * ord; i++) {
			printf("E(x^%1d) =  %.12f\n", i, GMRFLib_noncentral_moment(i, 0, mi, 0.0, Sii, 0.0, 0.0));
		}

		for (int i = 1; i <= ord; i++) {
			for (int j = 1; j <= ord; j++) {
				printf("E(x^%1d * y^%1d) =  %.12f\n", i, j, GMRFLib_noncentral_moment(i, j, mi, mj, Sii, Sij, Sjj));
			}
		}

		mi = mj = 0.0;
		for (int i = 1; i <= 2 * ord; i++) {
			printf("DIFF E(x^%1d) =  %.12f\n", i,
			       GMRFLib_noncentral_moment(i, 0, mi, 0.0, Sii, 0.0, 0.0) - GMRFLib_central_moment(i, 0, Sii, 0.0, 0.0));
		}

		for (int i = 1; i <= ord; i++) {
			for (int j = 1; j <= ord; j++) {
				printf("DIFF E(x^%1d * y^%1d) =  %.12f\n", i, j,
				       GMRFLib_noncentral_moment(i, j, mi, mj, Sii, Sij, Sjj) - GMRFLib_central_moment(i, j, Sii, Sij, Sjj));
			}
		}
	}
		break;

	case 154:
	{
		double skew = 0.54;
		double *cx = GMRFLib_sn_g_get_coof(skew, NULL);

		P(skew);
		P(GMRFLib_sn_g_eval(-1, cx));
		P(GMRFLib_sn_g_eval_deriv(-1, cx));
		P(GMRFLib_sn_g_eval(0, cx));
		P(GMRFLib_sn_g_eval_deriv(0, cx));
		P(GMRFLib_sn_g_eval(1, cx));
		P(GMRFLib_sn_g_eval_deriv(1, cx));

		skew = -skew;
		GMRFLib_sn_g_get_coof(skew, cx);

		printf("\n");
		P(skew);
		P(GMRFLib_sn_g_eval(-1, cx));
		P(GMRFLib_sn_g_eval_deriv(-1, cx));
		P(GMRFLib_sn_g_eval(0, cx));
		P(GMRFLib_sn_g_eval_deriv(0, cx));
		P(GMRFLib_sn_g_eval(1, cx));
		P(GMRFLib_sn_g_eval_deriv(1, cx));
	}
		break;

	case 155:
	{
		double skew = atof(args[0]);

		P(skew);

		double *cx = GMRFLib_sn_g_get_coof(skew, NULL);
		double *icx = GMRFLib_sn_ginv_get_coof(skew, NULL);

		for (double x = -6; x <= 6; x += 0.01) {
			double zx = GMRFLib_sn_g_eval(x, cx);
			double izx = GMRFLib_sn_g_eval(x, icx);
			double zz = GMRFLib_sn_g_eval(zx, icx);

			printf("XX %f %f %f %f\n", x, zx, izx, zz);
			printf("YY %f %f %f\n", x, zx, izx);
		}
	}
		break;

	case 156:
	{
		double xi = atof(args[0]);
		double intercept = atof(args[1]);

		link_gev_test(xi, intercept);
	}
		break;

	case 157:
	{
#       if defined(INLA_WITH_NUMA) && defined(__linux__)
		Pint(numa_available());
		Pint(numa_max_possible_node());
		Pint(numa_num_possible_nodes());
		Pint(numa_max_node());
		Pint(numa_num_configured_nodes());
		Pint(numa_num_configured_cpus());
		Pint(numa_num_task_cpus());
		Pint(numa_num_task_nodes());
#              pragma omp parallel for
		for (int i = 0; i < GMRFLib_MAX_THREADS(); i++) {
			int c = -1, n = -1;

			GMRFLib_numa_get(&c, &n);
#              pragma omp critical (Name_bbc039e6c082e74f76e14604b3457c14112f1e69)
			printf("thread %1d belongs to cpu %d at numa %d\n", omp_get_thread_num(), c, n);
		}
#       else
		printf("\n\tNUMA support is not included in this build.\n");
#       endif
	}
		break;

	case 158:
	{
		double xi = atof(args[0]);
		double intercept = atof(args[1]);

		link_gev_test(xi, intercept);
	}
		break;

	case 159:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		int *ix = Calloc(n, int);

		double tref = 0.0;
		double tref2 = 0.0;

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				ix[j] = (int) ((2 * n) * GMRFLib_uniform());
			}

			tref -= GMRFLib_timer();
			my_insertionSort_i(ix, n);
			tref += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (ix[j] < ix[j - 1]);
			}
			Assert(errors == 0);

			tref2 -= GMRFLib_timer();
			QSORT_FUN(ix, (size_t) n, sizeof(int), GMRFLib_icmp);
			tref2 += GMRFLib_timer();

		}

		printf("integer insertsort %.4f  QSORT %.4f\n", tref / (tref + tref2), tref2 / (tref + tref2));

		double *x = Calloc(n, double);

		tref = 0.0;
		tref2 = 0.0;
		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				x[j] = GMRFLib_uniform();
			}

			tref -= GMRFLib_timer();
			my_insertionSort_d(x, n);
			tref += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (x[j] < x[j - 1]);
			}
			Assert(errors == 0);

			tref2 -= GMRFLib_timer();
			QSORT_FUN(x, (size_t) n, sizeof(int), GMRFLib_dcmp);
			tref2 += GMRFLib_timer();

		}

		printf("double insertsort %.4f  QSORT %.4f\n", tref / (tref + tref2), tref2 / (tref + tref2));
	}
		break;

	case 160:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		int *ix = Calloc(n, int);
		double *x = Calloc(n, double);

		double tref = 0.0;

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				ix[j] = (int) (GMRFLib_uniform() * INT_MAX);
				x[j] = GMRFLib_uniform();
			}

			tref -= GMRFLib_timer();
			my_sort2_id(ix, x, n);
			tref += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (ix[j] < ix[j - 1]);
			}
			Assert(errors == 0);
		}

		double tref2 = 0.0;
		double *work = Calloc(2 * n, double);

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				ix[j] = (int) (GMRFLib_uniform() * INT_MAX);
				x[j] = GMRFLib_uniform();
			}

			tref2 -= GMRFLib_timer();
			my_sort2_id_work(ix, x, n, (double *) work);
			tref2 += GMRFLib_timer();

			int errors = 0;

			for (int j = 1; j < n; j++) {
				errors += (ix[j] < ix[j - 1]);
			}
			Assert(errors == 0);
		}

		printf("sort2 %g sort2_work %g\n", tref / (tref + tref2), tref2 / (tref + tref2));
	}
		break;

	case 161:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		if (m <= 0)
			m = n;
		P(n);
		P(m);

		double tref[2] = { 0, 0 };
		double dummy = 0.0;

		for (int i = 0; i < n; i++) {

			tref[0] -= GMRFLib_timer();
			double *x = Malloc(m, double);

			if (1) {
				x[0] = x[m - 1] = 1;
			} else {
#       pragma omp simd
				for (int j = 0; j < m; j++) {
					x[j] = j;
				}
			}
			dummy += x[0] + x[m - 1];
			Free(x);
			tref[0] += GMRFLib_timer();
			tref[1] -= GMRFLib_timer();
			double *xx = Calloc(m, double);

			if (1) {
				xx[0] = xx[m - 1] = 1;
			} else {
#       pragma omp simd
				for (int j = 0; j < m; j++) {
					xx[j] = j;
				}
			}
			dummy += xx[0] + xx[m - 1];
			Free(xx);
			tref[1] += GMRFLib_timer();
		}
		P(dummy);
		printf("malloc %g calloc %g\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 162:
	{
		double y = atof(args[0]);

		P(y);

		for (double a = -1.00001; a <= 1.0; a += 0.0001) {
			printf("a %.12f expr %.12f series %.12f\n", a, dgompertz_helper(y, a), (exp(a * y) - 1.0) / a);
		}
	}
		break;

	case 163:
	{
		/*
		 * > besselI(x = seq(0.5,2.0,by=0.1), nu = 0, expon.scaled = TRUE)
		 * 
		 * 0.6450352704 0.5993272031 0.5593055265 0.5241489419 0.4931629661 0.4657596076 0.4414403775 0.4197820789 0.4004249127
		 * 0.3830625154 0.3674336091 0.3533149977 0.3405156880 0.3288719497 0.3182431629 0.3085083226 
		 */
		for (double x = 0.5; x <= 2.0; x += 0.1) {
			printf("x %.12f besselI(kappa,nu = 0,expon.scaled = TRUE) %.12f %.12f\n", x,
			       gsl_sf_bessel_I0_scaled(x), MATHLIB_FUN(bessel_i) (x, 0.0, 2.0));
		}
	}
		break;

	case 164:
	{

		for (double x = 1.0;; x *= 10.0) {
			printf("x %.12f log(besselI) = %.12f\n", x, log(gsl_sf_bessel_I0_scaled(x)));
		}
	}
		break;

	case 165:
	{
		/*
		 * > log(besselI(c(1,6),nu=0))
		 * 
		 * 0.23591435850717853984 4.20818512507597741745
		 * 
		 * > log(besselI(c(1,6),nu=1))
		 * 
		 * -0.57064798749083123219 4.11646373265194398527
		 * 
		 * > log(besselI(c(1,6),nu=2))
		 * 
		 * -1.9969574859357672736 3.8456074109918989556 
		 */

		for (double x = 1.0; x <= 10; x += 5.0) {
			printf("x %.12f log(besselI0) = %.12f\n", x, log(gsl_sf_bessel_In_scaled(0, x)) + x);
			printf("x %.12f log(besselI1) = %.12f\n", x, log(gsl_sf_bessel_In_scaled(1, x)) + x);
			printf("x %.12f log(besselI2) = %.12f\n", x, log(gsl_sf_bessel_In_scaled(2, x)) + x);
		}
	}
		break;

	case 166:
		break;

	case 167:
		break;

	case 168:
		break;

	case 169:
		break;

	case 170:
	{
		printf("n.times n.rhs graph.name\n");
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		char *graph_name = args[2];
		GMRFLib_graph_tp *graph = NULL;

		GMRFLib_graph_read(&graph, graph_name);
		int N = graph->n;

		P(N);
		P(GMRFLib_opt_solve);

		GMRFLib_problem_tp *problem = NULL;
		int thread_id = 0;
		GMRFLib_smtp_tp smtp = GMRFLib_smtp = GMRFLib_SMTP_TAUCS;

		GMRFLib_openmp_implement_strategy(GMRFLib_OPENMP_PLACES_DEFAULT, NULL, &smtp);

		GMRFLib_init_problem(thread_id, &problem, NULL, NULL, NULL, NULL, graph, testit_Qfunc, (void *) graph, NULL, NULL,
				     (GMRFLib_smtp_tp *) & smtp);

		double *x = Malloc(N * m, double);
		double *b = Malloc(N * m, double);
		double *sol0 = Malloc(N * m, double);
		double *sol1 = Malloc(N * m, double);

#       if 0
		double *sol2 = Malloc(N * m, double);
		double *sol3 = Malloc(N * m, double);
#       endif
		double *w = Malloc(N * m, double);

		for (int i = 0; i < N * m; i++) {
			b[i] = GMRFLib_uniform() - 0.5;
		}
		Memcpy(x, b, N * m * sizeof(double));

		double tref[4] = { 0 };
		tref[0] = -GMRFLib_timer();
		for (int iter = 0; iter < n; iter++) {
#       pragma omp parallel for num_threads(GMRFLib_openmp->max_threads_outer)
			for (int i = 0; i < m; i++) {
				int offset = i * graph->n;

				GMRFLib_solve_llt_sparse_matrix_TAUCS(x + offset,
								      (&((*problem).sub_sm_fact))->TAUCS_L,
								      (&((*problem).sub_sm_fact))->TAUCS_LL,
								      graph, (&((*problem).sub_sm_fact))->remap, w + offset);
			}
		}
		tref[0] += GMRFLib_timer();

		Memcpy(sol0, x, N * m * sizeof(double));
		Memcpy(x, b, N * m * sizeof(double));

		tref[1] = -GMRFLib_timer();
		for (int iter = 0; iter < n; iter++) {
			GMRFLib_solve_llt_sparse_matrix(x, m, &((*problem).sub_sm_fact), graph, problem, NULL);
		}
		tref[1] += GMRFLib_timer();

		Memcpy(sol1, x, N * m * sizeof(double));
		Memcpy(x, b, N * m * sizeof(double));

		GMRFLib_free_problem(problem);
		problem = NULL;

#       if 0
		smtp = GMRFLib_smtp = GMRFLib_SMTP_STILES;
		GMRFLib_openmp_implement_strategy(GMRFLib_OPENMP_PLACES_DEFAULT, NULL, &smtp);
		GMRFLib_ptr_tp *ptr = NULL;

		GMRFLib_ptr_add(&ptr, graph);
		GMRFLib_idx_tp *iptr = NULL;

		GMRFLib_idx_add(&iptr, m);
		GMRFLib_stiles_setup_tp setup = { ptr, iptr };
		GMRFLib_stiles_setup(&setup);

#              pragma omp parallel for num_threads(1)
		for (int iter = 0; iter < 1; iter++) {
			GMRFLib_stiles_idx_tp stiles_idx = { 0, 0, 0 };
			GMRFLib_stiles_set_idx(&stiles_idx, 1);
			GMRFLib_stiles_bind(&stiles_idx);
			GMRFLib_init_problem(thread_id, &problem, NULL, NULL, NULL, NULL, graph, testit_Qfunc, (void *) graph,
					     NULL, &stiles_idx, (GMRFLib_smtp_tp *) & smtp);
			GMRFLib_stiles_unbind(&stiles_idx);
		}
		GMRFLib_stiles_print(stdout);

		tref[2] = -GMRFLib_timer();
#              pragma omp parallel for num_threads(1)
		for (int iter = 0; iter < n; iter++) {
			GMRFLib_stiles_idx_tp stiles_idx = { 0, 0, 0 };
			GMRFLib_stiles_set_idx(&stiles_idx, 1);

			for (int i = 0; i < m; i++) {
				int offset = i * graph->n;

				GMRFLib_stiles_solve_LLT(&stiles_idx, x + offset);
			}
		}
		tref[2] += GMRFLib_timer();
		Memcpy(sol2, x, N * m * sizeof(double));
		Memcpy(x, b, N * m * sizeof(double));

		tref[3] = -GMRFLib_timer();
#              pragma omp parallel for num_threads(1)
		for (int iter = 0; iter < n; iter++) {
			GMRFLib_stiles_idx_tp stiles_idx = { 0, 0, 0 };
			GMRFLib_stiles_set_idx(&stiles_idx, m);
			GMRFLib_stiles_solve_LLT(&stiles_idx, x);
		}
		tref[3] += GMRFLib_timer();

		Memcpy(sol3, x, N * m * sizeof(double));
#       endif
		printf("TAUCS   pr rhs x 1E6  %.6f sec\n", 1e6 * tref[0] / m);
		printf("TAUCS2  pr rhs x 1E6  %.6f sec\n", 1e6 * tref[1] / m);
#       if 0
		printf("STILES  pr rhs x 1E6  %.6f sec\n", 1e6 * tref[2] / m);
		printf("STILES2 pr rhs x 1E6  %.6f sec\n", 1e6 * tref[3] / m);
#       endif

		double err[4] = { 0.0 };
		for (int i = 0; i < N * m; i++) {
			err[1] += SQR(sol0[i] - sol1[i]);
#       if 0
			err[2] += SQR(sol0[i] - sol2[i]);
			err[3] += SQR(sol0[i] - sol3[i]);
#       endif
		}
		printf("\n");
		P(sqrt(err[1] / (double) (N * m)));
#       if 0
		P(sqrt(err[2] / (double) (N * m)));
		P(sqrt(err[3] / (double) (N * m)));
#       endif
	}
		break;

	case 171:
	{
#       define CODE_BLOCK							\
		for(int i = 0; i < GMRFLib_MAX_THREADS(); i++) {	\
			CODE_BLOCK_INIT();				\
			double *a = CODE_BLOCK_WORK_PTR(0);		\
			a[0] = i;					\
			int cpu = -1, numa = -1, numa_ptr = -1;		\
			GMRFLib_numa_get(&cpu, &numa);			\
			numa_ptr = GMRFLib_numa_node_of_ptr(a);		\
			printf("thread %1d/%1d cpu %1d numa %1d numa_ptr %1d\n", omp_get_thread_num(), omp_get_num_threads(), \
			       cpu, numa, numa_ptr);			\
		}

		RUN_CODE_BLOCK(GMRFLib_MAX_THREADS(), 1, 8);
#       undef CODE_BLOCK
	}
		break;

	case 172:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		P(GMRFLib_MAX_THREADS());
		GMRFLib_openmp_implement_strategy_special(n, m);
		double s = 0.0;

#       pragma omp parallel for num_threads(n) schedule(static, GMRFLib_OPENMP_DEFAULT_CHUNK_SIZE_STATIC) reduction(+: s)
		for (int i = 0; i < n; i++) {
			int tnum1 = omp_get_thread_num();
			int cpu1 = 0;

			GMRFLib_numa_get(&cpu1, NULL);
#       pragma omp parallel for num_threads(m) schedule(static, GMRFLib_OPENMP_DEFAULT_CHUNK_SIZE_STATIC)
			for (int j = 0; j < m; j++) {
				s += i * j + i;

				int id = 0;

				GMRFLib_CACHE_SET_IDX(id);

				int level = omp_get_level();
				int tnum2 = omp_get_thread_num();
				int tnum12 = -1;

				if (level == 2) {
					tnum12 = omp_get_ancestor_thread_num(level - 1);
				}

				int cpu2 = 0;

				GMRFLib_numa_get(&cpu2, NULL);

				printf("id %1d i %1d j %1d level %1d tnum12 %1d tnum1 %1d tnum2 %1d cpu1 %1d cpu2 %1d\n", id, i, j, level, tnum12,
				       tnum1, tnum2, cpu1, cpu2);
			}
		}
		P(s);
	}
		break;

	case 173:
	{
		FIXME("omp");
#       pragma omp parallel for num_threads(4)
		for (int i = 0; i < 4; i++) {
			P(GMRFLib_OPENMP_IN_INNER());
			P(GMRFLib_OPENMP_IN_OUTER());
		}

		FIXME("no omp");
		for (int i = 0; i < 4; i++) {
			P(GMRFLib_OPENMP_IN_INNER());
			P(GMRFLib_OPENMP_IN_OUTER());
		}
	}
		break;

	case 174:
	{
		int n = atoi(args[0]);

		P(n);

		double tref = -GMRFLib_timer();
		double sum = 0.0;

		for (int i = 0; i < n; i++) {
			for (int j = 0; j < i; j++) {
				sum += sin(i + j) * cos(i - j);
			}
		}
		printf("serial time %g sum %g\n", GMRFLib_timer() + tref, sum);

		tref = -GMRFLib_timer();
		sum = 0.0;
#       pragma omp parallel for num_threads(1) reduction(+: sum)
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < i; j++) {
				sum += sin(i + j) * cos(i - j);
			}
		}
		printf("omp one thread time %g sum %g\n", GMRFLib_timer() + tref, sum);
	}
		break;

	case 175:
	{
		GMRFLib_openmp_timing();
	}
		break;

	case 176:
	{
		double std_mean = GMRFLib_uniform();
		double std_stdev = GMRFLib_uniform();

		double mean = GMRFLib_uniform();
		double stdev = GMRFLib_uniform();

		int n = 131;
		double *x = Calloc(n, double);
		double *ld = Calloc(n, double);

		for (int i = 0; i < n; i++) {
			x[i] = stdev * (-5.0 + 10.0 / (n - 1.0) * i) + mean;
			ld[i] = -0.5 * SQR((x[i] - mean) / stdev);
		}
		GMRFLib_density_tp *d = NULL;

		GMRFLib_density_create(&d, GMRFLib_DENSITY_TYPE_SCGAUSSIAN, n, x, ld, std_mean, std_stdev, 1);
		GMRFLib_density_printf(stdout, d);

		double user_mean = std_stdev * mean + std_mean;
		double user_stdev = std_stdev * stdev;

		P(std_mean);
		P(std_stdev);
		P(mean);
		P(stdev);
		P(user_mean);
		P(user_stdev);

		printf("\n");
		double new_user_mean = GMRFLib_uniform();

		P(new_user_mean);
		GMRFLib_density_tp *dd = NULL;

		GMRFLib_density_new_std_mean(&dd, d, d->std_mean + (new_user_mean - d->user_mean));
		GMRFLib_density_printf(stdout, dd);
	}
		break;

	case 177:
	{
		printf("[%s]\n", __GMRFLib_FuncName);
	}
		break;

	case 178:
	{
		int n = atoi(args[0]);
		double *x = Calloc(n, double);

		printf("%d\n", GMRFLib_is_zero(x, n));
		x[n - 1] = 1;
		printf("%d\n", GMRFLib_is_zero(x, n));
	}
		break;

	case 179:
	{
		int n = atoi(args[0]);
		double *x = Calloc(n, double);
		double sum = 0.0;

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
			sum += x[i];
		}

		P(sum);
		P(GMRFLib_dsum(n, x));

		int *ix = Calloc(n, int);
		int isum = 0.0;

		for (int i = 0; i < n; i++) {
			ix[i] = (int) (1000 * GMRFLib_uniform());
			isum += ix[i];
		}

		P(isum);
		P(GMRFLib_isum(n, ix));
	}
		break;

	case 180:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		double *tref = Calloc(2, double);

		for (int i = 0; i < m; i++) {

			for (int j = 0; j < n; j++) {
				x[j] = GMRFLib_uniform();
				y[j] = GMRFLib_uniform();
			}
			double a = GMRFLib_uniform();

			tref[0] -= GMRFLib_timer();
			GMRFLib_daxpy(n, a, x, y);
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			int inc = 1;

			daxpy_(&n, &a, x, &inc, y, &inc);
			tref[1] += GMRFLib_timer();
		}
		printf("daxpy simd %f blas %f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 181:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		double tref[2] = { 0.0 };
		for (int i = 0; i < m; i++) {
			double a = GMRFLib_uniform();

			for (int j = 0; j < n; j++) {
				x[j] = y[j] = GMRFLib_uniform();
			}

			tref[0] -= GMRFLib_timer();
			GMRFLib_dscale(n, a, x);
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd
			for (int j = 0; j < n; j++) {
				y[j] *= a;
			}
			tref[1] += GMRFLib_timer();

			double err = 0.0;

			for (int j = 0; j < n; j++) {
				err = DMAX(err, ABS(y[j] - x[j]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("dscale:  %.4f  simd:  %.4f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 182:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(n + 1, double);
		double *y = Calloc(n + 1, double);

		double tref[3] = { 0 };
		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n + 1; j++) {
				x[j] = y[j] = GMRFLib_uniform();
			}

			double sum = 0.0;

			tref[0] -= GMRFLib_timer();
#       pragma omp simd reduction(+: sum)
			for (int j = 0; j < n; j++) {
				sum += x[j] * y[j];
			}
			tref[0] += GMRFLib_timer();

			double sum1 = 0.0;

			tref[1] -= GMRFLib_timer();
			sum1 = GMRFLib_ddot(n, x, y);
			tref[1] += GMRFLib_timer();

			double sum2 = 0.0;

			tref[2] -= GMRFLib_timer();
			int one = 1;

			sum2 = ddot_(&n, x, &one, y, &one);
			tref[2] += GMRFLib_timer();

			Assert(ABS(sum - sum1) / sqrt(n) < FLT_EPSILON);
			Assert(ABS(sum - sum2) / sqrt(n) < FLT_EPSILON);
		}
		printf(" %f %f %f\n",
		       tref[0] / (tref[0] + tref[1] + tref[2]), tref[1] / (tref[0] + tref[1] + tref[2]), tref[2] / (tref[0] + tref[1] + tref[2]));

	}
		break;

	case 183:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(n + 1, double);
		double tref[5] = { 0 };

		GMRFLib_dfill(3, 0.0, tref);
		double err = 0, ierr = 0;

		for (int i = 0; i < m; i++) {
			double ref = 0.0;
			for (int j = 0; j < n; j++) {
				x[j] = GMRFLib_uniform();
				ref += x[j];
			}

			tref[0] -= GMRFLib_timer();
			GMRFLib_dsum_plain(n, x);
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_dsum_plain_simd(n, x);
			tref[1] += GMRFLib_timer();

			tref[2] -= GMRFLib_timer();
			GMRFLib_dsum_unroll(n, x);
			tref[2] += GMRFLib_timer();

			tref[3] -= GMRFLib_timer();
			GMRFLib_dsum_unroll_simd(n, x);
			tref[3] += GMRFLib_timer();

			tref[4] -= GMRFLib_timer();
			GMRFLib_dsum_simde(n, x);
			tref[4] += GMRFLib_timer();

			err += ABS(GMRFLib_dsum(n, x) - ref);
		}
		P(err / n);
		P(ierr / n);
		printf("dsum plain %f plain.simd %f unroll %f unroll.simd %f simde %f\n",
		       tref[0] / (tref[0] + tref[1] + tref[2] + tref[3] + tref[4]),
		       tref[1] / (tref[0] + tref[1] + tref[2] + tref[3] + tref[4]),
		       tref[2] / (tref[0] + tref[1] + tref[2] + tref[3] + tref[4]),
		       tref[3] / (tref[0] + tref[1] + tref[2] + tref[3] + tref[4]), tref[4] / (tref[0] + tref[1] + tref[2] + tref[3] + tref[4]));
	}
		break;

	case 184:
	{
		inla_bm_test();
	}
		break;

	case 185:
	{
		inla_prw2_test();
	}
		break;

	case 186:
	{
		fitsn_test();
	}
		break;

	case 187:
	{
		for (double x = 0; x < 1000; x += 0.1) {
			printf("x %f erf(x) %f erf(-x) %f\n", x, erf(x), erf(-x));
		}
	}
		break;

	case 188:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		int kk = 0;
		const int mm = 10;

		if (nargs >= 3) {
			kk = (atoi(args[2]) ? 1 : 0);
		}
		P(n);
		P(m);
		P(kk);
		double *x = Calloc(n + 100, double);
		double *y = Calloc(n + 100, double);
		double *xx = Calloc(n + 100, double);
		double *yy = Calloc(n + 100, double);
		double *ys = Calloc(mm * n + 100, double);
		int *ix = Calloc(n + 100, int);
		int *iy = Calloc(n + 100, int);
		int *idx = Calloc(n + 100, int);
		bool *bx = Calloc(n + 100, bool);

		x = x + kk;
		y = y + kk;
		xx = xx + kk;
		yy = yy + kk;
		ix = ix + kk;
		iy = iy + kk;
		idx = idx + kk;
		bx = bx + kk;

		P(GMRFLib_is_aligned(x));
		P(GMRFLib_is_aligned(y));
		P(GMRFLib_is_aligned(ix));
		P(GMRFLib_is_aligned(iy));
		P(GMRFLib_is_aligned(idx));
		P(GMRFLib_is_aligned(bx));

		double tref[20] = { 0.0 };
#       if defined(INLA_WITH_OPENBLAS)
		double tref_blas[20] = { 0.0 };
#       endif
		double tref_native[20] = { 0.0 };

		for (int j = 0; j < m; j++) {
			for (int i = 0; i < n; i++) {
				ix[i] = (int) (1000 * GMRFLib_uniform());
				iy[i] = (int) (1000 * GMRFLib_uniform());
				idx[i] = (i - 1 >= 0 ? idx[i - 1] : 0) + (int) (mm * GMRFLib_uniform());
				ys[idx[i]] = GMRFLib_uniform();
				x[i] = GMRFLib_uniform();
				y[i] = GMRFLib_uniform();
				bx[i] = (bool) (GMRFLib_uniform() < 0.5);
			}

			double a, e;

			tref[9] -= GMRFLib_timer();
			a = GMRFLib_ddot(n, x, y);
			tref[9] += GMRFLib_timer();

			tref_native[9] -= GMRFLib_timer();
			e = 0.0;
#       pragma omp simd reduction(+: e)
			for (int k = 0; k < n; k++)
				e += x[k] * y[k];
			tref_native[9] += GMRFLib_timer();
			Assert(ABS(e - a) < FLT_EPSILON);

			tref[0] -= GMRFLib_timer();
			a = GMRFLib_sparse_ddot(n, x, ys, idx);
			tref[0] += GMRFLib_timer();

			tref_native[0] -= GMRFLib_timer();
			e = 0.0;
#       pragma omp simd reduction(+: e)
			for (int k = 0; k < n; k++)
				e += x[k] * ys[idx[k]];
			tref_native[0] += GMRFLib_timer();
			Assert(ABS(e - a) < FLT_EPSILON);

			tref[1] -= GMRFLib_timer();
			a = GMRFLib_dsum(n, x);
			tref[1] += GMRFLib_timer();

			tref_native[1] -= GMRFLib_timer();
			e = 0.0;
#       pragma omp simd reduction(+: e)
			for (int k = 0; k < n; k++)
				e += x[k];
			tref_native[1] += GMRFLib_timer();
			Assert(ABS(e - a) < FLT_EPSILON);

#       if defined(INLA_WITH_OPENBLAS)
			double cblas_dsum(int, double *, int incx);

			tref_blas[1] -= GMRFLib_timer();
			a = cblas_dsum(n, x, 1);
			tref_blas[1] += GMRFLib_timer();
#       endif

			tref[2] -= GMRFLib_timer();
			a = GMRFLib_isum(n, ix);
			tref[2] += GMRFLib_timer();

			tref_native[2] -= GMRFLib_timer();
			e = 0.0;
#       pragma omp simd reduction(+: e)
			for (int k = 0; k < n; k++)
				e += ix[k];
			tref_native[2] += GMRFLib_timer();
			Assert(ABS(e - a) < FLT_EPSILON);

			tref[3] -= GMRFLib_timer();
			GMRFLib_dscale(n, GMRFLib_uniform(), x);
			tref[3] += GMRFLib_timer();

			tref[4] -= GMRFLib_timer();
			GMRFLib_daxpy(n, GMRFLib_uniform(), x, y);
			tref[4] += GMRFLib_timer();

			tref[8] -= GMRFLib_timer();
			a = GMRFLib_sparse_dsum(n, ys, idx);
			tref[8] += GMRFLib_timer();

			tref_native[8] -= GMRFLib_timer();
			e = 0.0;
#       pragma omp simd reduction(+: e)
			for (int k = 0; k < n; k++)
				e += ys[idx[k]];
			tref_native[8] += GMRFLib_timer();
			Assert(ABS(e - a) < FLT_EPSILON);

			tref[5] -= GMRFLib_timer();
			GMRFLib_dfill(n, GMRFLib_uniform(), x);
			tref[5] += GMRFLib_timer();
			Assert(x[0] == x[n - 1]);

			tref[6] -= GMRFLib_timer();
			GMRFLib_ifill(n, (int) (GMRFLib_uniform() * 10000), ix);
			tref[6] += GMRFLib_timer();
			Assert(ix[0] == ix[n - 1]);

			tref[7] -= GMRFLib_timer();
			GMRFLib_bfill(n, (bool) 1, bx);
			tref[7] += GMRFLib_timer();
			Assert(bx[0] == bx[n - 1]);

			tref[10] -= GMRFLib_timer();
			double f = GMRFLib_uniform();

			GMRFLib_dscale2(n, f, x, y);
			tref[10] += GMRFLib_timer();

			tref_native[10] -= GMRFLib_timer();
#       pragma omp simd
			for (int k = 0; k < n; k++)
				yy[k] = x[k] * f;
			tref_native[10] += GMRFLib_timer();

			double err = 0.0;

			for (int k = 0; k < n; k++) {
				err = DMAX(err, ABS(y[k] - yy[k]));
			}
			Assert(err < FLT_EPSILON);
		}
		printf("aligned %s\n", (GMRFLib_is_aligned(x)) ? "YES" : "NO");
		printf("ddot               %.8f\n", tref[9]);
		printf("sparse_ddot        %.8f\n", tref[0]);

		printf("dsum               %.8f\n", tref[1]);
#       if defined(INLA_WITH_OPENBLAS)
		printf("dsum (openblas)    %.8f\n", tref_blas[1]);
#       endif
		printf("isum               %.8f\n", tref[2]);
		printf("sparse_dsum        %.8f\n", tref[8]);
		printf("dsum simple        %.8f\n", tref_native[1]);
		printf("isum simple        %.8f\n", tref_native[2]);
		printf("sparse_dsum simple %.8f\n", tref_native[8]);

		printf("dscale             %.8f\n", tref[3]);
		printf("daxpy              %.8f\n", tref[4]);

		printf("dscale2            %.8f\n", tref[10]);
		printf("dscale2 simple     %.8f\n", tref_native[10]);

		printf("dfill              %.8f\n", tref[5]);
		printf("ifill              %.8f\n", tref[6]);
		printf("bfill              %.8f\n", tref[7]);
	}
		break;

	case 189:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x[2] = { NULL, NULL };
		double *xx[2] = { NULL, NULL };
		double *y[2] = { NULL, NULL };
		double *yy[2] = { NULL, NULL };
		int *ix[2] = { NULL, NULL };
		int *iy[2] = { NULL, NULL };
		int *idx[2] = { NULL, NULL };
		int *idxx[2] = { NULL, NULL };

		double tref_same[20] = { 0.0 };
		double tref_diff[20] = { 0.0 };
		for (int j = 0; j < m; j++) {

			GMRFLib_numa_free(x[0], (n + 100) * sizeof(double));
			GMRFLib_numa_free(x[1], (n + 100) * sizeof(double));
			x[0] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 0);
			x[1] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 1);

			GMRFLib_numa_free(y[0], (n + 100) * sizeof(double));
			GMRFLib_numa_free(y[1], (n + 100) * sizeof(double));
			y[0] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 0);
			y[1] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 1);

			GMRFLib_numa_free(xx[0], (n + 100) * sizeof(double));
			GMRFLib_numa_free(xx[1], (n + 100) * sizeof(double));
			xx[0] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 0);
			xx[1] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 1);

			GMRFLib_numa_free(yy[0], (n + 100) * sizeof(double));
			GMRFLib_numa_free(yy[1], (n + 100) * sizeof(double));
			yy[0] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 0);
			yy[1] = (double *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(double), 1);

			GMRFLib_numa_free(ix[0], (n + 100) * sizeof(int));
			GMRFLib_numa_free(ix[1], (n + 100) * sizeof(int));
			ix[0] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 0);
			ix[1] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 1);

			GMRFLib_numa_free(iy[0], (n + 100) * sizeof(int));
			GMRFLib_numa_free(iy[1], (n + 100) * sizeof(int));
			iy[0] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 0);
			iy[1] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 1);

			GMRFLib_numa_free(idx[0], (n + 100) * sizeof(int));
			GMRFLib_numa_free(idx[1], (n + 100) * sizeof(int));
			idx[0] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 0);
			idx[1] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 1);

			GMRFLib_numa_free(idxx[0], (n + 100) * sizeof(int));
			GMRFLib_numa_free(idxx[1], (n + 100) * sizeof(int));
			idxx[0] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 0);
			idxx[1] = (int *) GMRFLib_numa_alloc_onnode((n + 100) * sizeof(int), 1);

			for (int k = 0; k < 1; k++) {
				for (int i = 0; i < n; i++) {
					x[k][i] = GMRFLib_uniform();
					xx[k][i] = GMRFLib_uniform();
					y[k][i] = GMRFLib_uniform();
					yy[k][i] = GMRFLib_uniform();
					ix[k][i] = (int) (1000 * GMRFLib_uniform());
					iy[k][i] = (int) (1000 * GMRFLib_uniform());
					idx[k][i] = i;
					idxx[k][i] = i;
				}
			}

			double a, e, POSSIBLY_UNUSED(aa);
			int this_node = GMRFLib_numa_get_node();
			int other_node = GMRFLib_numa_nodes() - 1 - this_node;

			tref_same[9] -= GMRFLib_timer();
			a = GMRFLib_ddot(n, x[this_node], y[this_node]);
			aa = GMRFLib_ddot(n, x[other_node], y[other_node]);
			tref_same[9] += GMRFLib_timer();
			e = 0.0;
			for (int k = 0; k < n; k++)
				e += x[this_node][k] * y[this_node][k];
			Assert(ABS(e - a) < FLT_EPSILON);

			tref_diff[9] -= GMRFLib_timer();
			a = GMRFLib_ddot(n, xx[this_node], yy[other_node]);
			aa = GMRFLib_ddot(n, xx[other_node], yy[this_node]);
			tref_diff[9] += GMRFLib_timer();
			e = 0.0;
			for (int k = 0; k < n; k++)
				e += xx[this_node][k] * yy[other_node][k];
			Assert(ABS(e - a) < FLT_EPSILON);

			tref_same[0] -= GMRFLib_timer();
			a = GMRFLib_sparse_ddot(n, x[this_node], y[this_node], idx[this_node]);
			aa = GMRFLib_sparse_ddot(n, x[other_node], y[other_node], idx[other_node]);
			tref_same[0] += GMRFLib_timer();
			e = 0.0;
			for (int k = 0; k < n; k++)
				e += x[this_node][k] * y[this_node][idx[this_node][k]];
			Assert(ABS(e - a) < FLT_EPSILON);

			tref_diff[0] -= GMRFLib_timer();
			a = GMRFLib_sparse_ddot(n, xx[this_node], yy[other_node], idxx[other_node]);
			aa = GMRFLib_sparse_ddot(n, xx[other_node], yy[this_node], idxx[this_node]);
			tref_diff[0] += GMRFLib_timer();
			e = 0.0;
			for (int k = 0; k < n; k++)
				e += xx[this_node][k] * yy[other_node][idxx[other_node][k]];
			Assert(ABS(e - a) < FLT_EPSILON);
		}
		printf("numa nodes       %8d\n", GMRFLib_numa_nodes());
		printf("ddot same        %.8f\n", tref_same[9]);
		printf("ddot diff        %.8f\n", tref_diff[9]);
		printf("sparse_ddot same %.8f\n", tref_same[0]);
		printf("sparse_ddot diff %.8f\n", tref_diff[0]);
	}
		break;

	case 190:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double *x = Calloc(n + 100, double);
		double *y = Calloc(n + 100, double);
		double *yy = Calloc(n + 100, double);
		double *r = Calloc(n + 100, double);
		double *dmap = Calloc(n + 100, double);
		int *map = Calloc(n + 100, int);

		double tref[20] = { 0.0 };
		double tref_simple[20] = { 0.0 };
		for (int j = -100; j < m; j++) {

			if (j == 0) {
				Memset(tref, 0, sizeof(tref));
				Memset(tref_simple, 0, sizeof(tref_simple));
			}
			for (int i = 0; i < n; i++) {
				map[i] = i;
				dmap[i] = i;
				x[i] = GMRFLib_uniform();
				y[i] = x[i];
				yy[i] = x[i];
				r[i] = GMRFLib_uniform();
			}

			my_sort2_dd(r, dmap, n);
			for (int i = 0; i < n; i++) {
				map[i] = (int) dmap[i];
			}

			GMRFLib_pack(n, x, map, NULL, y);

			tref[0] -= GMRFLib_timer();
			GMRFLib_pack(n, x, map, NULL, y);
			tref[0] += GMRFLib_timer();

			tref_simple[0] -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				yy[i] = x[map[i]];
			}
			tref_simple[0] += GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				Assert(y[i] == yy[i]);
			}

			tref[1] -= GMRFLib_timer();
			GMRFLib_unpack(n, x, y, map);
			tref[1] += GMRFLib_timer();

			tref_simple[1] -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				yy[map[i]] = x[i];
			}
			tref_simple[1] += GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				Assert(y[i] == yy[i]);
			}
		}
		printf("pack             %.6f\n", tref[0]);
		printf("pack (simple)    %.6f\n", tref_simple[0]);
		printf("unpack           %.6f\n", tref[1]);
		printf("unpack (simple)  %.6f\n", tref_simple[1]);
	}
		break;

	case 191:
		break;

	case 192:
	{
		int cutoff1 = GMRFLib_daxpy_tune(stdout);

		P(cutoff1);
		int cutoff2 = GMRFLib_ddot_tune(stdout);

		P(cutoff2);
		int cutoff3 = GMRFLib_dscale_tune(stdout);

		P(cutoff3);
	}
		break;

	case 193:
	{
		int m = atoi(args[0]);
		int n = atoi(args[1]);
		int N = atoi(args[2]);

		P(m);
		P(n);
		P(N);

		gsl_matrix *A = gsl_matrix_calloc(m, n);
		gsl_matrix *B = gsl_matrix_calloc(n, m);

		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				gsl_matrix_set(A, i, j, GMRFLib_uniform());
			}
		}
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < m; j++) {
				gsl_matrix_set(B, i, j, GMRFLib_uniform());
			}
		}

		double tref0 = 0;
		double tref1 = 0;
		double one = 1;
		double zero = 0;
		double dummy = 0.0;

		for (int k = 0; k < N; k++) {
			int ii = (int) (m * GMRFLib_uniform());
			int jj = (int) (m * GMRFLib_uniform());
			int i = IMIN(ii, jj);
			int j = IMAX(ii, jj);

			gsl_matrix *C = gsl_matrix_calloc(m, m);

			tref0 -= GMRFLib_timer();
			gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, one, A, B, zero, C);
			tref0 += GMRFLib_timer();
			dummy += gsl_matrix_get(C, i, j);

			tref1 -= GMRFLib_timer();
			GMRFLib_gsl_dgemm_sym(A, B, C, 1);
			tref1 += GMRFLib_timer();
			dummy -= gsl_matrix_get(C, i, j);
			gsl_matrix_free(C);
		}
		P(dummy);
		printf("GSL %.6g NEW %.6g\n", tref0 / tref0, tref1 / tref0);
		gsl_matrix_free(A);
		gsl_matrix_free(B);
	}
		break;

	case 194:
	{
		int N = atoi(args[0]);

		P(N);
		int *ix = Malloc(N, int);

		for (int i = 0; i < N; i++)
			ix[i] = i;

		printf("\nThis test runs forever...interupt when you're done\n\n");
		while (1) {
			int k = (int) (N * GMRFLib_uniform());
			int *ptr = GMRFLib_bsearch_timing(k, N, ix);

			Assert(*ptr == k);
		}
		Free(ix);
	}
		break;

	case 195:
	{
		int N = atoi(args[0]);

		P(N);
		double tref = -GMRFLib_timer();
		int k = 0;

		for (int i = 0; i < N; i++) {
			volatile int tnum = i + omp_get_thread_num();

			k += tnum;
		}
		tref += GMRFLib_timer();

		double treff = -GMRFLib_timer();
		double dk = 0;

		for (int i = 0; i < N; i++) {
			dk += sin(i);
		}
		treff += GMRFLib_timer();
		printf("Time get_thread_num %g\n", tref / N);
		printf("Time sum sine       %g\n", treff / N);
		printf("Ratio               %g\n", tref / treff);
		P(k / N);
		P(dk / N);
	}
		break;

	case 196:
	{
		omp_set_nested_(1);
		printf("\nSerial loop\n");
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
		}

		printf("\nParallel loop\n");
#       pragma omp parallel for num_threads(2)
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
		}

		printf("\nParallel loop turned off\n");
#       pragma omp parallel for num_threads(2) if(0)
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
		}

		printf("\nDouble parallel loop\n");
#       pragma omp parallel for num_threads(2)
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
#       pragma omp parallel for num_threads(2)
			for (int ii = 0; ii < 2; ii++) {
				if (i == 0 && ii == 0)
					printf("i[%1d] ii[%1d] in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
					       i, ii, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
					       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			}
		}

		printf("\nDouble parallel loop, outer loop turned off\n");
#       pragma omp parallel for num_threads(2) if(0)
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
#       pragma omp parallel for num_threads(2)
			for (int ii = 0; ii < 2; ii++) {
				if (i == 0 && ii == 0)
					printf("i[%1d] ii[%1d] in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
					       i, ii, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
					       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			}
		}

		printf("\nDouble parallel loop, inner loop turned off\n");
#       pragma omp parallel for num_threads(2)
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
#       pragma omp parallel for num_threads(2) if (0)
			for (int ii = 0; ii < 2; ii++) {
				if (i == 0 && ii == 0)
					printf("i[%1d] ii[%1d] in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
					       i, ii, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
					       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			}
		}

		printf("\nDouble parallel loop, outer and inner loop turned off\n");
#       pragma omp parallel for num_threads(2) if(0)
		for (int i = 0; i < 2; i++) {
			if (i == 0)
				printf("i[%1d]       in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
				       i, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
				       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
#       pragma omp parallel for num_threads(2) if (0)
			for (int ii = 0; ii < 2; ii++) {
				if (i == 0 && ii == 0)
					printf("i[%1d] ii[%1d] in_outer[%1d] in_inner[%1d] in_serial[%1d] in_parallel_one_thread[%1d]\n",
					       i, ii, GMRFLib_OPENMP_IN_OUTER(), GMRFLib_OPENMP_IN_INNER(), GMRFLib_OPENMP_IN_SERIAL(),
					       GMRFLib_OPENMP_IN_PARALLEL_ONE_THREAD());
			}
		}
	}
		break;

	case 197:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double tref[2] = { 0, 0 };

		double *x = Malloc(n, double);
		double *y = Malloc(n, double);

		for (int i = 0; i < m; i++) {
			double eps = 0.01;

			for (int k = 0; k < n; k++) {
				x[k] = y[k] = 2.0 * (GMRFLib_uniform() - 0.5);
			}

			tref[0] -= GMRFLib_timer();
			GMRFLib_zero_small(n, eps, x);
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd
			for (int k = 0; k < n; k++) {
				double val = y[k];

				y[k] = (ABS(val) < eps) ? 0.0 : val;
			}
			tref[1] += GMRFLib_timer();

			for (int k = 0; k < n; k++)
				if (x[k] != y[k]) {
					P(x[k]);
					P(y[k]);
					P(x[k] - y[k]);
					Assert(x[k] == y[k]);
				}
		}
		printf("Time intrinsic  %.6g\n", tref[0]);
		printf("Time simd loop  %.6g\n", tref[1]);
		printf("Fraction %.3g %.3g\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 198:
	{
		GMRFLib_graph_tp *g = NULL;

		GMRFLib_graph_read(&g, args[0]);
		GMRFLib_printf_graph(stdout, g);
	}
		break;

	case 199:
	{
		GMRFLib_memory_alignment = 32;
		P(GMRFLib_memory_alignment);
		for (int n = 1; n < 100; n++) {
			printf("n = %1d,", n);
			int nn;

			nn = GMRFLib_align_len(n, sizeof(double));
			printf(" n.double = %1d", nn);
			nn = GMRFLib_align_len(n, sizeof(int));
			printf(" n.int = %1d", nn);
			nn = GMRFLib_align_len(n, sizeof(bool));
			printf(" n.bool = %1d", nn);

			nn = GMRFLib_align_len_OLD(n, sizeof(double));
			printf(" n2.double = %1d", nn);
			nn = GMRFLib_align_len_OLD(n, sizeof(int));
			printf(" n2.int = %1d", nn);
			nn = GMRFLib_align_len_OLD(n, sizeof(bool));
			printf(" n2.bool = %1d", nn);
			printf("\n");

			Assert(GMRFLib_align_len(n, sizeof(double)) == GMRFLib_align_len_OLD(n, sizeof(double)));
			Assert(GMRFLib_align_len(n, sizeof(int)) == GMRFLib_align_len_OLD(n, sizeof(int)));
			Assert(GMRFLib_align_len(n, sizeof(bool)) == GMRFLib_align_len_OLD(n, sizeof(bool)));
		}
	}
		break;

	case 200:
	{
		printf("n m len\n");
		int n = atoi(args[0]);
		int m = atoi(args[1]);
		int len = atoi(args[2]);

		P(n);
		P(m);
		P(len);
	}
		break;

	case 201:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);
		double tref[4];

		GMRFLib_dfill(4, 0.0, tref);

		const int off = 16;
		double *x = Malloc(n + off, double);
		double *y = Malloc(n + off, double);

		for (int i = 0; i < m; i++) {
			for (int k = 0; k < n + off; k++) {
				x[k] = 2.0 * (GMRFLib_uniform() - 0.5);
				y[k] = 2.0 * (GMRFLib_uniform() - 0.5);
			}

			double s0 = 0.0, s1 = 0.0, s2 = 1.0, s3 = 1.0;

			tref[0] -= GMRFLib_timer();
#       pragma omp simd reduction(+: s0)
			for (int k = 0; k < n; k++) {
				s0 += x[k] + x[k + 1] + x[k + 2] + x[k + 3] + x[k + 4] + x[k + 5] + x[k + 6] + x[k + 7];
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd reduction(+: s1)
			for (int k = 0; k < n; k++) {
				s1 += ((x[k] + x[k + 1]) + (x[k + 2] + x[k + 3])) + ((x[k + 4] + x[k + 5]) + (x[k + 6] + x[k + 7]));
			}
			tref[1] += GMRFLib_timer();

			tref[2] -= GMRFLib_timer();
#       pragma omp simd reduction(+: s2)
			for (int k = 0; k < n; k++) {
				s2 += x[k] * x[k + 1] * x[k + 2] * x[k + 3] * x[k + 4] * x[k + 5] * x[k + 6] * x[k + 7];
			}
			tref[2] += GMRFLib_timer();

			tref[3] -= GMRFLib_timer();
#       pragma omp simd reduction(+: s3)
			for (int k = 0; k < n; k++) {
				s3 += ((x[k] * x[k + 1]) * (x[k + 2] * x[k + 3])) * ((x[k + 4] * x[k + 5]) * (x[k + 6] * x[k + 7]));
			}
			tref[3] += GMRFLib_timer();

			Assert(ABS(s0 - s1) < FLT_EPSILON);
			Assert(ABS(s2 - s3) < FLT_EPSILON);
		}
		P2(tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
		P2(tref[2] / (tref[2] + tref[3]), tref[3] / (tref[2] + tref[3]));
	}
		break;

	case 202:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[2] = { 0, 0 };
		for (int j = 0; j < m; j++) {
			double x0 = GMRFLib_uniform();
			double x = x0, xx = x0;

			tref[0] -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				x += i;
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp parallel for reduction(+: xx) num_threads(1)
			for (int i = 0; i < n; i++) {
				xx += i;
			}
			tref[1] += GMRFLib_timer();
			Assert(ABS(x - xx) / sqrt(n) < FLT_EPSILON);
		}
		double s = tref[0] + tref[1];

		printf("plain %.3f omp %.3f\n", tref[0] / s, tref[1] / s);
	}
		break;

	case 203:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		int nn;

		for (nn = n; nn % 4 != 0; nn++);
		P(nn);

		double tref[2] = { 0, 0 };
		for (int j = 0; j < m; j++) {
			double x0 = GMRFLib_uniform();
			double x = x0, xx = x0;

			tref[0] -= GMRFLib_timer();
#       pragma omp simd reduction(+: x)
			for (int i = 0; i < n; i++) {
				x += i;
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd reduction(+: xx)
			for (int i = 0; i < nn; i++) {
				xx += i;
			}
			tref[1] += GMRFLib_timer();
			Assert(x > 0);
			Assert(xx > 0);

		}
		double s = tref[0] + tref[1];

		printf("plain %.3f augmented %.3f\n", tref[0] / s, tref[1] / s);
	}
		break;

	case 204:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[2] = { 0, 0 };
		for (int j = 0; j < m; j++) {
			double x0 = GMRFLib_uniform();
			double x = x0, xx = x0;

			tref[0] -= GMRFLib_timer();
			for (int i = 0; i < n; i++) {
				x += i;
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
#       pragma omp simd reduction(+: xx)
			for (int i = 0; i < n; i++) {
				xx += i;
			}
			tref[1] += GMRFLib_timer();
			Assert(x > 0);
			Assert(xx > 0);

		}
		double s = tref[0] + tref[1];

		printf("plain %.3f simd %.3f\n", tref[0] / s, tref[1] / s);
	}
		break;

	case 205:
	{
		int n = 10;
		GMRFLib_idxval_tp *h = NULL;

		for (int i = 0; i < n; i++) {
			GMRFLib_idxval_addto(&h, 2 * i + 1, sqrt(i));
		}
		GMRFLib_idxval_prepare(&h, 1, 1);
		GMRFLib_idx_bitmap_tp *bm = GMRFLib_idxval_bitmap_get(h);

		for (int i = 0 - 10; i < h->idx[n - 1] + 10; i++) {
			GMRFLib_idxval_tp *v;

			GMRFLib_idxval_add(&v, i, 0.0);
			printf("i = %1d in idx: %1d\n", i, GMRFLib_idxval_nmatch(v, bm));
		}
	}
		break;

	case 206:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[2] = { 0, 0 };
		double z[2] = { 0, 0 };
		for (int j = 0; j < m; j++) {
			tref[0] += -GMRFLib_timer();
			z[0] = 0;
			for (int i = 0; i < n; i++) {
				double x = (i + 1) / (double) n * 10;

				z[0] += MATHLIB_FUN(gammafn) (x);
			}
			tref[0] += GMRFLib_timer();
		}
		for (int j = 0; j < m; j++) {
			tref[1] += -GMRFLib_timer();
			z[1] = 0;
			for (int i = 0; i < n; i++) {
				double x = (i + 1) / (double) n * 10;

				z[1] += tgamma(x);
			}
			tref[1] += GMRFLib_timer();
		}
		P(z[0]);
		P(z[1]);
		P(tref[0]);
		P(tref[1]);
		P(tref[0] / (tref[0] + tref[1]));
	}
		break;

	case 207:
	{
		for (int i = -20; i <= 20; i++) {
			double x = 5.0 + (double) i / 10;

			printf("x %g gsl.lgamma %g lgamma %g diff %g (is.integer %s)\n",
			       x, my_gsl_sf_lngamma(x), lgamma(x), my_gsl_sf_lngamma(x) - lgamma(x), ((int) x == x ? "TRUE" : "FALSE"));
		}
	}
		break;

	case 210:
	{
		int n = atoi(args[0]);
		GMRFLib_idx_tp *h = NULL;

		for (int i = 0; i < n; i++) {
			GMRFLib_idx_add(&h, i / 3L);
		}
		GMRFLib_idx_printf(stdout, h, "ORIGINAL");
		GMRFLib_idx_remove_duplicates(h);
		GMRFLib_idx_printf(stdout, h, "AFTER DUPLICATES HAS BEEN REMOVED");
		GMRFLib_idx_free(h);
	}
		break;

	case 211:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[3] = { 0.0 };
		double *x = Malloc(n, double);
		double *x1 = Malloc(n, double);
		double *x2 = Malloc(n, double);
		double *x3 = Malloc(n, double);
		int *ix = Malloc(n, int);

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
			x2[i] = GMRFLib_uniform();
			x3[i] = x2[i];
			ix[i] = i;
		}
		GMRFLib_qsort2((void *) x, (size_t) n, sizeof(double), (void *) ix, sizeof(int), GMRFLib_dcmp);

		int *perm = ix;
		int *iperm = Malloc(n, int);

		for (int i = 0; i < n; i++) {
			iperm[perm[i]] = i;
		}

		for (int j = 0; j < m; j++) {
			tref[0] += -GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				x1[perm[i]] = x[i];
			}
			tref[0] += GMRFLib_timer();

			tref[1] += -GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				x2[i] = x[iperm[i]];
			}
			tref[1] += GMRFLib_timer();

			tref[2] += -GMRFLib_timer();
			GMRFLib_pack(n, x, iperm, NULL, x3);
			tref[2] += GMRFLib_timer();
			Assert(x2[0] == x1[0]);
			Assert(x3[0] == x1[0]);
		}

		printf("perm %.3f iperm %.3f _pack %.3f\n",
		       tref[0] / (tref[0] + tref[1] + tref[2]), tref[1] / (tref[0] + tref[1] + tref[2]), tref[2] / (tref[0] + tref[1] + tref[2]));
	}
		break;

	case 212:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[2] = { 0.0 };
		double *x = Malloc(n, double);
		double *y = Malloc(n, double);
		double *yy = Malloc(n, double);

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		for (int j = 0; j < m; j++) {
			double a = GMRFLib_uniform();

			tref[0] -= GMRFLib_timer();
#       pragma omp simd
			for (int i = 0; i < n; i++) {
				y[i] = a * x[i];
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			GMRFLib_dscale2(n, a, x, yy);
			tref[1] += GMRFLib_timer();
			Assert(y[0] == yy[0]);
		}

		printf("simd %.3f dscale2 %.3f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 213:
	{
		int n = 16;
		int m = atoi(args[0]);

		P(n);
		P(m);

		double tref[2] = { 0.0 };
		double *x = Malloc(n, double);
		double *y = Malloc(n, double);
		double *z = Malloc(n, double);

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
			y[i] = GMRFLib_uniform();
			z[i] = GMRFLib_uniform();
		}

		for (int j = 0; j < m; j++) {
			tref[0] -= GMRFLib_timer();
			double s1 = 0.0, s2 = 0.0;

#       pragma omp simd reduction(+: s1, s2)
			for (int i = 0; i < n; i++) {
				s1 += x[i] * y[i];
				s2 += x[i] * z[i];
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			double ss1 = 0.0, ss2 = 0.0;

			GMRFLib_ddot2(&ss1, &ss2, n, x, y, z);
			tref[1] += GMRFLib_timer();
			Assert(ABS(s1 - ss1) < FLT_EPSILON);
			Assert(ABS(s2 - ss2) < FLT_EPSILON);
		}
		printf("simd %.3f ddot2 %.3f\n", tref[0] / (tref[0] + tref[1]), tref[1] / (tref[0] + tref[1]));
	}
		break;

	case 214:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[3] = { 0.0 };
		double *x = Malloc(n, double);

		for (int i = 0; i < n; i++) {
			x[i] = GMRFLib_uniform();
		}

		for (int j = 0; j < m; j++) {
			tref[0] -= GMRFLib_timer();
			double s = 0.0;

#       pragma omp simd reduction(+: s)
			for (int i = 0; i < n; i++) {
				s += x[i];
			}
			tref[0] += GMRFLib_timer();

			tref[1] -= GMRFLib_timer();
			double ss = 0.0;

			ss = GMRFLib_dsum_simde(n, x);
			tref[1] += GMRFLib_timer();

			tref[2] -= GMRFLib_timer();
			double sss = 0.0;

			sss = GMRFLib_dsum(n, x);
			tref[2] += GMRFLib_timer();

			Assert(ABS(s - ss) < FLT_EPSILON);
			Assert(ABS(s - sss) < FLT_EPSILON);
		}
		printf("simd %.3f dsum_ext %.3f dsum %.3f\n",
		       tref[0] / (tref[0] + tref[1] + tref[2]), tref[1] / (tref[0] + tref[1] + tref[2]), tref[2] / (tref[0] + tref[1] + tref[2]));
	}
		break;

	case 215:
	{
		int n = atoi(args[0]);
		int m = atoi(args[1]);

		P(n);
		P(m);

		double tref[4] = { 0.0 };
		double *x = Malloc(n, double);
		int *ix = Malloc(n, int);

		for (int i = 0; i < n; i++) {
			x[i] = i;
			ix[i] = i;
		}

		for (int j = 0; j < m; j++) {
			tref[0] -= GMRFLib_timer();
			volatile int r0 = GMRFLib_is_sorted_iinc(n, ix);
			tref[0] += GMRFLib_timer();
			tref[1] -= GMRFLib_timer();
			volatile int r1 = GMRFLib_is_sorted_iinc_plain(n, ix);
			tref[1] += GMRFLib_timer();
			tref[2] -= GMRFLib_timer();
			volatile int r2 = GMRFLib_is_sorted_dinc(n, x);
			tref[2] += GMRFLib_timer();
			tref[3] -= GMRFLib_timer();
			volatile int r3 = GMRFLib_is_sorted_dinc_plain(n, x);
			tref[3] += GMRFLib_timer();
			Assert(r1 == r0);
			Assert(r2 == r0);
			Assert(r3 == r0);
		}
		printf("int_simd %.3f int_plain %.3f d_simd %.3f d_plain %.3f\n",
		       tref[0] / (tref[0] + tref[1] + tref[2] + tref[3]),
		       tref[1] / (tref[0] + tref[1] + tref[2] + tref[3]),
		       tref[2] / (tref[0] + tref[1] + tref[2] + tref[3]), tref[3] / (tref[0] + tref[1] + tref[2] + tref[3]));
	}
		break;

	case 216:
	{
		printf("Number of   cores  %d\n", GMRFLib_MAX_THREADS());
		int p_cores = inla_num_p_cores(1);
		printf("Number of P-cores %d\n", p_cores);
		omp_set_num_threads(p_cores);
		double *xx = Calloc(p_cores, double);

#       pragma omp parallel for schedule(static, GMRFLib_OPENMP_DEFAULT_CHUNK_SIZE_STATIC)
		for (int i = 0; i < p_cores; i++) {
			int tid = omp_get_thread_num();
			inla_lock_thread_to_p_core(tid, 1);
			for (int j = 0; j < 10000; j++) {
				xx[tid] += i + j;
			}
		}
		double sum = GMRFLib_dsum(p_cores, xx);
		P(sum);
	}
		break;

	case 217:
	{
		const char *text = "hello world";
		uint8_t buf[GMRFLib_SHA_DIGEST_LEN];
		GMRFLib_SHA_TP ctx;

		GMRFLib_SHA_Init(&ctx);
		GMRFLib_SHA_Update(&ctx, (const uint8_t *) text, strlen(text));
		GMRFLib_SHA_Final(&ctx, buf);
		// do not call this function, as buf is treated as string later on, so _Fix will change '\0'
		// GMRFLib_SHA_Final_Fix(buf);

#       if defined(INLA_WITH_OPENSSL)
		printf("Use openssl depreciated functions\n");
#       else
		printf("Use stand-alone implementation\n");
#       endif
		printf("DIGEST_LEN %ld\n", GMRFLib_SHA_DIGEST_LEN);
		printf("Result is       SHA256: ");
		for (size_t i = 0; i < GMRFLib_SHA_DIGEST_LEN; i++) {
			printf("%02x", buf[i]);
		}
		printf("\n");
		printf("SHOULD EQUAL TO SHA256: b94d27b9934d3e08a52e52d7da7dabfac484efe37a5380ee9088f7ace2efcde9\n");
		printf("\necho -n hello world | sha256sum' gives: \n");
		int POSSIBLY_UNUSED(ret) = system("echo -n '                        '; echo -n hello world | sha256sum");
	}
		break;

	case 218:
	{
		LOG_INFO("This is a info statement: %d", 1);
		LOG_WARNING("This is a warning statement: %d", 2);
		LOG_ERROR("This is an error statement: %d", 3);

		LOG_INFO_WRAPPER(fprintf(stderr, "Wrap info line 1\n"); fprintf(stderr, "Wrap info line 2\n"););

		LOG_WARNING_WRAPPER(fprintf(stderr, "Wrap warning line 1\n"); fprintf(stderr, "Wrap warning line 2\n"););

		LOG_ERROR_WRAPPER(fprintf(stderr, "Wrap error line 1\n"); fprintf(stderr, "Wrap error line 2\n"););

		FIXME("Assert should not trigger");
		Assert(1 == 1);
		FIXME("Assert should trigger");
		Assert(1 == 0 && "1 == 0");
	}
		break;

	case 219:
	{
		int nn = atoi(args[0]);
		int mm = atoi(args[1]);

		int m = IMIN(nn, mm);
		int n = IMAX(nn, mm);

		int i = 0;
		for (; i < n - (m - 1); i += m) {
			for (int j = 0; j < m; j++) {
				int k = i + j;
				P(k);
			}
		}
		printf("int the last block %d terms\n", n - i);
		for (; i < n; i++) {
			int j = i;
			P(j);
		}
	}
		break;

	case 220:
	{
		int n = atoi(args[0]);
		int s = atoi(args[1]);
		P(n);
		P(s);

		GMRFLib_seasonaldef_tp *sdef = Calloc(1, GMRFLib_seasonaldef_tp);
		sdef->n = n;
		sdef->s = s;
		sdef->cyclic = 0;
		sdef->log_prec_omp = NULL;
		GMRFLib_seasonal_setup(sdef);

		GMRFLib_graph_tp *graph = NULL;
		GMRFLib_make_seasonal_graph(&graph, sdef);

		double *Q = Calloc(ISQR(n), double);
		double *Qref = Calloc(ISQR(n), double);
		for (int i = 0; i < n; i++) {
			Q[i + i * n] = GMRFLib_seasonal(0, i, i, NULL, sdef);
			for (int jj = 0; jj < graph->nnbs[i]; jj++) {
				int j = graph->nbs[i][jj];
				Q[i + j * n] = GMRFLib_seasonal(0, i, j, NULL, sdef);
			}
		}

		for (int i = 0; i < n; i++) {
			if (i + s <= n) {
				for (int j = i; j < i + s; j++) {
					for (int jj = i; jj < i + s; jj++) {
						Qref[j + jj * n]++;
					}
				}
			}
		}

		size_t nn = (size_t) n;
		for (size_t i = 0; i < nn; i++) {
			for (size_t j = 0; j < nn; j++) {
				printf("%3.0f", Q[i + j * nn]);
			}
			printf("\n");
		}

		printf("Qref\n");
		for (size_t i = 0; i < nn; i++) {
			for (size_t j = 0; j < nn; j++) {
				printf("%3.0f", Qref[i + j * nn]);
			}
			printf("\n");
		}

		int agree = 1;
		for (size_t i = 0; i < nn; i++) {
			for (size_t j = 0; j < nn; j++) {
				agree = agree && (Q[i + j * nn] == Qref[i + j * nn]);
			}
		}
		printf("Q == Qref ? %s\n", (agree ? "YES" : "NO"));

		gsl_matrix *Qm = gsl_matrix_alloc(nn, nn);
		for (size_t j = 0; j < nn; j++) {
			for (size_t i = 0; i < nn; i++) {
				gsl_matrix_set(Qm, i, j, Q[i + j * nn]);
			}
		}
		gsl_eigen_symmv_workspace *work = NULL;
		gsl_matrix *U = GMRFLib_gsl_duplicate_matrix(Qm);
		gsl_vector *S = gsl_vector_alloc(Qm->size1);
		work = gsl_eigen_symmv_alloc(Qm->size1);
		gsl_eigen_symmv(Qm, S, U, work);

		int nz = 0;
		for (size_t i = 0; i < nn; i++) {
			if (ABS(gsl_vector_get(S, i)) < FLT_EPSILON)
				nz++;
			printf("eigenvalue[%1zu] = %f\n", i, gsl_vector_get(S, i));
		}
		printf("rank-deficiancy: %d\n", nz);
	}
		break;

	case 221:
	{
		int n = atoi(args[0]);
		int s = atoi(args[1]);
		P(n);
		P(s);

		GMRFLib_seasonaldef_tp *sdef = Calloc(1, GMRFLib_seasonaldef_tp);
		sdef->n = n;
		sdef->s = s;
		sdef->cyclic = 1;
		sdef->log_prec_omp = NULL;
		Assert(sdef->cyclic);
		GMRFLib_seasonal_setup(sdef);
		Assert(sdef->cyclic);
		GMRFLib_graph_tp *graph = NULL;
		GMRFLib_make_seasonal_graph(&graph, sdef);
		Assert(sdef->cyclic);
		GMRFLib_seasonal_scale(0, sdef);
		Assert(sdef->cyclic);
		P(sdef->prec_scale[0]);
	}
		break;

	case 222:
	{
		P(GMRFLib_BLOCK_SIZE);
		GMRFLib_block_test();
	}
		break;

	case 223:
	{
		const char *home = inla_get_home_dir();
		if (home) {
			printf("Home directory: %s\n", home);
		} else {
			fprintf(stderr, "Could not determine home directory.\n");
		}
	}
		break;

	default:
	{
		printf("\nNo such test: %d\n", test_no);
	}
		break;
	}
	exit(EXIT_SUCCESS);
}
#endif
