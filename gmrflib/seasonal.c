#include "GMRFLib/GMRFLib.h"

#define BIDX(def_, i_, j_) (IMIN((i_), (j_)) * (def_)->s + IABS((j_) - (i_)))
#define BIDX_OPT(def_, imin_, imax_) ((imin_) * (def_)->s + (imax_) - (imin_))

void GMRFLib_seasonal_setup(GMRFLib_seasonaldef_tp *def)
{
	if (def->cyclic) {
		def->M = NULL;
	} else {
		// build the lookup matrix
		Assert(def->s >= 1);
		int s = def->s;
		int n = def->n;
		def->M = Calloc(n * s, int);

		for (int i = 0; i < n; i++) {
			if (i + s <= n) {
				for (int ii = i; ii < i + s; ii++) {
					for (int jj = ii; jj < i + s; jj++) {
						def->M[BIDX(def, ii, jj)]++;
					}
				}
			}
		}

#if 0
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) {
				printf("%3d", (IABS(i - j) < def->s ? def->M[BIDX(def, i, j)] : 0));
			}
			printf("\n");
		}
		printf("\n");
#endif
	}
}

double GMRFLib_seasonal(int thread_id, int node, int nnode, double *UNUSED(values), void *def)
{
	if (nnode < 0) {
		return NAN;
	}

	double val = 0.0;
	GMRFLib_seasonaldef_tp *sdef = (GMRFLib_seasonaldef_tp *) def;

	if (sdef->n < sdef->s) {
		return 0.0;
	}

	if (sdef->cyclic) {
		int diff = IMIN(IABS(node - nnode), IABS(IMIN(node, nnode) - IMAX(node, nnode) + sdef->n));
		if (diff >= sdef->s) {
			return 0.0;
		} else {
			val = (double) (sdef->s - diff);
		}
	} else {
		int imin = IMIN(node, nnode);
		int imax = IMAX(node, nnode);
		int diff = imax - imin;

		if (diff >= sdef->s) {
			return 0.0;
		} else {
			val = sdef->M[BIDX_OPT(sdef, imin, imax)];
		}
	}
	double prec = GMRFLib_SET_PREC(sdef);
	prec *= (sdef->prec_scale ? sdef->prec_scale[0] : 1.0);

	return val * prec;
}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
int GMRFLib_seasonal_scale(int thread_id, GMRFLib_seasonaldef_tp *def)
{
	GMRFLib_seasonaldef_tp *sdef = Calloc(1, GMRFLib_seasonaldef_tp);

	if (def->s == 1) {
		def->prec_scale = Calloc(1, double);
		def->prec_scale[0] = 1.0;
		return GMRFLib_SUCCESS;
	}

	int i, ii, j, k, n, m, s, nc = 0;

	Memcpy(sdef, def, sizeof(GMRFLib_seasonaldef_tp));
	n = sdef->n = (def->n / def->s) * def->s;	       // make sure its a multiplum of 's'
	s = sdef->s = def->s;
	m = n / s;
	Assert(m > 0);

	GMRFLib_graph_tp *graph = NULL;
	GMRFLib_constr_tp *constr = NULL;

	GMRFLib_make_seasonal_graph(&graph, sdef);

	if (sdef->cyclic) {
		LOG_ERROR("cyclic seasonal model with scale.model=TRUE is not implemented. Contact developers.");
		abort();
	} else {
		GMRFLib_make_empty_constr(&constr);
		nc = constr->nc = s - 1;
		constr->a_matrix = Calloc(nc * n, double);

		for (ii = 0; ii < m; ii++) {
			k = ii * s;
			for (j = 0; j < nc; j++) {
				i = k + j;
				constr->a_matrix[i * nc + j] = 1.0;
			}
			i = k + nc;
			for (j = 0; j < nc; j++) {
				constr->a_matrix[i * nc + j] = -1.0;
			}
		}
		constr->e_vector = Calloc(nc, double);
		GMRFLib_prepare_constr(constr, graph, GMRFLib_TRUE);
	}

	double *c = Calloc(n, double);
	double eps = GSL_SQRT_FLT_EPSILON;
	int retval = GMRFLib_SUCCESS, ok = 0, num_try = 0, num_try_max = 100;
	GMRFLib_error_handler_tp *old_handler = GMRFLib_set_error_handler_off();
	GMRFLib_smtp_tp local_smtp = GMRFLib_SMTP_TAUCS;
	GMRFLib_problem_tp *problem = NULL;
	GMRFLib_dfill(n, eps, c);

	while (!ok) {
		retval =
		    GMRFLib_init_problem(thread_id, &problem, NULL, NULL, c, NULL, graph, GMRFLib_seasonal, (void *) sdef, constr, NULL,
					 &local_smtp);
		switch (retval) {
		case GMRFLib_EPOSDEF:
			for (i = 0; i < n; i++) {
				c[i] *= 10.0;
			}
			problem = NULL;
			break;
		case GMRFLib_SUCCESS:
			ok = 1;
			break;
		default:
			GMRFLib_set_error_handler(old_handler);
			GMRFLib_ERROR(retval);
			abort();
			break;
		}

		if (++num_try >= num_try_max) {
			FIXME("This should not happen. Contact developers...");
			abort();
		}
	}
	GMRFLib_set_error_handler(old_handler);
	GMRFLib_Qinv(problem);

	double sum = 0.0;
	for (i = 0; i < n; i++) {
		sum += log(*(GMRFLib_Qinv_get(problem, i, i)));
	}
	def->prec_scale = Calloc(1, double);
	def->prec_scale[0] = exp(sum / n);

	Free(c);
	Free(sdef);
	GMRFLib_free_constr(constr);
	GMRFLib_graph_free(graph);
	GMRFLib_free_problem(problem);

	return GMRFLib_SUCCESS;
}

#pragma GCC diagnostic pop

int GMRFLib_make_seasonal_graph(GMRFLib_graph_tp **graph, GMRFLib_seasonaldef_tp *def)
{
	GMRFLib_graph_mk_linear(graph, def->n, def->s - 1, def->cyclic);
	return GMRFLib_SUCCESS;
}
