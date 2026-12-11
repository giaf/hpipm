/* Regression for the local linear term in QCQP absolute Newton models.
 * Only approximation/update routines are called: no IPM initialization,
 * complementarity RHS, KKT solve, stopping rule, or application is involved.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <blasfeo_d_aux.h>
#include <hpipm_d_ocp_qcqp_dim.h>
#include <hpipm_d_ocp_qcqp.h>
#include <hpipm_d_ocp_qcqp_sol.h>
#include <hpipm_d_ocp_qcqp_ipm.h>
#include <hpipm_d_ocp_qp.h>
#include <hpipm_d_dense_qcqp_dim.h>
#include <hpipm_d_dense_qcqp.h>
#include <hpipm_d_dense_qcqp_sol.h>
#include <hpipm_d_dense_qcqp_ipm.h>
#include <hpipm_d_dense_qp.h>

/* Internal entry points under test; no public API is added. */
void d_ocp_qcqp_approx_qp(struct d_ocp_qcqp *, struct d_ocp_qcqp_sol *,
    struct d_ocp_qp *, struct d_ocp_qcqp_ipm_ws *);
void d_ocp_qcqp_update_qp_abs_step(struct d_ocp_qcqp *,
    struct d_ocp_qcqp_sol *, struct d_ocp_qp *, struct d_ocp_qcqp_ipm_ws *);
void d_dense_qcqp_approx_qp(struct d_dense_qcqp *, struct d_dense_qcqp_sol *,
    struct d_dense_qp *, struct d_dense_qcqp_ipm_ws *);
void d_dense_qcqp_update_qp_abs_step(struct d_dense_qcqp *,
    struct d_dense_qcqp_sol *, struct d_dense_qp *, struct d_dense_qcqp_ipm_ws *);

/* Column-major, symmetric input data. Nonzero affine constraint terms ensure
 * that subtracting the complete cached constraint gradient is not accepted. */
static const double H0[] = {3.0, 0.2, 0.2, 5.0};
static const double Hq[2][4] = {{2.0, 0.25, 0.25, 1.5},
                              {1.0, -0.3, -0.3, 2.5}};
static const double affine[2][2] = {{1.1, -0.9}, {-0.4, 0.6}};
static const double points[][2] = {{0.4, -0.7}, {0.4, -0.7}, {-0.2, 0.6},
                                 {0.8, 0.15}, {0.8, 0.15}, {0.0, 0.0},
                                 {0.4, -0.7}};
static const double multipliers[][2] = {{1.25, 0.75}, {1.25, 0.75},
    {1.25, 0.75}, {0.3, 2.2}, {0.0, 0.0}, {2.0, 1.0}, {1.25, 0.75}};

static void *allocate(hpipm_size_t bytes)
    {
    void *memory = calloc(1, bytes ? bytes : 1);
    if(!memory)
        {
        fputs("allocation failed\n", stderr);
        exit(2);
        }
    return memory;
    }

static void base_gradient(int stage, int zero_base, double *g)
    {
    g[0] = zero_base ? 0.0 : 0.7+stage;
    g[1] = zero_base ? 0.0 : -1.2-stage;
    g[2] = 11.0+stage;
    g[3] = 13.0+stage;
    }

static void set_iterate(int nq, int ns, int update,
    struct blasfeo_dvec *z, struct blasfeo_dvec *lam)
    {
    int i;
    blasfeo_pack_dvec(2, (double *) points[update], 1, z, 0);
    blasfeo_dvecse(2*nq+2*ns, 0.0, lam, 0);
    for(i=0; i<nq; i++)
        blasfeo_dvecin1(multipliers[update][i], lam, nq+i);
    }

static int check_gradient(const char *name, int stage, int nq, int ns, int zero_base,
    int update, struct blasfeo_dvec *actual, struct blasfeo_dvec *original,
    struct blasfeo_dmat *actual_H)
    {
    int i, j, q, failures = 0;
    double g[4], observed[4], unchanged[4], W[4];
    base_gradient(stage, zero_base, g);
    blasfeo_unpack_dvec(2+2*ns, actual, 0, observed, 1);
    blasfeo_unpack_dvec(2+2*ns, original, 0, unchanged, 1);
    if(actual_H)
        blasfeo_unpack_dmat(2, 2, actual_H, 0, 0, W, 2);
    for(i=0; i<2+2*ns; i++)
        {
        double curvature = 0.0;
        if(i<2)
            for(q=0; q<nq; q++)
                for(j=0; j<2; j++)
                    curvature += multipliers[update][q]*Hq[q][i+2*j]*points[update][j];
        if(!isfinite(observed[i]) || fabs(observed[i]-(g[i]-curvature))>1e-12)
            {
            fprintf(stderr, "%s stage=%d update=%d g[%d]: expected %.17g, got %.17g\n",
                name, stage, update, i, g[i]-curvature, observed[i]);
            failures++;
            }
        if(!isfinite(unchanged[i]) || fabs(unchanged[i]-g[i])>1e-12)
            {
            fprintf(stderr, "%s changed the original objective at stage=%d g[%d]\n",
                name, stage, i);
            failures++;
            }
        if(i<2 && actual_H)
            {
            double objective_gradient = g[i];
            double model_gradient = observed[i];
            /* This additional identity uses the actual QP Hessian only in
             * the control-only OCP and dense zero-base cases, where Hessian
             * rebuilding is independent of the state-column reset issue. */
            for(j=0; j<2; j++)
                {
                objective_gradient += H0[i+2*j]*points[update][j];
                model_gradient += W[i+2*j]*points[update][j];
                }
            if(!isfinite(model_gradient) || fabs(model_gradient-objective_gradient)>1e-12)
                {
                fprintf(stderr, "%s stage=%d update=%d model gradient mismatch\n",
                    name, stage, update);
                failures++;
                }
            }
        }
    return failures;
    }

static int test_ocp(const char *name, int N, int nq, int ns, int zero_base)
    {
    int stage, q, update, failures = 0;
    double g[4];
    struct d_ocp_qcqp_dim dim = {0};
    struct d_ocp_qcqp qcqp = {0};
    struct d_ocp_qcqp_sol sol = {0};
    struct d_ocp_qcqp_ipm_arg arg = {0};
    struct d_ocp_qcqp_ipm_ws ws = {0};
    void *dm = allocate(d_ocp_qcqp_dim_memsize(N));
    void *qm, *sm, *am, *wm;
    d_ocp_qcqp_dim_create(N, &dim, dm);
    for(stage=0; stage<=N; stage++)
        {
        int nu = zero_base ? 2 : (stage<N ? 1 : 0);
        d_ocp_qcqp_dim_set_nu(stage, nu, &dim);
        d_ocp_qcqp_dim_set_nx(stage, 2-nu, &dim);
        d_ocp_qcqp_dim_set_nq(stage, nq, &dim);
        d_ocp_qcqp_dim_set_ns(stage, ns, &dim);
        }
    qm = allocate(d_ocp_qcqp_memsize(&dim));
    d_ocp_qcqp_create(&dim, &qcqp, qm);
    d_ocp_qcqp_set_all_zero(&qcqp);
    for(stage=0; stage<=N; stage++)
        {
        base_gradient(stage, zero_base, g);
        blasfeo_pack_dmat(2, 2, (double *) H0, 2, qcqp.RSQrq+stage, 0, 0);
        blasfeo_pack_dvec(2+2*ns, g, 1, qcqp.rqz+stage, 0);
        for(q=0; q<nq; q++)
            {
            blasfeo_pack_dmat(2, 2, (double *) Hq[q], 2, &qcqp.Hq[stage][q], 0, 0);
            blasfeo_pack_dmat(2, 1, (double *) affine[q], 2, qcqp.DCt+stage, 0, q);
            }
        if(ns)
            qcqp.idxs_rev[stage][0] = 0;
        }
    sm = allocate(d_ocp_qcqp_sol_memsize(&dim));
    d_ocp_qcqp_sol_create(&dim, &sol, sm);
    for(stage=0; stage<=N; stage++)
        set_iterate(nq, ns, 0, sol.ux+stage, sol.lam+stage);
    am = allocate(d_ocp_qcqp_ipm_arg_memsize(&dim));
    d_ocp_qcqp_ipm_arg_create(&dim, &arg, am);
    d_ocp_qcqp_ipm_arg_set_default(SPEED_ABS, &arg);
    wm = allocate(d_ocp_qcqp_ipm_ws_memsize(&dim, &arg));
    d_ocp_qcqp_ipm_ws_create(&dim, &arg, &ws, wm);
    d_ocp_qcqp_approx_qp(&qcqp, &sol, ws.qp, &ws);
    for(update=0; update<7; update++)
        {
        for(stage=0; stage<=N; stage++)
            set_iterate(nq, ns, update, sol.ux+stage, sol.lam+stage);
        d_ocp_qcqp_update_qp_abs_step(&qcqp, &sol, ws.qp, &ws);
        for(stage=0; stage<=N; stage++)
            failures += check_gradient(name, stage, nq, ns, zero_base, update,
                ws.qp->rqz+stage, qcqp.rqz+stage, zero_base ? ws.qp->RSQrq+stage : NULL);
        }
    printf("%s: %s\n", name, failures ? "FAIL" : "PASS");
    free(wm); free(am); free(sm); free(qm); free(dm);
    return failures;
    }

static int test_dense(const char *name, int nq, int ns, int zero_base)
    {
    int q, update, failures = 0;
    double g[4];
    struct d_dense_qcqp_dim dim = {0};
    struct d_dense_qcqp qcqp = {0};
    struct d_dense_qcqp_sol sol = {0};
    struct d_dense_qcqp_ipm_arg arg = {0};
    struct d_dense_qcqp_ipm_ws ws = {0};
    void *dm = allocate(d_dense_qcqp_dim_memsize());
    void *qm, *sm, *am, *wm;
    d_dense_qcqp_dim_create(&dim, dm);
    d_dense_qcqp_dim_set_nv(2, &dim);
    d_dense_qcqp_dim_set_nq(nq, &dim);
    d_dense_qcqp_dim_set_ns(ns, &dim);
    qm = allocate(d_dense_qcqp_memsize(&dim));
    d_dense_qcqp_create(&dim, &qcqp, qm);
    base_gradient(0, zero_base, g);
    blasfeo_pack_dmat(2, 2, (double *) H0, 2, qcqp.Hv, 0, 0);
    blasfeo_pack_dvec(2+2*ns, g, 1, qcqp.gz, 0);
    for(q=0; q<nq; q++)
        {
        blasfeo_pack_dmat(2, 2, (double *) Hq[q], 2, qcqp.Hq+q, 0, 0);
        blasfeo_pack_dmat(2, 1, (double *) affine[q], 2, qcqp.Ct, 0, q);
        }
    if(ns)
        qcqp.idxs_rev[0] = 0;
    sm = allocate(d_dense_qcqp_sol_memsize(&dim));
    d_dense_qcqp_sol_create(&dim, &sol, sm);
    set_iterate(nq, ns, 0, sol.v, sol.lam);
    am = allocate(d_dense_qcqp_ipm_arg_memsize(&dim));
    d_dense_qcqp_ipm_arg_create(&dim, &arg, am);
    d_dense_qcqp_ipm_arg_set_default(SPEED_ABS, &arg);
    wm = allocate(d_dense_qcqp_ipm_ws_memsize(&dim, &arg));
    d_dense_qcqp_ipm_ws_create(&dim, &arg, &ws, wm);
    d_dense_qcqp_approx_qp(&qcqp, &sol, ws.qp, &ws);
    for(update=0; update<7; update++)
        {
        set_iterate(nq, ns, update, sol.v, sol.lam);
        d_dense_qcqp_update_qp_abs_step(&qcqp, &sol, ws.qp, &ws);
        failures += check_gradient(name, 0, nq, ns, zero_base, update,
            ws.qp->gz, qcqp.gz, zero_base ? ws.qp->Hv : NULL);
        }
    printf("%s: %s\n", name, failures ? "FAIL" : "PASS");
    free(wm); free(am); free(sm); free(qm); free(dm);
    return failures;
    }

int main(void)
    {
    int failures = 0;
    failures += test_ocp("OCP zero-base control-only", 0, 2, 0, 1);
    failures += test_dense("Dense zero-base", 2, 0, 1);
    failures += test_ocp("OCP quadratic", 0, 2, 0, 0);
    failures += test_ocp("OCP staged soft", 1, 2, 1, 0);
    failures += test_ocp("OCP QP special case", 0, 0, 0, 0);
    failures += test_dense("Dense quadratic", 2, 0, 0);
    failures += test_dense("Dense soft", 2, 1, 0);
    failures += test_dense("Dense QP special case", 0, 0, 0);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
    }
