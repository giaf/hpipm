/* Regression for the complementarity RHS buffer used by QCQP SPEED_ABS.
 *
 * All test problems are QPs represented through the QCQP APIs (nq == 0):
 *     min 0.5*z*z + g*z, subject to -1 <= z <= 1.
 * The OCP case is N=0, nu=0, nx=1 (a free terminal state).
 * Therefore quadratic-constraint Hessian and gradient updates cannot affect
 * this regression. No solver settings are changed after set_default().
 *
 * Build from the HPIPM root, with BLASFEO installed at $BLASFEO_PATH:
 * cc -O2 -Iinclude -I$BLASFEO_PATH/include test_problems/test_d_qcqp_abs_rhs.c \
 *    lib/libhpipm.a $BLASFEO_PATH/lib/libblasfeo.a -lm -o test_qcqp_abs_rhs
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <hpipm_d_ocp_qcqp.h>
#include <hpipm_d_ocp_qcqp_dim.h>
#include <hpipm_d_ocp_qcqp_ipm.h>
#include <hpipm_d_ocp_qcqp_res.h>
#include <hpipm_d_ocp_qcqp_sol.h>
#include <hpipm_d_dense_qcqp.h>
#include <hpipm_d_dense_qcqp_dim.h>
#include <hpipm_d_dense_qcqp_ipm.h>
#include <hpipm_d_dense_qcqp_res.h>
#include <hpipm_d_dense_qcqp_sol.h>

static void *allocate(hpipm_size_t size)
    {
    void *memory = calloc(1, size ? size : 1);
    if(!memory)
        {
        fputs("allocation failed\n", stderr);
        exit(2);
        }
    return memory;
    }

static int check(const char *name, enum hpipm_mode mode, double g,
        int status, int iter, double z, double *res)
    {
    const double expected = fmax(-1.0, fmin(1.0, -g));
    int i;
    int pass = status==0 && isfinite(z) && fabs(z-expected)<1e-7;
    for(i=0; i<4; i++)
        pass = pass && isfinite(res[i]) && res[i]<1e-7;
    printf("%s mode=%d g=%g status=%d iter=%d z=%.17g expected=%g "
            "res=[%.3e %.3e %.3e %.3e] %s\n",
            name, mode, g, status, iter, z, expected,
            res[0], res[1], res[2], res[3], pass ? "PASS" : "FAIL");
    return !pass;
    }

static int test_ocp(enum hpipm_mode mode, double g)
    {
    struct d_ocp_qcqp_dim dim;
    void *dm=allocate(d_ocp_qcqp_dim_memsize(0));
    d_ocp_qcqp_dim_create(0, &dim, dm);
    d_ocp_qcqp_dim_set_nx(0, 1, &dim);
    d_ocp_qcqp_dim_set_nu(0, 0, &dim);
    d_ocp_qcqp_dim_set_nbx(0, 1, &dim);
    d_ocp_qcqp_dim_set_nbu(0, 0, &dim);
    d_ocp_qcqp_dim_set_ng(0, 0, &dim);
    d_ocp_qcqp_dim_set_nq(0, 0, &dim);
    d_ocp_qcqp_dim_set_ns(0, 0, &dim);
    struct d_ocp_qcqp qp;
    void *qm=allocate(d_ocp_qcqp_memsize(&dim));
    d_ocp_qcqp_create(&dim, &qp, qm);
    d_ocp_qcqp_set_all_zero(&qp);
    double h=1.0, lower=-1.0, upper=1.0;
    int index=0;
    d_ocp_qcqp_set_Q(0, &h, &qp);
    d_ocp_qcqp_set_q(0, &g, &qp);
    d_ocp_qcqp_set_idxbx(0, &index, &qp);
    d_ocp_qcqp_set_lbx(0, &lower, &qp);
    d_ocp_qcqp_set_ubx(0, &upper, &qp);

    struct d_ocp_qcqp_sol sol;
    void *sm=allocate(d_ocp_qcqp_sol_memsize(&dim));
    d_ocp_qcqp_sol_create(&dim, &sol, sm);
    struct d_ocp_qcqp_ipm_arg arg = {0};
    void *am=allocate(d_ocp_qcqp_ipm_arg_memsize(&dim));
    d_ocp_qcqp_ipm_arg_create(&dim, &arg, am);
    d_ocp_qcqp_ipm_arg_set_default(mode, &arg);
    struct d_ocp_qcqp_ipm_ws ws;
    void *wm=allocate(d_ocp_qcqp_ipm_ws_memsize(&dim, &arg));
    d_ocp_qcqp_ipm_ws_create(&dim, &arg, &ws, wm);
    d_ocp_qcqp_ipm_solve(&qp, &sol, &arg, &ws);
    int status, iter;
    double z;
    d_ocp_qcqp_ipm_get_status(&ws, &status);
    d_ocp_qcqp_ipm_get_iter(&ws, &iter);
    d_ocp_qcqp_sol_get_x(0, &sol, &z);
    struct d_ocp_qcqp_res res;
    struct d_ocp_qcqp_res_ws rws;
    void *rm=allocate(d_ocp_qcqp_res_memsize(&dim));
    void *rwm=allocate(d_ocp_qcqp_res_ws_memsize(&dim));
    d_ocp_qcqp_res_create(&dim, &res, rm);
    d_ocp_qcqp_res_ws_create(&dim, &rws, rwm);
    d_ocp_qcqp_res_compute(&qp, &sol, &res, &rws);
    d_ocp_qcqp_res_compute_inf_norm(&res);
    int failed=check("OCP-QCQP", mode, g, status, iter, z, res.res_max);
    free(rwm); free(rm); free(wm); free(am); free(sm); free(qm); free(dm);
    return failed;
    }

static int test_dense(enum hpipm_mode mode, double g)
    {
    struct d_dense_qcqp_dim dim;
    void *dm=allocate(d_dense_qcqp_dim_memsize());
    d_dense_qcqp_dim_create(&dim, dm);
    d_dense_qcqp_dim_set_nv(1, &dim);
    d_dense_qcqp_dim_set_ne(0, &dim);
    d_dense_qcqp_dim_set_nb(1, &dim);
    d_dense_qcqp_dim_set_ng(0, &dim);
    d_dense_qcqp_dim_set_nq(0, &dim);
    d_dense_qcqp_dim_set_ns(0, &dim);
    struct d_dense_qcqp qp;
    void *qm=allocate(d_dense_qcqp_memsize(&dim));
    d_dense_qcqp_create(&dim, &qp, qm);
    double h=1.0, lower=-1.0, upper=1.0;
    int index=0;
    d_dense_qcqp_set_H(&h, &qp);
    d_dense_qcqp_set_g(&g, &qp);
    d_dense_qcqp_set_idxb(&index, &qp);
    d_dense_qcqp_set_lb(&lower, &qp);
    d_dense_qcqp_set_ub(&upper, &qp);

    struct d_dense_qcqp_sol sol;
    void *sm=allocate(d_dense_qcqp_sol_memsize(&dim));
    d_dense_qcqp_sol_create(&dim, &sol, sm);
    struct d_dense_qcqp_ipm_arg arg = {0};
    void *am=allocate(d_dense_qcqp_ipm_arg_memsize(&dim));
    d_dense_qcqp_ipm_arg_create(&dim, &arg, am);
    d_dense_qcqp_ipm_arg_set_default(mode, &arg);
    struct d_dense_qcqp_ipm_ws ws;
    void *wm=allocate(d_dense_qcqp_ipm_ws_memsize(&dim, &arg));
    d_dense_qcqp_ipm_ws_create(&dim, &arg, &ws, wm);
    d_dense_qcqp_ipm_solve(&qp, &sol, &arg, &ws);
    int status, iter;
    double z;
    d_dense_qcqp_ipm_get_status(&ws, &status);
    d_dense_qcqp_ipm_get_iter(&ws, &iter);
    d_dense_qcqp_sol_get_v(&sol, &z);
    struct d_dense_qcqp_res res;
    struct d_dense_qcqp_res_ws rws;
    void *rm=allocate(d_dense_qcqp_res_memsize(&dim));
    void *rwm=allocate(d_dense_qcqp_res_ws_memsize(&dim));
    d_dense_qcqp_res_create(&dim, &res, rm);
    d_dense_qcqp_res_ws_create(&dim, &rws, rwm);
    d_dense_qcqp_res_compute(&qp, &sol, &res, &rws);
    d_dense_qcqp_res_compute_inf_norm(&res);
    int failed=check("Dense-QCQP", mode, g, status, iter, z, res.res_max);
    free(rwm); free(rm); free(wm); free(am); free(sm); free(qm); free(dm);
    return failed;
    }

int main(void)
    {
    const enum hpipm_mode modes[]={SPEED_ABS, SPEED, ROBUST};
    const double gradients[]={-2.0, 0.25, 2.0};
    int i, j, failed=0;
    for(i=0; i<3; i++)
        for(j=0; j<3; j++)
            {
            failed += test_ocp(modes[i], gradients[j]);
            failed += test_dense(modes[i], gradients[j]);
            }
    return failed ? EXIT_FAILURE : EXIT_SUCCESS;
    }
