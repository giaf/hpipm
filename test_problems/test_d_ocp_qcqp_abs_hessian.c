/* Regression test for the Hessian reset in the OCP-QCQP absolute update.
 * This exercises matrix construction only: no IPM initialization, Newton
 * system or convergence test is involved.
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

/* Internal entry points under test; they are not part of the public API. */
void d_ocp_qcqp_approx_qp(struct d_ocp_qcqp *, struct d_ocp_qcqp_sol *,
    struct d_ocp_qp *, struct d_ocp_qcqp_ipm_ws *);
void d_ocp_qcqp_update_qp_abs_step(struct d_ocp_qcqp *,
    struct d_ocp_qcqp_sol *, struct d_ocp_qp *, struct d_ocp_qcqp_ipm_ws *);

static void *allocate(hpipm_size_t bytes)
    {
    void *memory = calloc(1, bytes ? bytes : 1);
    if(memory == NULL)
        {
        fprintf(stderr, "allocation failed\n");
        exit(2);
        }
    return memory;
    }

static int check_hessian(const char *name, int update, int n,
    double lambda, const double *H0, const double *Hq, struct d_ocp_qp *qp)
    {
    int row, col, failures = 0;
    double H[9];
    blasfeo_unpack_dmat(n, n, qp->RSQrq, 0, 0, H, n);
    for(col=0; col<n; col++)
        for(row=col; row<n; row++)
            {
            double expected = H0[row+n*col] + lambda*Hq[row+n*col];
            double actual = H[row+n*col];
            if(!isfinite(actual) || fabs(actual-expected)>1e-12)
                {
                fprintf(stderr,
                    "%s, update %d, H(%d,%d): expected %.17g, got %.17g\n",
                    name, update, row, col, expected, actual);
                failures++;
                }
            }
    return failures;
    }

static int run_case(const char *name, int nu, int nx)
    {
    int i, j, failures = 0, n = nu+nx;
    const double multipliers[] = {2.0, 2.0, 3.0, 0.0};
    double H0[9], Hq[9], z[3];
    struct d_ocp_qcqp_dim dim = {0};
    struct d_ocp_qcqp qcqp = {0};
    struct d_ocp_qcqp_sol sol = {0};
    struct d_ocp_qcqp_ipm_arg arg = {0};
    struct d_ocp_qcqp_ipm_ws ws = {0};
    void *dim_mem = allocate(d_ocp_qcqp_dim_memsize(0));
    void *qcqp_mem, *sol_mem, *arg_mem, *ws_mem;

    d_ocp_qcqp_dim_create(0, &dim, dim_mem);
    d_ocp_qcqp_dim_set_nu(0, nu, &dim);
    d_ocp_qcqp_dim_set_nx(0, nx, &dim);
    d_ocp_qcqp_dim_set_nq(0, 1, &dim);
    /* ns=0: all ordinary state columns must still be restored. */
    d_ocp_qcqp_dim_set_ns(0, 0, &dim);
    qcqp_mem = allocate(d_ocp_qcqp_memsize(&dim));
    d_ocp_qcqp_create(&dim, &qcqp, qcqp_mem);
    d_ocp_qcqp_set_all_zero(&qcqp);
    for(j=0; j<n; j++)
        for(i=0; i<n; i++)
            {
            H0[i+n*j] = i==j ? 1.0+i : 0.1;
            Hq[i+n*j] = i==j ? 2.0+i : 0.2;
            }
    /* Pack the complete ordinary-variable blocks, including off-diagonals. */
    blasfeo_pack_dmat(n, n, H0, n, qcqp.RSQrq, 0, 0);
    blasfeo_pack_dmat(n, n, Hq, n, &qcqp.Hq[0][0], 0, 0);
    sol_mem = allocate(d_ocp_qcqp_sol_memsize(&dim));
    d_ocp_qcqp_sol_create(&dim, &sol, sol_mem);
    for(i=0; i<n; i++)
        z[i] = 0.25*(i+1);
    blasfeo_pack_dvec(n, z, 1, sol.ux, 0);
    blasfeo_dvecin1(0.0, sol.lam, 0);
    blasfeo_dvecin1(multipliers[0], sol.lam, 1);
    arg_mem = allocate(d_ocp_qcqp_ipm_arg_memsize(&dim));
    d_ocp_qcqp_ipm_arg_create(&dim, &arg, arg_mem);
    d_ocp_qcqp_ipm_arg_set_default(SPEED_ABS, &arg);
    ws_mem = allocate(d_ocp_qcqp_ipm_ws_memsize(&dim, &arg));
    d_ocp_qcqp_ipm_ws_create(&dim, &arg, &ws, ws_mem);

    d_ocp_qcqp_approx_qp(&qcqp, &sol, ws.qp, &ws);
    failures += check_hessian(name, 0, n, multipliers[0], H0, Hq, ws.qp);
    for(i=0; i<4; i++)
        {
        blasfeo_dvecin1(multipliers[i], sol.lam, 1);
        d_ocp_qcqp_update_qp_abs_step(&qcqp, &sol, ws.qp, &ws);
        failures += check_hessian(name, i+1, n, multipliers[i], H0, Hq, ws.qp);
        }
    printf("%s: %s\n", name, failures ? "FAIL" : "PASS");
    free(ws_mem);
    free(arg_mem);
    free(sol_mem);
    free(qcqp_mem);
    free(dim_mem);
    return failures;
    }

int main(void)
    {
    int failures = 0;
    failures += run_case("state-only (nu=0,nx=1,ns=0)", 0, 1);
    failures += run_case("mixed (nu=1,nx=2,ns=0)", 1, 2);
    failures += run_case("control-only (nu=2,nx=0,ns=0)", 2, 0);
    return failures ? 1 : 0;
    }
