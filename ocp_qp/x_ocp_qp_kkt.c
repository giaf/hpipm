/**************************************************************************************************
*                                                                                                 *
* This file is part of HPIPM.                                                                     *
*                                                                                                 *
* HPIPM -- High-Performance Interior Point Method.                                                *
* Copyright (C) 2019 by Gianluca Frison.                                                          *
* Developed at IMTEK (University of Freiburg) under the supervision of Moritz Diehl.              *
* All rights reserved.                                                                            *
*                                                                                                 *
* The 2-Clause BSD License                                                                        *
*                                                                                                 *
* Redistribution and use in source and binary forms, with or without                              *
* modification, are permitted provided that the following conditions are met:                     *
*                                                                                                 *
* 1. Redistributions of source code must retain the above copyright notice, this                  *
*    list of conditions and the following disclaimer.                                             *
* 2. Redistributions in binary form must reproduce the above copyright notice,                    *
*    this list of conditions and the following disclaimer in the documentation                    *
*    and/or other materials provided with the distribution.                                       *
*                                                                                                 *
* THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND                 *
* ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED                   *
* WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE                          *
* DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR                 *
* ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES                  *
* (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;                    *
* LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND                     *
* ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT                      *
* (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS                   *
* SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.                                    *
*                                                                                                 *
* Author: Gianluca Frison, gianluca.frison (at) imtek.uni-freiburg.de                             *
*                                                                                                 *
**************************************************************************************************/



#if 0
static REAL hypot2(REAL x, REAL y)
{
    return sqrt(x*x + y*y);
}



/* Symmetric Householder reduction to tridiagonal form. */
static void tred2(int dim, REAL *V, REAL *d, REAL *e)
{
    /* This is derived from the Algol procedures tred2 by
    Bowdler, Martin, Reinsch, and Wilkinson, Handbook for
    Auto. Comp., Vol.ii-Linear Algebra, and the corresponding
    Fortran subroutine in EISPACK. */

    int i, j, k;
    REAL f, g, h, hh, scale;
    for (j = 0; j < dim; j++)
    {
        d[j] = V[(dim - 1) * dim + j];
    }

    /* Householder reduction to tridiagonal form. */

    for (i = dim - 1; i > 0; i--)
    {
        /* Scale to avoid under/overflow. */

        scale = 0.0;
        h = 0.0;
        for (k = 0; k < i; k++)
        {
            scale = scale + fabs(d[k]);
        }
        if (scale == 0.0)
        {
            e[i] = d[i - 1];
            for (j = 0; j < i; j++)
            {
                d[j] = V[(i - 1) * dim + j];
                V[i * dim + j] = 0.0;
                V[j * dim + i] = 0.0;
            }
        }
        else
        {
            /* Generate Householder vector. */

            for (k = 0; k < i; k++)
            {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            f = d[i - 1];
            g = sqrt(h);
            if (f > 0)
            {
                g = -g;
            }
            e[i] = scale * g;
            h = h - f * g;
            d[i - 1] = f - g;
            for (j = 0; j < i; j++)
            {
                e[j] = 0.0;
            }

            /* Apply similarity transformation to remaining columns. */

            for (j = 0; j < i; j++)
            {
                f = d[j];
                V[j * dim + i] = f;
                g = e[j] + V[j * dim + j] * f;
                for (k = j + 1; k <= i - 1; k++)
                {
                    g += V[k * dim + j] * d[k];
                    e[k] += V[k * dim + j] * f;
                }
                e[j] = g;
            }
            f = 0.0;
            for (j = 0; j < i; j++)
            {
                e[j] /= h;
                f += e[j] * d[j];
            }
            hh = f / (h + h);
            for (j = 0; j < i; j++)
            {
                e[j] -= hh * d[j];
            }
            for (j = 0; j < i; j++)
            {
                f = d[j];
                g = e[j];
                for (k = j; k <= i - 1; k++)
                {
                    V[k * dim + j] -= (f * e[k] + g * d[k]);
                }
                d[j] = V[(i - 1) * dim + j];
                V[i * dim + j] = 0.0;
            }
        }
        d[i] = h;
    }

    /* Accumulate transformations. */

    for (i = 0; i < dim - 1; i++)
    {
        V[(dim - 1) * dim + i] = V[i * dim + i];
        V[i * dim + i] = 1.0;
        h = d[i + 1];
        if (h != 0.0)
        {
            for (k = 0; k <= i; k++)
            {
                d[k] = V[k * dim + i + 1] / h;
            }
            for (j = 0; j <= i; j++)
            {
                g = 0.0;
                for (k = 0; k <= i; k++)
                {
                    g += V[k * dim + i + 1] * V[k * dim + j];
                }
                for (k = 0; k <= i; k++)
                {
                    V[k * dim + j] -= g * d[k];
                }
            }
        }
        for (k = 0; k <= i; k++)
        {
            V[k * dim + i + 1] = 0.0;
        }
    }
    for (j = 0; j < dim; j++)
    {
        d[j] = V[(dim - 1) * dim + j];
        V[(dim - 1) * dim + j] = 0.0;
    }
    if (dim > 0)
    {
        V[(dim - 1) * dim + dim - 1] = 1.0;
        e[0] = 0.0;
    }
}



/* Symmetric tridiagonal QL algorithm. */
static void tql2(int dim, REAL *V, REAL *d, REAL *e)
{
    /*  This is derived from the Algol procedures tql2, by
    Bowdler, Martin, Reinsch, and Wilkinson, Handbook for
    Auto. Comp., Vol.ii-Linear Algebra, and the corresponding
    Fortran subroutine in EISPACK. */
    // http://www.netlib.org/eispack/tql2.f

    int i, m, l, k;
    REAL g, p, r, dl1, h, f, tst1, eps;
    REAL c, c2, c3, el1, s, s2;

    for (i = 1; i < dim; i++)
    {
        e[i - 1] = e[i];
    }
    e[dim - 1] = 0.0;

    f = 0.0;
    tst1 = 0.0;
    eps = pow(2.0, -52.0);
    for (l = 0; l < dim; l++)
    {
        /* Find small subdiagonal element */

        tst1 = fmax(tst1, fabs(d[l]) + fabs(e[l]));
        m = l;
        while (m < dim-1)
        {
            if (fabs(e[m]) <= eps * tst1)
            {
                break;
            }
            m++;
        }

        /* If m == l, d[l] is an eigenvalue,
        otherwise, iterate. */

        if (m > l)
        {
            int iter = 0;
            do
            {
                iter = iter + 1;
                /* Compute implicit shift */

                g = d[l];
                p = (d[l + 1] - g) / (2.0 * e[l]);
                r = hypot2(p, 1.0);
                if (p < 0)
                {
                    r = -r;
                }
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                dl1 = d[l + 1];
                h = g - d[l];
                for (i = l + 2; i < dim; i++)
                {
                    d[i] -= h;
                }
                f = f + h;

                /* Implicit QL transformation. */

                p = d[m];
                c = 1.0;
                c2 = c;
                c3 = c;
                el1 = e[l + 1];
                s = 0.0;
                s2 = 0.0;
                for (i = m - 1; i >= l; i--)
                {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = hypot2(p, e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);

                    /* Accumulate transformation. */

                    for (k = 0; k < dim; k++)
                    {
                        h = V[k * dim + i + 1];
                        V[k * dim + i + 1] = s * V[k * dim + i] + c * h;
                        V[k * dim + i] = c * V[k * dim + i] - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;

                /* Check for convergence. */

            } while (fabs(e[l]) > eps * tst1 && iter < 20); /* (Check iteration count here.) */
        }
        d[l] = d[l] + f;
        e[l] = 0.0;
    }
}



static void acados_eigen_decomposition(int dim, REAL *V, REAL *d, REAL *e)
{
    int i, j;

    tred2(dim, V, d, e);
    tql2(dim, V, d, e);

    return;
}
#endif


// backward Riccati recursion
void OCP_QP_FACT_SOLVE_KKT_UNCONSTR(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	int ii;

	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;

	struct STRMAT *BAbt = qp->BAbt;
	struct STRMAT *RSQrq = qp->RSQrq;
	struct STRVEC *b = qp->b;
	struct STRVEC *rqz = qp->rqz;

	struct STRVEC *ux = qp_sol->ux;
	struct STRVEC *pi = qp_sol->pi;

	struct STRMAT *L = ws->L;
	struct STRVEC *l = ws->l;
	struct STRMAT *AL = ws->AL;

	struct STRVEC *tmp_nuxM = ws->tmp_nuxM;

	if(arg->square_root_alg)
		{
		ws->valid_ric_p = 0;

		// factorization and backward substitution

		// last stage
		ROWIN(nu[N]+nx[N], 1.0, rqz+N, 0, RSQrq+N, nu[N]+nx[N], 0);
		DIARE(nu[N]+nx[N], arg->reg_prim, RSQrq+N, 0, 0);
		POTRF_L_MN(nu[N]+nx[N]+1, nu[N]+nx[N], RSQrq+N, 0, 0, L+N, 0, 0);
		DIARE(nu[N]+nx[N], -arg->reg_prim, RSQrq+N, 0, 0);

		// middle stages
		for(ii=0; ii<N; ii++)
			{
			ROWIN(nx[N-ii], 1.0, b+N-ii-1, 0, BAbt+N-ii-1, nu[N-ii-1]+nx[N-ii-1], 0);
			TRMM_RLNN(nu[N-ii-1]+nx[N-ii-1]+1, nx[N-ii], 1.0, L+(N-ii), nu[N-ii], nu[N-ii], BAbt+N-ii-1, 0, 0, AL, 0, 0);
			GEAD(1, nx[N-ii], 1.0, L+N-ii, nu[N-ii]+nx[N-ii], nu[N-ii], AL, nu[N-ii-1]+nx[N-ii-1], 0);

			ROWIN(nu[N-ii-1]+nx[N-ii-1], 1.0, rqz+N-ii-1, 0, RSQrq+N-ii-1, nu[N-ii-1]+nx[N-ii-1], 0);
			DIARE(nu[N-ii-1]+nx[N-ii-1], arg->reg_prim, RSQrq+N-ii-1, 0, 0);
			SYRK_POTRF_LN_MN(nu[N-ii-1]+nx[N-ii-1]+1, nu[N-ii-1]+nx[N-ii-1], nx[N-ii], AL, 0, 0, AL, 0, 0, RSQrq+(N-ii-1), 0, 0, L+(N-ii-1), 0, 0);
			DIARE(nu[N-ii-1]+nx[N-ii-1], -arg->reg_prim, RSQrq+N-ii-1, 0, 0);
			}

		// forward substitution

		// first stage
		ii = 0;
		ROWEX(nu[ii]+nx[ii], -1.0, L+ii, nu[ii]+nx[ii], 0, ux+ii, 0);
		VECCPSC(nu[ii]+nx[ii], -1.0, ux+ii, 0, l+ii, 0);
		ROWEX(nx[ii+1], 1.0, L+ii+1, nu[ii+1]+nx[ii+1], nu[ii+1], tmp_nuxM, 0);
		VECCP(nx[ii+1], tmp_nuxM, 0, l+ii+1, nu[ii+1]); // TODO remove tmp_nuxM and use l instead !!!!!
		TRSV_LTN(nu[ii]+nx[ii], L+ii, 0, 0, ux+ii, 0, ux+ii, 0);
		GEMV_T(nu[ii]+nx[ii], nx[ii+1], 1.0, BAbt+ii, 0, 0, ux+ii, 0, 1.0, b+ii, 0, ux+ii+1, nu[ii+1]);
		if(arg->comp_dual_sol_eq)
			{
			TRMV_LTN(nx[ii+1], L+(ii+1), nu[ii+1], nu[ii+1], ux+(ii+1), nu[ii+1], pi+ii, 0);
			AXPY(nx[ii+1], 1.0, tmp_nuxM, 0, pi+ii, 0, pi+ii, 0);
			TRMV_LNN(nx[ii+1], L+(ii+1), nu[ii+1], nu[ii+1], pi+ii, 0, pi+ii, 0);
			}

		// middle stages
		for(ii=1; ii<N; ii++)
			{
			ROWEX(nu[ii], -1.0, L+ii, nu[ii]+nx[ii], 0, ux+ii, 0);
			VECCPSC(nu[ii], -1.0, ux+ii, 0, l+ii, 0);
			ROWEX(nx[ii+1], 1.0, L+(ii+1), nu[ii+1]+nx[ii+1], nu[ii+1], tmp_nuxM, 0);
			VECCP(nx[ii+1], tmp_nuxM, 0, l+ii+1, nu[ii+1]); // TODO remove tmp_nuxM and use l instead !!!!!
			TRSV_LTN_MN(nu[ii]+nx[ii], nu[ii], L+ii, 0, 0, ux+ii, 0, ux+ii, 0);
			GEMV_T(nu[ii]+nx[ii], nx[ii+1], 1.0, BAbt+ii, 0, 0, ux+ii, 0, 1.0, b+ii, 0, ux+(ii+1), nu[ii+1]);
			if(arg->comp_dual_sol_eq)
				{
				TRMV_LTN(nx[ii+1], L+(ii+1), nu[ii+1], nu[ii+1], ux+(ii+1), nu[ii+1], pi+ii, 0);
				AXPY(nx[ii+1], 1.0, tmp_nuxM, 0, pi+ii, 0, pi+ii, 0);
				TRMV_LNN(nx[ii+1], L+(ii+1), nu[ii+1], nu[ii+1], pi+ii, 0, pi+ii, 0);
				}
			}
		
		// last stage
		ii = N;
		ROWEX(nu[ii], -1.0, L+ii, nu[ii]+nx[ii], 0, ux+ii, 0);
		VECCPSC(nu[ii], -1.0, ux+ii, 0, l+ii, 0);
		TRSV_LTN_MN(nu[ii]+nx[ii], nu[ii], L+ii, 0, 0, ux+ii, 0, ux+ii, 0);

		}
	else
		{
		ws->valid_ric_p = 1;

		struct STRMAT *P = ws->P;
		struct STRMAT *Ls = ws->Ls;

		// factorization and backward substitution

		// last stage
		ROWIN(nu[N]+nx[N], 1.0, rqz+N, 0, RSQrq+N, nu[N]+nx[N], 0);
		DIARE(nu[N], arg->reg_prim, RSQrq+N, 0, 0);
		POTRF_L_MN(nu[N]+nx[N]+1, nu[N], RSQrq+N, 0, 0, L+N, 0, 0);
		DIARE(nu[N], -arg->reg_prim, RSQrq+N, 0, 0);
		GECP(nx[N]+1, nu[N], L+N, nu[N], 0, Ls, 0, 0);
		SYRK_LN_MN(nx[N]+1, nx[N], nu[N], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, RSQrq+N, nu[N], nu[N], P+N, 0, 0);
		TRTR_L(nx[N], P+N, 0, 0, P+N, 0, 0);

		// middle statges
		for(ii=0; ii<N-1; ii++)
			{
			ROWIN(nx[N-ii], 1.0, b+N-ii-1, 0, BAbt+N-ii-1, nu[N-ii-1]+nx[N-ii-1], 0);
			GEMM_NT(nu[N-ii-1]+nx[N-ii-1]+1, nx[N-ii], nx[N-ii], 1.0, BAbt+N-ii-1, 0, 0, P+N-ii, 0, 0, 0.0, AL, 0, 0, AL, 0, 0); // TODO symm
			GEAD(1, nx[N-ii], 1.0, P+N-ii, nx[N-ii], 0, AL, nu[N-ii-1]+nx[N-ii-1], 0);
			ROWIN(nu[N-ii-1]+nx[N-ii-1], 1.0, rqz+N-ii-1, 0, RSQrq+N-ii-1, nu[N-ii-1]+nx[N-ii-1], 0);
			DIARE(nu[N-ii-1], arg->reg_prim, RSQrq+N-ii-1, 0, 0);
			SYRK_LN_MN(nu[N-ii-1]+nx[N-ii-1]+1, nu[N-ii-1]+nx[N-ii-1], nx[N-ii], 1.0, AL, 0, 0, BAbt+N-ii-1, 0, 0, 1.0, RSQrq+N-ii-1, 0, 0, L+N-ii-1, 0, 0);
			DIARE(nu[N-ii-1], -arg->reg_prim, RSQrq+N-ii-1, 0, 0);
			POTRF_L_MN(nu[N-ii-1]+nx[N-ii-1]+1, nu[N-ii-1], L+N-ii-1, 0, 0, L+N-ii-1, 0, 0);
			GECP(nx[N-ii-1]+1, nu[N-ii-1], L+N-ii-1, nu[N-ii-1], 0, Ls, 0, 0);
			SYRK_LN_MN(nx[N-ii-1]+1, nx[N-ii-1], nu[N-ii-1], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, L+N-ii-1, nu[N-ii-1], nu[N-ii-1], P+N-ii-1, 0, 0);
			TRTR_L(nx[N-ii-1], P+N-ii-1, 0, 0, P+N-ii-1, 0, 0);
			}

		// first stage: factorize P in L too
		if(N>0)
			{
			ROWIN(nx[N-ii], 1.0, b+N-ii-1, 0, BAbt+N-ii-1, nu[N-ii-1]+nx[N-ii-1], 0);
			GEMM_NT(nu[N-ii-1]+nx[N-ii-1]+1, nx[N-ii], nx[N-ii], 1.0, BAbt+N-ii-1, 0, 0, P+N-ii, 0, 0, 0.0, AL, 0, 0, AL, 0, 0); // TODO symm
			GEAD(1, nx[N-ii], 1.0, P+N-ii, nx[N-ii], 0, AL, nu[N-ii-1]+nx[N-ii-1], 0);
			ROWIN(nu[N-ii-1]+nx[N-ii-1], 1.0, rqz+N-ii-1, 0, RSQrq+N-ii-1, nu[N-ii-1]+nx[N-ii-1], 0);
			DIARE(nu[N-ii-1], arg->reg_prim, RSQrq+N-ii-1, 0, 0);
			SYRK_POTRF_LN_MN(nu[N-ii-1]+nx[N-ii-1]+1, nu[N-ii-1]+nx[N-ii-1], nx[N-ii], AL, 0, 0, BAbt+N-ii-1, 0, 0, RSQrq+N-ii-1, 0, 0, L+N-ii-1, 0, 0);
			DIARE(nu[N-ii-1], -arg->reg_prim, RSQrq+N-ii-1, 0, 0);
			}

		// forward substitution

		// first stage
		ii = 0;
		ROWEX(nu[ii]+nx[ii], -1.0, L+ii, nu[ii]+nx[ii], 0, ux+ii, 0);
		VECCPSC(nu[ii]+nx[ii], -1.0, ux+ii, 0, l+ii, 0);
		ROWEX(nx[ii+1], 1.0, P+ii+1, nx[ii+1], 0, tmp_nuxM, 0);
		VECCP(nx[ii+1], tmp_nuxM, 0, l+ii+1, nu[ii+1]); // TODO remove tmp_nuxM and use l instead !!!!!
		TRSV_LTN(nu[ii]+nx[ii], L+ii, 0, 0, ux+ii, 0, ux+ii, 0);
		GEMV_T(nu[ii]+nx[ii], nx[ii+1], 1.0, BAbt+ii, 0, 0, ux+ii, 0, 1.0, b+ii, 0, ux+ii+1, nu[ii+1]);
		if(arg->comp_dual_sol_eq)
			{
			GEMV_N(nx[ii+1], nx[ii+1], 1.0, P+ii+1, 0, 0, ux+ii+1, nu[ii+1], 1.0, tmp_nuxM, 0, pi+ii, 0);
			}

		// middle stages
		for(ii=1; ii<N; ii++)
			{
			ROWEX(nu[ii], -1.0, L+ii, nu[ii]+nx[ii], 0, ux+ii, 0);
			VECCPSC(nu[ii], -1.0, ux+ii, 0, l+ii, 0);
			ROWEX(nx[ii+1], 1.0, P+ii+1, nx[ii+1], 0, tmp_nuxM, 0);
			VECCP(nx[ii+1], tmp_nuxM, 0, l+ii+1, nu[ii+1]); // TODO remove tmp_nuxM and use l instead !!!!!
			TRSV_LTN_MN(nu[ii]+nx[ii], nu[ii], L+ii, 0, 0, ux+ii, 0, ux+ii, 0);
			GEMV_T(nu[ii]+nx[ii], nx[ii+1], 1.0, BAbt+ii, 0, 0, ux+ii, 0, 1.0, b+ii, 0, ux+(ii+1), nu[ii+1]);
			if(arg->comp_dual_sol_eq)
				{
				GEMV_N(nx[ii+1], nx[ii+1], 1.0, P+ii+1, 0, 0, ux+ii+1, nu[ii+1], 1.0, tmp_nuxM, 0, pi+ii, 0);
				}
			}

		// last stage
		ii = N;
		ROWEX(nu[ii], -1.0, L+ii, nu[ii]+nx[ii], 0, ux+ii, 0);
		VECCPSC(nu[ii], -1.0, ux+ii, 0, l+ii, 0);
		TRSV_LTN_MN(nu[ii]+nx[ii], nu[ii], L+ii, 0, 0, ux+ii, 0, ux+ii, 0);

		}

	ws->last_square_root_alg = arg->square_root_alg;

	return;

	}



static int SLACK_MAP_COUNT(int ncon, int *idxs_rev, int slack_idx)
	{
	int ii;
	int count = 0;
	for(ii=0; ii<ncon; ii++)
		if(idxs_rev[ii]==slack_idx)
			count++;
	return count;
	}



// constraints per slack of stage ss, computed once per solve (ws->slack_n_shared[ss] is reset to -1 at solve start)
static int SLACK_COUNT(int ss, struct OCP_QP *qp, struct OCP_QP_IPM_WS *ws)
	{
	if(ws->slack_n_shared[ss]>=0)
		return ws->slack_n_shared[ss];
	int ii, idx;
	int ncon = qp->dim->nb[ss] + qp->dim->ng[ss];
	int ns = qp->dim->ns[ss];
	int *idxs_rev = qp->idxs_rev[ss];
	int *cnt = ws->slack_cnt + ws->slack_cnt_off[ss];
	int n_shared = 0;
	for(idx=0; idx<ns; idx++)
		cnt[idx] = 0;
	for(ii=0; ii<ncon; ii++)
		{
		idx = idxs_rev[ii];
		if(idx>=0)
			cnt[idx]++;
		}
	for(idx=0; idx<ns; idx++)
		if(cnt[idx]>1)
			n_shared++;
	ws->slack_n_shared[ss] = n_shared;
	return n_shared;
	}



// H -= W W', with columns sqrt(Zs_inv_k) * sum_i Gamma_i a_i for each shared slack k and side
static void ADD_SHARED_SLACK_HESSIAN(int ss, struct OCP_QP *qp, struct OCP_QP_IPM_WS *ws, struct STRMAT *H)
	{
	int ii, jj, jc, slack_idx, col, first;
	int nux = qp->dim->nu[ss] + qp->dim->nx[ss];
	int nb = qp->dim->nb[ss];
	int ncon = nb + qp->dim->ng[ss];
	int ns = qp->dim->ns[ss];
	int *idxs_rev = qp->idxs_rev[ss];
	int *idxb = qp->idxb[ss];
	int *cnt = ws->slack_cnt + ws->slack_cnt_off[ss];
	struct STRMAT *DCt = qp->DCt+ss;
	struct STRMAT *W = ws->tmp_nuxM_nuxM+0;
	int col_max = W->n;
	REAL *ptr_Gamma = (ws->Gamma+ss)->pa;
	REAL *ptr_Zs_inv = (ws->Zs_inv+ss)->pa;
	REAL scale0, scale1, gam0, gam1, a, w0, w1;

	if(nux==0)
		return;

	if(col_max<2) // nux==1: W does not hold the two columns of a slack
		{
		for(slack_idx=0; slack_idx<ns; slack_idx++)
			{
			if(cnt[slack_idx]<2)
				continue;
			scale0 = sqrt(ptr_Zs_inv[slack_idx]);
			scale1 = sqrt(ptr_Zs_inv[ns+slack_idx]);
			w0 = 0.0;
			w1 = 0.0;
			for(ii=0; ii<ncon; ii++)
				{
				if(idxs_rev[ii]!=slack_idx)
					continue;
				a = ii<nb ? 1.0 : MATEL(DCt, 0, ii-nb);
				w0 += scale0*ptr_Gamma[ii]*a;
				w1 += scale1*ptr_Gamma[ncon+ii]*a;
				}
			MATEL(H, 0, 0) -= w0*w0 + w1*w1;
			}
		return;
		}

	col = 0;
	for(slack_idx=0; slack_idx<ns; slack_idx++)
		{
		if(cnt[slack_idx]<2)
			continue;
		if(col+2>col_max)
			{
			SYRK_LN(nux, col, -1.0, W, 0, 0, W, 0, 0, 1.0, H, 0, 0, H, 0, 0);
			col = 0;
			}
		scale0 = sqrt(ptr_Zs_inv[slack_idx]);
		scale1 = sqrt(ptr_Zs_inv[ns+slack_idx]);
		first = 1;
		for(ii=0; ii<ncon; ii++)
			{
			if(idxs_rev[ii]!=slack_idx)
				continue;
			gam0 = scale0*ptr_Gamma[ii];
			gam1 = scale1*ptr_Gamma[ncon+ii];
			if(ii<nb)
				{
				if(first)
					{
					for(jj=0; jj<nux; jj++)
						{
						MATEL(W, jj, col) = 0.0;
						MATEL(W, jj, col+1) = 0.0;
						}
					}
				MATEL(W, idxb[ii], col) += gam0;
				MATEL(W, idxb[ii], col+1) += gam1;
				}
			else
				{
				jc = ii-nb;
				if(first)
					{
					for(jj=0; jj<nux; jj++)
						{
						a = MATEL(DCt, jj, jc);
						MATEL(W, jj, col) = gam0*a;
						MATEL(W, jj, col+1) = gam1*a;
						}
					}
				else
					{
					for(jj=0; jj<nux; jj++)
						{
						a = MATEL(DCt, jj, jc);
						MATEL(W, jj, col) += gam0*a;
						MATEL(W, jj, col+1) += gam1*a;
						}
					}
				}
			first = 0;
			}
		col += 2;
		}
	if(col>0)
		SYRK_LN(nux, col, -1.0, W, 0, 0, W, 0, 0, 1.0, H, 0, 0, H, 0, 0);
	}



static void TRANSFORM_SHARED_SLACKS_LQ(int ss, struct OCP_QP *qp, struct OCP_QP_IPM_WS *ws, struct STRMAT *lq0)
	{
	int ii, jj, kk, row, slack_idx;
	int nux = qp->dim->nu[ss] + qp->dim->nx[ss];
	int nb = qp->dim->nb[ss];
	int ncon = nb + qp->dim->ng[ss];
	int ns = qp->dim->ns[ss];
	int *idxs_rev = qp->idxs_rev[ss];
	int **idxb = qp->idxb;
	struct STRMAT *DCt = qp->DCt;
	struct STRVEC *Gamma = ws->Gamma+ss;
	struct STRVEC *Zs_inv = ws->Zs_inv+ss;
	struct STRMAT *U_lower = ws->tmp_nuxM_nuxM+0;
	struct STRMAT *U_upper = ws->tmp_nuxM_nuxM+1;
	REAL *ptr_Gamma = Gamma->pa;
	REAL *ptr_Zs_inv = Zs_inv->pa;
	REAL *z_lower = (ws->tmp_nbgM+2)->pa;
	REAL *z_upper = (ws->tmp_nbgM+3)->pa;

	if(nux==0)
		return;

	for(slack_idx=0; slack_idx<ns; slack_idx++)
		{
		if(SLACK_MAP_COUNT(ncon, idxs_rev, slack_idx)<2)
			continue;

		REAL inv_d_lower = ptr_Zs_inv[slack_idx];
		REAL inv_d_upper = ptr_Zs_inv[ns+slack_idx];
		REAL b11 = 0.0;
		REAL b12 = 0.0;
		REAL b22 = 0.0;
		for(ii=0; ii<ncon; ii++)
			{
			z_lower[ii] = 0.0;
			z_upper[ii] = 0.0;
			if(idxs_rev[ii]!=slack_idx)
				continue;
			REAL gamma_lower = ptr_Gamma[ii];
			REAL gamma_upper = ptr_Gamma[ncon+ii];
			REAL gamma_sum = gamma_lower + gamma_upper;
			if(gamma_sum<=0.0)
				continue;
			z_lower[ii] = sqrt(gamma_lower/gamma_sum)*sqrt(gamma_lower*inv_d_lower);
			z_upper[ii] = sqrt(gamma_upper/gamma_sum)*sqrt(gamma_upper*inv_d_upper);
			b11 += z_lower[ii]*z_lower[ii];
			b12 += z_lower[ii]*z_upper[ii];
			b22 += z_upper[ii]*z_upper[ii];
			}

		REAL eig_spread = sqrt((b11-b22)*(b11-b22) + 4.0*b12*b12);
		REAL eig_max = 0.5*(b11+b22+eig_spread);
		REAL eig_min = 0.5*(b11+b22-eig_spread);
		eig_max = eig_max<0.0 ? 0.0 : (eig_max>1.0 ? 1.0 : eig_max);
		eig_min = eig_min<0.0 ? 0.0 : (eig_min>1.0 ? 1.0 : eig_min);
		REAL f_max = 1.0/(1.0+sqrt(1.0-eig_max));
		REAL f_min = 1.0/(1.0+sqrt(1.0-eig_min));
		REAL f_diag, f_offdiag;
		if(eig_max-eig_min>1e-12)
			{
			f_offdiag = (f_max-f_min)/(eig_max-eig_min);
			f_diag = f_min - f_offdiag*eig_min;
			}
		else
			{
			f_diag = 0.5*(f_max+f_min);
			f_offdiag = 0.0;
			}
		REAL c11 = f_diag + f_offdiag*b11;
		REAL c12 = f_offdiag*b12;
		REAL c22 = f_diag + f_offdiag*b22;

		for(row=0; row<nux; row++)
			{
			REAL sum_lower = 0.0;
			REAL sum_upper = 0.0;
			for(ii=0; ii<ncon; ii++)
				{
				if(idxs_rev[ii]!=slack_idx)
					continue;
				int col = ii<nb ? nux+idxb[ss][ii] : 2*nux+ii-nb;
				REAL constraint_col = MATEL(lq0, row, col);
				sum_lower += constraint_col*z_lower[ii];
				sum_upper += constraint_col*z_upper[ii];
				}
			MATEL(U_lower, row, 0) = sum_lower;
			MATEL(U_upper, row, 0) = sum_upper;
			}

		for(ii=0; ii<ncon; ii++)
			{
			if(idxs_rev[ii]!=slack_idx)
				continue;
			int col = ii<nb ? nux+idxb[ss][ii] : 2*nux+ii-nb;
			REAL coeff_lower = c11*z_lower[ii] + c12*z_upper[ii];
			REAL coeff_upper = c12*z_lower[ii] + c22*z_upper[ii];
			for(kk=0; kk<nux; kk++)
				MATEL(lq0, kk, col) -= MATEL(U_lower, kk, 0)*coeff_lower + MATEL(U_upper, kk, 0)*coeff_upper;
			}
		}

	return;
	}



static void COND_SLACKS_FACT_SOLVE(int ss, struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	int ii, idx;
	int has_shared, shared;
	int *cnt;

	int nx0 = qp->dim->nx[ss];
	int nu0 = qp->dim->nu[ss];
	int nb0 = qp->dim->nb[ss];
	int ng0 = qp->dim->ng[ss];
	int ns0 = qp->dim->ns[ss];

	struct STRVEC *Z = qp->Z+ss;
	int *idxs_rev0 = qp->idxs_rev[ss];

//	struct STRVEC *res_g = ws->res->res_g+ss; // TODO !!!
	struct STRVEC *res_g = qp->rqz+ss;

//	struct STRVEC *dux = ws->sol_step->ux+ss; // TODO !!!
	struct STRVEC *dux = qp_sol->ux+ss;

	struct STRVEC *Gamma = ws->Gamma+ss;
	struct STRVEC *gamma = ws->gamma+ss;
	struct STRVEC *Zs_inv = ws->Zs_inv+ss;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;

	REAL *ptr_Gamma = Gamma->pa;
	REAL *ptr_gamma = gamma->pa;
	REAL *ptr_Z = Z->pa;
	REAL *ptr_Zs_inv = Zs_inv->pa;
	REAL *ptr_dux = dux->pa;
	REAL *ptr_res_g = res_g->pa;
	REAL *ptr_tmp0 = (tmp_nbgM+0)->pa;
	REAL *ptr_tmp1 = (tmp_nbgM+1)->pa;
	REAL *ptr_tmp2 = (tmp_nbgM+2)->pa;
	REAL *ptr_tmp3 = (tmp_nbgM+3)->pa;
	has_shared = SLACK_COUNT(ss, qp, ws)>0;
	cnt = ws->slack_cnt + ws->slack_cnt_off[ss];

	// idxs_rev
	#if 1
	// ii   constr index
	// idx <= slack index
	for(idx=0; idx<ns0; idx++)
		{
		ptr_Zs_inv[0+idx]   = ptr_Z[0+idx]   + arg->reg_prim + ptr_Gamma[2*nb0+2*ng0+idx];
		ptr_Zs_inv[ns0+idx] = ptr_Z[ns0+idx] + arg->reg_prim + ptr_Gamma[2*nb0+2*ng0+ns0+idx];
		ptr_dux[nu0+nx0+idx]      = ptr_res_g[nu0+nx0+idx]     + ptr_gamma[2*nb0+2*ng0+idx];
		ptr_dux[nu0+nx0+ns0+idx]  = ptr_res_g[nu0+nx0+ns0+idx] + ptr_gamma[2*nb0+2*ng0+ns0+idx];
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			ptr_Zs_inv[0+idx]   += ptr_Gamma[0+ii];
			ptr_Zs_inv[ns0+idx] += ptr_Gamma[nb0+ng0+ii];
			ptr_dux[nu0+nx0+idx]      += ptr_gamma[0+ii];
			ptr_dux[nu0+nx0+ns0+idx]  += ptr_gamma[nb0+ng0+ii];
			}
		}
	for(idx=0; idx<ns0; idx++)
		{
		ptr_Zs_inv[0+idx]   = 1.0/ptr_Zs_inv[0+idx];
		ptr_Zs_inv[ns0+idx] = 1.0/ptr_Zs_inv[ns0+idx];
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		shared = idx>=0 && has_shared && cnt[idx]>1;
		if(idx!=-1)
			{
			ptr_tmp0[ii] = shared ? ptr_Gamma[0+ii] :
				ptr_Gamma[0+ii] - ptr_Gamma[0+ii]*ptr_Zs_inv[0+idx]*ptr_Gamma[0+ii];
			ptr_tmp1[ii] = shared ? ptr_Gamma[nb0+ng0+ii] :
				ptr_Gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_Gamma[nb0+ng0+ii];
			ptr_tmp2[ii] = ptr_gamma[0+ii]       - ptr_Gamma[0+ii]      *ptr_Zs_inv[0+idx]  *ptr_dux[nu0+nx0+idx];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_dux[nu0+nx0+ns0+idx]; // + ???
			}
		else
			{
			ptr_tmp0[ii] = ptr_Gamma[0+ii];
			ptr_tmp1[ii] = ptr_Gamma[nb0+ng0+ii];
			ptr_tmp2[ii] = ptr_gamma[0+ii];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii];
			}
		}
	#else // old version, not working for a slack entering in multiple constraints
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			// ii   constr index
			// idx <= slack index
			ptr_Zs_inv[0+idx]   = ptr_Z[0+idx]   + arg->reg_prim + ptr_Gamma[0+ii]       + ptr_Gamma[2*nb0+2*ng0+idx];
			ptr_Zs_inv[ns0+idx] = ptr_Z[ns0+idx] + arg->reg_prim + ptr_Gamma[nb0+ng0+ii] + ptr_Gamma[2*nb0+2*ng0+ns0+idx];
			ptr_dux[nu0+nx0+idx]      = ptr_res_g[nu0+nx0+idx]     + ptr_gamma[0+ii]       + ptr_gamma[2*nb0+2*ng0+idx];
			ptr_dux[nu0+nx0+ns0+idx]  = ptr_res_g[nu0+nx0+ns0+idx] + ptr_gamma[nb0+ng0+ii] + ptr_gamma[2*nb0+2*ng0+ns0+idx];
			ptr_Zs_inv[0+idx]   = 1.0/ptr_Zs_inv[0+idx];
			ptr_Zs_inv[ns0+idx] = 1.0/ptr_Zs_inv[ns0+idx];
			ptr_tmp0[ii] = ptr_Gamma[0+ii]       - ptr_Gamma[0+ii]      *ptr_Zs_inv[0+idx]  *ptr_Gamma[0+ii];
			ptr_tmp1[ii] = ptr_Gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_Gamma[nb0+ng0+ii];
			ptr_tmp2[ii] = ptr_gamma[0+ii]       - ptr_Gamma[0+ii]      *ptr_Zs_inv[0+idx]  *ptr_dux[nu0+nx0+idx];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_dux[nu0+nx0+ns0+idx]; // + ???
			}
		else
			{
			ptr_tmp0[ii] = ptr_Gamma[0+ii];
			ptr_tmp1[ii] = ptr_Gamma[nb0+ng0+ii];
			ptr_tmp2[ii] = ptr_gamma[0+ii];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii];
			}
		}
	#endif
	if(has_shared)
		ADD_SHARED_SLACK_HESSIAN(ss, qp, ws, ws->L+ss);

	AXPY(nb0+ng0,  1.0, tmp_nbgM+1, 0, tmp_nbgM+0, 0, tmp_nbgM+0, 0);
	AXPY(nb0+ng0, -1.0, tmp_nbgM+3, 0, tmp_nbgM+2, 0, tmp_nbgM+1, 0);

	return;

	}



static void COND_SLACKS_FACT(int ss, struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	int ii, idx;
	int has_shared, shared;
	int *cnt;

	int nx0 = qp->dim->nx[ss];
	int nu0 = qp->dim->nu[ss];
	int nb0 = qp->dim->nb[ss];
	int ng0 = qp->dim->ng[ss];
	int ns0 = qp->dim->ns[ss];

	struct STRVEC *Z = qp->Z+ss;
	int *idxs_rev0 = qp->idxs_rev[ss];

	struct STRVEC *Gamma = ws->Gamma+ss;
	struct STRVEC *Zs_inv = ws->Zs_inv+ss;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;

	REAL *ptr_Gamma = Gamma->pa;
	REAL *ptr_Z = Z->pa;
	REAL *ptr_Zs_inv = Zs_inv->pa;
	REAL *ptr_tmp0 = (tmp_nbgM+0)->pa;
	REAL *ptr_tmp1 = (tmp_nbgM+1)->pa;
	has_shared = SLACK_COUNT(ss, qp, ws)>0;
	cnt = ws->slack_cnt + ws->slack_cnt_off[ss];

	// idxs_rev
	#if 1
	// ii   constr index
	// idx <= slack index
	for(idx=0; idx<ns0; idx++)
		{
		ptr_Zs_inv[0+idx]   = ptr_Z[0+idx]   + arg->reg_prim + ptr_Gamma[2*nb0+2*ng0+idx];
		ptr_Zs_inv[ns0+idx] = ptr_Z[ns0+idx] + arg->reg_prim + ptr_Gamma[2*nb0+2*ng0+ns0+idx];
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			ptr_Zs_inv[0+idx]   += ptr_Gamma[0+ii];
			ptr_Zs_inv[ns0+idx] += ptr_Gamma[nb0+ng0+ii];
			}
		}
	for(idx=0; idx<ns0; idx++)
		{
		ptr_Zs_inv[0+idx]   = 1.0/ptr_Zs_inv[0+idx];
		ptr_Zs_inv[ns0+idx] = 1.0/ptr_Zs_inv[ns0+idx];
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		shared = idx>=0 && has_shared && cnt[idx]>1;
		if(idx!=-1)
			{
			ptr_tmp0[ii] = shared ? ptr_Gamma[0+ii] :
				ptr_Gamma[0+ii] - ptr_Gamma[0+ii]*ptr_Zs_inv[0+idx]*ptr_Gamma[0+ii];
			ptr_tmp1[ii] = shared ? ptr_Gamma[nb0+ng0+ii] :
				ptr_Gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_Gamma[nb0+ng0+ii];
			}
		else
			{
			ptr_tmp0[ii] = ptr_Gamma[0+ii];
			ptr_tmp1[ii] = ptr_Gamma[nb0+ng0+ii];
			}
		}
	#else // old version, not working for a slack entering in multiple constraints
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			// ii   constr index
			// idx <= slack index
			ptr_Zs_inv[0+idx]   = ptr_Z[0+idx]   + arg->reg_prim + ptr_Gamma[0+ii]       + ptr_Gamma[2*nb0+2*ng0+idx];
			ptr_Zs_inv[ns0+idx] = ptr_Z[ns0+idx] + arg->reg_prim + ptr_Gamma[nb0+ng0+ii] + ptr_Gamma[2*nb0+2*ng0+ns0+idx];
			ptr_Zs_inv[0+idx]   = 1.0/ptr_Zs_inv[0+idx];
			ptr_Zs_inv[ns0+idx] = 1.0/ptr_Zs_inv[ns0+idx];
			ptr_tmp0[ii] = ptr_Gamma[0+ii]       - ptr_Gamma[0+ii]      *ptr_Zs_inv[0+idx]  *ptr_Gamma[0+ii];
			ptr_tmp1[ii] = ptr_Gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_Gamma[nb0+ng0+ii];
			}
		else
			{
			ptr_tmp0[ii] = ptr_Gamma[0+ii];
			ptr_tmp1[ii] = ptr_Gamma[nb0+ng0+ii];
			}
		}
	#endif
	if(has_shared)
		ADD_SHARED_SLACK_HESSIAN(ss, qp, ws, ws->L+ss);

	AXPY(nb0+ng0,  1.0, tmp_nbgM+1, 0, tmp_nbgM+0, 0, tmp_nbgM+0, 0);

	return;

	}



static void COND_SLACKS_SOLVE(int ss, struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_WS *ws)
	{

	int ii, idx;

	int nx0 = qp->dim->nx[ss];
	int nu0 = qp->dim->nu[ss];
	int nb0 = qp->dim->nb[ss];
	int ng0 = qp->dim->ng[ss];
	int ns0 = qp->dim->ns[ss];

	int *idxs_rev0 = qp->idxs_rev[ss];

//	struct STRVEC *res_g = ws->res->res_g+ss; // TODO !!!
	struct STRVEC *res_g = qp->rqz+ss;

//	struct STRVEC *dux = ws->sol_step->ux+ss; // TODO !!!
	struct STRVEC *dux = qp_sol->ux+ss;

	struct STRVEC *Gamma = ws->Gamma+ss;
	struct STRVEC *gamma = ws->gamma+ss;
	struct STRVEC *Zs_inv = ws->Zs_inv+ss;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;

	REAL *ptr_Gamma = Gamma->pa;
	REAL *ptr_gamma = gamma->pa;
	REAL *ptr_Zs_inv = Zs_inv->pa;
	REAL *ptr_dux = dux->pa;
	REAL *ptr_res_g = res_g->pa;
	REAL *ptr_tmp2 = (tmp_nbgM+2)->pa;
	REAL *ptr_tmp3 = (tmp_nbgM+3)->pa;

	// idxs_rev
	#if 1
	// ii   constr index
	// idx <= slack index
	for(idx=0; idx<ns0; idx++)
		{
		ptr_dux[nu0+nx0+idx]      = ptr_res_g[nu0+nx0+idx]     + ptr_gamma[2*nb0+2*ng0+idx];
		ptr_dux[nu0+nx0+ns0+idx]  = ptr_res_g[nu0+nx0+ns0+idx] + ptr_gamma[2*nb0+2*ng0+ns0+idx];
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			ptr_dux[nu0+nx0+idx]      += ptr_gamma[0+ii];
			ptr_dux[nu0+nx0+ns0+idx]  += ptr_gamma[nb0+ng0+ii];
			}
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			ptr_tmp2[ii] = ptr_gamma[0+ii]       - ptr_Gamma[0+ii]      *ptr_Zs_inv[0+idx]  *ptr_dux[nu0+nx0+idx];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_dux[nu0+nx0+ns0+idx]; // + ???
			}
		else
			{
			ptr_tmp2[ii] = ptr_gamma[0+ii];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii];
			}
		}
	#else // old version, not working for a slack entering in multiple constraints
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			// ii  <= constr index
			// idx <= slack index
			ptr_dux[nu0+nx0+idx]      = ptr_res_g[nu0+nx0+idx]     + ptr_gamma[0+ii]       + ptr_gamma[2*nb0+2*ng0+idx];
			ptr_dux[nu0+nx0+ns0+idx]  = ptr_res_g[nu0+nx0+ns0+idx] + ptr_gamma[nb0+ng0+ii] + ptr_gamma[2*nb0+2*ng0+ns0+idx];
			ptr_tmp2[ii] = ptr_gamma[0+ii]       - ptr_Gamma[0+ii]      *ptr_Zs_inv[0+idx]  *ptr_dux[nu0+nx0+idx];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii] - ptr_Gamma[nb0+ng0+ii]*ptr_Zs_inv[ns0+idx]*ptr_dux[nu0+nx0+ns0+idx]; // + ???
			}
		else
			{
			ptr_tmp2[ii] = ptr_gamma[0+ii];
			ptr_tmp3[ii] = ptr_gamma[nb0+ng0+ii];
			}
		}
	#endif

	AXPY(nb0+ng0, -1.0, tmp_nbgM+3, 0, tmp_nbgM+2, 0, tmp_nbgM+1, 0);

	return;

	}



static void EXPAND_SLACKS(int ss, struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_WS *ws)
	{

	int ii, idx;

	int nx0 = qp->dim->nx[ss];
	int nu0 = qp->dim->nu[ss];
	int nb0 = qp->dim->nb[ss];
	int ng0 = qp->dim->ng[ss];
	int ns0 = qp->dim->ns[ss];

	int *idxs_rev0 = qp->idxs_rev[ss];

	struct STRVEC *dux = qp_sol->ux+ss;
	struct STRVEC *dt = qp_sol->t+ss;

	struct STRVEC *Gamma = ws->Gamma+ss;
	struct STRVEC *Zs_inv = ws->Zs_inv+ss;

	REAL *ptr_Gamma = Gamma->pa;
	REAL *ptr_dux = dux->pa;
	REAL *ptr_dt = dt->pa;
	REAL *ptr_Zs_inv = Zs_inv->pa;

	// idxs_rev
	#if 1
	// ii  <= constr index
	// idx <= slack index
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			ptr_dux[nu0+nx0+idx]     += ptr_Gamma[0+ii]      *ptr_dt[0+ii];
			ptr_dux[nu0+nx0+ns0+idx] += ptr_Gamma[nb0+ng0+ii]*ptr_dt[nb0+ng0+ii];
			}
		}
	for(idx=0; idx<ns0; idx++)
		{
		ptr_dux[nu0+nx0+idx]     = - ptr_Zs_inv[0+idx]   * ptr_dux[nu0+nx0+idx];
		ptr_dux[nu0+nx0+ns0+idx] = - ptr_Zs_inv[ns0+idx] * ptr_dux[nu0+nx0+ns0+idx];
		ptr_dt[2*nb0+2*ng0+idx]     = ptr_dux[nu0+nx0+idx];
		ptr_dt[2*nb0+2*ng0+ns0+idx] = ptr_dux[nu0+nx0+ns0+idx];
		}
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			ptr_dt[0+ii]       += ptr_dux[nu0+nx0+idx];
			ptr_dt[nb0+ng0+ii] += ptr_dux[nu0+nx0+ns0+idx];
			}
		}
	#else // old version, not working for a slack entering in multiple constraints
	for(ii=0; ii<nb0+ng0; ii++)
		{
		idx = idxs_rev0[ii];
		if(idx!=-1)
			{
			// ii  <= constr index
			// idx <= slack index
			ptr_dux[nu0+nx0+idx]     = - ptr_Zs_inv[0+idx]   * (ptr_dux[nu0+nx0+idx]     + ptr_Gamma[0+ii]      *ptr_dt[0+ii]);
			ptr_dux[nu0+nx0+ns0+idx] = - ptr_Zs_inv[ns0+idx] * (ptr_dux[nu0+nx0+ns0+idx] + ptr_Gamma[nb0+ng0+ii]*ptr_dt[nb0+ng0+ii]);
			ptr_dt[2*nb0+2*ng0+idx]     = ptr_dux[nu0+nx0+idx];
			ptr_dt[2*nb0+2*ng0+ns0+idx] = ptr_dux[nu0+nx0+ns0+idx];
			ptr_dt[0+ii]       = ptr_dt[0+ii]       + ptr_dux[nu0+nx0+idx];
			ptr_dt[nb0+ng0+ii] = ptr_dt[nb0+ng0+ii] + ptr_dux[nu0+nx0+ns0+idx];
			}
		}
	#endif

	return;

	}



// backward Riccati recursion
void OCP_QP_FACT_KKT_STEP(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct STRMAT *BAbt = qp->BAbt;
	struct STRMAT *RSQrq = qp->RSQrq;
	struct STRMAT *DCt = qp->DCt;
	struct STRVEC *Z = qp->Z;
	//struct STRVEC *res_g = qp->rqz;
	//struct STRVEC *res_b = qp->b;
	//struct STRVEC *res_d = qp->d;
	//struct STRVEC *res_m = qp->m;
	int **idxb = qp->idxb;

	struct STRMAT *L = ws->L;
	//struct STRVEC *l = ws->l;
	struct STRMAT *AL = ws->AL;
	struct STRVEC *Gamma = ws->Gamma;
	//struct STRVEC *gamma = ws->gamma;
	//struct STRVEC *Pb = ws->Pb;
	struct STRVEC *Zs_inv = ws->Zs_inv;
	//struct STRVEC *tmp_nuxM = ws->tmp_nuxM;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;

	REAL *ptr0, *ptr1, *ptr2, *ptr3;

	//
	int ii, nn, ss, idx;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	COMPUTE_GGAMMA_QP(cws);

	if(arg->square_root_alg)
		{
		ws->valid_ric_p = 0; // no RHS

		// backward factorization

		// last stage
		ss = N;
#if defined(DOUBLE_PRECISION)
		TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#else
		GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#endif
		DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);

		if(ns[ss]>0)
			{
			COND_SLACKS_FACT(ss, qp, arg, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
			}
		if(nb[ss]>0)
			{
			DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
			}
		if(ng[ss]>0)
			{
			GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, 0, AL+0, 0, 0);
			SYRK_POTRF_LN(nu[ss]+nx[ss], ng[ss], AL+0, 0, 0, DCt+ss, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
			}
		else
			{
			POTRF_L(nu[ss]+nx[ss], L+ss, 0, 0, L+ss, 0, 0);
			}

		// middle stages
		for(nn=0; nn<N; nn++)
			{
			ss = N-nn-1;
			TRMM_RLNN(nu[ss]+nx[ss], nx[ss+1], 1.0, L+ss+1, nu[ss+1], nu[ss+1], BAbt+ss, 0, 0, AL, 0, 0);

#if defined(DOUBLE_PRECISION)
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
			GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
			DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);

			if(ns[ss]>0)
				{
				COND_SLACKS_FACT(ss, qp, arg, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
				}
			if(nb[ss]>0)
				{
				DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
				}
			if(ng[ss]>0)
				{
				GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
				GECP(nu[ss]+nx[ss], nx[ss+1], AL+0, 0, 0, AL+1, 0, 0);
				GECP(nu[ss]+nx[ss], ng[ss], DCt+ss, 0, 0, AL+1, 0, nx[ss+1]);
				SYRK_POTRF_LN(nu[ss]+nx[ss], nx[ss+1]+ng[ss], AL+0, 0, 0, AL+1, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
				}
			else
				{
				SYRK_POTRF_LN(nu[ss]+nx[ss], nx[ss+1], AL, 0, 0, AL, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
				}

			}

		}
	else // classical algorithm
		{
		ws->valid_ric_p = 0; // no RHS

		struct STRMAT *P = ws->P;
		struct STRMAT *Ls = ws->Ls;

		// factorization and backward substitution

		// last stage
		ss = N;
#if defined(DOUBLE_PRECISION)
		TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#else
		GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#endif
		DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);

		if(ns[ss]>0)
			{
			COND_SLACKS_FACT(ss, qp, arg, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
			}
		if(nb[ss]>0)
			{
			DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
			}
		if(ng[ss]>0)
			{
			GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, 0, AL+0, 0, 0);
			SYRK_LN(nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, 0, DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
			}
		POTRF_L_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, L+ss, 0, 0);
		GECP(nx[ss], nu[ss], L+ss, nu[ss], 0, Ls, 0, 0);
		SYRK_LN(nx[ss], nu[ss], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, L+ss, nu[ss], nu[ss], P+ss, 0, 0);
		TRTR_L(nx[ss], P+ss, 0, 0, P+ss, 0, 0);

		// middle stages
		for(nn=0; nn<N-1; nn++)
			{
			ss = N-nn-1;
			GEMM_NT(nu[ss]+nx[ss], nx[ss+1], nx[ss+1], 1.0, BAbt+ss, 0, 0, P+ss+1, 0, 0, 0.0, AL, 0, 0, AL, 0, 0); // TODO symm

#if defined(DOUBLE_PRECISION)
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
			GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
			DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);

			if(ns[ss]>0)
				{
				COND_SLACKS_FACT(ss, qp, arg, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
				}
			if(nb[ss]>0)
				{
				DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
				}
			if(ng[ss]>0)
				{
				GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
				SYRK_LN(nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, nx[ss+1], DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
				}
			SYRK_LN(nu[ss]+nx[ss], nx[ss+1], 1.0, AL, 0, 0, BAbt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
			POTRF_L_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, L+ss, 0, 0);
			GECP(nx[ss], nu[ss], L+ss, nu[ss], 0, Ls, 0, 0);
			SYRK_LN(nx[ss], nu[ss], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, L+ss, nu[ss], nu[ss], P+ss, 0, 0);
			TRTR_L(nx[ss], P+ss, 0, 0, P+ss, 0, 0);
			}

		// first stage: factorize P in L too
		if(N>0)
			{
			ss = N-nn-1;
			GEMM_NT(nu[ss]+nx[ss], nx[ss+1], nx[ss+1], 1.0, BAbt+ss, 0, 0, P+ss+1, 0, 0, 0.0, AL, 0, 0, AL, 0, 0); // TODO symm

#if defined(DOUBLE_PRECISION)
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
			GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
			DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);

			if(ns[ss]>0)
				{
				COND_SLACKS_FACT(ss, qp, arg, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
				}
			if(nb[ss]>0)
				{
				DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
				}
			if(ng[ss]>0)
				{
				GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
				SYRK_LN(nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, nx[ss+1], DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
				}
			SYRK_POTRF_LN(nu[ss]+nx[ss], nx[ss+1], AL, 0, 0, BAbt+ss, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
			}

		}

	ws->last_square_root_alg = arg->square_root_alg;

	return;

	}



void OCP_QP_FACT_SOLVE_KKT_STEP(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct STRMAT *BAbt = qp->BAbt;
	struct STRMAT *RSQrq = qp->RSQrq;
	struct STRMAT *DCt = qp->DCt;
	struct STRVEC *Z = qp->Z;
	struct STRVEC *res_g = qp->rqz;
	struct STRVEC *res_b = qp->b;
	struct STRVEC *res_d = qp->d;
	struct STRVEC *res_m = qp->m;
	int **idxb = qp->idxb;

	struct STRVEC *dux = qp_sol->ux;
	struct STRVEC *dpi = qp_sol->pi;
	struct STRVEC *dlam = qp_sol->lam;
	struct STRVEC *dt = qp_sol->t;

	struct STRMAT *L = ws->L;
	struct STRVEC *l = ws->l;
	struct STRMAT *AL = ws->AL;
	struct STRVEC *Gamma = ws->Gamma;
	struct STRVEC *gamma = ws->gamma;
	struct STRVEC *Pb = ws->Pb;
	struct STRVEC *Zs_inv = ws->Zs_inv;
	struct STRVEC *tmp_nuxM = ws->tmp_nuxM;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;
	struct STRMAT *tmp_nuxM_nuxM = ws->tmp_nuxM_nuxM;

	REAL *ptr0, *ptr1, *ptr2, *ptr3;

	//
	int ii, nn, ss, idx;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	ws->npd_reg_hess = 0;

	COMPUTE_GAMMA_GAMMA_QP(res_d[0].pa, res_m[0].pa, cws);

	int square_root_alg = arg->square_root_alg;

	REAL preg = arg->reg_prim;
	int preg_init = 0;
	int preg_first = 0;
	//printf("\nreg default %e\n", preg);

	goto main_loop;

compute_preg:

	square_root_alg = 0; // just use classical algorithm in case of singular hessian

	if(preg_init==0)
		{
		preg = ws->preg_last;
		preg_init = 1;
		preg_first = 1;
		//printf("\nreg init %e\n", preg);
		}

	if(preg_first)
		{
		if(ws->preg_last==arg->reg_prim) // no regularizations yet in previous iterations
			{
			preg += 1e-4;
			}
		else
			{
			preg /= 3.0;
			}
		}
	else
		{
		if(ws->preg_last==arg->reg_prim) // no regularizations yet in previous iterations
			{
			preg *= 100.0;
			}
		else
			{
			preg *= 8.0;
			}
		}

	if(preg>1e30)
		{
		ws->status = FAILED_REG;
		return;
		}

	preg_first = 0;

	//printf("\nreg updated %e\n", preg);

main_loop:

	if(square_root_alg)
		{
		ws->valid_ric_p = 0;

		// factorization and backward substitution

		// last stage
		ss = N;
#if defined(DOUBLE_PRECISION)
		TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#else
		GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#endif
		DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0);
		ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);

		if(ns[ss]>0)
			{
			COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
			ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
			}
		if(ng[ss]>0)
			{
			GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, 0, AL+0, 0, 0);
			ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], 0);
			SYRK_POTRF_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], ng[ss], AL+0, 0, 0, DCt+ss, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
			}
		else
			{
			POTRF_L_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0, L+ss, 0, 0);
			}

		int singular = 0;
		for(ii=0; ii<nu[ss]+nx[ss]; ii++)
			{
			if((L+ss)->dA[ii]==0.0)
				{
				singular = 1;
				break;
				}
			}
		//printf("singular %d at stage %d\n", singular, ss);

		if(singular)
			{
			//d_print_mat(1, nu[ss]+nx[ss], (L+ss)->dA, 1);
			ws->npd_reg_hess += 1;
			goto compute_preg;
			}

		// middle stages
		for(nn=0; nn<N; nn++)
			{
			ss = N-nn-1;
			ROWIN(nx[ss+1], 1.0, res_b+ss, 0, BAbt+ss, nu[ss]+nx[ss], 0);
			TRMM_RLNN(nu[ss]+nx[ss]+1, nx[ss+1], 1.0, L+ss+1, nu[ss+1], nu[ss+1], BAbt+ss, 0, 0, AL, 0, 0);
			ROWEX(nx[ss+1], 1.0, AL, nu[ss]+nx[ss], 0, tmp_nuxM, 0);
			TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, Pb+ss, 0);
			GEAD(1, nx[ss+1], 1.0, L+ss+1, nu[ss+1]+nx[ss+1], nu[ss+1], AL, nu[ss]+nx[ss], 0);

#if defined(DOUBLE_PRECISION)
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
			GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
			DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0);
			ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);

			if(ns[ss]>0)
				{
				COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
				AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
				}
			if(nb[ss]>0)
				{
				DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
				ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
				}
			if(ng[ss]>0)
				{
				GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
				ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], nx[ss+1]);
				GECP(nu[ss]+nx[ss], nx[ss+1], AL+0, 0, 0, AL+1, 0, 0);
				GECP(nu[ss]+nx[ss], ng[ss], DCt+ss, 0, 0, AL+1, 0, nx[ss+1]);
				SYRK_POTRF_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1]+ng[ss], AL+0, 0, 0, AL+1, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
				}
			else
				{
				SYRK_POTRF_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1], AL, 0, 0, AL, 0, 0, L+ss, 0, 0, L+ss, 0, 0);
				}

			singular = 0;
			for(ii=0; ii<nu[ss]+nx[ss]; ii++)
				{
				if((L+ss)->dA[ii]==0.0)
					{
					singular = 1;
					break;
					}
				}
			//printf("singular %d at stage %d\n", singular, ss);

			if(singular)
				{
				//d_print_mat(1, nu[ss]+nx[ss], (L+ss)->dA, 1);
				ws->npd_reg_hess += 1;
				goto compute_preg;

				#if 0
#if defined(DOUBLE_PRECISION)
				TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
				GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
				//DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);
				ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);

				if(nb[ss]>0)
					{
					DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
					ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
					}
				if(ng[ss]>0)
					{
					GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
					ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], nx[ss+1]);
					GECP(nu[ss]+nx[ss], nx[ss+1], AL+0, 0, 0, AL+1, 0, 0);
					GECP(nu[ss]+nx[ss], ng[ss], DCt+ss, 0, 0, AL+1, 0, nx[ss+1]);
					SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1]+ng[ss], 1.0, AL+0, 0, 0, AL+1, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
					}
				else
					{
					SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1], 1.0, AL, 0, 0, AL, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
					}

				TRCP_L(nu[ss]+nx[ss], L+ss, 0, 0, tmp_nuxM_nuxM, 0, 0);
				TRTR_L(nu[ss]+nx[ss], tmp_nuxM_nuxM, 0, 0, tmp_nuxM_nuxM, 0, 0);
				UNPACK_MAT(nu[ss]+nx[ss], nu[ss]+nx[ss], tmp_nuxM_nuxM, 0, 0, ws->eig_V, nu[ss]+nx[ss]);
				//d_print_mat(nu[ss]+nx[ss], nu[ss]+nx[ss], ws->eig_V, nu[ss]+nx[ss]);
				acados_eigen_decomposition(nu[ss]+nx[ss], ws->eig_V, ws->eig_d, ws->eig_e);
				//d_print_mat(nu[ss]+nx[ss], nu[ss]+nx[ss], ws->eig_V, nu[ss]+nx[ss]);
				//d_print_mat(1, nu[ss]+nx[ss], ws->eig_d, 1);
				//d_print_mat(1, nu[ss]+nx[ss], ws->eig_e, 1);

				REAL neig = 0.0;
				REAL peig = 1e30;
				for(int ii=0; ii<nu[ss]+nx[ss]; ii++)
					{
					REAL eig = ws->eig_d[ii];
					if(eig<neig)
						neig = eig;
					if(eig>=0.0 && eig<peig)
						peig = eig;
					}
				REAL meig = -neig<peig ? -neig : peig;
				//meig = -neig;
				//meig = meig<1e-3 ? meig : 1e-3;
				printf("\nmost negative eig %e smallest positive eig %e min %e\n", neig, peig, meig);
				//neig = - neig + 1e-3; // project I
				//neig = - 2.0*neig + arg->reg_prim; // mirror I
				//REAL treg = - neig + 1e-3; // mirror I
				//REAL treg = - 2.0*neig + arg->reg_prim; // mirror I
				REAL treg = - neig + meig + arg->reg_prim; // mirror I
				printf("\nreg old %e new %e\n", preg, treg);
				if(treg>preg)
					{
					//preg = treg;
					//preg = 0.9*preg+0.1*treg;
					printf("\nreg updated %e\n", preg);
					//goto main_loop;
					}

				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0);
				//DIARE(nu[ss]+nx[ss], neig, L+ss, 0, 0);
				//DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0);
				DIARE(nu[ss]+nx[ss], treg, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0);
				POTRF_L_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0);

				singular = 0;
				for(ii=0; ii<nu[ss]+nx[ss]; ii++)
					{
					if((L+ss)->dA[ii]==0.0)
						{
						singular = 1;
						break;
						}
					}
				printf("after singular %d at stage %d\n", singular, ss);
				#endif
				}

			}

		// forward substitution

		// first stage
		ss = 0;
		ROWEX(nu[ss]+nx[ss], -1.0, L+ss, nu[ss]+nx[ss], 0, dux+ss, 0);
		VECCPSC(nu[ss]+nx[ss], -1.0, dux+ss, 0, l+ss, 0);
		ROWEX(nx[ss+1], 1.0, L+ss+1, nu[ss+1]+nx[ss+1], nu[ss+1], tmp_nuxM, 0);
		VECCP(nx[ss+1], tmp_nuxM, 0, l+ss+1, nu[ss+1]); // TODO remove tmp_nuxM and use l instead !!!!!
		TRSV_LTN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
		GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
		if(arg->comp_dual_sol_eq)
			{
			TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
			AXPY(nx[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0, dpi+ss, 0);
			TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], dpi+ss, 0, dpi+ss, 0);
			}

		// middle stages
		for(ss=1; ss<N; ss++)
			{
			ROWEX(nu[ss], -1.0, L+ss, nu[ss]+nx[ss], 0, dux+ss, 0);
			VECCPSC(nu[ss], -1.0, dux+ss, 0, l+ss, 0);
			ROWEX(nx[ss+1], 1.0, L+ss+1, nu[ss+1]+nx[ss+1], nu[ss+1], tmp_nuxM, 0);
			VECCP(nx[ss+1], tmp_nuxM, 0, l+ss+1, nu[ss+1]); // TODO remove tmp_nuxM and use l instead !!!!!
			TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
			GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+(ss+1), nu[ss+1]);
			if(arg->comp_dual_sol_eq)
				{
				TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
				AXPY(nx[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0, dpi+ss, 0);
				TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], dpi+ss, 0, dpi+ss, 0);
				}
			}

		ss = N;
		ROWEX(nu[ss], -1.0, L+ss, nu[ss]+nx[ss], 0, dux+ss, 0);
		VECCPSC(nu[ss], -1.0, dux+ss, 0, l+ss, 0);
		TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		}
	else // classical algorithm
		{
		ws->valid_ric_p = 1;

		struct STRMAT *P = ws->P;
		struct STRMAT *Ls = ws->Ls;

		// factorization and backward substitution

		// last stage
		ss = N;
#if defined(DOUBLE_PRECISION)
		TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#else
		GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0); // TODO blasfeo_dtrcp_l with m and n, for m>=n
#endif
		//DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0); // reg all
		DIARE(nu[ss], preg, L+ss, 0, 0); // reg only controls
		DIARE(nx[ss], arg->reg_prim, L+ss, nu[ss], nu[ss]);
		ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);

		if(ns[ss]>0)
			{
			COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
			ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
			}
		if(ng[ss]>0)
			{
			GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, 0, AL+0, 0, 0);
			ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], 0);
			SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, 0, DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
			}
		POTRF_L_MN(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0, L+ss, 0, 0);
		GECP(nx[ss]+1, nu[ss], L+ss, nu[ss], 0, Ls, 0, 0);
		SYRK_LN_MN(nx[ss]+1, nx[ss], nu[ss], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, L+ss, nu[ss], nu[ss], P+ss, 0, 0);
		TRTR_L(nx[ss], P+ss, 0, 0, P+ss, 0, 0);

		int singular = 0;
		for(ii=0; ii<nu[ss]; ii++)
			{
			if((L+ss)->dA[ii]==0.0)
				{
				singular = 1;
				break;
				}
			}
		//printf("singular %d at stage %d\n", singular, ss);

		if(singular)
			{
			//d_print_mat(1, nu[ss], (L+ss)->dA, 1);
			ws->npd_reg_hess += 1;
			goto compute_preg;
			}

		// middle stages
		for(nn=0; nn<N-1; nn++)
			{
			ss = N-nn-1;
			ROWIN(nx[ss+1], 1.0, res_b+ss, 0, BAbt+ss, nu[ss]+nx[ss], 0);
			GEMM_NT(nu[ss]+nx[ss]+1, nx[ss+1], nx[ss+1], 1.0, BAbt+ss, 0, 0, P+ss+1, 0, 0, 0.0, AL, 0, 0, AL, 0, 0); // TODO symm
			ROWEX(nx[ss+1], 1.0, AL, nu[ss]+nx[ss], 0, Pb+ss, 0);
			GEAD(1, nx[ss+1], 1.0, P+ss+1, nx[ss+1], 0, AL, nu[ss]+nx[ss], 0);

#if defined(DOUBLE_PRECISION)
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
			GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
			//DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0); // reg all
			DIARE(nu[ss], preg, L+ss, 0, 0); // reg only controls
			DIARE(nx[ss], arg->reg_prim, L+ss, nu[ss], nu[ss]);
			ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);

			if(ns[ss]>0)
				{
				COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
				AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
				}
			if(nb[ss]>0)
				{
				DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
				ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
				}
			if(ng[ss]>0)
				{
				GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
				ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], nx[ss+1]);
				SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, nx[ss+1], DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
				}
			SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1], 1.0, AL, 0, 0, BAbt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
			//GECP(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0, tmp_nuxM_nuxM, 0, 0);
			GECP(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, tmp_nuxM_nuxM, 0, 0);
			POTRF_L_MN(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0, L+ss, 0, 0);

			singular = 0;
			for(ii=0; ii<nu[ss]; ii++)
				{
				if((L+ss)->dA[ii]==0.0)
					{
					singular = 1;
					break;
					}
				}
			//printf("singular %d at stage %d\n", singular, ss);

			if(singular)
				{
				//d_print_mat(1, nu[ss], (L+ss)->dA, 1);
				ws->npd_reg_hess += 1;
				goto compute_preg;

				#if 0
#if defined(DOUBLE_PRECISION)
				TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
				GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
				DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0);
				ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);
				if(nb[ss]>0)
					{
					DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
					ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
					}
				if(ng[ss]>0)
					{
					GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
					ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], nx[ss+1]);
					SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, nx[ss+1], DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
					}
				SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1], 1.0, AL, 0, 0, BAbt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);

				//GECP(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0, tmp_nuxM_nuxM, 0, 0);
				TRCP_L(nu[ss], L+ss, 0, 0, tmp_nuxM_nuxM, 0, 0);
				TRTR_L(nu[ss], tmp_nuxM_nuxM, 0, 0, tmp_nuxM_nuxM, 0, 0);
				UNPACK_MAT(nu[ss], nu[ss], tmp_nuxM_nuxM, 0, 0, ws->eig_V, nu[ss]);
				//d_print_mat(nu[ss], nu[ss], ws->eig_V, nu[ss]);
				acados_eigen_decomposition(nu[ss], ws->eig_V, ws->eig_d, ws->eig_e);
				//d_print_mat(nu[ss], nu[ss], ws->eig_V, nu[ss]);
				//d_print_mat(1, nu[ss], ws->eig_d, 1);
				//d_print_mat(1, nu[ss], ws->eig_e, 1);

				REAL neig = 0.0;
				REAL peig = 1e30;
				for(int ii=0; ii<nu[ss]; ii++)
					{
					REAL eig = ws->eig_d[ii];
					//REAL eig = ws->eig_d[ii] - preg; // take into account the effect of reg already applied
					if(eig<neig)
						neig = eig;
					if(eig>=0.0 && eig<peig)
						peig = eig;
					}
				REAL meig = -neig<peig ? -neig : peig;
				//meig = meig<1e0 ? meig : 1e0;
				printf("\nmost negative eig %e smallest positive eig %e min %e\n", neig, peig, meig);
				//neig = - neig + 1e-3; // project I
				//neig = - 2.0*neig; // mirror I // TODO reg_prim ???
				REAL treg = - 2.0*neig + arg->reg_prim; // mirror I
				//REAL treg = - neig + meig + arg->reg_prim; // mirror I

				if(treg>preg)
					{
					preg = treg;
					//preg = 0.9*preg+0.1*treg;
					printf("\nreg updated %e\n", preg);
					goto main_loop;
					}

				// update P using original R
				#if 0
				PACK_TRAN_MAT(nu[ss], nu[ss], ws->eig_V, nu[ss], tmp_nuxM_nuxM+0, 0, 0);
				PACK_VEC(nu[ss], ws->eig_d, 1, tmp_nuxM, 0);
				for(int ii=0; ii<nu[ss]; ii++)
					{
					REAL el = VECEL(tmp_nuxM, ii);
					// TODO set min magnitude
					VECEL(tmp_nuxM, ii) = 1.0/el;
					}
				GEMM_ND(nu[ss], nu[ss], 1.0, tmp_nuxM_nuxM+0, 0, 0, tmp_nuxM, 0, 0.0, tmp_nuxM_nuxM+1, 0, 0, tmp_nuxM_nuxM+1, 0, 0);
				GEMM_NT(nu[ss], nu[ss], nu[ss], 1.0, tmp_nuxM_nuxM+1, 0, 0, tmp_nuxM_nuxM+0, 0, 0, 0.0, tmp_nuxM_nuxM+2, 0, 0, tmp_nuxM_nuxM+2, 0, 0); // real inverse TODO syrk_ln

				GECP(nx[ss]+1, nu[ss], L+ss, nu[ss], 0, Ls+0, 0, 0);
				GEMM_NN(nx[ss]+1, nu[ss], nu[ss], 1.0, Ls+0, 0, 0, tmp_nuxM_nuxM+2, 0, 0, 0.0, Ls+1, 0, 0, Ls+1, 0, 0); // TODO symm
				SYRK_LN_MN(nx[ss]+1, nx[ss], nu[ss], -1.0, Ls+1, 0, 0, Ls+0, 0, 0, 1.0, L+ss, nu[ss], nu[ss], P+ss, 0, 0);
				#endif

				//GECP(nu[ss]+nx[ss]+1, nu[ss], tmp_nuxM_nuxM, 0, 0, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0);
				DIARE(nu[ss], treg, L+ss, 0, 0);
				//DIARE(nu[ss], preg, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0);
				POTRF_L_MN(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss], L+ss, 0, 0);

				singular = 0;
				for(ii=0; ii<nu[ss]; ii++)
					{
					if((L+ss)->dA[ii]==0.0)
						{
						singular = 1;
						break;
						}
					}
				printf("after singular %d at stage %d\n\n", singular, ss);

				GECP(nx[ss]+1, nu[ss], L+ss, nu[ss], 0, Ls, 0, 0);
				SYRK_LN_MN(nx[ss]+1, nx[ss], nu[ss], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, L+ss, nu[ss], nu[ss], P+ss, 0, 0);
				TRTR_L(nx[ss], P+ss, 0, 0, P+ss, 0, 0);
				#endif
				}
			else
				{
				GECP(nx[ss]+1, nu[ss], L+ss, nu[ss], 0, Ls, 0, 0);
				SYRK_LN_MN(nx[ss]+1, nx[ss], nu[ss], -1.0, Ls, 0, 0, Ls, 0, 0, 1.0, L+ss, nu[ss], nu[ss], P+ss, 0, 0);
				TRTR_L(nx[ss], P+ss, 0, 0, P+ss, 0, 0);
				}

			}

		// first stage: factorize P in L too
		if(N>0)
			{
			ss = N-nn-1;
			ROWIN(nx[ss+1], 1.0, res_b+ss, 0, BAbt+ss, nu[ss]+nx[ss], 0);
			GEMM_NT(nu[ss]+nx[ss]+1, nx[ss+1], nx[ss+1], 1.0, BAbt+ss, 0, 0, P+ss+1, 0, 0, 0.0, AL, 0, 0, AL, 0, 0); // TODO symm
			ROWEX(nx[ss+1], 1.0, AL, nu[ss]+nx[ss], 0, Pb+ss, 0);
			GEAD(1, nx[ss+1], 1.0, P+ss+1, nx[ss+1], 0, AL, nu[ss]+nx[ss], 0);

#if defined(DOUBLE_PRECISION)
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
			GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
			DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0); // reg all
			ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);

			if(ns[ss]>0)
				{
				COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
				AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
				}
			if(nb[ss]>0)
				{
				DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
				ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
				}
			if(ng[ss]>0)
				{
				GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
				ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], nx[ss+1]);
				SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, nx[ss+1], DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
				}
			SYRK_POTRF_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1], AL, 0, 0, BAbt+ss, 0, 0, L+ss, 0, 0, L+ss, 0, 0);

			singular = 0;
			for(ii=0; ii<nu[ss]+nx[ss]; ii++)
				{
				if((L+ss)->dA[ii]==0.0)
					{
					singular = 1;
					break;
					}
				}
			//printf("singular %d at stage %d\n", singular, ss);

			if(singular)
				{
				//d_print_mat(1, nu[ss]+nx[ss], (L+ss)->dA, 1);
				ws->npd_reg_hess += 1;
				goto compute_preg;

				#if 0
#if defined(DOUBLE_PRECISION)
				TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#else
				GECP(nu[ss]+nx[ss], nu[ss]+nx[ss], RSQrq+ss, 0, 0, L+ss, 0, 0);
#endif
				//DIARE(nu[ss]+nx[ss], arg->reg_prim, L+ss, 0, 0);
				ROWIN(nu[ss]+nx[ss], 1.0, res_g+ss, 0, L+ss, nu[ss]+nx[ss], 0);
				if(nb[ss]>0)
					{
					DIAAD_SP(nb[ss], 1.0, tmp_nbgM+0, 0, idxb[ss], L+ss, 0, 0);
					ROWAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], L+ss, nu[ss]+nx[ss], 0);
					}
				if(ng[ss]>0)
					{
					GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, AL+0, 0, nx[ss+1], AL+0, 0, nx[ss+1]);
					ROWIN(ng[ss], 1.0, tmp_nbgM+1, nb[ss], AL+0, nu[ss]+nx[ss], nx[ss+1]);
					SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], ng[ss], 1.0, AL+0, 0, nx[ss+1], DCt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);
					}
				SYRK_LN_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], nx[ss+1], 1.0, AL, 0, 0, BAbt+ss, 0, 0, 1.0, L+ss, 0, 0, L+ss, 0, 0);

				TRCP_L(nu[ss]+nx[ss], L+ss, 0, 0, tmp_nuxM_nuxM, 0, 0);
				TRTR_L(nu[ss]+nx[ss], tmp_nuxM_nuxM, 0, 0, tmp_nuxM_nuxM, 0, 0);
				UNPACK_MAT(nu[ss]+nx[ss], nu[ss]+nx[ss], tmp_nuxM_nuxM, 0, 0, ws->eig_V, nu[ss]+nx[ss]);
				//d_print_mat(nu[ss]+nx[ss], nu[ss]+nx[ss], ws->eig_V, nu[ss]+nx[ss]);
				acados_eigen_decomposition(nu[ss]+nx[ss], ws->eig_V, ws->eig_d, ws->eig_e);
				//d_print_mat(nu[ss]+nx[ss], nu[ss]+nx[ss], ws->eig_V, nu[ss]+nx[ss]);
				//d_print_mat(1, nu[ss]+nx[ss], ws->eig_d, 1);
				//d_print_mat(1, nu[ss]+nx[ss], ws->eig_e, 1);

				REAL neig = 0.0;
				REAL peig = 1e30;
				for(int ii=0; ii<nu[ss]+nx[ss]; ii++)
					{
					REAL eig = ws->eig_d[ii];
					if(eig<neig)
						neig = eig;
					if(eig>=0.0 && eig<peig)
						peig = eig;
					}
				REAL meig = -neig<peig ? -neig : peig;
				//meig = meig<1e0 ? meig : 1e0;
				printf("\nmost negative eig %e smallest positive eig %e min %e\n", neig, peig, meig);
				//neig = - neig + 1e-3; // project I
				REAL treg = - 2.0*neig + arg->reg_prim; // mirror I
				//REAL treg = - neig + meig + arg->reg_prim; // mirror I

				if(treg>preg)
					{
					preg = treg;
					//preg = 0.9*preg+0.1*treg;
					printf("\nreg updated %e\n", preg);
					goto main_loop;
					}

				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0);
				DIARE(nu[ss]+nx[ss], treg, L+ss, 0, 0);
				//DIARE(nu[ss]+nx[ss], preg, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0);
				POTRF_L_MN(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0, L+ss, 0, 0);
				//blasfeo_print_dmat(nu[ss]+nx[ss]+1, nu[ss]+nx[ss], L+ss, 0, 0);

				singular = 0;
				for(ii=0; ii<nu[ss]+nx[ss]; ii++)
					{
					if((L+ss)->dA[ii]==0.0)
						{
						singular = 1;
						break;
						}
					}
				printf("after singular %d at stage %d\n\n", singular, ss);
				#endif
				}

			}

		// forward substitution

		// first stage
		ss = 0;
		ROWEX(nu[ss]+nx[ss], -1.0, L+ss, nu[ss]+nx[ss], 0, dux+ss, 0);
		// XXX P+0 is empty !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		VECCPSC(nu[ss], -1.0, dux+ss, 0, l+ss, 0);
//		ROWEX(nx[ss], 1.0, P+ss, nx[ss], 0, l+ss, nu[ss]);
		VECCPSC(nu[ss]+nx[ss], -1.0, dux+ss, 0, l+ss, 0);
		ROWEX(nx[ss+1], 1.0, P+ss+1, nx[ss+1], 0, tmp_nuxM, 0);
		VECCP(nx[ss+1], tmp_nuxM, 0, l+ss+1, nu[ss+1]); // TODO remove tmp_nuxM and use l instead !!!!!
		TRSV_LTN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
		GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
		if(arg->comp_dual_sol_eq)
			{
			GEMV_N(nx[ss+1], nx[ss+1], 1.0, P+ss+1, 0, 0, dux+ss+1, nu[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0);
			}

		// middle stages
		for(ss=1; ss<N; ss++)
			{
			ROWEX(nu[ss], -1.0, L+ss, nu[ss]+nx[ss], 0, dux+ss, 0);
			VECCPSC(nu[ss], -1.0, dux+ss, 0, l+ss, 0);
			ROWEX(nx[ss+1], 1.0, P+ss+1, nx[ss+1], 0, tmp_nuxM, 0);
			VECCP(nx[ss+1], tmp_nuxM, 0, l+ss+1, nu[ss+1]); // TODO remove tmp_nuxM and use l instead !!!!!
			TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
			GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+(ss+1), nu[ss+1]);
			if(arg->comp_dual_sol_eq)
				{
				GEMV_N(nx[ss+1], nx[ss+1], 1.0, P+ss+1, 0, 0, dux+ss+1, nu[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0);
				}
			}

		ss = N;
		ROWEX(nu[ss], -1.0, L+ss, nu[ss]+nx[ss], 0, dux+ss, 0);
		VECCPSC(nu[ss], -1.0, dux+ss, 0, l+ss, 0);
		TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		}

	for(ss=0; ss<=N; ss++)
		VECEX_SP(nb[ss], 1.0, idxb[ss], dux+ss, 0, dt+ss, 0);
	for(ss=0; ss<=N; ss++)
		GEMV_T(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, dux+ss, 0, 0.0, dt+ss, nb[ss], dt+ss, nb[ss]);
	
	for(ss=0; ss<=N; ss++)
		{
		VECCP(nb[ss]+ng[ss], dt+ss, 0, dt+ss, nb[ss]+ng[ss]);
		VECSC(nb[ss]+ng[ss], -1.0, dt+ss, nb[ss]+ng[ss]);
		}

	for(ss=0; ss<=N; ss++)
		{
		if(ns[ss]>0)
			EXPAND_SLACKS(ss, qp, qp_sol, ws);
		}

	COMPUTE_LAM_T_QP(res_d[0].pa, res_m[0].pa, dlam[0].pa, dt[0].pa, cws);

	// save back preg
	if(preg_init)
		{
		ws->preg_last = preg;
		}

	ws->last_square_root_alg = square_root_alg;
	ws->last_lq_fact = 0;

	return;

	}



void OCP_QP_FACT_LQ_SOLVE_KKT_STEP(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	ws->npd_reg_hess = 0;

	if(!arg->square_root_alg || ws->npd_hess)
		{
		int bkp_square_root_alg = arg->square_root_alg;
		arg->square_root_alg = 0; // force classical algorithm
		OCP_QP_FACT_SOLVE_KKT_STEP(qp, qp_sol, arg, ws);
		arg->square_root_alg = bkp_square_root_alg;
		return;
		}

	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct STRMAT *BAbt = qp->BAbt;
	struct STRMAT *RSQrq = qp->RSQrq;
	struct STRMAT *DCt = qp->DCt;
	struct STRVEC *Z = qp->Z;
	struct STRVEC *res_g = qp->rqz;
	struct STRVEC *res_b = qp->b;
	struct STRVEC *res_d = qp->d;
	struct STRVEC *res_m = qp->m;
	int **idxb = qp->idxb;

	struct STRVEC *dux = qp_sol->ux;
	struct STRVEC *dpi = qp_sol->pi;
	struct STRVEC *dlam = qp_sol->lam;
	struct STRVEC *dt = qp_sol->t;

	struct STRMAT *L = ws->L;
	struct STRVEC *l = ws->l;
	struct STRMAT *Lh = ws->Lh;
	struct STRMAT *AL = ws->AL;
	struct STRVEC *Gamma = ws->Gamma;
	struct STRVEC *gamma = ws->gamma;
	struct STRVEC *Pb = ws->Pb;
	struct STRVEC *Zs_inv = ws->Zs_inv;
	struct STRVEC *tmp_nuxM = ws->tmp_nuxM;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;
	struct STRMAT *lq0 = ws->lq0;
	void *lq_work0 = ws->lq_work0;

	REAL *ptr0, *ptr1, *ptr2, *ptr3;

	REAL tmp;

	//
	int ii, nn, ss, idx;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	ws->valid_ric_p = 1;

	COMPUTE_GAMMA_GAMMA_QP(res_d[0].pa, res_m[0].pa, cws);

	// factorization and backward substitution

	// last stage
	ss = N;

	VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);

#if defined(LA_HIGH_PERFORMANCE) | defined(LA_REFERENCE)
	GESE(nu[ss]+nx[ss], nu[ss]+nx[ss]+ng[ss], 0.0, lq0, 0, nu[ss]+nx[ss]);
#else
	GESE(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+ng[ss], 0.0, lq0, 0, 0);
#endif

	if(ns[ss]>0)
		{
		COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
		}
	else if(nb[ss]+ng[ss]>0)
		{
		AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
		AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
		}
	if(nb[ss]>0)
		{
		for(ii=0; ii<nb[ss]; ii++)
			{
			tmp = VECEL(tmp_nbgM+0, ii);
			tmp = tmp>=0.0 ? tmp : 0.0;
			tmp = sqrt( tmp );
			MATEL(lq0, idxb[ss][ii], nu[ss]+nx[ss]+idxb[ss][ii]) = tmp>0.0 ? tmp : 0.0;
			}
		VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
		}
	if(ng[ss]>0)
		{
		for(ii=0; ii<ng[ss]; ii++)
			{
			tmp = VECEL(tmp_nbgM+0, nb[ss]+ii);
			tmp = tmp>=0.0 ? tmp : 0.0;
			tmp = sqrt( tmp );
			VECEL(tmp_nbgM+0, nb[ss]+ii) = tmp;
			}
		GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, lq0, 0, 2*nu[ss]+2*nx[ss], lq0, 0, 2*nu[ss]+2*nx[ss]);
		GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
		}
	if(SLACK_COUNT(ss, qp, ws)>0)
		TRANSFORM_SHARED_SLACKS_LQ(ss, qp, ws, lq0);

	if(ws->use_hess_fact[ss]==0)
		{
		TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, Lh+ss, 0, 0);
		DIARE(nu[ss]+nx[ss], arg->reg_prim, Lh+ss, 0, 0);
		POTRF_L(nu[ss]+nx[ss], Lh+ss, 0, 0, Lh+ss, 0, 0);
		int singular = 0;
		for(ii=0; ii<nu[ss]+nx[ss]; ii++)
			{
			if((Lh+ss)->dA[ii]==0.0)
				{
				singular = 1;
				break;
				}
			}
		//printf("singular %d at stage %d\n", singular, ss);
		if(singular)
			{
			ws->npd_hess = 1;
			int bkp_square_root_alg = arg->square_root_alg;
			arg->square_root_alg = 0; // force classical algorithm
			OCP_QP_FACT_SOLVE_KKT_STEP(qp, qp_sol, arg, ws);
			arg->square_root_alg = bkp_square_root_alg;
			return;
			}
		ws->use_hess_fact[ss]=1;
		}

#if defined(LA_HIGH_PERFORMANCE) | defined(LA_REFERENCE)
	TRCP_L(nu[ss]+nx[ss], Lh+ss, 0, 0, L+ss, 0, 0);
//	GELQF_PD(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+ng[ss], lq0, 0, 0, lq0, 0, 0, lq_work0);
	if(SLACK_COUNT(ss, qp, ws)>0) // box columns not lower triangular any more
		GELQF_PD_LA(nu[ss]+nx[ss], nu[ss]+nx[ss]+ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq_work0);
	else
		GELQF_PD_LLA(nu[ss]+nx[ss], ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq0, 0, 2*nu[ss]+2*nx[ss], lq_work0); // TODO reduce lq1 size !!!
#else
	TRCP_L(nu[ss]+nx[ss], Lh+ss, 0, 0, lq0, 0, 0);
	GELQF(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+ng[ss], lq0, 0, 0, lq0, 0, 0, lq_work0);
	TRCP_L(nu[ss]+nx[ss], lq0, 0, 0, L+ss, 0, 0);
	for(ii=0; ii<nu[ss]+nx[ss]; ii++)
		if(MATEL(L+ss, ii, ii) < 0)
			COLSC(nu[ss]+nx[ss]-ii, -1.0, L+ss, ii, ii);
#endif

	TRSV_LNN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);


	// middle stages
	for(nn=0; nn<N-1; nn++)
		{
		ss = N-nn-1;

#if defined(LA_HIGH_PERFORMANCE) | defined(LA_REFERENCE)
		GESE(nu[ss]+nx[ss], nu[ss]+nx[ss]+ng[ss], 0.0, lq0, 0, nu[ss]+nx[ss]);
#else
		GESE(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+nx[ss+1]+ng[ss], 0.0, lq0, 0, 0);
#endif

		TRMM_RLNN(nu[ss]+nx[ss], nx[ss+1], 1.0, L+ss+1, nu[ss+1], nu[ss+1], BAbt+ss, 0, 0, lq0, 0, 2*nu[ss]+2*nx[ss]+ng[ss]);
		TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], res_b+ss, 0, Pb+ss, 0);
		TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], Pb+ss, 0, Pb+ss, 0);

		VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
		AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], Pb+ss, 0, tmp_nuxM, 0);
		GEMV_N(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, tmp_nuxM, 0, 1.0, dux+ss, 0, dux+ss, 0);

		if(ns[ss]>0)
			{
			COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			for(ii=0; ii<nb[ss]; ii++)
				{
				tmp = VECEL(tmp_nbgM+0, ii);
				tmp = tmp>=0.0 ? tmp : 0.0;
				tmp = sqrt( tmp );
				MATEL(lq0, idxb[ss][ii], nu[ss]+nx[ss]+idxb[ss][ii]) = tmp>0.0 ? tmp : 0.0;
				}
			VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
			}
		if(ng[ss]>0)
			{
			for(ii=0; ii<ng[ss]; ii++)
				{
				tmp = VECEL(tmp_nbgM+0, nb[ss]+ii);
				tmp = tmp>=0.0 ? tmp : 0.0;
				tmp = sqrt( tmp );
				VECEL(tmp_nbgM+0, nb[ss]+ii) = tmp;
				}
			GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, lq0, 0, 2*nu[ss]+2*nx[ss], lq0, 0, 2*nu[ss]+2*nx[ss]);
			GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
			}
		if(SLACK_COUNT(ss, qp, ws)>0)
			TRANSFORM_SHARED_SLACKS_LQ(ss, qp, ws, lq0);

		if(ws->use_hess_fact[ss]==0)
			{
			TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, Lh+ss, 0, 0);
			DIARE(nu[ss]+nx[ss], arg->reg_prim, Lh+ss, 0, 0);
			POTRF_L(nu[ss]+nx[ss], Lh+ss, 0, 0, Lh+ss, 0, 0);
			int singular = 0;
			for(ii=0; ii<nu[ss]+nx[ss]; ii++)
				{
				if((Lh+ss)->dA[ii]==0.0)
					{
					singular = 1;
					break;
					}
				}
			//printf("singular %d at stage %d\n", singular, ss);
			if(singular)
				{
				ws->npd_hess = 1;
				int bkp_square_root_alg = arg->square_root_alg;
				arg->square_root_alg = 0; // force classical algorithm
				OCP_QP_FACT_SOLVE_KKT_STEP(qp, qp_sol, arg, ws);
				arg->square_root_alg = bkp_square_root_alg;
				return;
				}
			ws->use_hess_fact[ss]=1;
			}

#if defined(LA_HIGH_PERFORMANCE) | defined(LA_REFERENCE)
		TRCP_L(nu[ss]+nx[ss], Lh+ss, 0, 0, L+ss, 0, 0);
//		GELQF_PD(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+nx[ss+1]+ng[ss], lq0, 0, 0, lq0, 0, 0, lq_work0);
//		GELQF_PD_LA(nu[ss]+nx[ss], nu[ss]+nx[ss]+nx[ss+1]+ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq_work0); // TODO reduce lq1 size !!!
		if(SLACK_COUNT(ss, qp, ws)>0) // box columns not lower triangular any more
			GELQF_PD_LA(nu[ss]+nx[ss], nu[ss]+nx[ss]+nx[ss+1]+ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq_work0);
		else
			GELQF_PD_LLA(nu[ss]+nx[ss], nx[ss+1]+ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq0, 0, 2*nu[ss]+2*nx[ss], lq_work0); // TODO reduce lq1 size !!!
#else
		TRCP_L(nu[ss]+nx[ss], Lh+ss, 0, 0, lq0, 0, 0);
		GELQF(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+nx[ss+1]+ng[ss], lq0, 0, 0, lq0, 0, 0, lq_work0);
		TRCP_L(nu[ss]+nx[ss], lq0, 0, 0, L+ss, 0, 0);
		for(ii=0; ii<nu[ss]+nx[ss]; ii++)
			if(MATEL(L+ss, ii, ii) < 0)
				COLSC(nu[ss]+nx[ss]-ii, -1.0, L+ss, ii, ii);
#endif

		TRSV_LNN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		}

	// first stage
	nn = N-1;
	ss = N-nn-1;

#if defined(LA_HIGH_PERFORMANCE) | defined(LA_REFERENCE)
	GESE(nu[ss]+nx[ss], nu[ss]+nx[ss]+ng[ss], 0.0, lq0, 0, nu[ss]+nx[ss]);
#else
	GESE(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+nx[ss+1]+ng[ss], 0.0, lq0, 0, 0);
#endif

	TRMM_RLNN(nu[ss]+nx[ss], nx[ss+1], 1.0, L+ss+1, nu[ss+1], nu[ss+1], BAbt+ss, 0, 0, lq0, 0, 2*nu[ss]+2*nx[ss]+ng[ss]);
	TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], res_b+ss, 0, Pb+ss, 0);
	TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], Pb+ss, 0, Pb+ss, 0);

	VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
	AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], Pb+ss, 0, tmp_nuxM, 0);
	GEMV_N(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, tmp_nuxM, 0, 1.0, dux+ss, 0, dux+ss, 0);

	if(ns[ss]>0)
		{
		COND_SLACKS_FACT_SOLVE(ss, qp, qp_sol, arg, ws);
		}
	else if(nb[ss]+ng[ss]>0)
		{
		AXPY(nb[ss]+ng[ss],  1.0, Gamma+ss, nb[ss]+ng[ss], Gamma+ss, 0, tmp_nbgM+0, 0);
		AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
		}
	if(nb[ss]>0)
		{
		for(ii=0; ii<nb[ss]; ii++)
			{
			tmp = VECEL(tmp_nbgM+0, ii);
			tmp = tmp>=0.0 ? tmp : 0.0;
			tmp = sqrt( tmp );
			MATEL(lq0, idxb[ss][ii], nu[ss]+nx[ss]+idxb[ss][ii]) = tmp>0.0 ? tmp : 0.0;
			}
		VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
		}
	if(ng[ss]>0)
		{
		for(ii=0; ii<ng[ss]; ii++)
			{
			tmp = VECEL(tmp_nbgM+0, nb[ss]+ii);
			tmp = tmp>=0.0 ? tmp : 0.0;
			tmp = sqrt( tmp );
			VECEL(tmp_nbgM+0, nb[ss]+ii) = tmp;
			}
		GEMM_ND(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+0, nb[ss], 0.0, lq0, 0, 2*nu[ss]+2*nx[ss], lq0, 0, 2*nu[ss]+2*nx[ss]);
		GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
		}
	if(SLACK_COUNT(ss, qp, ws)>0)
		TRANSFORM_SHARED_SLACKS_LQ(ss, qp, ws, lq0);

	if(ws->use_hess_fact[ss]==0)
		{
		TRCP_L(nu[ss]+nx[ss], RSQrq+ss, 0, 0, Lh+ss, 0, 0);
		DIARE(nu[ss]+nx[ss], arg->reg_prim, Lh+ss, 0, 0);
		POTRF_L(nu[ss]+nx[ss], Lh+ss, 0, 0, Lh+ss, 0, 0);
		int singular = 0;
		for(ii=0; ii<nu[ss]+nx[ss]; ii++)
			{
			if((Lh+ss)->dA[ii]==0.0)
				{
				singular = 1;
				break;
				}
			}
		//printf("singular %d at stage %d\n", singular, ss);
		if(singular)
			{
			ws->npd_hess = 1;
			int bkp_square_root_alg = arg->square_root_alg;
			arg->square_root_alg = 0; // force classical algorithm
			OCP_QP_FACT_SOLVE_KKT_STEP(qp, qp_sol, arg, ws);
			arg->square_root_alg = bkp_square_root_alg;
			return;
			}
		ws->use_hess_fact[ss]=1;
		}

#if defined(LA_HIGH_PERFORMANCE) | defined(LA_REFERENCE)
	TRCP_L(nu[ss]+nx[ss], Lh+ss, 0, 0, L+ss, 0, 0);
//	GELQF_PD(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+nx[ss+1]+ng[ss], lq0, 0, 0, lq0, 0, 0, lq_work0);
	if(SLACK_COUNT(ss, qp, ws)>0) // box columns not lower triangular any more
		GELQF_PD_LA(nu[ss]+nx[ss], nu[ss]+nx[ss]+nx[ss+1]+ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq_work0);
	else
		GELQF_PD_LLA(nu[ss]+nx[ss], nx[ss+1]+ng[ss], L+ss, 0, 0, lq0, 0, nu[ss]+nx[ss], lq0, 0, 2*nu[ss]+2*nx[ss], lq_work0); // TODO reduce lq1 size !!!
#else
	TRCP_L(nu[ss]+nx[ss], Lh+ss, 0, 0, lq0, 0, 0);
	GELQF(nu[ss]+nx[ss], 2*nu[ss]+2*nx[ss]+nx[ss+1]+ng[ss], lq0, 0, 0, lq0, 0, 0, lq_work0);
	TRCP_L(nu[ss]+nx[ss], lq0, 0, 0, L+ss, 0, 0);
	for(ii=0; ii<nu[ss]+nx[ss]; ii++)
		if(MATEL(L+ss, ii, ii) < 0)
			COLSC(nu[ss]+nx[ss]-ii, -1.0, L+ss, ii, ii);
#endif

	TRSV_LNN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

	// forward substitution

	// first stage
	ss = 0;
	VECCP(nu[ss]+nx[ss], dux+ss, 0, l+ss, 0);
	VECCP(nx[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
	VECCP(nx[ss+1], dux+ss+1, nu[ss+1], l+ss+1, nu[ss+1]);
	VECSC(nu[ss]+nx[ss], -1.0, dux+ss, 0);
	TRSV_LTN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
	GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
	VECCP(nx[ss+1], dux+ss+1, nu[ss+1], tmp_nuxM, 0);
	TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
	TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
	AXPY(nx[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0, dpi+ss, 0);

	// middle stages
	for(ss=1; ss<N; ss++)
		{
		VECCP(nu[ss], dux+ss, 0, l+ss, 0);
		VECCP(nx[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
		VECCP(nx[ss+1], dux+ss+1, nu[ss+1], l+ss+1, nu[ss+1]);
		VECSC(nu[ss], -1.0, dux+ss, 0);
		TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
		GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
		VECCP(nx[ss+1], dux+ss+1, nu[ss+1], tmp_nuxM, 0);
		TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
		TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
		AXPY(nx[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0, dpi+ss, 0);
		}

	ss = N;
	VECSC(nu[ss], -1.0, dux+ss, 0);
	VECCP(nu[ss], dux+ss, 0, l+ss, 0);
	TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);


	for(ss=0; ss<=N; ss++)
		VECEX_SP(nb[ss], 1.0, idxb[ss], dux+ss, 0, dt+ss, 0);
	for(ss=0; ss<=N; ss++)
		GEMV_T(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, dux+ss, 0, 0.0, dt+ss, nb[ss], dt+ss, nb[ss]);
	
	for(ss=0; ss<=N; ss++)
		{
		VECCP(nb[ss]+ng[ss], dt+ss, 0, dt+ss, nb[ss]+ng[ss]);
		VECSC(nb[ss]+ng[ss], -1.0, dt+ss, nb[ss]+ng[ss]);
		}

	for(ss=0; ss<=N; ss++)
		{
		if(ns[ss]>0)
			EXPAND_SLACKS(ss, qp, qp_sol, ws);
		}

	COMPUTE_LAM_T_QP(res_d[0].pa, res_m[0].pa, dlam[0].pa, dt[0].pa, cws);

	ws->last_square_root_alg = 1;
	ws->last_lq_fact = 1;

	return;

	}



// backward Riccati recursion
void OCP_QP_SOLVE_KKT_STEP(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct STRMAT *BAbt = qp->BAbt;
//	struct STRMAT *RSQrq = qp->RSQrq;
	struct STRMAT *DCt = qp->DCt;
	struct STRVEC *res_g = qp->rqz;
	struct STRVEC *res_b = qp->b;
	struct STRVEC *res_d = qp->d;
	struct STRVEC *res_m = qp->m;
	int **idxb = qp->idxb;

	struct STRVEC *dux = qp_sol->ux;
	struct STRVEC *dpi = qp_sol->pi;
	struct STRVEC *dlam = qp_sol->lam;
	struct STRVEC *dt = qp_sol->t;

	struct STRMAT *L = ws->L;
	struct STRVEC *l = ws->l;
	struct STRVEC *gamma = ws->gamma;
	struct STRVEC *Pb = ws->Pb;
	struct STRVEC *tmp_nuxM = ws->tmp_nuxM;
	struct STRVEC *tmp_nbgM = ws->tmp_nbgM;

	// use actual value used in factorization
	int square_root_alg = ws->last_square_root_alg;

	//
	int ss, nn, ii;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

//printf("\nin solve\n");
	COMPUTE_GAMMA_QP(res_d[0].pa, res_m[0].pa, cws);

	if(square_root_alg)
		{
		ws->valid_ric_p = 1;

		// backward substitution

		// last stage
		ss = N;
//blasfeo_print_exp_tran_dvec(2*nb[ss]+2*ng[ss], gamma+ss, 0);
		VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
		if(ns[ss]>0)
			{
			COND_SLACKS_SOLVE(ss, qp, qp_sol, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
			}
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
		if(ng[ss]>0)
			{
			GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
			}
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
		TRSV_LNN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);

		// middle stages
		for(nn=0; nn<N-1; nn++)
			{
			ss = N-nn-1;
			VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
			if(ns[ss]>0)
				{
				COND_SLACKS_SOLVE(ss, qp, qp_sol, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
				}
			if(nb[ss]>0)
				{
				VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
				}
			if(ng[ss]>0)
				{
				GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
				}
			if(ws->use_Pb)
				{
				AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], Pb+ss, 0, tmp_nuxM, 0);
				}
			else
				{
				TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], res_b+ss, 0, tmp_nuxM, 0);
				TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
				AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
				}
			GEMV_N(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, tmp_nuxM, 0, 1.0, dux+ss, 0, dux+ss, 0);
			TRSV_LNN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
			}

		// first stage
		nn = N-1;
		ss = N-nn-1;
		VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
		if(ns[ss]>0)
			{
			COND_SLACKS_SOLVE(ss, qp, qp_sol, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
			}
		if(ng[ss]>0)
			{
			GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
			}
		if(ws->use_Pb)
			{
			AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], Pb+ss, 0, tmp_nuxM, 0);
			}
		else
			{
			TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], res_b+ss, 0, tmp_nuxM, 0);
			TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
			AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
			}
		GEMV_N(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, tmp_nuxM, 0, 1.0, dux+ss, 0, dux+ss, 0);
		TRSV_LNN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		// forward substitution

		// first stage
		ss = 0;
		if(arg->comp_dual_sol_eq)
			{
			VECCP(nx[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
			}
		VECCP(nu[ss]+nx[ss], dux+ss, 0, l+ss, 0);
		VECCP(nx[ss+1], dux+ss+1, nu[ss+1], l+ss+1, nu[ss+1]);
		VECSC(nu[ss]+nx[ss], -1.0, dux+ss, 0);
		TRSV_LTN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
		GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
		if(arg->comp_dual_sol_eq)
			{
			TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], dux+ss+1, nu[ss+1], tmp_nuxM, 0);
			TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
			AXPY(nx[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0, dpi+ss, 0);
			}

		// middle stages
		for(ss=1; ss<N; ss++)
			{
			if(arg->comp_dual_sol_eq)
				{
				VECCP(nx[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
				}
			VECCP(nu[ss], dux+ss, 0, l+ss, 0);
			VECCP(nx[ss+1], dux+ss+1, nu[ss+1], l+ss+1, nu[ss+1]);
			VECSC(nu[ss], -1.0, dux+ss, 0);
			TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
			GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
			if(arg->comp_dual_sol_eq)
				{
				TRMV_LTN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], dux+ss+1, nu[ss+1], tmp_nuxM, 0);
				TRMV_LNN(nx[ss+1], L+ss+1, nu[ss+1], nu[ss+1], tmp_nuxM, 0, tmp_nuxM, 0);
				AXPY(nx[ss+1], 1.0, tmp_nuxM, 0, dpi+ss, 0, dpi+ss, 0);
				}
			}

		ss = N;
		VECCP(nu[ss], dux+ss, 0, l+ss, 0);
		VECSC(nu[ss], -1.0, dux+ss, 0);
		TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		}
	else // classical algirthm
		{
		ws->valid_ric_p = 1;

		struct STRMAT *P = ws->P;

		// backward substitution

		// last stage
		ss = N;
//blasfeo_print_exp_tran_dvec(2*nb[ss]+2*ng[ss], gamma+ss, 0);
		VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
		if(ns[ss]>0)
			{
			COND_SLACKS_SOLVE(ss, qp, qp_sol, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
			}
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
		if(ng[ss]>0)
			{
			GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
			}
//blasfeo_print_dmat(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
		TRSV_LNN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);

		// middle stages
		for(nn=0; nn<N-1; nn++)
			{
			ss = N-nn-1;
			VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
			if(ns[ss]>0)
				{
				COND_SLACKS_SOLVE(ss, qp, qp_sol, ws);
				}
			else if(nb[ss]+ng[ss]>0)
				{
				AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
				}
			if(nb[ss]>0)
				{
				VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
				}
			if(ng[ss]>0)
				{
				GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
				}
			if(ws->use_Pb)
				{
				AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], Pb+ss, 0, tmp_nuxM, 0);
				}
			else
				{
				GEMV_N(nx[ss+1], nx[ss+1], 1.0, P+ss+1, 0, 0, res_b+ss, 0, 1.0, dux+ss+1, nu[ss+1], tmp_nuxM, 0);
				}
			GEMV_N(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, tmp_nuxM, 0, 1.0, dux+ss, 0, dux+ss, 0);
//blasfeo_print_dmat(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
			TRSV_LNN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
//blasfeo_print_exp_tran_dvec(nu[ss]+nx[ss], dux+ss, 0);
//exit(1);
			}

		// first stage
		nn = N-1;
		ss = N-nn-1;
		VECCP(nu[ss]+nx[ss], res_g+ss, 0, dux+ss, 0);
		if(ns[ss]>0)
			{
			COND_SLACKS_SOLVE(ss, qp, qp_sol, ws);
			}
		else if(nb[ss]+ng[ss]>0)
			{
			AXPY(nb[ss]+ng[ss], -1.0, gamma+ss, nb[ss]+ng[ss], gamma+ss, 0, tmp_nbgM+1, 0);
			}
		if(nb[ss]>0)
			{
			VECAD_SP(nb[ss], 1.0, tmp_nbgM+1, 0, idxb[ss], dux+ss, 0);
			}
		if(ng[ss]>0)
			{
			GEMV_N(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, tmp_nbgM+1, nb[ss], 1.0, dux+ss, 0, dux+ss, 0);
			}
		if(ws->use_Pb)
			{
			AXPY(nx[ss+1], 1.0, dux+ss+1, nu[ss+1], Pb+ss, 0, tmp_nuxM, 0);
			}
		else
			{
			GEMV_N(nx[ss+1], nx[ss+1], 1.0, P+ss+1, 0, 0, res_b+ss, 0, 1.0, dux+ss+1, nu[ss+1], tmp_nuxM, 0);
			}
		GEMV_N(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, tmp_nuxM, 0, 1.0, dux+ss, 0, dux+ss, 0);
		TRSV_LNN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		// forward substitution

		// first stage
		ss = 0;
		if(arg->comp_dual_sol_eq)
			{
			VECCP(nx[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
			}
		VECCP(nu[ss]+nx[ss], dux+ss, 0, l+ss, 0);
		VECCP(nx[ss+1], dux+ss+1, nu[ss+1], l+ss+1, nu[ss+1]);
		VECSC(nu[ss]+nx[ss], -1.0, dux+ss, 0);
		TRSV_LTN(nu[ss]+nx[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
		GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
		if(arg->comp_dual_sol_eq)
			{
			GEMV_N(nx[ss+1], nx[ss+1], 1.0, P+ss+1, 0, 0, dux+ss+1, nu[ss+1], 1.0, dpi+ss, 0, dpi+ss, 0);
			}

		// middle stages
		for(ss=1; ss<N; ss++)
			{
			if(arg->comp_dual_sol_eq)
				{
				VECCP(nx[ss+1], dux+ss+1, nu[ss+1], dpi+ss, 0);
				}
			VECCP(nu[ss], dux+ss, 0, l+ss, 0);
			VECCP(nx[ss+1], dux+ss+1, nu[ss+1], l+ss+1, nu[ss+1]);
			VECSC(nu[ss], -1.0, dux+ss, 0);
			TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);
			GEMV_T(nu[ss]+nx[ss], nx[ss+1], 1.0, BAbt+ss, 0, 0, dux+ss, 0, 1.0, res_b+ss, 0, dux+ss+1, nu[ss+1]);
			if(arg->comp_dual_sol_eq)
				{
				GEMV_N(nx[ss+1], nx[ss+1], 1.0, P+ss+1, 0, 0, dux+ss+1, nu[ss+1], 1.0, dpi+ss, 0, dpi+ss, 0);
				}
			}

		ss = N;
		VECCP(nu[ss], dux+ss, 0, l+ss, 0);
		VECSC(nu[ss], -1.0, dux+ss, 0);
		TRSV_LTN_MN(nu[ss]+nx[ss], nu[ss], L+ss, 0, 0, dux+ss, 0, dux+ss, 0);

		}

	for(ss=0; ss<=N; ss++)
		VECEX_SP(nb[ss], 1.0, idxb[ss], dux+ss, 0, dt+ss, 0);
	for(ss=0; ss<=N; ss++)
		GEMV_T(nu[ss]+nx[ss], ng[ss], 1.0, DCt+ss, 0, 0, dux+ss, 0, 0.0, dt+ss, nb[ss], dt+ss, nb[ss]);

	for(ss=0; ss<=N; ss++)
		{
		VECCP(nb[ss]+ng[ss], dt+ss, 0, dt+ss, nb[ss]+ng[ss]);
		VECSC(nb[ss]+ng[ss], -1.0, dt+ss, nb[ss]+ng[ss]);
		}

	for(ss=0; ss<=N; ss++)
		{
		if(ns[ss]>0)
			EXPAND_SLACKS(ss, qp, qp_sol, ws);
		}

	COMPUTE_LAM_T_QP(res_d[0].pa, res_m[0].pa, dlam[0].pa, dt[0].pa, cws);

	return;

	}


