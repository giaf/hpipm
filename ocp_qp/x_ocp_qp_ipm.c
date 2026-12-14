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



hpipm_size_t OCP_QP_IPM_ARG_STRSIZE()
	{
	return sizeof(struct OCP_QP_IPM_ARG);
	}



hpipm_size_t OCP_QP_IPM_ARG_MEMSIZE(struct OCP_QP_DIM *dim)
	{

	return 0;

	}



void OCP_QP_IPM_ARG_CREATE(struct OCP_QP_DIM *dim, struct OCP_QP_IPM_ARG *arg, void *mem)
	{

	// zero memory (to avoid corrupted memory like e.g. NaN)
	//hpipm_size_t memsize = OCP_QP_IPM_ARG_MEMSIZE(dim);
	//hpipm_zero_memset(memsize, mem);

	arg->memsize = 0;

	return;

	}



void OCP_QP_IPM_ARG_SET_DEFAULT(enum HPIPM_MODE mode, struct OCP_QP_IPM_ARG *arg)
	{

	REAL mu0, alpha_min, res_g_max, res_b_max, res_d_max, res_m_max, dual_gap_max, reg_prim, lam_min, t_min, tau_min, lam0_min, t0_min, m_safe;
	int iter_max, stat_max, pred_corr, cond_pred_corr, mehr_prob, itref_pred_max, itref_corr_max, lq_fact, warm_start, abs_form, comp_res_exit, comp_res_pred, square_root_alg, comp_dual_sol_eq, split_step, var_init_scheme, t_lam_min, t0_init, update_fact_exit;

	if(mode==SPEED_ABS)
		{
		mu0 = 1e1;
		alpha_min = 1e-12;
		res_g_max = 1e0; // not used
		res_b_max = 1e0; // not used
		res_d_max = 1e0; // not used
		res_m_max = 1e-8;
		dual_gap_max = 1e15;
		iter_max = 15;
		stat_max = 15;
		pred_corr = 1;
		cond_pred_corr = 1;
		mehr_prob = 1;
		itref_pred_max = 0; // not used
		itref_corr_max = 0; // not used
		reg_prim = 1e-15;
		square_root_alg = 1;
		lq_fact = 0; // not used
		lam_min = 1e-16;
		t_min = 1e-16;
		tau_min = 1e-16;
		lam0_min = 1e-9;
		t0_min = 1e-9;
		warm_start = 0;
		abs_form = 1;
		comp_dual_sol_eq = 0;
		comp_res_exit = 0;
		comp_res_pred = 0;
		split_step = 1;
		m_safe = 0.3;
		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
		update_fact_exit = 1;
		}
	else if(mode==SPEED)
		{
		mu0 = 1e1;
		alpha_min = 1e-12;
		res_g_max = 1e-6;
		res_b_max = 1e-8;
		res_d_max = 1e-8;
		res_m_max = 1e-8;
		dual_gap_max = 1e15;
		iter_max = 15;
		stat_max = 15;
		pred_corr = 1;
		cond_pred_corr = 1;
		mehr_prob = 1;
		itref_pred_max = 0;
		itref_corr_max = 0;
		reg_prim = 1e-15;
		square_root_alg = 1;
		lq_fact = 0;
		lam_min = 1e-16;
		t_min = 1e-16;
		tau_min = 1e-16;
		lam0_min = 1e-9;
		t0_min = 1e-9;
		warm_start = 0;
		abs_form = 0;
		comp_dual_sol_eq = 1;
		comp_res_exit = 1;
		comp_res_pred = 1;
		split_step = 1;
		m_safe = 0.3;
		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
		update_fact_exit = 1;
		}
	else if(mode==BALANCE)
		{
		mu0 = 1e1;
		alpha_min = 1e-12;
		res_g_max = 1e-6;
		res_b_max = 1e-8;
		res_d_max = 1e-8;
		res_m_max = 1e-8;
		dual_gap_max = 1e15;
		iter_max = 30;
		stat_max = 30;
		pred_corr = 1;
		cond_pred_corr = 1;
		mehr_prob = 1;
		itref_pred_max = 0;
		itref_corr_max = 2;
		reg_prim = 1e-15;
		square_root_alg = 1;
		lq_fact = 1;
		lam_min = 1e-16;
		t_min = 1e-16;
		tau_min = 1e-16;
		lam0_min = 1e-9;
		t0_min = 1e-9;
		warm_start = 0;
		abs_form = 0;
		comp_dual_sol_eq = 1;
		comp_res_exit = 1;
		comp_res_pred = 1;
		split_step = 0;
		m_safe = 0.5;
		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
		update_fact_exit = 1;
		}
	else if(mode==ROBUST)
		{
		mu0 = 1e2;
		alpha_min = 1e-12;
		res_g_max = 1e-6;
		res_b_max = 1e-8;
		res_d_max = 1e-8;
		res_m_max = 1e-8;
		dual_gap_max = 1e15;
		iter_max = 100;
		stat_max = 100;
		pred_corr = 1;
		cond_pred_corr = 1;
		mehr_prob = 1;
		itref_pred_max = 0;
		itref_corr_max = 8;
		reg_prim = 1e-15;
		square_root_alg = 1;
		lq_fact = 2;
		lam_min = 1e-16;
		t_min = 1e-16;
		tau_min = 1e-16;
		lam0_min = 1e-9;
		t0_min = 1e-9;
		warm_start = 0;
		abs_form = 0;
		comp_dual_sol_eq = 1;
		comp_res_exit = 1;
		comp_res_pred = 1;
		split_step = 0;
		m_safe = 0.5;
		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
		update_fact_exit = 1;
		}
	else
		{
#ifdef EXT_DEP
		printf("\nerror: OCP_QP_IPM_ARG_SET_DEFAULT: wrong set default mode\n");
#endif
		exit(1);
		}

	// use individual setters when available
	OCP_QP_IPM_ARG_SET_MU0(&mu0, arg);
	OCP_QP_IPM_ARG_SET_ALPHA_MIN(&alpha_min, arg);
	OCP_QP_IPM_ARG_SET_TOL_STAT(&res_g_max, arg);
	OCP_QP_IPM_ARG_SET_TOL_EQ(&res_b_max, arg);
	OCP_QP_IPM_ARG_SET_TOL_INEQ(&res_d_max, arg);
	OCP_QP_IPM_ARG_SET_TOL_COMP(&res_m_max, arg);
	OCP_QP_IPM_ARG_SET_TOL_DUAL_GAP(&dual_gap_max, arg);
	OCP_QP_IPM_ARG_SET_ITER_MAX(&iter_max, arg);
	arg->stat_max = stat_max;
	OCP_QP_IPM_ARG_SET_PRED_CORR(&pred_corr, arg);
	OCP_QP_IPM_ARG_SET_COND_PRED_CORR(&cond_pred_corr, arg);
	OCP_QP_IPM_ARG_SET_MEHR_PROB(&mehr_prob, arg);
	OCP_QP_IPM_ARG_SET_RIC_ALG(&square_root_alg, arg);
	arg->itref_pred_max = itref_pred_max;
	arg->itref_corr_max = itref_corr_max;
	OCP_QP_IPM_ARG_SET_REG_PRIM(&reg_prim, arg);
	arg->lq_fact = lq_fact;
	OCP_QP_IPM_ARG_SET_LAM_MIN(&lam_min, arg);
	OCP_QP_IPM_ARG_SET_T_MIN(&t_min, arg);
	OCP_QP_IPM_ARG_SET_TAU_MIN(&tau_min, arg);
	OCP_QP_IPM_ARG_SET_LAM0_MIN(&lam0_min, arg);
	OCP_QP_IPM_ARG_SET_T0_MIN(&t0_min, arg);
	OCP_QP_IPM_ARG_SET_WARM_START(&warm_start, arg);
	arg->abs_form = abs_form;
	OCP_QP_IPM_ARG_SET_COMP_DUAL_SOL_EQ(&comp_dual_sol_eq, arg);
	OCP_QP_IPM_ARG_SET_COMP_RES_PRED(&comp_res_pred, arg);
	OCP_QP_IPM_ARG_SET_COMP_RES_EXIT(&comp_res_pred, arg);
	OCP_QP_IPM_ARG_SET_SPLIT_STEP(&split_step, arg);
	OCP_QP_IPM_ARG_SET_M_SAFE(&m_safe, arg);
	OCP_QP_IPM_ARG_SET_VAR_INIT_SCHEME(&var_init_scheme, arg);
	OCP_QP_IPM_ARG_SET_T_LAM_MIN(&t_lam_min, arg);
	OCP_QP_IPM_ARG_SET_T0_INIT(&t0_init, arg);
	OCP_QP_IPM_ARG_SET_UPDATE_FACT_EXIT(&update_fact_exit, arg);
	int res_lin_red = 0;
	OCP_QP_IPM_ARG_SET_RES_LIN_RED(&res_lin_red, arg);
	arg->mode = mode;

	return;

	}



void OCP_QP_IPM_ARG_SET(char *field, void *value, struct OCP_QP_IPM_ARG *arg)
	{
	if(hpipm_strcmp(field, "iter_max"))
		{
		OCP_QP_IPM_ARG_SET_ITER_MAX(value, arg);
		}
	else if(hpipm_strcmp(field, "alpha_min"))
		{
		OCP_QP_IPM_ARG_SET_ALPHA_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "mu0"))
		{
		OCP_QP_IPM_ARG_SET_MU0(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_stat"))
		{
		OCP_QP_IPM_ARG_SET_TOL_STAT(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_eq"))
		{
		OCP_QP_IPM_ARG_SET_TOL_EQ(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_ineq"))
		{
		OCP_QP_IPM_ARG_SET_TOL_INEQ(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_comp"))
		{
		OCP_QP_IPM_ARG_SET_TOL_COMP(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_dual_gap"))
		{
		OCP_QP_IPM_ARG_SET_TOL_DUAL_GAP(value, arg);
		}
	else if(hpipm_strcmp(field, "reg_prim"))
		{
		OCP_QP_IPM_ARG_SET_REG_PRIM(value, arg);
		}
	else if(hpipm_strcmp(field, "itref_corr_max"))
		{
		OCP_QP_IPM_ARG_SET_ITREF_CORR_MAX(value, arg);
		}
	else if(hpipm_strcmp(field, "lq_fact"))
		{
		OCP_QP_IPM_ARG_SET_LQ_FACT(value, arg);
		}
	else if(hpipm_strcmp(field, "warm_start"))
		{
		OCP_QP_IPM_ARG_SET_WARM_START(value, arg);
		}
	else if(hpipm_strcmp(field, "pred_corr"))
		{
		OCP_QP_IPM_ARG_SET_PRED_CORR(value, arg);
		}
	else if(hpipm_strcmp(field, "cond_pred_corr"))
		{
		OCP_QP_IPM_ARG_SET_COND_PRED_CORR(value, arg);
		}
	else if(hpipm_strcmp(field, "mehr_prob"))
		{
		OCP_QP_IPM_ARG_SET_MEHR_PROB(value, arg);
		}
	else if(hpipm_strcmp(field, "ric_alg"))
		{
		OCP_QP_IPM_ARG_SET_RIC_ALG(value, arg);
		}
	else if(hpipm_strcmp(field, "comp_dual_sol_eq"))
		{
		OCP_QP_IPM_ARG_SET_COMP_DUAL_SOL_EQ(value, arg);
		}
	else if(hpipm_strcmp(field, "comp_res_exit"))
		{
		OCP_QP_IPM_ARG_SET_COMP_RES_EXIT(value, arg);
		}
	else if(hpipm_strcmp(field, "comp_res_pred"))
		{
		OCP_QP_IPM_ARG_SET_COMP_RES_PRED(value, arg);
		}
	else if(hpipm_strcmp(field, "lam_min"))
		{
		OCP_QP_IPM_ARG_SET_LAM_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "t_min"))
		{
		OCP_QP_IPM_ARG_SET_T_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "tau_min"))
		{
		OCP_QP_IPM_ARG_SET_TAU_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "lam0_min"))
		{
		OCP_QP_IPM_ARG_SET_LAM0_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "t0_min"))
		{
		OCP_QP_IPM_ARG_SET_T0_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "split_step"))
		{
		OCP_QP_IPM_ARG_SET_SPLIT_STEP(value, arg);
		}
	else if(hpipm_strcmp(field, "m_safe"))
		{
		OCP_QP_IPM_ARG_SET_M_SAFE(value, arg);
		}
	else if(hpipm_strcmp(field, "var_init_scheme"))
		{
		OCP_QP_IPM_ARG_SET_VAR_INIT_SCHEME(value, arg);
		}
	else if(hpipm_strcmp(field, "t_lam_min"))
		{
		OCP_QP_IPM_ARG_SET_T_LAM_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "t0_init"))
		{
		OCP_QP_IPM_ARG_SET_T0_INIT(value, arg);
		}
	else if(hpipm_strcmp(field, "update_fact_exit"))
		{
		OCP_QP_IPM_ARG_SET_UPDATE_FACT_EXIT(value, arg);
		}
	else if(hpipm_strcmp(field, "res_lin_red"))
		{
		OCP_QP_IPM_ARG_SET_RES_LIN_RED(value, arg);
		}
	else
		{
#ifdef EXT_DEP
		printf("error: OCP_QP_IPM_ARG_SET: wrong field %s\n", field);
#endif
		exit(1);	
		}
	return;
	}



void OCP_QP_IPM_ARG_SET_ITER_MAX(int *iter_max, struct OCP_QP_IPM_ARG *arg)
	{
	arg->iter_max = *iter_max;
	return;
	}



void OCP_QP_IPM_ARG_SET_ALPHA_MIN(REAL *alpha_min, struct OCP_QP_IPM_ARG *arg)
	{
	arg->alpha_min = *alpha_min;
	return;
	}



void OCP_QP_IPM_ARG_SET_MU0(REAL *mu0, struct OCP_QP_IPM_ARG *arg)
	{
	arg->mu0 = *mu0;
	return;
	}



void OCP_QP_IPM_ARG_SET_TOL_STAT(REAL *tol_stat, struct OCP_QP_IPM_ARG *arg)
	{
	arg->res_g_max = *tol_stat;
	return;
	}



void OCP_QP_IPM_ARG_SET_TOL_EQ(REAL *tol_eq, struct OCP_QP_IPM_ARG *arg)
	{
	arg->res_b_max = *tol_eq;
	return;
	}



void OCP_QP_IPM_ARG_SET_TOL_INEQ(REAL *tol_ineq, struct OCP_QP_IPM_ARG *arg)
	{
	arg->res_d_max = *tol_ineq;
	return;
	}



void OCP_QP_IPM_ARG_SET_TOL_COMP(REAL *tol_comp, struct OCP_QP_IPM_ARG *arg)
	{
	arg->res_m_max = *tol_comp;
	return;
	}



void OCP_QP_IPM_ARG_SET_TOL_DUAL_GAP(REAL *tol_dual_gap, struct OCP_QP_IPM_ARG *arg)
	{
	arg->dual_gap_max = *tol_dual_gap;
	return;
	}



void OCP_QP_IPM_ARG_SET_REG_PRIM(REAL *reg, struct OCP_QP_IPM_ARG *arg)
	{
	arg->reg_prim = *reg;
	return;
	}



void OCP_QP_IPM_ARG_SET_ITREF_CORR_MAX(int *itref_corr_max, struct OCP_QP_IPM_ARG *arg)
	{
	arg->itref_corr_max = *itref_corr_max;
	return;
	}



void OCP_QP_IPM_ARG_SET_LQ_FACT(int *lq_fact, struct OCP_QP_IPM_ARG *arg)
	{
	arg->lq_fact = *lq_fact;
	return;
	}



void OCP_QP_IPM_ARG_SET_WARM_START(int *warm_start, struct OCP_QP_IPM_ARG *arg)
	{
	arg->warm_start = *warm_start;
	return;
	}



void OCP_QP_IPM_ARG_SET_PRED_CORR(int *pred_corr, struct OCP_QP_IPM_ARG *arg)
	{
	arg->pred_corr = *pred_corr;
	return;
	}



void OCP_QP_IPM_ARG_SET_COND_PRED_CORR(int *cond_pred_corr, struct OCP_QP_IPM_ARG *arg)
	{
	arg->cond_pred_corr = *cond_pred_corr;
	return;
	}



void OCP_QP_IPM_ARG_SET_MEHR_PROB(int *mehr_prob, struct OCP_QP_IPM_ARG *arg)
	{
	arg->mehr_prob = *mehr_prob;
	return;
	}



void OCP_QP_IPM_ARG_SET_RIC_ALG(int *ric_alg, struct OCP_QP_IPM_ARG *arg)
	{
	arg->square_root_alg = *ric_alg;
	return;
	}



void OCP_QP_IPM_ARG_SET_COMP_DUAL_SOL_EQ(int *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->comp_dual_sol_eq = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_COMP_RES_EXIT(int *comp_res_exit, struct OCP_QP_IPM_ARG *arg)
	{
	arg->comp_res_exit = *comp_res_exit;
	if(*comp_res_exit!=0)
		arg->comp_dual_sol_eq = 1;
	return;
	}



void OCP_QP_IPM_ARG_SET_COMP_RES_PRED(int *comp_res_pred, struct OCP_QP_IPM_ARG *arg)
	{
	arg->comp_res_pred = *comp_res_pred;
	return;
	}



void OCP_QP_IPM_ARG_SET_LAM_MIN(REAL *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->lam_min = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_T_MIN(REAL *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->t_min = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_TAU_MIN(REAL *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->tau_min = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_LAM0_MIN(REAL *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->lam0_min = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_T0_MIN(REAL *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->t0_min = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_SPLIT_STEP(int *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->split_step = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_M_SAFE(REAL *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->m_safe = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_VAR_INIT_SCHEME(int *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->var_init_scheme = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_T_LAM_MIN(int *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->t_lam_min = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_T0_INIT(int *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->t0_init = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_UPDATE_FACT_EXIT(int *value, struct OCP_QP_IPM_ARG *arg)
	{
	arg->update_fact_exit = *value;
	return;
	}



void OCP_QP_IPM_ARG_SET_RES_LIN_RED(int *res_lin_red, struct OCP_QP_IPM_ARG *arg)
	{
	arg->res_lin_red = *res_lin_red;
	return;
	}



void OCP_QP_IPM_ARG_GET(char *field, struct OCP_QP_IPM_ARG *arg, void *value)
	{
	if(hpipm_strcmp(field, "lam0_min"))
		{
		OCP_QP_IPM_ARG_GET_LAM0_MIN(arg, value);
		}
	else if(hpipm_strcmp(field, "t0_min"))
		{
		OCP_QP_IPM_ARG_GET_T0_MIN(arg, value);
		}
	else 
		{
#ifdef EXT_DEP
		printf("error: OCP_QP_IPM_ARG_GET: wrong field %s\n", field);
#endif
		exit(1);
		}
	return;
	}



void OCP_QP_IPM_ARG_GET_LAM0_MIN(struct OCP_QP_IPM_ARG *arg, REAL *value)
	{
	*value = arg->lam0_min;
	return;
	}



void OCP_QP_IPM_ARG_GET_T0_MIN(struct OCP_QP_IPM_ARG *arg, REAL *value)
	{
	*value = arg->t0_min;
	return;
	}



void OCP_QP_IPM_ARG_DEEPCOPY(struct OCP_QP_IPM_ARG *arg_s, struct OCP_QP_IPM_ARG *arg_d)
	{
	arg_d->mu0 = arg_s->mu0;
	arg_d->alpha_min = arg_s->alpha_min;
	arg_d->res_g_max = arg_s->res_g_max;
	arg_d->res_b_max = arg_s->res_b_max;
	arg_d->res_d_max = arg_s->res_d_max;
	arg_d->res_m_max = arg_s->res_m_max;
	arg_d->dual_gap_max = arg_s->dual_gap_max;
	arg_d->reg_prim = arg_s->reg_prim;
	arg_d->lam_min = arg_s->lam_min;
	arg_d->t_min = arg_s->t_min;
	arg_d->tau_min = arg_s->tau_min;
	arg_d->lam0_min = arg_s->lam0_min;
	arg_d->t0_min = arg_s->t0_min;
	arg_d->iter_max = arg_s->iter_max;
	arg_d->stat_max = arg_s->stat_max;
	arg_d->pred_corr = arg_s->pred_corr;
	arg_d->cond_pred_corr = arg_s->cond_pred_corr;
	arg_d->mehr_prob = arg_s->mehr_prob;
	arg_d->itref_pred_max = arg_s->itref_pred_max;
	arg_d->itref_corr_max = arg_s->itref_corr_max;
	arg_d->warm_start = arg_s->warm_start;
	arg_d->square_root_alg = arg_s->square_root_alg;
	arg_d->lq_fact = arg_s->lq_fact;
	arg_d->abs_form = arg_s->abs_form;
	arg_d->comp_dual_sol_eq = arg_s->comp_dual_sol_eq;
	arg_d->comp_res_exit = arg_s->comp_res_exit;
	arg_d->comp_res_pred = arg_s->comp_res_pred;
	arg_d->split_step = arg_s->split_step;
	arg_d->m_safe = arg_s->m_safe;
	arg_d->var_init_scheme = arg_s->var_init_scheme;
	arg_d->t_lam_min = arg_s->t_lam_min;
	arg_d->update_fact_exit = arg_s->update_fact_exit;
	arg_d->res_lin_red = arg_s->res_lin_red;
	arg_d->mode = arg_s->mode;
	// TODO keep updated !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	return;
	}



hpipm_size_t OCP_QP_IPM_WS_STRSIZE()
	{
	return sizeof(struct OCP_QP_IPM_WS);
	}



hpipm_size_t OCP_QP_IPM_WS_MEMSIZE(struct OCP_QP_DIM *dim, struct OCP_QP_IPM_ARG *arg)
	{

	// stat_max is at least as big as iter_max
	if(arg->iter_max > arg->stat_max)
		arg->stat_max = arg->iter_max;

	// loop index
	int ii;

	// extract ocp qp size
	int N = dim->N;
	int *nx = dim->nx;
	int *nu = dim->nu;
	int *nb = dim->nb;
	int *ng = dim->ng;
	int *ns = dim->ns;
	int *nbxe = dim->nbxe;
	int *nbue = dim->nbue;
	int *nge = dim->nge;

	// compute core qp size and max size
	int nvt = 0;
	int net = 0;
	int nct = 0;
	int niet = 0;
	int nxM = 0;
	int nuM = 0;
	int nbM = 0;
	int ngM = 0;
	int nsM = 0;
	for(ii=0; ii<N; ii++)
		{
		nvt += nx[ii]+nu[ii]+2*ns[ii];
		net += nx[ii+1];
		nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
		niet += nbxe[ii]+nbue[ii]+nge[ii];
		nxM = nx[ii]>nxM ? nx[ii] : nxM;
		nuM = nu[ii]>nuM ? nu[ii] : nuM;
		nbM = nb[ii]>nbM ? nb[ii] : nbM;
		ngM = ng[ii]>ngM ? ng[ii] : ngM;
		nsM = ns[ii]>nsM ? ns[ii] : nsM;
		}
	nvt += nx[ii]+nu[ii]+2*ns[ii];
	nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
	niet += nbxe[ii]+nbue[ii]+nge[ii];
	nxM = nx[ii]>nxM ? nx[ii] : nxM;
	nuM = nu[ii]>nuM ? nu[ii] : nuM;
	nbM = nb[ii]>nbM ? nb[ii] : nbM;
	ngM = ng[ii]>ngM ? ng[ii] : ngM;
	nsM = ns[ii]>nsM ? ns[ii] : nsM;

	hpipm_size_t size = 0;

	size += 1*sizeof(struct CORE_QP_IPM_WORKSPACE);
	size += 1*MEMSIZE_CORE_QP_IPM(nvt, net, nct);

	size += 1*sizeof(struct OCP_QP_RES_WS); // res_workspace
	size += 1*OCP_QP_RES_WS_MEMSIZE(dim); // res_workspace

	size += 2*sizeof(struct OCP_QP); // qp_step qp_itref

	size += 2*sizeof(struct OCP_QP_SOL); // sol_step sol_itref
	size += 1*OCP_QP_SOL_MEMSIZE(dim); // sol_itref

	size += 2*sizeof(struct OCP_QP_RES); // res res_itref
	size += 1*OCP_QP_RES_MEMSIZE(dim); // res_itref

	size += 10*(N+1)*sizeof(struct STRVEC); // res_g res_d res_m Gamma gamma Zs_inv sol_step(v,lam,t)  tmp_m
	size += 3*N*sizeof(struct STRVEC); // res_b Pb sol_step(pi)
	size += 5*sizeof(struct STRVEC); // tmp_nuxM 4*tmp_nbgM
	size += 1*(N+1)*sizeof(struct STRVEC); // l

	size += 1*(N+1)*sizeof(struct STRMAT); // L
	//if(!arg->square_root_alg)
	//	{
		size += 1*(N+1)*sizeof(struct STRMAT); // P
	//	}
	size += 3*sizeof(struct STRMAT); // tmp_nuxM_nuxM Ls
	//size += 5*sizeof(struct STRMAT); // tmp_nuxM_nuxM Ls reg
	if(arg->lq_fact>0)
		{
		size += 1*(N+1)*sizeof(struct STRMAT); // Lh
		}
	size += 2*sizeof(struct STRMAT); // AL
	if(arg->lq_fact>0)
		{
		size += 1*sizeof(struct STRMAT); // lq0
		}

	size += 1*SIZE_STRVEC(nuM+nxM); // tmp_nuxM
	size += 4*SIZE_STRVEC(nbM+ngM); // tmp_nbgM
	for(ii=0; ii<N; ii++) size += 1*SIZE_STRVEC(nx[ii+1]); // Pb
	for(ii=0; ii<=N; ii++) size += 1*SIZE_STRVEC(2*ns[ii]); // Zs_inv
	for(ii=0; ii<=N; ii++) size += 1*SIZE_STRVEC(nu[ii]+nx[ii]); // l

	for(ii=0; ii<=N; ii++) size += 1*SIZE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii]); // L
	//if(!arg->square_root_alg)
	//	{
		for(ii=0; ii<=N; ii++) size += 1*SIZE_STRMAT(nx[ii]+1, nx[ii]); // P
	//	}
	size += 2*SIZE_STRMAT(nuM+nxM, nuM+nxM); // tmp_nuxM_nuxM
	size += 1*SIZE_STRMAT(nxM+1, nuM); // Ls
	//size += 3*SIZE_STRMAT(nuM+nxM, nuM+nxM); // tmp_nuxM_nuxM reg
	//size += 2*SIZE_STRMAT(nxM+1, nuM); // Ls reg
	if(arg->lq_fact>0)
		{
		for(ii=0; ii<=N; ii++) size += 1*SIZE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii]); // Lh
		}
	size += 2*SIZE_STRMAT(nuM+nxM+1, nxM+ngM); // AL
	if(arg->lq_fact>0)
		{
		size += 1*SIZE_STRMAT(nuM+nxM, 2*nuM+3*nxM+ngM); // lq0
		}
	size += 1*SIZE_STRVEC(nct); // tmp_m

	if(arg->lq_fact>0)
		{
		size += 1*GELQF_WORKSIZE(nuM+nxM, 2*nuM+3*nxM+ngM); // lq_work0
		}

	int stat_m = 21;
	size += stat_m*(1+arg->stat_max)*sizeof(REAL); // stat

	//size += (nuM+nxM)*(nuM+nxM+2)*sizeof(REAL); // eig_V eig_d eig_e reg

	size += (N+1)*sizeof(int); // use_hess_fact

	size += niet*sizeof(int); // d_mask_idxe

	int nst = 0;
	for(ii=0; ii<=N; ii++)
		nst += ns[ii];
	size += nst*sizeof(int); // slack_cnt
	size += 2*(N+1)*sizeof(int); // slack_cnt_off slack_n_shared

	size += 1*64; // align once to typical cache line size
	size += 1*8; // align once to 8-byte boundary
	size = (size+63)/64*64; // make multiple of typical cache line size

	return size;

	}



void OCP_QP_IPM_WS_CREATE(struct OCP_QP_DIM *dim, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *workspace, void *mem)
	{

	// loop index
	int ii;

	// zero memory (to avoid corrupted memory like e.g. NaN)
	hpipm_size_t memsize = OCP_QP_IPM_WS_MEMSIZE(dim, arg);
	hpipm_zero_memset(memsize, mem);

	// extract ocp qp size
	int N = dim->N;
	int *nx = dim->nx;
	int *nu = dim->nu;
	int *nb = dim->nb;
	int *ng = dim->ng;
	int *ns = dim->ns;
	int *nbxe = dim->nbxe;
	int *nbue = dim->nbue;
	int *nge = dim->nge;

	// compute core qp size and max size
	int nvt = 0;
	int net = 0;
	int nct = 0;
	int niet = 0;
	int nxM = 0;
	int nuM = 0;
	int nbM = 0;
	int ngM = 0;
	int nsM = 0;
	for(ii=0; ii<N; ii++)
		{
		nvt += nx[ii]+nu[ii]+2*ns[ii];
		net += nx[ii+1];
		nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
		niet += nbxe[ii]+nbue[ii]+nge[ii];
		nxM = nx[ii]>nxM ? nx[ii] : nxM;
		nuM = nu[ii]>nuM ? nu[ii] : nuM;
		nbM = nb[ii]>nbM ? nb[ii] : nbM;
		ngM = ng[ii]>ngM ? ng[ii] : ngM;
		nsM = ns[ii]>nsM ? ns[ii] : nsM;
		}
	nvt += nx[ii]+nu[ii]+2*ns[ii];
	nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
	niet += nbxe[ii]+nbue[ii]+nge[ii];
	nxM = nx[ii]>nxM ? nx[ii] : nxM;
	nuM = nu[ii]>nuM ? nu[ii] : nuM;
	nbM = nb[ii]>nbM ? nb[ii] : nbM;
	ngM = ng[ii]>ngM ? ng[ii] : ngM;
	nsM = ns[ii]>nsM ? ns[ii] : nsM;


	// core struct
	struct CORE_QP_IPM_WORKSPACE *sr_ptr = mem;

	// core workspace
	workspace->core_workspace = sr_ptr;
	sr_ptr += 1;
	struct CORE_QP_IPM_WORKSPACE *cws = workspace->core_workspace;


	// res struct
	struct OCP_QP_RES *res_ptr = (struct OCP_QP_RES *) sr_ptr;
	workspace->res = res_ptr;
	res_ptr += 1;
	workspace->res_itref = res_ptr;
	res_ptr += 1;


	// res workspace struct
	struct OCP_QP_RES_WS *res_ws_ptr = (struct OCP_QP_RES_WS *) res_ptr;
	workspace->res_workspace = res_ws_ptr;
	res_ws_ptr += 1;


	// qp sol struct
	struct OCP_QP_SOL *qp_sol_ptr = (struct OCP_QP_SOL *) res_ws_ptr;

	workspace->sol_step = qp_sol_ptr;
	qp_sol_ptr += 1;
	workspace->sol_itref = qp_sol_ptr;
	qp_sol_ptr += 1;


	// qp struct
	struct OCP_QP *qp_ptr = (struct OCP_QP *) qp_sol_ptr;

	workspace->qp_step = qp_ptr;
	qp_ptr += 1;
	workspace->qp_itref = qp_ptr;
	qp_ptr += 1;


	// matrix struct
	struct STRMAT *sm_ptr = (struct STRMAT *) qp_ptr;

	workspace->L = sm_ptr;
	sm_ptr += N+1;
	//if(!arg->square_root_alg)
	//	{
		workspace->P = sm_ptr;
		sm_ptr += N+1;
	//	}
	workspace->tmp_nuxM_nuxM = sm_ptr;
	sm_ptr += 2;
	//sm_ptr += 3; // reg
	workspace->Ls = sm_ptr;
	sm_ptr += 1;
	//sm_ptr += 2; // reg
	if(arg->lq_fact>0)
		{
		workspace->Lh = sm_ptr;
		sm_ptr += N+1;
		}
	workspace->AL = sm_ptr;
	sm_ptr += 2;
	if(arg->lq_fact>0)
		{
		workspace->lq0 = sm_ptr;
		sm_ptr += 1;
		}


	// vector struct
	struct STRVEC *sv_ptr = (struct STRVEC *) sm_ptr;

	workspace->l = sv_ptr;
	sv_ptr += N+1;
	workspace->sol_step->ux = sv_ptr;
	sv_ptr += N+1;
	workspace->sol_step->pi = sv_ptr;
	sv_ptr += N;
	workspace->sol_step->lam = sv_ptr;
	sv_ptr += N+1;
	workspace->sol_step->t = sv_ptr;
	sv_ptr += N+1;
	workspace->res->res_g = sv_ptr;
	sv_ptr += N+1;
	workspace->res->res_b = sv_ptr;
	sv_ptr += N;
	workspace->res->res_d = sv_ptr;
	sv_ptr += N+1;
	workspace->res->res_m = sv_ptr;
	sv_ptr += N+1;
	workspace->Gamma = sv_ptr;
	sv_ptr += N+1;
	workspace->gamma = sv_ptr;
	sv_ptr += N+1;
	workspace->Pb = sv_ptr;
	sv_ptr += N;
	workspace->Zs_inv = sv_ptr;
	sv_ptr += N+1;
	workspace->tmp_nuxM = sv_ptr;
	sv_ptr += 1;
	workspace->tmp_nbgM = sv_ptr;
	sv_ptr += 4;
	workspace->tmp_m = sv_ptr;
	sv_ptr += N+1;


	// align to 8-byte boundary
	hpipm_size_t s_ptr = (hpipm_size_t) sv_ptr;
	s_ptr = (s_ptr+7)/8*8;


	// double/float stuff
	REAL *d_ptr = (REAL *) s_ptr;

	workspace->stat = d_ptr;
	int stat_m = 21;
	d_ptr += stat_m*(1+arg->stat_max);

	// reg
	//workspace->eig_V = d_ptr;
	//d_ptr += (nuM+nxM)*(nuM+nxM);
	//workspace->eig_d = d_ptr;
	//d_ptr += nuM+nxM;
	//workspace->eig_e = d_ptr;
	//d_ptr += nuM+nxM;


	// int stuff
	int *i_ptr = (int *) d_ptr;

	workspace->use_hess_fact = i_ptr;
	i_ptr += N+1;

	workspace->d_mask_idxe = i_ptr;
	i_ptr += niet;

	workspace->slack_cnt_off = i_ptr;
	i_ptr += N+1;

	workspace->slack_n_shared = i_ptr;
	i_ptr += N+1;

	workspace->slack_cnt = i_ptr;
	for(ii=0; ii<=N; ii++)
		{
		workspace->slack_cnt_off[ii] = i_ptr - workspace->slack_cnt;
		workspace->slack_n_shared[ii] = -1;
		i_ptr += ns[ii];
		}


	// align to typical cache line size
	s_ptr = (hpipm_size_t) i_ptr;
	s_ptr = (s_ptr+63)/64*64;


	// void stuf
	char *c_ptr = (char *) s_ptr;

	OCP_QP_SOL_CREATE(dim, workspace->sol_itref, c_ptr);
	c_ptr += workspace->sol_itref->memsize;

	OCP_QP_RES_CREATE(dim, workspace->res_itref, c_ptr);
	c_ptr += workspace->res_itref->memsize;

	OCP_QP_RES_WS_CREATE(dim, workspace->res_workspace, c_ptr);
	c_ptr += workspace->res_workspace->memsize;

	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii], workspace->L+ii, c_ptr);
		c_ptr += (workspace->L+ii)->memsize;
		}
	//if(!arg->square_root_alg)
	//	{
		for(ii=0; ii<=N; ii++)
			{
			CREATE_STRMAT(nx[ii]+1, nx[ii], workspace->P+ii, c_ptr);
			c_ptr += (workspace->P+ii)->memsize;
			}
	//	}
	CREATE_STRMAT(nuM+nxM, nuM+nxM, workspace->tmp_nuxM_nuxM+0, c_ptr);
	c_ptr += (workspace->tmp_nuxM_nuxM+0)->memsize;
	CREATE_STRMAT(nuM+nxM, nuM+nxM, workspace->tmp_nuxM_nuxM+1, c_ptr);
	c_ptr += (workspace->tmp_nuxM_nuxM+1)->memsize;
	//CREATE_STRMAT(nuM+nxM, nuM+nxM, workspace->tmp_nuxM_nuxM+2, c_ptr); // reg
	//c_ptr += (workspace->tmp_nuxM_nuxM+2)->memsize; // reg
	CREATE_STRMAT(nxM+1, nuM, workspace->Ls+0, c_ptr);
	c_ptr += (workspace->Ls+0)->memsize;
	//CREATE_STRMAT(nxM+1, nuM, workspace->Ls+1, c_ptr); // reg
	//c_ptr += (workspace->Ls+1)->memsize; // reg

	if(arg->lq_fact>0)
		{
		for(ii=0; ii<=N; ii++)
			{
			CREATE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii], workspace->Lh+ii, c_ptr);
			c_ptr += (workspace->Lh+ii)->memsize;
			}
		}

	CREATE_STRMAT(nuM+nxM+1, nxM+ngM, workspace->AL+0, c_ptr);
	c_ptr += (workspace->AL+0)->memsize;

	CREATE_STRMAT(nuM+nxM+1, nxM+ngM, workspace->AL+1, c_ptr);
	c_ptr += (workspace->AL+1)->memsize;

	if(arg->lq_fact>0)
		{
		CREATE_STRMAT(nuM+nxM, 2*nuM+3*nxM+ngM, workspace->lq0, c_ptr);
		c_ptr += (workspace->lq0)->memsize;
		}

	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(nu[ii]+nx[ii], workspace->l+ii, c_ptr);
		c_ptr += (workspace->l+ii)->memsize;
		}

	for(ii=0; ii<N; ii++)
		{
		CREATE_STRVEC(nx[ii+1], workspace->Pb+ii, c_ptr);
		c_ptr += (workspace->Pb+ii)->memsize;
		}

	for(ii=0; ii<N+1; ii++)
		{
		CREATE_STRVEC(2*ns[ii], workspace->Zs_inv+ii, c_ptr);
		c_ptr += (workspace->Zs_inv+ii)->memsize;
		}

	CREATE_STRVEC(nuM+nxM, workspace->tmp_nuxM, c_ptr);
	c_ptr += workspace->tmp_nuxM->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+0, c_ptr);
	c_ptr += (workspace->tmp_nbgM+0)->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+1, c_ptr);
	c_ptr += (workspace->tmp_nbgM+1)->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+2, c_ptr);
	c_ptr += (workspace->tmp_nbgM+2)->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+3, c_ptr);
	c_ptr += (workspace->tmp_nbgM+3)->memsize;

	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->tmp_m+ii, c_ptr);
		c_ptr += (2*nb[ii]+2*ng[ii]+2*ns[ii])*sizeof(REAL);
		}

	CREATE_CORE_QP_IPM(nvt, net, nct, cws, c_ptr);
	c_ptr += workspace->core_workspace->memsize;

	if(arg->lq_fact>0)
		{
		workspace->lq_work0 = c_ptr;
		c_ptr += GELQF_WORKSIZE(nuM+nxM, 2*nuM+3*nxM+ngM);
		}


	// alias members of workspace and core_workspace
	//
	c_ptr = (char *) cws->dv;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(nu[ii]+nx[ii]+2*ns[ii], workspace->sol_step->ux+ii, c_ptr);
		c_ptr += (nu[ii]+nx[ii])*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->dpi;
	for(ii=0; ii<N; ii++)
		{
		CREATE_STRVEC(nx[ii+1], workspace->sol_step->pi+ii, c_ptr);
		c_ptr += (nx[ii+1])*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->dlam;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->sol_step->lam+ii, c_ptr);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->dt;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->sol_step->t+ii, c_ptr);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->res_g;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(nu[ii]+nx[ii]+2*ns[ii], workspace->res->res_g+ii, c_ptr);
		c_ptr += (nu[ii]+nx[ii])*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->res_b;
	for(ii=0; ii<N; ii++)
		{
		CREATE_STRVEC(nx[ii+1], workspace->res->res_b+ii, c_ptr);
		c_ptr += (nx[ii+1])*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->res_d;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->res->res_d+ii, c_ptr);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->res_m;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->res->res_m+ii, c_ptr);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->Gamma;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->Gamma+ii, c_ptr);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->gamma;
	for(ii=0; ii<=N; ii++)
		{
		CREATE_STRVEC(2*nb[ii]+2*ng[ii]+2*ns[ii], workspace->gamma+ii, c_ptr);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += nb[ii]*sizeof(REAL);
		c_ptr += ng[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}


	workspace->res->dim = dim;

	workspace->stat_max = arg->stat_max;
	workspace->stat_m = stat_m;

	// initialize flags
	for(ii=0; ii<=N; ii++)
		workspace->use_hess_fact[ii] = 0;
	workspace->use_Pb = 0;
	workspace->valid_ric_vec = 0;

	workspace->preg_last = 0.0;
	workspace->npd_hess = 0;
	workspace->last_lq_fact = 0;

	// cache stuff
	workspace->dim = dim;
	//workspace->square_root_alg = arg->square_root_alg; // XXX don't needed any more since ws won't depend on it
	workspace->lq_fact = arg->lq_fact;

	workspace->npd_reg_hess = 0;

	workspace->memsize = memsize; //OCP_QP_IPM_WS_MEMSIZE(dim, arg);


#if defined(RUNTIME_CHECKS)
	if(c_ptr > ((char *) mem) + workspace->memsize)
		{
#ifdef EXT_DEP
		printf("\nCreate_ocp_qp_ipm: outside memory bounds!\n\n");
#endif
		exit(1);
		}
#endif

	return;

	}


void OCP_QP_IPM_GET(char *field, struct OCP_QP_IPM_WS *ws, void *value)
	{
	if(hpipm_strcmp(field, "status"))
		{
		OCP_QP_IPM_GET_STATUS(ws, value);
		}
	else if(hpipm_strcmp(field, "iter"))
		{
		OCP_QP_IPM_GET_ITER(ws, value);
		}
	else if(hpipm_strcmp(field, "max_res_stat"))
		{
		OCP_QP_IPM_GET_MAX_RES_STAT(ws, value);
		}
	else if(hpipm_strcmp(field, "max_res_eq"))
		{
		OCP_QP_IPM_GET_MAX_RES_EQ(ws, value);
		}
	else if(hpipm_strcmp(field, "max_res_ineq"))
		{
		OCP_QP_IPM_GET_MAX_RES_INEQ(ws, value);
		}
	else if(hpipm_strcmp(field, "max_res_comp"))
		{
		OCP_QP_IPM_GET_MAX_RES_COMP(ws, value);
		}
	else if(hpipm_strcmp(field, "dual_gap"))
		{
		OCP_QP_IPM_GET_DUAL_GAP(ws, value);
		}
	else if(hpipm_strcmp(field, "obj"))
		{
		OCP_QP_IPM_GET_OBJ(ws, value);
		}
	else if(hpipm_strcmp(field, "tau_iter"))
		{
		OCP_QP_IPM_GET_TAU_ITER(ws, value);
		}
	else if(hpipm_strcmp(field, "stat"))
		{
		OCP_QP_IPM_GET_STAT(ws, value);
		}
	else if(hpipm_strcmp(field, "stat_m"))
		{
		OCP_QP_IPM_GET_STAT_M(ws, value);
		}
	else 
		{
#ifdef EXT_DEP
		printf("error: OCP_QP_IPM_GET: wrong field %s\n", field);
#endif
		exit(1);
		}
	return;
	}



void OCP_QP_IPM_GET_STATUS(struct OCP_QP_IPM_WS *ws, int *status)
	{
	*status = ws->status;
	return;
	}



void OCP_QP_IPM_GET_ITER(struct OCP_QP_IPM_WS *ws, int *iter)
	{
	*iter = ws->iter;
	return;
	}



void OCP_QP_IPM_GET_MAX_RES_STAT(struct OCP_QP_IPM_WS *ws, REAL *res_stat)
	{
	*res_stat = ws->res->res_max[0];
	return;
	}



void OCP_QP_IPM_GET_MAX_RES_EQ(struct OCP_QP_IPM_WS *ws, REAL *res_eq)
	{
	*res_eq = ws->res->res_max[1];
	return;
	}



void OCP_QP_IPM_GET_MAX_RES_INEQ(struct OCP_QP_IPM_WS *ws, REAL *res_ineq)
	{
	*res_ineq = ws->res->res_max[2];
	return;
	}



void OCP_QP_IPM_GET_MAX_RES_COMP(struct OCP_QP_IPM_WS *ws, REAL *res_comp)
	{
	*res_comp = ws->res->res_max[3];
	return;
	}



void OCP_QP_IPM_GET_DUAL_GAP(struct OCP_QP_IPM_WS *ws, REAL *dual_gap)
	{
	*dual_gap = ws->res->dual_gap;
	return;
	}



void OCP_QP_IPM_GET_OBJ(struct OCP_QP_IPM_WS *ws, REAL *obj)
	{
	*obj = ws->res->obj;
	return;
	}



void OCP_QP_IPM_GET_TAU_ITER(struct OCP_QP_IPM_WS *ws, REAL *tau_iter)
	{
	*tau_iter = ws->core_workspace->tau_iter;
	return;
	}



void OCP_QP_IPM_GET_STAT(struct OCP_QP_IPM_WS *ws, REAL **stat)
	{
	*stat = ws->stat;
	}



void OCP_QP_IPM_GET_STAT_M(struct OCP_QP_IPM_WS *ws, int *stat_m)
	{
	*stat_m = ws->stat_m;
	}



void OCP_QP_IPM_GET_RIC_LR(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *Lr)
	{
	int *nu = ws->dim->nu;

	int nu0 = nu[stage];

	UNPACK_MAT(nu0, nu0, ws->L+stage, 0, 0, Lr, nu0);
	}



void OCP_QP_IPM_GET_RIC_LS(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *Ls)
	{
	int *nu = ws->dim->nu;
	int *nx = ws->dim->nx;

	int nu0 = nu[stage];
	int nx0 = nx[stage];

	UNPACK_MAT(nx0, nu0, ws->L+stage, nu0, 0, Ls, nx0);
	}



void OCP_QP_IPM_GET_RIC_P(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *P)
	{
	int *nu = ws->dim->nu;
	int *nx = ws->dim->nx;

	int nu0 = nu[stage];
	int nx0 = nx[stage];

	if(ws->last_square_root_alg==1 | stage==0)
		{
		GESE(nx0, nx0, 0.0, ws->tmp_nuxM_nuxM+0, 0, 0);
		TRCP_L(nx0, ws->L+stage, nu0, nu0, ws->tmp_nuxM_nuxM+0, 0, 0);
		SYRK_LN(nx0, nx0, 1.0, ws->tmp_nuxM_nuxM+0, 0, 0, ws->tmp_nuxM_nuxM+0, 0, 0, 0.0, ws->tmp_nuxM_nuxM+1, 0, 0, ws->tmp_nuxM_nuxM+1, 0, 0); // TODO lauum
		TRTR_L(nx0, ws->tmp_nuxM_nuxM+1, 0, 0, ws->tmp_nuxM_nuxM+1, 0, 0);
		UNPACK_MAT(nx0, nx0, ws->tmp_nuxM_nuxM+1, 0, 0, P, nx0);
		}
	else
		{
		UNPACK_MAT(nx0, nx0, ws->P+stage, 0, 0, P, nx0);
		}
	}



//
void OCP_QP_IPM_GET_RIC_LR_VEC(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *lr)
	{
	int *nu = ws->dim->nu;
	int *nx = ws->dim->nx;

	int nu0 = nu[stage];
	int nx0 = nx[stage];

	if(ws->valid_ric_vec==0)
		{
		int ii;

		struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

		// arg to core workspace
		cws->lam_min = arg->lam_min;
		cws->t_min = arg->t_min;
		cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
		cws->t_lam_min = arg->t_lam_min;

		// alias qp vectors into qp_sol
		cws->v = ws->sol_itref->ux->pa;
		cws->pi = ws->sol_itref->pi->pa;
		cws->lam = ws->sol_itref->lam->pa;
		cws->t = ws->sol_itref->t->pa;

		// load sol from bkp
		for(ii=0; ii<cws->nv; ii++)
			cws->v[ii] = cws->v_bkp[ii];
		for(ii=0; ii<cws->ne; ii++)
			cws->pi[ii] = cws->pi_bkp[ii];
		for(ii=0; ii<cws->nc; ii++)
			cws->lam[ii] = cws->lam_bkp[ii];
		for(ii=0; ii<cws->nc; ii++)
			cws->t[ii] = cws->t_bkp[ii];

		ws->use_Pb = 0;
		OCP_QP_SOLVE_KKT_STEP(qp, ws->sol_itref, arg, ws);

		ws->valid_ric_vec = 1;
		}

//	UNPACK_MAT(1, nu0, ws->L+stage, nu0+nx0, 0, lr, 1);
	UNPACK_VEC(nu0, ws->l+stage, 0, lr, 1);
	}



//
void OCP_QP_IPM_GET_RIC_P_VEC(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *p)
	{
	int *nu = ws->dim->nu;
	int *nx = ws->dim->nx;

	int nu0 = nu[stage];
	int nx0 = nx[stage];

	if(ws->valid_ric_vec==0)
		{
		int ii;

		struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

		// arg to core workspace
		cws->lam_min = arg->lam_min;
		cws->t_min = arg->t_min;
		cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
		cws->t_lam_min = arg->t_lam_min;

		// alias qp vectors into qp_sol
		cws->v = ws->sol_itref->ux->pa;
		cws->pi = ws->sol_itref->pi->pa;
		cws->lam = ws->sol_itref->lam->pa;
		cws->t = ws->sol_itref->t->pa;

		// load sol from bkp
		for(ii=0; ii<cws->nv; ii++)
			cws->v[ii] = cws->v_bkp[ii];
		for(ii=0; ii<cws->ne; ii++)
			cws->pi[ii] = cws->pi_bkp[ii];
		for(ii=0; ii<cws->nc; ii++)
			cws->lam[ii] = cws->lam_bkp[ii];
		for(ii=0; ii<cws->nc; ii++)
			cws->t[ii] = cws->t_bkp[ii];

		ws->use_Pb = 0;
		OCP_QP_SOLVE_KKT_STEP(qp, ws->sol_itref, arg, ws);

		ws->valid_ric_vec = 1;
		}

//	if(ws->square_root_alg)
	if(ws->valid_ric_p==0 | stage==0)
		{
//		ROWEX(nx0, 1.0, ws->L+stage, nu0+nx0, nu0, ws->tmp_nuxM, 0);
//		TRMV_LNN(nx0, ws->L+stage, nu0, nu0, ws->tmp_nuxM, 0, ws->tmp_nuxM, 0);
		TRMV_LNN(nx0, ws->L+stage, nu0, nu0, ws->l+stage, nu0, ws->tmp_nuxM, 0);
		UNPACK_VEC(nx0, ws->tmp_nuxM, 0, p, 1);
		}
	else
		{
//		UNPACK_MAT(1, nx0, ws->P+stage, nx0, 0, p, 1);
		UNPACK_VEC(nx0, ws->l+stage, nu0, p, 1);
		}
	}



void OCP_QP_IPM_GET_RIC_K(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *K)
	{
	int *nu = ws->dim->nu;
	int *nx = ws->dim->nx;

	int nu0 = nu[stage];
	int nx0 = nx[stage];

	// XXX when implemented in HP, better copy-to-align first
	TRSM_RLNN(nx0, nu0, -1.0, ws->L+stage, 0, 0, ws->L+stage, nu0, 0, ws->Ls, 0, 0);
	
	UNPACK_TRAN_MAT(nx0, nu0, ws->Ls, 0, 0, K, nu0);

	return;
	}



void OCP_QP_IPM_GET_RIC_K_VEC(struct OCP_QP *qp, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws, int stage, REAL *k)
	{
	int *nu = ws->dim->nu;
	int *nx = ws->dim->nx;

	int nu0 = nu[stage];
	int nx0 = nx[stage];

	if(ws->valid_ric_vec==0)
		{
		int ii;

		struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

		// arg to core workspace
		cws->lam_min = arg->lam_min;
		cws->t_min = arg->t_min;
		cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
		cws->t_lam_min = arg->t_lam_min;

		// alias qp vectors into qp_sol
		cws->v = ws->sol_itref->ux->pa;
		cws->pi = ws->sol_itref->pi->pa;
		cws->lam = ws->sol_itref->lam->pa;
		cws->t = ws->sol_itref->t->pa;

		// load sol from bkp
		for(ii=0; ii<cws->nv; ii++)
			cws->v[ii] = cws->v_bkp[ii];
		for(ii=0; ii<cws->ne; ii++)
			cws->pi[ii] = cws->pi_bkp[ii];
		for(ii=0; ii<cws->nc; ii++)
			cws->lam[ii] = cws->lam_bkp[ii];
		for(ii=0; ii<cws->nc; ii++)
			cws->t[ii] = cws->t_bkp[ii];

		ws->use_Pb = 0;
		OCP_QP_SOLVE_KKT_STEP(qp, ws->sol_itref, arg, ws);

		ws->valid_ric_vec = 1;
		}

	TRSV_LTN(nu0, ws->L+stage, 0, 0, ws->l+stage, 0, ws->tmp_nuxM, 0);
	VECSC(nu0, -1.0, ws->tmp_nuxM, 0);
	UNPACK_VEC(nu0, ws->tmp_nuxM, 0, k, 1);

	return;
	}



// with warm_start==2 also init dual variables
void OCP_QP_INIT_VAR(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

//	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;
	
	// loop index
	int ii, jj;

	//
	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	REAL mu0 = arg->mu0;

	//
	REAL *ux, *s, *pi, *d_lb, *d_ub, *d_lg, *d_ug, *d_ls, *d_us, *lam_lb, *lam_ub, *lam_lg, *lam_ug, *lam_ls, *lam_us, *t_lb, *t_ub, *t_lg, *t_ug, *t_ls, *t_us, *d_lb_mask, *d_ub_mask, *d_lg_mask, *d_ug_mask, *d_ls_mask, *d_us_mask;
	int *idxb, *idxs_rev;
	int idx;

	REAL thr0 = 1e-1;

	// hot start: keep initial solution as it is
	if(arg->warm_start>=3)
		{
		REAL lam0_min = arg->lam0_min;
		REAL t0_min = arg->t0_min;
		for(ii=0; ii<=N; ii++)
			{
			lam_lb = qp_sol->lam[ii].pa+0;
			t_lb = qp_sol->t[ii].pa+0;
			for(jj=0; jj<2*nb[ii]+2*ng[ii]+2*ns[ii]; jj++)
				{
				if(lam_lb[jj]<lam0_min)
					lam_lb[jj] = lam0_min;
				if(t_lb[jj]<t0_min)
					t_lb[jj] = t0_min;
				}
			}
		return;
		}

	// primal and dual variables
	if(arg->warm_start==2)
		{
		// TODO lam and t on relaxed central path instead of clipping
		for(ii=0; ii<=N; ii++)
			{
			lam_lb = qp_sol->lam[ii].pa+0;
			t_lb = qp_sol->t[ii].pa+0;
			for(jj=0; jj<2*nb[ii]+2*ng[ii]+2*ns[ii]; jj++)
				{
				if(lam_lb[jj]<thr0)
					lam_lb[jj] = thr0;
				if(t_lb[jj]<thr0)
					t_lb[jj] = thr0;
				}
			}
		return;
		}

	// ux
	if(arg->warm_start==0)
		{
		// cold start
		for(ii=0; ii<=N; ii++)
			{
			ux = qp_sol->ux[ii].pa;
			for(jj=0; jj<nu[ii]+nx[ii]+2*ns[ii]; jj++)
				{
				ux[jj] = 0.0;
				}
			}
		}
//	else
//		{
//
//		// warm start (keep u and x in solution)
//		for(ii=0; ii<=N; ii++)
//			{
//			ux = qp_sol->ux[ii].pa;
//			for(jj=nu[ii]+nx[ii]; jj<nu[ii]+nx[ii]+2*ns[ii]; jj++)
//				{
//				ux[jj] = 0.0;
//				}
//			}
//
//		}
	
	// pi
	for(ii=0; ii<N; ii++)
		{
		pi = qp_sol->pi[ii].pa;
		for(jj=0; jj<nx[ii+1]; jj++)
			{
			pi[jj] = 0.0;
			}
		}

	if(arg->t0_init==0) // sqrt(mu0)
		{
		REAL sqmu0 = sqrt(mu0);
		for(ii=0; ii<=N; ii++)
			{
			lam_lb = qp_sol->lam[ii].pa+0;
			t_lb = qp_sol->t[ii].pa+0;
			for(jj=0; jj<2*nb[ii]+2*ng[ii]+2*ns[ii]; jj++)
				{
				lam_lb[jj] = sqmu0;
				t_lb[jj] = sqmu0;
				}
			}
		}
	else if(arg->t0_init==1) // 1.0
		{
		for(ii=0; ii<=N; ii++)
			{
			lam_lb = qp_sol->lam[ii].pa+0;
			t_lb = qp_sol->t[ii].pa+0;
			for(jj=0; jj<2*nb[ii]+2*ng[ii]+2*ns[ii]; jj++)
				{
				lam_lb[jj] = mu0;
				t_lb[jj] = 1.0;
				}
			}
		}
	else if(arg->t0_init==3) // sqrt(sqrt(mu0))
		{
		REAL sqmu0 = sqrt(mu0);
		REAL ssqmu0 = sqrt(sqmu0);
		for(ii=0; ii<=N; ii++)
			{
			lam_lb = qp_sol->lam[ii].pa+0;
			t_lb = qp_sol->t[ii].pa+0;
			for(jj=0; jj<2*nb[ii]+2*ng[ii]+2*ns[ii]; jj++)
				{
				lam_lb[jj] = ssqmu0*ssqmu0*ssqmu0;
				t_lb[jj] = ssqmu0;
				}
			}
		}
	else // 2: heuristic for primal feasibility
		{

		if(arg->var_init_scheme==0) // safest scheme, no tailored init for soft constr
			{

			// box constraints
			for(ii=0; ii<=N; ii++)
				{
				ux = qp_sol->ux[ii].pa;
				d_lb = qp->d[ii].pa+0;
				d_ub = qp->d[ii].pa+nb[ii]+ng[ii];
				d_lb_mask = qp->d_mask[ii].pa+0;
				d_ub_mask = qp->d_mask[ii].pa+nb[ii]+ng[ii];
				lam_lb = qp_sol->lam[ii].pa+0;
				lam_ub = qp_sol->lam[ii].pa+nb[ii]+ng[ii];
				t_lb = qp_sol->t[ii].pa+0;
				t_ub = qp_sol->t[ii].pa+nb[ii]+ng[ii];
				idxb = qp->idxb[ii];
				for(jj=0; jj<nb[ii]; jj++)
					{
					REAL d_lb0 = d_lb[jj];
					REAL d_ub0 = d_ub[jj];
					if(d_lb_mask[jj]==0.0)
						{
						d_lb0 = ux[idxb[jj]] - 1.0;
						}
					if(d_ub_mask[jj]==0.0)
						{
						d_ub0 = - ux[idxb[jj]] - 1.0;
						}
					t_lb[jj] = - d_lb0 + ux[idxb[jj]];
					t_ub[jj] = - d_ub0 - ux[idxb[jj]];
					if(t_lb[jj]<thr0)
						{
						if(t_ub[jj]<thr0)
							{
							ux[idxb[jj]] = 0.5*(d_lb0 - d_ub0);
							t_lb[jj] = thr0;
							t_ub[jj] = thr0;
							}
						else
							{
							t_lb[jj] = thr0;
							ux[idxb[jj]] = d_lb0 + thr0;
							}
						}
					else if(t_ub[jj]<thr0)
						{
						t_ub[jj] = thr0;
						ux[idxb[jj]] = - d_ub0 - thr0;
						}
					lam_lb[jj] = mu0/t_lb[jj];
					lam_ub[jj] = mu0/t_ub[jj];
					}
		//		blasfeo_print_tran_dvec(nb[ii], qp->d+ii, 0);
		//		blasfeo_print_tran_dvec(nb[ii], qp->d+ii, nb[ii]+ng[ii]);
		//		blasfeo_print_tran_dvec(nu[ii]+nx[ii], qp_sol->ux+ii, 0);
		//		blasfeo_print_tran_dvec(nb[ii], qp_sol->t+ii, 0);
		//		blasfeo_print_tran_dvec(nb[ii], qp_sol->t+ii, nb[ii]+ng[ii]);
		//		exit(1);
				}

			// general constraints
			for(ii=0; ii<=N; ii++)
				{
				t_lg = qp_sol->t[ii].pa+nb[ii];
				t_ug = qp_sol->t[ii].pa+2*nb[ii]+ng[ii];
				lam_lg = qp_sol->lam[ii].pa+nb[ii];
				lam_ug = qp_sol->lam[ii].pa+2*nb[ii]+ng[ii];
				d_lg = qp->d[ii].pa+nb[ii];
				d_ug = qp->d[ii].pa+2*nb[ii]+ng[ii];
				d_lg_mask = qp->d_mask[ii].pa+nb[ii];
				d_ug_mask = qp->d_mask[ii].pa+2*nb[ii]+ng[ii];
				ux = qp_sol->ux[ii].pa;
				GEMV_T(nu[ii]+nx[ii], ng[ii], 1.0, qp->DCt+ii, 0, 0, qp_sol->ux+ii, 0, 0.0, qp_sol->t+ii, nb[ii], qp_sol->t+ii, nb[ii]);
				for(jj=0; jj<ng[ii]; jj++)
					{
					t_ug[jj] = - t_lg[jj];
					if(d_lg_mask[jj]!=0.0)
						t_lg[jj] -= d_lg[jj];
					if(d_ug_mask[jj]!=0.0)
						t_ug[jj] -= d_ug[jj];
		//			t_lg[jj] = fmax(thr0, t_lg[jj]);
		//			t_ug[jj] = fmax(thr0, t_ug[jj]);
					t_lg[jj] = thr0>t_lg[jj] ? thr0 : t_lg[jj];
					t_ug[jj] = thr0>t_ug[jj] ? thr0 : t_ug[jj];
					lam_lg[jj] = mu0/t_lg[jj];
					lam_ug[jj] = mu0/t_ug[jj];
					}
				//blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, nb[ii]);
				//d_print_mat(1, ng[ii], d_lg, 1);
				//d_print_mat(1, ng[ii], d_ug, 1);
				//exit(1);
				}

			// soft constraints
			//thr0 = 10.0;
			// TODO !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
			for(ii=0; ii<=N; ii++)
				{
				lam_ls = qp_sol->lam[ii].pa+2*nb[ii]+2*ng[ii];
				lam_us = qp_sol->lam[ii].pa+2*nb[ii]+2*ng[ii]+ns[ii];
				t_ls = qp_sol->t[ii].pa+2*nb[ii]+2*ng[ii];
				t_us = qp_sol->t[ii].pa+2*nb[ii]+2*ng[ii]+ns[ii];
				d_ls = qp->d[ii].pa+2*nb[ii]+2*ng[ii];
				d_us = qp->d[ii].pa+2*nb[ii]+2*ng[ii]+ns[ii];
				d_ls_mask = qp->d_mask[ii].pa+2*nb[ii]+2*ng[ii];
				d_us_mask = qp->d_mask[ii].pa+2*nb[ii]+2*ng[ii]+ns[ii];
				s = qp_sol->ux[ii].pa+nu[ii]+nx[ii];
				for(jj=0; jj<ns[ii]; jj++)
					{
					REAL d_ls0 = d_ls[jj];
					REAL d_us0 = d_us[jj];
					if(d_ls_mask[jj]==0.0)
						{
						d_ls0 = s[jj] - 1.0;
						}
					if(d_us_mask[jj]==0.0)
						{
						d_us0 = s[ns[ii]+jj] - 1.0;
						}
					t_ls[jj] = - d_ls0 + s[jj];
					t_us[jj] = - d_us0 - s[ns[ii]+jj];
					if(t_ls[jj]<thr0)
						{
						t_ls[jj] = thr0;
						s[jj] = d_ls0 + thr0;
						}
					if(t_us[jj]<thr0)
						{
						t_us[jj] = thr0;
						s[ns[ii]+jj] = d_us0 + thr0;
						}
					//t_ls[jj] = 1.0; // thr0;
					//t_us[jj] = 1.0; // thr0;
					t_ls[jj] = sqrt(mu0); // thr0;
					t_us[jj] = sqrt(mu0); // thr0;
					lam_ls[jj] = mu0/t_ls[jj];
					lam_us[jj] = mu0/t_us[jj];
					}
				}
		
			}
		else // alternative scheme for soft constr
			{

			// TODO mask !!!!!!!!!

			for(ii=0; ii<=N; ii++)
				{

		//		printf("\nii = %d\n", ii);

				ux = qp_sol->ux[ii].pa;
				s = qp_sol->ux[ii].pa+nu[ii]+nx[ii];
				d_lb = qp->d[ii].pa+0;
				d_ub = qp->d[ii].pa+nb[ii]+ng[ii];
				d_lg = qp->d[ii].pa+nb[ii];
				d_ug = qp->d[ii].pa+2*nb[ii]+ng[ii];
				d_ls = qp->d[ii].pa+2*nb[ii]+2*ng[ii];
				lam_lb = qp_sol->lam[ii].pa+0;
				lam_ub = qp_sol->lam[ii].pa+nb[ii]+ng[ii];
				lam_lg = qp_sol->lam[ii].pa+nb[ii];
				lam_ug = qp_sol->lam[ii].pa+2*nb[ii]+ng[ii];
				lam_ls = qp_sol->lam[ii].pa+2*nb[ii]+2*ng[ii];
				t_lb = qp_sol->t[ii].pa+0;
				t_ub = qp_sol->t[ii].pa+nb[ii]+ng[ii];
				t_lg = qp_sol->t[ii].pa+nb[ii];
				t_ug = qp_sol->t[ii].pa+2*nb[ii]+ng[ii];
				t_ls = qp_sol->t[ii].pa+2*nb[ii]+2*ng[ii];
				idxb = qp->idxb[ii];
				idxs_rev = qp->idxs_rev[ii];

				// lower bound on slacks
				AXPY(2*ns[ii], -1.0, qp->d+ii, 2*nb[ii]+2*ng[ii], qp_sol->ux+ii, nu[ii]+nx[ii], qp_sol->t+ii, 2*nb[ii]+2*ng[ii]);
				for(jj=0; jj<2*ns[ii]; jj++)
					{
	#if 1
					if(t_ls[jj]<thr0)
						{
						t_ls[jj] = thr0; //1.0;
						s[jj] = d_ls[jj] + t_ls[jj];
						}
	#else
					t_ls[jj] = 1.0;
		//			t_ls[jj] = sqrt(mu0);
	#endif
					}
		//		blasfeo_print_tran_dvec(2*ns[ii], qp_sol->ux+ii, nu[ii]+nx[ii]);
		//		blasfeo_print_tran_dvec(2*ns[ii], qp_sol->t+ii, 2*nb[ii]+2*ng[ii]);

				// upper and lower bounds on inputs and states
				VECEX_SP(nb[ii], 1.0, qp->idxb[ii], qp_sol->ux+ii, 0, qp_sol->t+ii, 0);
				VECCPSC(nb[ii], -1.0, qp_sol->t+ii, 0, qp_sol->t+ii, nb[ii]+ng[ii]);
				for(jj=0; jj<nb[ii]; jj++)
					{
					idx = idxs_rev[jj];
					if(idx!=-1)
						{
						// softed bound
						t_lb[jj] += s[idx];
						t_ub[jj] += s[ns[ii]+idx];
						}
					}
				AXPY(nb[ii], -1.0, qp->d+ii, 0, qp_sol->t+ii, 0, qp_sol->t+ii, 0);
				AXPY(nb[ii], -1.0, qp->d+ii, nb[ii]+ng[ii], qp_sol->t+ii, nb[ii]+ng[ii], qp_sol->t+ii, nb[ii]+ng[ii]);
		//		blasfeo_print_tran_dvec(nb[ii], qp_sol->t+ii, 0);
		//		blasfeo_print_tran_dvec(nb[ii], qp_sol->t+ii, nb[ii]+ng[ii]);
				for(jj=0; jj<nb[ii]; jj++)
					{
	#if 1
					if(t_lb[jj]<thr0)
						{
						if(t_ub[jj]<thr0)
							{
		//					ux[idxb[jj]] = 0.5*(d_lb[jj] + d_ub[jj]);
							ux[idxb[jj]] = 0.5*(d_lb[jj] - d_ub[jj]);
							t_lb[jj] = thr0;
							t_ub[jj] = thr0;
							}
						else
							{
							t_lb[jj] = thr0;
							ux[idxb[jj]] = d_lb[jj] + thr0;
							}
						}
					else if(t_ub[jj]<thr0)
						{
						t_ub[jj] = thr0;
						ux[idxb[jj]] = - d_ub[jj] - thr0;
						}
	#else
					t_lb[jj] = 1.0;
					t_ub[jj] = 1.0;
	#endif
					}
		//		blasfeo_print_tran_dvec(nu[ii]+nx[ii], qp_sol->ux+ii, 0);
		//		blasfeo_print_tran_dvec(nb[ii], qp_sol->t+ii, 0);
		//		blasfeo_print_tran_dvec(nb[ii], qp_sol->t+ii, nb[ii]+ng[ii]);

				// upper and lower general constaints
				GEMV_T(nu[ii]+nx[ii], ng[ii], 1.0, qp->DCt+ii, 0, 0, qp_sol->ux+ii, 0, 0.0, qp_sol->t+ii, nb[ii], qp_sol->t+ii, nb[ii]);
				VECCPSC(ng[ii], -1.0, qp_sol->t+ii, nb[ii], qp_sol->t+ii, 2*nb[ii]+ng[ii]);
		//		blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, nb[ii]);
		//		blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, 2*nb[ii]+ng[ii]);
				for(jj=0; jj<ng[ii]; jj++)
					{
					idx = idxs_rev[nb[ii]+jj];
					if(idx!=-1)
						{
						// softed general constraint
						t_lb[nb[ii]+jj] += s[idx];
						t_ub[nb[ii]+jj] += s[ns[ii]+idx];
						}
					}
		//		blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, nb[ii]);
		//		blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, 2*nb[ii]+ng[ii]);
				AXPY(ng[ii], -1.0, qp->d+ii, nb[ii], qp_sol->t+ii, nb[ii], qp_sol->t+ii, nb[ii]);
				AXPY(ng[ii], -1.0, qp->d+ii, 2*nb[ii]+ng[ii], qp_sol->t+ii, 2*nb[ii]+ng[ii], qp_sol->t+ii, 2*nb[ii]+ng[ii]);
				for(jj=0; jj<ng[ii]; jj++)
					{
	#if 1
					t_lg[jj] = thr0>t_lg[jj] ? thr0 : t_lg[jj];
					t_ug[jj] = thr0>t_ug[jj] ? thr0 : t_ug[jj];
	#else
					t_lg[jj] = 1.0;
					t_ug[jj] = 1.0;
	#endif
					}
		//		blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, nb[ii]);
		//		blasfeo_print_tran_dvec(ng[ii], qp_sol->t+ii, 2*nb[ii]+ng[ii]);

				// multipliers
				for(jj=0; jj<2*nb[ii]+2*ng[ii]+2*ns[ii]; jj++)
					lam_lb[jj] = mu0/t_lb[jj];

				}

			}

		}

	//d_ocp_qp_sol_print(qp_sol->dim, qp_sol);
	//exit(1);

	return;

	}



void OCP_QP_IPM_ABS_STEP(int kk, struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{
	
	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	int ii;

	REAL tmp;
	REAL mu_aff0; //, mu;

	REAL *stat = ws->stat;
	int stat_m = ws->stat_m;

	// update rhs m for abs ipm form
	//VECSC(cws->nc, -1.0, ws->tmp_m, 0);
	AXPBY(cws->nc, -1.0, ws->res->res_m, 0, -2.0, qp->m, 0, ws->res->res_m, 0);

	BACKUP_RES_M(cws);

	// tau_min as barrier parameter for affine step
	COMPUTE_TAU_MIN_QP(cws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
		}

	// fact solve
//d_ocp_qp_print(ws->qp_step->dim, ws->qp_step);
//exit(1);
	OCP_QP_FACT_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
//blasfeo_print_tran_dvec(cws->nv, ws->sol_step->ux, 0);
//d_ocp_qp_sol_print(ws->qp_step->dim, ws->sol_step);
//exit(1);

	// compute step
	AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
	AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
	AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
	AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		//for(ii=0; ii<=N; ii++)
		//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
		VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
		VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
		}

	if(kk+1<ws->stat_max)
		stat[stat_m*(kk+1)+20] = ws->npd_reg_hess;

	// alpha
	COMPUTE_ALPHA_QP(cws);
	if(kk+1<ws->stat_max)
		{
		stat[stat_m*(kk+1)+0] = cws->alpha_prim;
		stat[stat_m*(kk+1)+1] = cws->alpha_dual;
		}

	// Mehrotra's predictor-corrector
	if(arg->pred_corr==1)
		{
		// mu_aff
		COMPUTE_MU_AFF_QP(cws);
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+2] = cws->mu_aff;

		tmp = cws->mu_aff/cws->mu;
		cws->sigma = tmp*tmp*tmp;
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+3] = cws->sigma;

		// Mehrotra probing
		if(arg->mehr_prob==2 || (arg->mehr_prob==1 && ws->npd_reg_hess) )
			{

			// centering direction
			COMPUTE_CENTERING_QP(cws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
				}

			// solve kkt
			OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
			// compute step
			AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
			AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
			AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+4] = cws->alpha_prim;
				stat[stat_m*(kk+1)+5] = cws->alpha_dual;
				}

			}
		else
			{

			COMPUTE_CENTERING_CORRECTION_QP(cws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
				}

			// fact and solve kkt
			ws->use_Pb = 1;
			OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);

			// compute step
			AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
			AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
			AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+4] = cws->alpha_prim;
				stat[stat_m*(kk+1)+5] = cws->alpha_dual;
				}

			// conditional Mehrotra's predictor-corrector
			if(arg->cond_pred_corr==1)
				{

				// save mu_aff (from prediction sol_step)
				mu_aff0 = cws->mu_aff;

				// compute mu for predictor-corrector-centering
				COMPUTE_MU_AFF_QP(cws);

	//			if(cws->mu_aff > 2.0*cws->mu)
				if(cws->mu_aff > 2.0*mu_aff0)
					{

					// centering direction
					COMPUTE_CENTERING_QP(cws);
					if(ws->mask_constr)
						{
						// mask out disregarded constraints
						VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
						}

					// solve kkt
					OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
					// compute step
					AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
					AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
					AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
					AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
					if(ws->mask_constr)
						{
						// mask out disregarded constraints
						//for(ii=0; ii<=N; ii++)
						//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
						VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
						VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
						}

					// alpha
					COMPUTE_ALPHA_QP(cws);
					if(kk+1<ws->stat_max)
						{
						stat[stat_m*(kk+1)+4] = cws->alpha_prim;
						stat[stat_m*(kk+1)+5] = cws->alpha_dual;
						}

					}

				}

			}

		}

	//
	UPDATE_VAR_QP(cws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		//VECMUL(cws->nc, qp->d_mask, 0, qp_sol->t, 0, qp_sol->t, 0); // XXX keep for all components t>0
		VECMUL(cws->nc, qp->d_mask, 0, qp_sol->lam, 0, qp_sol->lam, 0);
		}

	return;

	}



void OCP_QP_IPM_DELTA_STEP(int kk, struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

//d_ocp_qp_print(qp->dim, qp);
//d_ocp_qp_sol_print(qp->dim, qp_sol);
//exit(1);
	// dim
	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	int itref0=0, itref1=0, iter_ref_step;
	int ii;
	REAL tmp;
	REAL mu_aff0, mu;

	REAL *stat = ws->stat;
	int stat_m = ws->stat_m;

	REAL itref_qp_norm[4] = {0,0,0,0};
	REAL itref_qp_norm0[4] = {0,0,0,0};

	int force_lq = 0;

	// step body

	BACKUP_RES_M(cws);

	// tau_min as barrier parameter for affine step
	COMPUTE_TAU_MIN_QP(cws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
		}

	// fact and solve kkt
	if(ws->lq_fact==0)
		{

		// syrk+cholesky
		OCP_QP_FACT_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<=N; ii++)
			//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			}
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+13] = ws->last_lq_fact; //0;
		}
	else if(ws->lq_fact==1 & force_lq==0)
		{

		// syrk+chol, switch to lq when needed
		OCP_QP_FACT_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<=N; ii++)
			//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			}

		// compute res of linear system
		if(arg->res_lin_red)
			{
			OCP_QP_RES_COMPUTE_LIN_RED(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			}
		else
			{
			OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			//if(ws->mask_constr)
			//	{
			//	// mask out disregarded constraints
			//	//for(ii=0; ii<=N; ii++)
			//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
			//	}
			OCP_QP_RES_COMPUTE_INF_NORM(ws->res_itref);
			}
		itref_qp_norm[0] = ws->res_itref->res_max[0];
		itref_qp_norm[1] = ws->res_itref->res_max[1];
		itref_qp_norm[2] = ws->res_itref->res_max[2];
		itref_qp_norm[3] = ws->res_itref->res_max[3];

		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+13] = ws->last_lq_fact; //0;

		// inaccurate factorization: switch to lq
		if(
#ifdef USE_C99_MATH
			( itref_qp_norm[0]==0.0 & isnan(BLASFEO_VECEL(ws->res_itref->res_g+0, 0)) ) |
#else
			( itref_qp_norm[0]==0.0 & BLASFEO_VECEL(ws->res_itref->res_g+0, 0)!=BLASFEO_VECEL(ws->res_itref->res_g+0, 0) ) |
#endif
			itref_qp_norm[0]>1e-5 |
			itref_qp_norm[1]>1e-5 |
			itref_qp_norm[2]>1e-5 |
			itref_qp_norm[3]>1e-5 )
			{

			// refactorize using lq
			OCP_QP_FACT_LQ_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			// switch to lq
			force_lq = 1;

			if(kk+1<ws->stat_max)
				stat[stat_m*(kk+1)+13] = ws->last_lq_fact; //1;

			}

		}
	else // ws->lq_fact==2
		{

		OCP_QP_FACT_LQ_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<=N; ii++)
			//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			}
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+13] = ws->last_lq_fact; //1;

		}

	// iterative refinement on prediction step
	if(arg->itref_pred_max==0)
		{
		if(kk+1<ws->stat_max)
			{
			stat[stat_m*(kk+1)+16] = 0.0;
			stat[stat_m*(kk+1)+17] = 0.0;
			stat[stat_m*(kk+1)+18] = 0.0;
			stat[stat_m*(kk+1)+19] = 0.0;
			}
		}
	else
		{
		if (!(ws->lq_fact == 1 & force_lq == 0)) // skip residual evaluation in case LQ-fallback is active but not triggered.
			{
			if(arg->res_lin_red)
				{
				OCP_QP_RES_COMPUTE_LIN_RED(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				}
			else
				{
				OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				//if(ws->mask_constr)
				//	{
				//	// mask out disregarded constraints
				//	//for(ii=0; ii<=N; ii++)
				//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
				//	}
				OCP_QP_RES_COMPUTE_INF_NORM(ws->res_itref);
				}
			itref_qp_norm[0] = ws->res_itref->res_max[0];
			itref_qp_norm[1] = ws->res_itref->res_max[1];
			itref_qp_norm[2] = ws->res_itref->res_max[2];
			itref_qp_norm[3] = ws->res_itref->res_max[3];
			}

		if(kk+1<ws->stat_max)
			{
			stat[stat_m*(kk+1)+16] = itref_qp_norm[0];
			stat[stat_m*(kk+1)+17] = itref_qp_norm[1];
			stat[stat_m*(kk+1)+18] = itref_qp_norm[2];
			stat[stat_m*(kk+1)+19] = itref_qp_norm[3];
			}

		REAL max_itref_qp_norm = itref_qp_norm[0]>itref_qp_norm[1] ? itref_qp_norm[0] : itref_qp_norm[1];
		max_itref_qp_norm = itref_qp_norm[2]>max_itref_qp_norm ? itref_qp_norm[2] : max_itref_qp_norm;
		max_itref_qp_norm = itref_qp_norm[3]>max_itref_qp_norm ? itref_qp_norm[3] : max_itref_qp_norm;

		for(itref0=0; itref0<arg->itref_pred_max; itref0++)
			{

			if( \
					(itref_qp_norm[0]<1e0*arg->res_g_max | itref_qp_norm[0]<1e-3*ws->res->res_max[0]) & \
					(itref_qp_norm[1]<1e0*arg->res_b_max | itref_qp_norm[1]<1e-3*ws->res->res_max[1]) & \
					(itref_qp_norm[2]<1e0*arg->res_d_max | itref_qp_norm[2]<1e-3*ws->res->res_max[2]) & \
					(itref_qp_norm[3]<1e0*arg->res_m_max | itref_qp_norm[3]<1e-3*ws->res->res_max[3]) )
				{
				break;
				}

			if(arg->res_lin_red!=0 & itref0==0)
				{
				// the refinement step needs the full residual
				OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				}

			ws->use_Pb = 0;
			OCP_QP_SOLVE_KKT_STEP(ws->qp_itref, ws->sol_itref, arg, ws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			for(ii=0; ii<=N; ii++)
				AXPY(nu[ii]+nx[ii]+2*ns[ii], 1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
			for(ii=0; ii<N; ii++)
				AXPY(nx[ii+1], 1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
			for(ii=0; ii<=N; ii++)
				AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
			for(ii=0; ii<=N; ii++)
				AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

			itref_qp_norm0[0] = itref_qp_norm[0];
			itref_qp_norm0[1] = itref_qp_norm[1];
			itref_qp_norm0[2] = itref_qp_norm[2];
			itref_qp_norm0[3] = itref_qp_norm[3];
			REAL max_itref_qp_norm0 = max_itref_qp_norm;

			OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			//if(ws->mask_constr)
			//	{
			//	// mask out disregarded constraints
			//	//for(ii=0; ii<=N; ii++)
			//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
			//	}
			OCP_QP_RES_COMPUTE_INF_NORM(ws->res_itref);
			itref_qp_norm[0] = ws->res_itref->res_max[0];
			itref_qp_norm[1] = ws->res_itref->res_max[1];
			itref_qp_norm[2] = ws->res_itref->res_max[2];
			itref_qp_norm[3] = ws->res_itref->res_max[3];
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+16] = itref_qp_norm[0];
				stat[stat_m*(kk+1)+17] = itref_qp_norm[1];
				stat[stat_m*(kk+1)+18] = itref_qp_norm[2];
				stat[stat_m*(kk+1)+19] = itref_qp_norm[3];
				}

			REAL max_itref_qp_norm = itref_qp_norm[0]>itref_qp_norm[1] ? itref_qp_norm[0] : itref_qp_norm[1];
			max_itref_qp_norm = itref_qp_norm[2]>max_itref_qp_norm ? itref_qp_norm[2] : max_itref_qp_norm;
			max_itref_qp_norm = itref_qp_norm[3]>max_itref_qp_norm ? itref_qp_norm[3] : max_itref_qp_norm;

			if(max_itref_qp_norm>=max_itref_qp_norm0) // last itref step actually made worse
				{
				// remove last itref step
				for(ii=0; ii<=N; ii++)
					AXPY(nu[ii]+nx[ii]+2*ns[ii], -1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
				for(ii=0; ii<N; ii++)
					AXPY(nx[ii+1], -1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
				for(ii=0; ii<=N; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], -1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
				for(ii=0; ii<=N; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], -1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

				// restore norm of lin residuals
				itref_qp_norm[0] = itref_qp_norm0[0];
				itref_qp_norm[1] = itref_qp_norm0[1];
				itref_qp_norm[2] = itref_qp_norm0[2];
				itref_qp_norm[3] = itref_qp_norm0[3];
				if(kk+1<ws->stat_max)
					{
					ws->stat[ws->stat_m*(kk+1)+16] = itref_qp_norm[0];
					ws->stat[ws->stat_m*(kk+1)+17] = itref_qp_norm[1];
					ws->stat[ws->stat_m*(kk+1)+18] = itref_qp_norm[2];
					ws->stat[ws->stat_m*(kk+1)+19] = itref_qp_norm[3];
					}
				break;
				}

			}

		}

	if(kk+1<ws->stat_max)
		{
		stat[stat_m*(kk+1)+14] = itref0;
		stat[stat_m*(kk+1)+20] = ws->npd_reg_hess;
		}

	// alpha
	COMPUTE_ALPHA_QP(cws);
	if(kk+1<ws->stat_max)
		{
		stat[stat_m*(kk+1)+0] = cws->alpha_prim;
		stat[stat_m*(kk+1)+1] = cws->alpha_dual;
		}

	// Mehrotra's predictor-corrector
	if(arg->pred_corr==1)
		{
		// mu_aff
		COMPUTE_MU_AFF_QP(cws);
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+2] = cws->mu_aff;

		tmp = cws->mu_aff/cws->mu;
		cws->sigma = tmp*tmp*tmp;
		//cws->sigma = tmp*tmp*tmp<1.0 ? tmp*tmp*tmp : 1.0;
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+3] = cws->sigma;

		// Mehrotra probing
		if(arg->mehr_prob==2 || (arg->mehr_prob==1 && ws->npd_reg_hess) )
			{

			// centering direction
			COMPUTE_CENTERING_QP(cws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
				}

			// solve kkt
			ws->use_Pb = 1;
			OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+4] = cws->alpha_prim;
				stat[stat_m*(kk+1)+5] = cws->alpha_dual;
				}

			}
		else
			{

			COMPUTE_CENTERING_CORRECTION_QP(cws); // TODO restore !!!!!!!!!!!!!
			//COMPUTE_CENTERING_QP(cws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
				}

			// fact and solve kkt
			ws->use_Pb = 1;
			OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+4] = cws->alpha_prim;
				stat[stat_m*(kk+1)+5] = cws->alpha_dual;
				}

			// conditional Mehrotra's predictor-corrector
			if(arg->cond_pred_corr==1)
				{

				// save mu_aff (from prediction step)
				mu_aff0 = cws->mu_aff;

				// compute mu for predictor-corrector-centering
				COMPUTE_MU_AFF_QP(cws);

	//			if(cws->mu_aff > 2.0*cws->mu)
				if(cws->mu_aff > 2.0*mu_aff0)
					{

					// centering direction
					COMPUTE_CENTERING_QP(cws);
					if(ws->mask_constr)
						{
						// mask out disregarded constraints
						VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
						}

					// solve kkt
					ws->use_Pb = 1;
					OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
					if(ws->mask_constr)
						{
						// mask out disregarded constraints
						//for(ii=0; ii<=N; ii++)
						//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
						VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
						VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
						}

					// alpha
					COMPUTE_ALPHA_QP(cws);
					if(kk+1<ws->stat_max)
						{
						stat[stat_m*(kk+1)+4] = cws->alpha_prim;
						stat[stat_m*(kk+1)+5] = cws->alpha_dual;
						}

					}

				}

			}

		iter_ref_step = 0;
		if(arg->itref_corr_max>0)
			{

			if(arg->res_lin_red)
				{
				OCP_QP_RES_COMPUTE_LIN_RED(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				}
			else
				{
				OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				//if(ws->mask_constr)
				//	{
				//	// mask out disregarded constraints
				//	//for(ii=0; ii<=N; ii++)
				//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
				//	}
				OCP_QP_RES_COMPUTE_INF_NORM(ws->res_itref);
				}
			itref_qp_norm[0] = ws->res_itref->res_max[0];
			itref_qp_norm[1] = ws->res_itref->res_max[1];
			itref_qp_norm[2] = ws->res_itref->res_max[2];
			itref_qp_norm[3] = ws->res_itref->res_max[3];
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+16] = itref_qp_norm[0];
				stat[stat_m*(kk+1)+17] = itref_qp_norm[1];
				stat[stat_m*(kk+1)+18] = itref_qp_norm[2];
				stat[stat_m*(kk+1)+19] = itref_qp_norm[3];
				}

			REAL max_itref_qp_norm = itref_qp_norm[0]>itref_qp_norm[1] ? itref_qp_norm[0] : itref_qp_norm[1];
			max_itref_qp_norm = itref_qp_norm[2]>max_itref_qp_norm ? itref_qp_norm[2] : max_itref_qp_norm;
			max_itref_qp_norm = itref_qp_norm[3]>max_itref_qp_norm ? itref_qp_norm[3] : max_itref_qp_norm;

			for(itref1=0; itref1<arg->itref_corr_max; itref1++)
				{

				if( \
						(itref_qp_norm[0]<1e0*arg->res_g_max | itref_qp_norm[0]<1e-3*ws->res->res_max[0]) & \
						(itref_qp_norm[1]<1e0*arg->res_b_max | itref_qp_norm[1]<1e-3*ws->res->res_max[1]) & \
						(itref_qp_norm[2]<1e0*arg->res_d_max | itref_qp_norm[2]<1e-3*ws->res->res_max[2]) & \
						(itref_qp_norm[3]<1e0*arg->res_m_max | itref_qp_norm[3]<1e-3*ws->res->res_max[3]) )
					{
					break;
					}

				if(arg->res_lin_red!=0 & itref1==0)
					{
					// the refinement step needs the full residual
					OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
					}

				ws->use_Pb = 0;
				OCP_QP_SOLVE_KKT_STEP(ws->qp_itref, ws->sol_itref, arg, ws);
				if(ws->mask_constr)
					{
					// mask out disregarded constraints
					//for(ii=0; ii<=N; ii++)
					//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
					VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
					VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
					}
				iter_ref_step = 1;

				for(ii=0; ii<=N; ii++)
					AXPY(nu[ii]+nx[ii]+2*ns[ii], 1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
				for(ii=0; ii<N; ii++)
					AXPY(nx[ii+1], 1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
				for(ii=0; ii<=N; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
				for(ii=0; ii<=N; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

				itref_qp_norm0[0] = itref_qp_norm[0];
				itref_qp_norm0[1] = itref_qp_norm[1];
				itref_qp_norm0[2] = itref_qp_norm[2];
				itref_qp_norm0[3] = itref_qp_norm[3];
				REAL max_itref_qp_norm0 = max_itref_qp_norm;

				OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				//if(ws->mask_constr)
				//	{
				//	// mask out disregarded constraints
				//	//for(ii=0; ii<=N; ii++)
				//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
				//	}
				OCP_QP_RES_COMPUTE_INF_NORM(ws->res_itref);
				itref_qp_norm[0] = ws->res_itref->res_max[0];
				itref_qp_norm[1] = ws->res_itref->res_max[1];
				itref_qp_norm[2] = ws->res_itref->res_max[2];
				itref_qp_norm[3] = ws->res_itref->res_max[3];
				if(kk+1<ws->stat_max)
					{
					stat[stat_m*(kk+1)+16] = itref_qp_norm[0];
					stat[stat_m*(kk+1)+17] = itref_qp_norm[1];
					stat[stat_m*(kk+1)+18] = itref_qp_norm[2];
					stat[stat_m*(kk+1)+19] = itref_qp_norm[3];
					}

				max_itref_qp_norm = itref_qp_norm[0]>itref_qp_norm[1] ? itref_qp_norm[0] : itref_qp_norm[1];
				max_itref_qp_norm = itref_qp_norm[2]>max_itref_qp_norm ? itref_qp_norm[2] : max_itref_qp_norm;
				max_itref_qp_norm = itref_qp_norm[3]>max_itref_qp_norm ? itref_qp_norm[3] : max_itref_qp_norm;

				if(max_itref_qp_norm>=max_itref_qp_norm0) // last itref step actually made worse
					{
					// remove last itref step
					for(ii=0; ii<=N; ii++)
						AXPY(nu[ii]+nx[ii]+2*ns[ii], -1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
					for(ii=0; ii<N; ii++)
						AXPY(nx[ii+1], -1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
					for(ii=0; ii<=N; ii++)
						AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], -1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
					for(ii=0; ii<=N; ii++)
						AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], -1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);
					// restore norm of lin residuals
					itref_qp_norm[0] = itref_qp_norm0[0];
					itref_qp_norm[1] = itref_qp_norm0[1];
					itref_qp_norm[2] = itref_qp_norm0[2];
					itref_qp_norm[3] = itref_qp_norm0[3];
					if(kk+1<ws->stat_max)
						{
						ws->stat[ws->stat_m*(kk+1)+16] = itref_qp_norm[0];
						ws->stat[ws->stat_m*(kk+1)+17] = itref_qp_norm[1];
						ws->stat[ws->stat_m*(kk+1)+18] = itref_qp_norm[2];
						ws->stat[ws->stat_m*(kk+1)+19] = itref_qp_norm[3];
						}
					break;
					}

				}

			}

		if(iter_ref_step)
			{
			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+4] = cws->alpha_prim;
				stat[stat_m*(kk+1)+5] = cws->alpha_dual;
				}
			}

		}
	if(arg->itref_corr_max==0)
		{
		if(kk+1<ws->stat_max)
			{
			stat[stat_m*(kk+1)+16] = 0.0;
			stat[stat_m*(kk+1)+17] = 0.0;
			stat[stat_m*(kk+1)+18] = 0.0;
			stat[stat_m*(kk+1)+19] = 0.0;
			}
		}
	if(kk+1<ws->stat_max)
		stat[stat_m*(kk+1)+15] = itref1;

	// TODO step length computation

	//
	//d_ocp_qp_sol_print(qp_sol->dim, ws->sol_step);
	//exit(1);
	UPDATE_VAR_QP(cws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		VECMUL(cws->nc, qp->d_mask, 0, qp_sol->lam, 0, qp_sol->lam, 0);
		}

	return;

	}



static int OCP_QP_IPM_MASK_IDXE(int kk, struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

	// dim
	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;
	int *nbue = qp->dim->nbue;
	int *nbxe = qp->dim->nbxe;
	int *nge = qp->dim->nge;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	int newres = 0;

	int ss, jj;

#if 0
printf("\niter %d t\n", kk);
for(int ii=0; ii<2*nb[0]+2*ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->t[0], ii));
printf("\niter %d lam\n", kk);
for(int ii=0; ii<2*nb[0]+2*ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[0], ii));
printf("\niter %d dlam\n", kk);
for(int ii=0; ii<nb[0]+ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[0], ii)-BLASFEO_DVECEL(&qp_sol->lam[0], nb[0]+ng[0]+ii));
printf("\niter %d res_m\n", kk);
for(int ii=0; ii<2*nb[0]+2*ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&ws->res->res_m[0], ii));
printf("\n");
#endif

#if 0
printf("\niter %d t\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->t[N], ii));
printf("\niter %d lam\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[N], ii));
printf("\niter %d dlam\n", kk);
for(int ii=0; ii<nb[N]+ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[N], ii)-BLASFEO_DVECEL(&qp_sol->lam[N], nb[N]+ng[N]+ii));
printf("\niter %d res_d\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&ws->res->res_d[N], ii));
printf("\niter %d res_m\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&ws->res->res_m[N], ii));
printf("\n");
#endif

	int *ptr_d_mask_idxe = ws->d_mask_idxe;
	for(ss=0; ss<=N; ss++)
		{
		int nb0 = nb[ss];
		int ng0 = ng[ss];
		int nie0 = nbue[ss]+nbxe[ss]+nge[ss];
		REAL *ptr_d_mask = qp->d_mask[ss].pa;
		REAL *ptr_m = qp->m[ss].pa;
		REAL *ptr_lam = qp_sol->lam[ss].pa;
		REAL *ptr_t = qp_sol->t[ss].pa;
		REAL *ptr_res_m = ws->res->res_m[ss].pa;
		REAL *ptr_res_d = ws->res->res_d[ss].pa;
		for(jj=0; jj<nie0; jj++)
			{
			int ll = qp->idxe[ss][jj];
			if(ptr_d_mask[ll]*ptr_d_mask[nb0+ng0+ll]==1.0)
				{
				if(ptr_res_m[ll]<1e-4 && ptr_res_m[nb0+ng0+ll]<1e-4) //if(qp_res_max[3]<1e-4)
					{
					newres = 1;
					REAL dlam = ptr_lam[ll]-ptr_lam[nb0+ng0+ll];
					if(dlam>0.0) // active at lower, mask upper
						{
						// shift upper
						//BLASFEO_DVECEL(qp->d+ss, nb0+ng[ss]+ll) = BLASFEO_DVECEL(&d_orig, nb0+ng[ss]+ll) + 1e-6;
						ptr_d_mask[nb0+ng0+ll] = 0.0;
						ptr_lam[ll] = dlam;
						ptr_lam[nb0+ng0+ll] = 1e-16;
						ptr_t[nb0+ng0+ll] = 1e-8; // TODO this has an effect on the code !!!!!!!
						ptr_res_m[ll] = dlam*ptr_t[ll] - ptr_m[ll];
						ptr_res_m[nb0+ng0+ll] = 0.0;
						ptr_res_d[nb0+ng0+ll] = 0.0;
						}
					else // active at upper, mask lower
						{
						// shift lower
						//BLASFEO_DVECEL(qp->d+ss, ll) = BLASFEO_DVECEL(&d_orig, ll) - 1e-6;
						//BLASFEO_DVECEL(qp->d+ss, ll) = BLASFEO_DVECEL(&d_orig, ll) - 1e-6;
						ptr_d_mask[ll] = 0.0;
						ptr_lam[ll] = 1e-16;
						ptr_lam[nb0+ng0+ll] = - dlam;
						ptr_t[ll] = 1e-8; // TODO this has an effect on the code !!!!!!!
						ptr_res_m[ll] = 0.0;
						ptr_res_m[nb0+ng0+ll] = - dlam*ptr_t[nb0+ng0+ll] - ptr_m[nb0+ng0+ll];
						ptr_res_d[ll] = 0.0;
						}
					ws->mask_constr = 1;
					ws->res_workspace->mask_constr = 1;
					cws->nc_mask -= 1;
					REAL nc_mask_inv = 1.0/cws->nc_mask;
					cws->nc_mask_inv = nc_mask_inv;
					ws->res_workspace->nc_mask_inv = nc_mask_inv;
					}
				}
			else
				{
				if(ptr_d_mask[ll]==0.0) // lower masked out, active at upper
					{
					if(ptr_d_mask_idxe[jj]&0x1 && ptr_t[nb0+ng0+ll]>1e-4)
						{
						newres = 1;
						//printf("\nloosening at upper\n");
						ptr_d_mask[ll] = 1.0; // unmask lower
						ptr_lam[ll] = 1e-1;
						ptr_lam[nb0+ng0+ll] += 1e-1;

						REAL dist = ptr_t[nb0+ng0+ll] - ptr_res_d[nb0+ng0+ll];

						ptr_t[ll] = 1e-1; //ptr_t[nb0+ng0+ll];
						//ptr_t[nb0+ng0+ll] = 1e-1;
						ptr_res_m[nb0+ng0+ll] = ptr_lam[nb0+ng0+ll]*ptr_t[nb0+ng0+ll] - ptr_m[nb0+ng0+ll];
						ptr_res_m[ll] = ptr_lam[ll]*ptr_t[ll] - ptr_m[ll];
						//ptr_res_m[ll] = ptr_res_m[nb0+ng0+ll];
						//ptr_t[ll] = (ptr_res_m[ll] + ptr_m[ll]) / ptr_lam[ll];

						//ptr_res_d[nb0+ng0+ll] = - dist + ptr_t[nb0+ng0+ll];
						ptr_res_d[ll] = dist + ptr_t[ll];

						cws->nc_mask += 1;
						REAL nc_mask_inv = 1.0/cws->nc_mask;
						cws->nc_mask_inv = nc_mask_inv;
						ws->res_workspace->nc_mask_inv = nc_mask_inv;
						}
					}
				else // upper masked out, active at lower
					{
					if(ptr_d_mask_idxe[jj]&0x2 && ptr_t[ll]>1e-4)
						{
						newres = 1;
						//printf("\nloosening at lower\n");
						ptr_d_mask[nb0+ng0+ll] = 1.0; // unmask upper
						ptr_lam[nb0+ng0+ll] = 1e-1;
						ptr_lam[ll] += 1e-1;

						REAL dist = ptr_res_d[ll] - ptr_t[ll];

						ptr_t[nb0+ng0+ll] = 1e-1; //ptr_t[ll];
						//ptr_t[ll] = 1e-1;
						ptr_res_m[ll] = ptr_lam[ll]*ptr_t[ll] - ptr_m[ll];
						ptr_res_m[nb0+ng0+ll] = ptr_lam[nb0+ng0+ll]*ptr_t[nb0+ng0+ll] - ptr_m[nb0+ng0+ll];
						//ptr_res_m[nb0+ng0+ll] = ptr_res_m[ll];
						//ptr_t[nb0+ng0+ll] = (ptr_res_m[nb0+ng0+ll] + ptr_m[nb0+ng0+ll]) / ptr_lam[nb0+ng0+ll];

						//ptr_res_d[ll] = dist + ptr_t[ll];
						ptr_res_d[nb0+ng0+ll] = - dist + ptr_t[nb0+ng0+ll];

						cws->nc_mask += 1;
						REAL nc_mask_inv = 1.0/cws->nc_mask;
						cws->nc_mask_inv = nc_mask_inv;
						ws->res_workspace->nc_mask_inv = nc_mask_inv;
						}
					}
				}
			}
		ptr_d_mask_idxe += nie0;
		}

#if 0
printf("\niter %d t\n", kk);
for(int ii=0; ii<2*nb[0]+2*ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->t[0], ii));
printf("\niter %d lam\n", kk);
for(int ii=0; ii<2*nb[0]+2*ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[0], ii));
printf("\niter %d dlam\n", kk);
for(int ii=0; ii<nb[0]+ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[0], ii)-BLASFEO_DVECEL(&qp_sol->lam[0], nb[0]+ng[0]+ii));
printf("\niter %d res_m\n", kk);
for(int ii=0; ii<2*nb[0]+2*ng[0]; ii++)
	printf(" %e", BLASFEO_DVECEL(&ws->res->res_m[0], ii));
printf("\n");
#endif

#if 0
printf("\niter %d t\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->t[N], ii));
printf("\niter %d lam\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[N], ii));
printf("\niter %d dlam\n", kk);
for(int ii=0; ii<nb[N]+ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&qp_sol->lam[N], ii)-BLASFEO_DVECEL(&qp_sol->lam[N], nb[N]+ng[N]+ii));
printf("\niter %d res_d\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&ws->res->res_d[N], ii));
printf("\niter %d res_m\n", kk);
for(int ii=0; ii<2*nb[N]+2*ng[N]; ii++)
	printf(" %e", BLASFEO_DVECEL(&ws->res->res_m[N], ii));
printf("\n");
#endif

	return newres;

	}



void OCP_QP_IPM_SOLVE(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

#if 0
	OCP_QP_DIM_PRINT(qp->dim);
	OCP_QP_PRINT(qp->dim, qp);
#endif

	ws->status = IN_PROGRESS;

	// shared-slack counts: recomputed at the first factorization of each stage
	for(int jj=0; jj<=qp->dim->N; jj++)
		ws->slack_n_shared[jj] = -1;

	// dim
	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;
	int *nbxe = qp->dim->nbxe;
	int *nbue = qp->dim->nbue;
	int *nge = qp->dim->nge;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	int kk, ii, ss;
	REAL mu;

	REAL *stat = ws->stat;
	int stat_m = ws->stat_m;
	REAL tau_min = arg->tau_min;

	// arg to core workspace
	cws->lam_min = arg->lam_min;
	cws->t_min = arg->t_min;
	cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
	cws->tau_min = arg->tau_min;
	cws->split_step = arg->split_step;
	cws->m_safe = arg->m_safe;
	cws->t_lam_min = arg->t_lam_min;

	// alias qp
	//cws->m = qp->m->pa;
	for(ii=0; ii<cws->nc; ii++)
		{
		cws->m[ii] = qp->m->pa[ii]*qp->d_mask->pa[ii];
		}

	// alias qp vectors into qp_sol
	cws->v = qp_sol->ux->pa;
	cws->pi = qp_sol->pi->pa;
	cws->lam = qp_sol->lam->pa;
	cws->t = qp_sol->t->pa;

	//cws->d_mask = qp->d_mask->pa;

	// alias members of qp_step
	ws->qp_step->dim = qp->dim;
	ws->qp_step->RSQrq = qp->RSQrq;
	ws->qp_step->BAbt = qp->BAbt;
	ws->qp_step->DCt = qp->DCt;
	ws->qp_step->Z = qp->Z;
	ws->qp_step->idxb = qp->idxb;
	ws->qp_step->idxs_rev = qp->idxs_rev;
	ws->qp_step->d_mask = qp->d_mask;
	ws->qp_step->rqz = ws->res->res_g;
	ws->qp_step->b = ws->res->res_b;
	ws->qp_step->d = ws->res->res_d;
	ws->qp_step->m = ws->res->res_m;

	// alias members of qp_itref
	ws->qp_itref->dim = qp->dim;
	ws->qp_itref->RSQrq = qp->RSQrq;
	ws->qp_itref->BAbt = qp->BAbt;
	ws->qp_itref->DCt = qp->DCt;
	ws->qp_itref->Z = qp->Z;
	ws->qp_itref->idxb = qp->idxb;
	ws->qp_itref->idxs_rev = qp->idxs_rev;
	ws->qp_itref->d_mask = qp->d_mask;
	ws->qp_itref->rqz = ws->res_itref->res_g;
	ws->qp_itref->b = ws->res_itref->res_b;
	ws->qp_itref->d = ws->res_itref->res_d;
	ws->qp_itref->m = ws->res_itref->res_m;

	REAL *qp_res_max = ws->res->res_max;
	qp_res_max[0] = 0;
	qp_res_max[1] = 0;
	qp_res_max[2] = 0;
	qp_res_max[3] = 0;

	// reset flags in workspace
	for(ii=0; ii<=N; ii++)
		ws->use_hess_fact[ii] = 0;
	ws->use_Pb = 0;
	ws->valid_ric_vec = 0;
	ws->npd_hess = 0;
	ws->last_lq_fact = 0;

	// initialize primal regularization
	ws->preg_last = arg->reg_prim;

	// set local flags
	int updated_fact = 0; // flag whether the factorization is updated with the current solution iterate

	// detect constr mask
	int mask_unconstr;
	int nc_mask = 0;
	for(ii=0; ii<cws->nc; ii++)
		{
		if(qp->d_mask->pa[ii]!=0.0)
			nc_mask++;
		}
	if(nc_mask<cws->nc)
		{
		ws->mask_constr = 1;
		ws->res_workspace->mask_constr = 1;
		}
	else
		{
		ws->mask_constr = 0;
		ws->res_workspace->mask_constr = 0;
		}
	if(nc_mask==0)
		{
		mask_unconstr = 1;
		cws->nc_mask = 0;
		cws->nc_mask_inv = 0.0;
		ws->res_workspace->nc_mask_inv = 0.0;
		}
	else
		{
		mask_unconstr = 0;
		cws->nc_mask = nc_mask;
		REAL nc_mask_inv = 1.0/nc_mask;
		cws->nc_mask_inv = nc_mask_inv;
		ws->res_workspace->nc_mask_inv = nc_mask_inv;
		}
	ws->res_workspace->valid_nc_mask = 1; // set to avoid mask_constr and nc_mask_inv recomputation in res

	// initialize d_mask_idxe
	{
	int *ptr_d_mask_idxe = ws->d_mask_idxe;
	for(ss=0; ss<=N; ss++)
		{
		int nb0 = nb[ss];
		int ng0 = ng[ss];
		int nie0 = nbue[ss]+nbxe[ss]+nge[ss];
		REAL *ptr_d_mask = qp->d_mask[ss].pa;
		//printf("d_mask_idxe[%d]:", ss);
		for(ii=0; ii<nie0; ii++)
			{
			int jj = qp->idxe[ss][ii];
			ptr_d_mask_idxe[ii] = 0;
			if(ptr_d_mask[jj]==1.0)
				ptr_d_mask_idxe[ii] |= 0x1;
			if(ptr_d_mask[nb0+ng0+jj]==1.0)
				ptr_d_mask_idxe[ii] |= 0x2;
			//printf(" %d", ptr_d_mask_idxe[ii]);
			}
		//printf("\n");
		ptr_d_mask_idxe += nie0;
		}
	}


	// no constraints
	if(cws->nc==0 | mask_unconstr==1)
		{
		ws->valid_ric_vec = 1;
		OCP_QP_FACT_SOLVE_KKT_UNCONSTR(qp, qp_sol, arg, ws);
		updated_fact = 1;
		if(arg->comp_res_exit)
			{
			OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
			cws->mu = ws->res->res_mu;
			if(0<ws->stat_max)
				{
				stat[6] = qp_res_max[0];
				stat[7] = qp_res_max[1];
				stat[8] = qp_res_max[2];
				stat[9] = qp_res_max[3];
				stat[10] = ws->res->dual_gap;
				stat[11] = ws->res->obj;
				}
			}
		ws->iter = 0;
#ifdef USE_C99_MATH
		if(isnan(BLASFEO_VECEL(qp_sol->ux+0, 0)))
			{
			// NaN in the solution
			ws->status = NAN_SOL;
			}
#else
		if(BLASFEO_VECEL(qp_sol->ux+0, 0)!=BLASFEO_VECEL(qp_sol->ux+0, 0))
			{
			// NaN in the solution
			ws->status = NAN_SOL;
			}
#endif
		else
			{
			// normal return
			ws->status = SUCCESS;
			}
		return;
		}


	// init solver
	OCP_QP_INIT_VAR(qp, qp_sol, arg, ws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		//VECMUL(cws->nc, qp->d_mask, 0, qp_sol->t, 0, qp_sol->t, 0); // XXX keep for all components t>0
		VECMUL(cws->nc, qp->d_mask, 0, qp_sol->lam, 0, qp_sol->lam, 0);
		}

	cws->alpha = 1.0;
	cws->alpha_prim = 1.0;
	cws->alpha_dual = 1.0;

	{
	REAL rtmp = 0.0;
	VECNRM_INF(cws->nc, qp->m, 0, &rtmp);
	if(rtmp==0.0)
		cws->m_zero = 1;
	else
		cws->m_zero = 0;
	}


	// absolute IPM formulation

	if(arg->abs_form)
		{

		// alias members of qp_step
		ws->qp_step->dim = qp->dim;
		ws->qp_step->RSQrq = qp->RSQrq;
		ws->qp_step->BAbt = qp->BAbt;
		ws->qp_step->DCt = qp->DCt;
		ws->qp_step->Z = qp->Z;
		ws->qp_step->idxb = qp->idxb;
		ws->qp_step->idxe = qp->idxe;
		ws->qp_step->idxs_rev = qp->idxs_rev;
		ws->qp_step->rqz = qp->rqz;
		ws->qp_step->b = qp->b;
		ws->qp_step->d = qp->d;
		ws->qp_step->d_mask = qp->d_mask;
		//ws->qp_step->m = ws->tmp_m;
		ws->qp_step->m = ws->res->res_m;

		// alias core workspace
		// TODO restore !!!!!!!!!!!!!!!!!!!!!!!!!
		//cws->res_m = ws->qp_step->m->pa;
		//cws->res_m_bkp = ws->qp_step->m->pa; // TODO remove (as in dense qp) ???

		ws->valid_ric_vec = 1;


		// TODO also take into account m
		//mu = VECMULDOT(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->tmp_m, 0);
		VECMUL(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->res->res_m, 0);
		AXPY(cws->nc, -1.0, qp->m, 0, ws->res->res_m, 0, ws->res->res_m, 0); // TODO not necessary if m is zero
		if(ws->mask_constr)
			VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0); // TODO not necessary if m is zero
		VECNRM_1(cws->nc, ws->res->res_m, 0, &mu);
		//mu /= cws->nc;
		mu *= cws->nc_mask_inv;
		cws->mu = mu;

		//for(ii=0; ii<cws->nc; ii++)
		//	cws->res_m[ii] = ws->tmp_m->pa[ii];
		//for(ii=0; ii<cws->nc; ii++)
		//	cws->res_m_bkp[ii] = ws->tmp_m->pa[ii];

		// IPM loop (absolute formulation)
		for(kk=0; \
				ws->status==IN_PROGRESS & \
				kk < arg->iter_max & \
				cws->alpha_prim > arg->alpha_min & \
				cws->alpha_dual > arg->alpha_min & \
				fabs(mu-tau_min) > arg->res_m_max \
				; kk++)
			{

			// compute delta step
			OCP_QP_IPM_ABS_STEP(kk, qp, qp_sol, arg, ws);
			updated_fact = 1;

			// compute mu
			//mu = VECMULDOT(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->tmp_m, 0);
			VECMUL(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->res->res_m, 0);
			AXPY(cws->nc, -1.0, qp->m, 0, ws->res->res_m, 0, ws->res->res_m, 0); // TODO not necessary if m is zero
			if(ws->mask_constr)
				VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0); // TODO not necessary if m is zero
			VECNRM_1(cws->nc, ws->res->res_m, 0, &mu);
			//mu /= cws->nc;
			mu *= cws->nc_mask_inv;
			cws->mu = mu;
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+6] = mu;
				}

			//for(ii=0; ii<cws->nc; ii++)
			//	cws->res_m[ii] = ws->tmp_m->pa[ii];
			//for(ii=0; ii<cws->nc; ii++)
			//	cws->res_m_bkp[ii] = ws->tmp_m->pa[ii];

			int newres = OCP_QP_IPM_MASK_IDXE(kk, qp, qp_sol, arg, ws);

			if(newres)
				{
				// compute residuals
				// XXX OCP_QP_IPM_MASK_IDXE recomputes only affected components of residuals
				//OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
				OCP_QP_RES_COMPUTE_MU(qp, qp_sol, ws->res, ws->res_workspace);
				cws->mu = ws->res->res_mu;
				// save infinity norm of residuals
				if(kk+1<ws->stat_max)
					{
					stat[stat_m*(kk+1)+6] = ws->res->res_mu;
					}
				mu = cws->mu;

				}

			}

		if(arg->comp_res_exit & arg->comp_dual_sol_eq)
			{
			// compute residuals
			OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
			// save infinity norm of residuals
			// XXX it is already kk+1
			if(kk<ws->stat_max)
				{
				stat[stat_m*(kk+0)+7] = qp_res_max[0];
				stat[stat_m*(kk+0)+8] = qp_res_max[1];
				stat[stat_m*(kk+0)+9] = qp_res_max[2];
				stat[stat_m*(kk+0)+10] = qp_res_max[3];
				stat[stat_m*(kk+0)+11] = ws->res->dual_gap;
				stat[stat_m*(kk+0)+12] = ws->res->obj;
				}
			}

		goto set_status;

		}



	// compute residuals
	OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
	cws->mu = ws->res->res_mu;
	// save infinity norm of residuals
	if(0<ws->stat_max)
		{
		stat[stat_m*(0)+7] = qp_res_max[0];
		stat[stat_m*(0)+8] = qp_res_max[1];
		stat[stat_m*(0)+9] = qp_res_max[2];
		stat[stat_m*(0)+10] = qp_res_max[3];
		stat[stat_m*(0)+11] = ws->res->dual_gap;
		stat[stat_m*(0)+12] = ws->res->obj;
		}




	// relative (delta) IPM formulation

	REAL res_m_tau = 0.0;
	AXPY(cws->nc, -tau_min, qp->d_mask, 0, ws->res->res_m, 0, ws->tmp_m, 0);
	VECNRM_INF(cws->nc, ws->tmp_m, 0, &res_m_tau);

	// IPM loop
	for(kk=0; \
			ws->status==IN_PROGRESS & \
			kk < arg->iter_max & \
			cws->alpha_prim > arg->alpha_min & \
			cws->alpha_dual > arg->alpha_min & \
			(qp_res_max[0] > arg->res_g_max | \
			qp_res_max[1] > arg->res_b_max | \
			qp_res_max[2] > arg->res_d_max | \
			res_m_tau > arg->res_m_max | \
			ws->res->dual_gap > arg->dual_gap_max) \
			; kk++)
		{

		// compute delta step
		OCP_QP_IPM_DELTA_STEP(kk, qp, qp_sol, arg, ws);
		updated_fact = 1;

		// compute residuals
		OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
		cws->mu = ws->res->res_mu;
		// save infinity norm of residuals
		if(kk+1<ws->stat_max)
			{
			stat[stat_m*(kk+1)+6] = ws->res->res_mu;
			stat[stat_m*(kk+1)+7] = qp_res_max[0];
			stat[stat_m*(kk+1)+8] = qp_res_max[1];
			stat[stat_m*(kk+1)+9] = qp_res_max[2];
			stat[stat_m*(kk+1)+10] = qp_res_max[3];
			stat[stat_m*(kk+1)+11] = ws->res->dual_gap;
			stat[stat_m*(kk+1)+12] = ws->res->obj;
			}

		AXPY(cws->nc, -tau_min, qp->d_mask, 0, ws->res->res_m, 0, ws->tmp_m, 0);
		VECNRM_INF(cws->nc, ws->tmp_m, 0, &res_m_tau);

		int newres = OCP_QP_IPM_MASK_IDXE(kk, qp, qp_sol, arg, ws);

		if(newres)
			{
			// compute residuals
			// XXX OCP_QP_IPM_MASK_IDXE recomputes only affected components of residuals
			//OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
			OCP_QP_RES_COMPUTE_MU(qp, qp_sol, ws->res, ws->res_workspace);
			cws->mu = ws->res->res_mu;
			OCP_QP_RES_COMPUTE_INF_NORM(ws->res);
			// save infinity norm of residuals
			if(kk+1<ws->stat_max)
				{
				stat[stat_m*(kk+1)+6] = ws->res->res_mu;
				stat[stat_m*(kk+1)+7] = qp_res_max[0];
				stat[stat_m*(kk+1)+8] = qp_res_max[1];
				stat[stat_m*(kk+1)+9] = qp_res_max[2];
				stat[stat_m*(kk+1)+10] = qp_res_max[3];
				stat[stat_m*(kk+1)+11] = ws->res->dual_gap;
				stat[stat_m*(kk+1)+12] = ws->res->obj;
				}

			AXPY(cws->nc, -tau_min, qp->d_mask, 0, ws->res->res_m, 0, ws->tmp_m, 0);
			VECNRM_INF(cws->nc, ws->tmp_m, 0, &res_m_tau);
			}

		}
		//d_ocp_qp_res_print(qp->dim, ws->res);

set_status:

	if(arg->update_fact_exit==1 & updated_fact==0)
		{
		// compute fresh factorization at current solution iterate
		OCP_QP_FACT_KKT_STEP(qp, arg, ws);
		// backup initial guess in core, for use in case it is already optimal
		BACKUP_VAR_QP(cws);
		}

	// reset to guard against changes in d_mask
	ws->res_workspace->valid_nc_mask = 0;

	// reset d_mask
	{
	//printf("\nreset d_mask\n");
	// XXX no need to update nc_mask since it's not valid any more in res and recomputed on entry to ipm solve !!!
	int *ptr_d_mask_idxe = ws->d_mask_idxe;
	for(ss=0; ss<=N; ss++)
		{
		int nb0 = nb[ss];
		int ng0 = ng[ss];
		int nie0 = nbue[ss]+nbxe[ss]+nge[ss];
		REAL *ptr_d_mask = qp->d_mask[ss].pa;
		//printf("d_mask_idxe[%d]:", ss);
		for(ii=0; ii<nie0; ii++)
			{
			int jj = qp->idxe[ss][ii];
			//printf(" %d", ptr_d_mask_idxe[ii]);
			if(ptr_d_mask_idxe[ii]&0x1)
				{
				ptr_d_mask[jj] = 1.0;
				}
			if(ptr_d_mask_idxe[ii]&0x2)
				{
				ptr_d_mask[nb0+ng0+jj] = 1.0;
				}
			}
		//printf("\n");
		ptr_d_mask_idxe += nie0;
		}
	}


	// save info before return
	ws->iter = kk;

	if(ws->status==IN_PROGRESS)
		{
		if(kk == arg->iter_max)
			{
			// max iteration number reached
			ws->status = MAX_ITER;
			}
		else if(cws->alpha_prim <= arg->alpha_min || cws->alpha_dual <= arg->alpha_min)
			{
			// min step lenght
			ws->status = MIN_STEP;
			}
#ifdef USE_C99_MATH
		else if(isnan(cws->mu))
			{
			// NaN in the solution
			ws->status = NAN_SOL;
			}
#else
		else if((cws->mu!=cws->mu))
			{
			// NaN in the solution
			ws->status = NAN_SOL;
			}
#endif
		else
			{
			// normal return
			ws->status = SUCCESS;
			}
		}

call_return:

	// return
	return;

	}



void OCP_QP_IPM_PREDICT(struct OCP_QP *qp, struct OCP_QP_SOL *qp_sol, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

#if 0
	OCP_QP_DIM_PRINT(qp->dim);
	OCP_QP_PRINT(qp->dim, qp);
#endif

	int ii;

	// shared-slack counts: recomputed at the first factorization of each stage
	for(ii=0; ii<=qp->dim->N; ii++)
		ws->slack_n_shared[ii] = -1;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	// arg to core workspace
	cws->lam_min = arg->lam_min;
	cws->t_min = arg->t_min;
	cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
	cws->t_lam_min = arg->t_lam_min;

	// alias qp vectors into qp_sol
	cws->v = qp_sol->ux->pa;
	cws->pi = qp_sol->pi->pa;
	cws->lam = qp_sol->lam->pa;
	cws->t = qp_sol->t->pa;

	// load sol from bkp
	for(ii=0; ii<cws->nv; ii++)
		cws->v[ii] = cws->v_bkp[ii];
	for(ii=0; ii<cws->ne; ii++)
		cws->pi[ii] = cws->pi_bkp[ii];
	for(ii=0; ii<cws->nc; ii++)
		cws->lam[ii] = cws->lam_bkp[ii];
	for(ii=0; ii<cws->nc; ii++)
		cws->t[ii] = cws->t_bkp[ii];

	if(arg->abs_form)
		{
		// solve kkt
		ws->use_Pb = 0;
		OCP_QP_SOLVE_KKT_STEP(qp, qp_sol, arg, ws);

		if(arg->comp_res_exit & arg->comp_dual_sol_eq)
			{
			// blasfeo alias for residuals
			struct STRVEC str_res_g;
			struct STRVEC str_res_b;
			struct STRVEC str_res_d;
			struct STRVEC str_res_m;
			str_res_g.m = cws->nv;
			str_res_b.m = cws->ne;
			str_res_d.m = cws->nc;
			str_res_m.m = cws->nc;
			str_res_g.pa = cws->res_g;
			str_res_b.pa = cws->res_b;
			str_res_d.pa = cws->res_d;
			str_res_m.pa = cws->res_m;

			REAL *qp_res_max = ws->res->res_max;
			qp_res_max[0] = 0;
			qp_res_max[1] = 0;
			qp_res_max[2] = 0;
			qp_res_max[3] = 0;

			// compute residuals
			OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);

			// compute infinity norm of residuals
			VECNRM_INF(cws->nv, &str_res_g, 0, &qp_res_max[0]);
			VECNRM_INF(cws->ne, &str_res_b, 0, &qp_res_max[1]);
			VECNRM_INF(cws->nc, &str_res_d, 0, &qp_res_max[2]);
			VECNRM_INF(cws->nc, &str_res_m, 0, &qp_res_max[3]);
			}

		return;
		}

	// alias members of qp_step
	ws->qp_step->dim = qp->dim;
	ws->qp_step->RSQrq = qp->RSQrq;
	ws->qp_step->BAbt = qp->BAbt;
	ws->qp_step->DCt = qp->DCt;
	ws->qp_step->Z = qp->Z;
	ws->qp_step->idxb = qp->idxb;
	ws->qp_step->idxs_rev = qp->idxs_rev;
	ws->qp_step->rqz = ws->res->res_g;
	ws->qp_step->b = ws->res->res_b;
	ws->qp_step->d = ws->res->res_d;
	ws->qp_step->m = ws->res->res_m;

	// TODO ?

	// blasfeo alias for residuals
	struct STRVEC str_res_g;
	struct STRVEC str_res_b;
	struct STRVEC str_res_d;
	struct STRVEC str_res_m;
	str_res_g.m = cws->nv;
	str_res_b.m = cws->ne;
	str_res_d.m = cws->nc;
	str_res_m.m = cws->nc;
	str_res_g.pa = cws->res_g;
	str_res_b.pa = cws->res_b;
	str_res_d.pa = cws->res_d;
	str_res_m.pa = cws->res_m;

	REAL *qp_res_max = ws->res->res_max;
	qp_res_max[0] = 0;
	qp_res_max[1] = 0;
	qp_res_max[2] = 0;
	qp_res_max[3] = 0;

	// TODO robust formulation !!!!!

	// compute residuals
	OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);

	// compute infinity norm of residuals
	VECNRM_INF(cws->nv, &str_res_g, 0, &qp_res_max[0]);
	VECNRM_INF(cws->ne, &str_res_b, 0, &qp_res_max[1]);
	VECNRM_INF(cws->nc, &str_res_d, 0, &qp_res_max[2]);
	VECNRM_INF(cws->nc, &str_res_m, 0, &qp_res_max[3]);

//printf("\npredict\t%e\t%e\t%e\t%e\n", qp_res_max[0], qp_res_max[1], qp_res_max[2], qp_res_max[3]);

	// solve kkt
	ws->use_Pb = 0;
	OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);

	// alpha TODO fix alpha=1 !!!!!
//	COMPUTE_ALPHA_QP(cws);
	cws->alpha = 1.0;

	//
	UPDATE_VAR_QP(cws);

	if(arg->comp_res_pred)
		{
		// compute residuals in exit
		OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);

		// compute infinity norm of residuals
		VECNRM_INF(cws->nv, &str_res_g, 0, &qp_res_max[0]);
		VECNRM_INF(cws->ne, &str_res_b, 0, &qp_res_max[1]);
		VECNRM_INF(cws->nc, &str_res_d, 0, &qp_res_max[2]);
		VECNRM_INF(cws->nc, &str_res_m, 0, &qp_res_max[3]);
		}

//printf("\npredict\t%e\t%e\t%e\t%e\n", qp_res_max[0], qp_res_max[1], qp_res_max[2], qp_res_max[3]);

	// TODO

	// do not change status

	return;

	}



// forward solution sensitivities
void OCP_QP_IPM_SENS_FRW(struct OCP_QP *qp, struct OCP_QP_SEED *seed, struct OCP_QP_SOL *sens, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

#if 0
	OCP_QP_DIM_PRINT(qp->dim);
	OCP_QP_PRINT(qp->dim, qp);
	OCP_QP_SEED_PRINT(qp->dim, seed);
#endif

	int ii;

	// dim
	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	// arg to core workspace
	cws->lam_min = arg->lam_min;
	cws->t_min = arg->t_min;
	cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
	cws->tau_min = arg->tau_min;
	cws->t_lam_min = arg->t_lam_min;

	// alias qp vectors into sens
	cws->v = sens->ux->pa;
	cws->pi = sens->pi->pa;
	cws->lam = sens->lam->pa;
	cws->t = sens->t->pa;

	// load sol from bkp
	for(ii=0; ii<cws->nv; ii++)
		cws->v[ii] = cws->v_bkp[ii];
	for(ii=0; ii<cws->ne; ii++)
		cws->pi[ii] = cws->pi_bkp[ii];
	for(ii=0; ii<cws->nc; ii++)
		cws->lam[ii] = cws->lam_bkp[ii];
	for(ii=0; ii<cws->nc; ii++)
		cws->t[ii] = cws->t_bkp[ii];

	//d_ocp_qp_sol_print(sens->dim, sens);

	// use seeds as qp rhs
	struct OCP_QP tmp_qp;
	// alias qp
	tmp_qp.dim = qp->dim;
	tmp_qp.idxb = qp->idxb;
	tmp_qp.BAbt = qp->BAbt;
	tmp_qp.b = seed->seed_b; // XXX
	tmp_qp.RSQrq = qp->RSQrq;
	tmp_qp.rqz = seed->seed_g; // XXX
	tmp_qp.DCt = qp->DCt;
	tmp_qp.d = seed->seed_d; // XXX
	tmp_qp.d_mask = qp->d_mask;
	tmp_qp.Z = qp->Z;
	tmp_qp.idxs_rev = qp->idxs_rev;
	tmp_qp.diag_H_flag = qp->diag_H_flag;
	tmp_qp.m = seed->seed_m; // XXX

	//d_ocp_qp_print(tmp_qp.dim, &tmp_qp);
	//exit(1);

#if 0
for(int ii=0; ii<cws->nc; ii++)
	{
	if(tmp_qp.d_mask->pa[ii]!=0.0)
		{
		cws->t_inv[ii] = 1.0/cws->t[ii];
		printf("non zero %d\n", ii);
		}
	else
		{
		cws->t_inv[ii] = 0.0;
		printf("zero %d\n", ii);
		}
	}
#endif

	// solve kkt
	ws->use_Pb = 0;
	OCP_QP_SOLVE_KKT_STEP(&tmp_qp, sens, arg, ws);

	return;

	}



// adjoint solution sensitivities
void OCP_QP_IPM_SENS_ADJ(struct OCP_QP *qp, struct OCP_QP_SEED *seed, struct OCP_QP_SOL *sens, struct OCP_QP_IPM_ARG *arg, struct OCP_QP_IPM_WS *ws)
	{

#if 0
	OCP_QP_DIM_PRINT(qp->dim);
	OCP_QP_PRINT(qp->dim, qp);
	OCP_QP_SEED_PRINT(qp->dim, seed);
#endif

	int ii;

	// dim
	int N = qp->dim->N;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	// arg to core workspace
	cws->lam_min = arg->lam_min;
	cws->t_min = arg->t_min;
	cws->t_min_inv = arg->t_min>0 ? 1.0/arg->t_min : 1e30;
	cws->tau_min = arg->tau_min;
	cws->t_lam_min = arg->t_lam_min;

	// alias qp vectors into sens
	cws->v = sens->ux->pa;
	cws->pi = sens->pi->pa;
	cws->lam = sens->lam->pa;
	cws->t = sens->t->pa;

	// load sol from bkp
	for(ii=0; ii<cws->nv; ii++)
		cws->v[ii] = cws->v_bkp[ii];
	for(ii=0; ii<cws->ne; ii++)
		cws->pi[ii] = cws->pi_bkp[ii];
	for(ii=0; ii<cws->nc; ii++)
		cws->lam[ii] = cws->lam_bkp[ii];
	for(ii=0; ii<cws->nc; ii++)
		cws->t[ii] = cws->t_bkp[ii];

	// backup and scale m
	REAL *seed_m = seed->seed_m->pa;
	REAL *tmp_m = ws->tmp_m->pa;
	for(ii=0; ii<cws->nc; ii++)
		{
		tmp_m[ii] = seed_m[ii];
		seed_m[ii] *= cws->t[ii];
		}

	// use seeds as qp rhs
	struct OCP_QP tmp_qp;
	// alias qp
	tmp_qp.dim = qp->dim;
	tmp_qp.idxb = qp->idxb;
	tmp_qp.BAbt = qp->BAbt;
	tmp_qp.b = seed->seed_b; // XXX
	tmp_qp.RSQrq = qp->RSQrq;
	tmp_qp.rqz = seed->seed_g; // XXX
	tmp_qp.DCt = qp->DCt;
	tmp_qp.d = seed->seed_d; // XXX
	tmp_qp.d_mask = qp->d_mask;
	tmp_qp.Z = qp->Z;
	tmp_qp.idxs_rev = qp->idxs_rev;
	tmp_qp.diag_H_flag = qp->diag_H_flag;
	tmp_qp.m = seed->seed_m; // XXX

	// solve kkt
	ws->use_Pb = 0;
	OCP_QP_SOLVE_KKT_STEP(&tmp_qp, sens, arg, ws);

	// scale t
	REAL *t = sens->t->pa;
	for(ii=0; ii<cws->nc; ii++)
		{
		t[ii] *= cws->t_inv[ii];
		}

	// restore seed_m XXX not needed if seed can be destructed
	for(ii=0; ii<cws->nc; ii++)
		{
		seed_m[ii] = tmp_m[ii];
		}

	return;

	}
