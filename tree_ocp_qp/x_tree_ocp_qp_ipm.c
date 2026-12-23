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

#include "../include/hpipm_tree.h"



hpipm_size_t TREE_OCP_QP_IPM_ARG_MEMSIZE(struct TREE_OCP_QP_DIM *dim)
	{

	return 0;

	}



void TREE_OCP_QP_IPM_ARG_CREATE(struct TREE_OCP_QP_DIM *dim, struct TREE_OCP_QP_IPM_ARG *arg, void *mem)
	{

	arg->memsize = 0;

	return;

	}



void TREE_OCP_QP_IPM_ARG_SET_DEFAULT(enum HPIPM_MODE mode, struct TREE_OCP_QP_IPM_ARG *arg)
	{

	REAL mu0, alpha_min, res_g_max, res_b_max, res_d_max, res_m_max, dual_gap_max, reg_prim, lam_min, t_min, tau_min, lam0_min, t0_min, m_safe;
	int iter_max, stat_max, pred_corr, cond_pred_corr, itref_pred_max, itref_corr_max, kkt_check_mode, lq_fact, warm_start, abs_form, comp_res_exit, comp_res_pred, square_root_alg, comp_dual_sol_eq, split_step, var_init_scheme, t_lam_min, t0_init;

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
		itref_pred_max = 0; // not used
		itref_corr_max = 0; // not used
		kkt_check_mode = 1; // not used
		reg_prim = 1e-15;
//		square_root_alg = 1;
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
//		comp_res_pred = 0;
		split_step = 1;
		m_safe = 0.3;
//		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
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
		itref_pred_max = 0;
		itref_corr_max = 0;
		kkt_check_mode = 1;
		reg_prim = 1e-15;
//		square_root_alg = 1;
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
//		comp_res_pred = 1;
		split_step = 1;
		m_safe = 0.3;
//		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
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
		itref_pred_max = 0;
		itref_corr_max = 2;
		kkt_check_mode = 1;
		reg_prim = 1e-15;
//		square_root_alg = 1;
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
//		comp_res_pred = 1;
		split_step = 0;
		m_safe = 0.5;
//		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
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
		itref_pred_max = 0;
		itref_corr_max = 8;
		kkt_check_mode = 0;
		reg_prim = 1e-15;
//		square_root_alg = 1;
		lq_fact = 2;
		lam_min = 1e-16;
		t_min = 1e-16;
		lam0_min = 1e-9;
		t0_min = 1e-9;
		tau_min = 1e-16;
		warm_start = 0;
		abs_form = 0;
		comp_dual_sol_eq = 1;
		comp_res_exit = 1;
//		comp_res_pred = 1;
		split_step = 0;
		m_safe = 0.5;
//		var_init_scheme = 0;
		t_lam_min = 2;
		t0_init = 2;
		}
	else
		{
#ifdef EXT_DEP
		printf("\nerror: OCP_QP_IPM_ARG_SET_DEFAULT: wrong set default mode\n");
#endif
		exit(1);
		}

	// use individual setters when available
	TREE_OCP_QP_IPM_ARG_SET_MU0(&mu0, arg);
	TREE_OCP_QP_IPM_ARG_SET_ALPHA_MIN(&alpha_min, arg);
	TREE_OCP_QP_IPM_ARG_SET_TOL_STAT(&res_g_max, arg);
	TREE_OCP_QP_IPM_ARG_SET_TOL_EQ(&res_b_max, arg);
	TREE_OCP_QP_IPM_ARG_SET_TOL_INEQ(&res_d_max, arg);
	TREE_OCP_QP_IPM_ARG_SET_TOL_COMP(&res_m_max, arg);
	TREE_OCP_QP_IPM_ARG_SET_TOL_DUAL_GAP(&dual_gap_max, arg);
	TREE_OCP_QP_IPM_ARG_SET_ITER_MAX(&iter_max, arg);
	arg->stat_max = stat_max;
	TREE_OCP_QP_IPM_ARG_SET_PRED_CORR(&pred_corr, arg);
	TREE_OCP_QP_IPM_ARG_SET_COND_PRED_CORR(&cond_pred_corr, arg);
//	TREE_OCP_QP_IPM_ARG_SET_RIC_ALG(&square_root_alg, arg);
	arg->itref_pred_max = itref_pred_max;
	arg->itref_corr_max = itref_corr_max;
	TREE_OCP_QP_IPM_ARG_SET_REG_PRIM(&reg_prim, arg);
	arg->lq_fact = lq_fact;
	TREE_OCP_QP_IPM_ARG_SET_LAM_MIN(&lam_min, arg);
	TREE_OCP_QP_IPM_ARG_SET_T_MIN(&t_min, arg);
	TREE_OCP_QP_IPM_ARG_SET_TAU_MIN(&tau_min, arg);
	TREE_OCP_QP_IPM_ARG_SET_LAM0_MIN(&lam0_min, arg);
	TREE_OCP_QP_IPM_ARG_SET_T0_MIN(&t0_min, arg);
	TREE_OCP_QP_IPM_ARG_SET_WARM_START(&warm_start, arg);
	arg->abs_form = abs_form;
	TREE_OCP_QP_IPM_ARG_SET_COMP_DUAL_SOL_EQ(&comp_dual_sol_eq, arg);
//	TREE_OCP_QP_IPM_ARG_SET_COMP_RES_PRED(&comp_res_pred, arg);
	TREE_OCP_QP_IPM_ARG_SET_COMP_RES_EXIT(&comp_res_exit, arg);
	TREE_OCP_QP_IPM_ARG_SET_SPLIT_STEP(&split_step, arg);
	TREE_OCP_QP_IPM_ARG_SET_M_SAFE(&m_safe, arg);
//	TREE_OCP_QP_IPM_ARG_SET_VAR_INIT_SCHEME(&var_init_scheme, arg);
	TREE_OCP_QP_IPM_ARG_SET_T_LAM_MIN(&t_lam_min, arg);
	arg->t0_init = t0_init;
	TREE_OCP_QP_IPM_ARG_SET_KKT_CHECK_MODE(&kkt_check_mode, arg);
	arg->mode = mode;

	return;

	}



void TREE_OCP_QP_IPM_ARG_SET(char *field, void *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	if(hpipm_strcmp(field, "iter_max"))
		{
		TREE_OCP_QP_IPM_ARG_SET_ITER_MAX(value, arg);
		}
	else if(hpipm_strcmp(field, "alpha_min"))
		{
		TREE_OCP_QP_IPM_ARG_SET_ALPHA_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "mu0"))
		{
		TREE_OCP_QP_IPM_ARG_SET_MU0(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_stat"))
		{
		TREE_OCP_QP_IPM_ARG_SET_TOL_STAT(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_eq"))
		{
		TREE_OCP_QP_IPM_ARG_SET_TOL_EQ(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_ineq"))
		{
		TREE_OCP_QP_IPM_ARG_SET_TOL_INEQ(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_comp"))
		{
		TREE_OCP_QP_IPM_ARG_SET_TOL_COMP(value, arg);
		}
	else if(hpipm_strcmp(field, "tol_dual_gap"))
		{
		TREE_OCP_QP_IPM_ARG_SET_TOL_DUAL_GAP(value, arg);
		}
	else if(hpipm_strcmp(field, "reg_prim"))
		{
		TREE_OCP_QP_IPM_ARG_SET_REG_PRIM(value, arg);
		}
	else if(hpipm_strcmp(field, "itref_corr_max"))
		{
		TREE_OCP_QP_IPM_ARG_SET_ITREF_CORR_MAX(value, arg);
		}
	else if(hpipm_strcmp(field, "lq_fact"))
		{
		TREE_OCP_QP_IPM_ARG_SET_LQ_FACT(value, arg);
		}
	else if(hpipm_strcmp(field, "kkt_check_mode"))
		{
		TREE_OCP_QP_IPM_ARG_SET_KKT_CHECK_MODE(value, arg);
		}
	else if(hpipm_strcmp(field, "warm_start"))
		{
		TREE_OCP_QP_IPM_ARG_SET_WARM_START(value, arg);
		}
	else if(hpipm_strcmp(field, "pred_corr"))
		{
		TREE_OCP_QP_IPM_ARG_SET_PRED_CORR(value, arg);
		}
	else if(hpipm_strcmp(field, "cond_pred_corr"))
		{
		TREE_OCP_QP_IPM_ARG_SET_COND_PRED_CORR(value, arg);
		}
//	else if(hpipm_strcmp(field, "ric_alg"))
//		{
//		TREE_OCP_QP_IPM_ARG_SET_RIC_ALG(value, arg);
//		}
	else if(hpipm_strcmp(field, "comp_res_exit")) 
		{
		TREE_OCP_QP_IPM_ARG_SET_COMP_RES_EXIT(value, arg);
		}
//	else if(hpipm_strcmp(field, "comp_res_pred"))
//		{
//		TREE_OCP_QP_IPM_ARG_SET_COMP_RES_PRED(value, arg);
//		}
	else if(hpipm_strcmp(field, "lam_min"))
		{
		TREE_OCP_QP_IPM_ARG_SET_LAM_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "t_min"))
		{
		TREE_OCP_QP_IPM_ARG_SET_T_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "tau_min"))
		{
		TREE_OCP_QP_IPM_ARG_SET_TAU_MIN(value, arg);
		}
	else if(hpipm_strcmp(field, "split_step"))
		{
		TREE_OCP_QP_IPM_ARG_SET_SPLIT_STEP(value, arg);
		}
	else if(hpipm_strcmp(field, "m_safe"))
		{
		TREE_OCP_QP_IPM_ARG_SET_M_SAFE(value, arg);
		}
	else if(hpipm_strcmp(field, "t_lam_min"))
		{
		TREE_OCP_QP_IPM_ARG_SET_T_LAM_MIN(value, arg);
		}
	else
		{
#ifdef EXT_DEP
		printf("error: TREE_OCP_QP_IPM_ARG_SET: wrong field %s\n", field);
#endif
		exit(1);	
		}
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_ITER_MAX(int *iter_max, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->iter_max = *iter_max;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_ALPHA_MIN(REAL *alpha_min, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->alpha_min = *alpha_min;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_MU0(REAL *mu0, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->mu0 = *mu0;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_TOL_STAT(REAL *tol_stat, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->res_g_max = *tol_stat;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_TOL_EQ(REAL *tol_eq, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->res_b_max = *tol_eq;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_TOL_INEQ(REAL *tol_ineq, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->res_d_max = *tol_ineq;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_TOL_COMP(REAL *tol_comp, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->res_m_max = *tol_comp;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_TOL_DUAL_GAP(REAL *tol_dual_gap, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->dual_gap_max = *tol_dual_gap;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_REG_PRIM(REAL *reg, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->reg_prim = *reg;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_ITREF_CORR_MAX(int *itref_corr_max, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->itref_corr_max = *itref_corr_max;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_LQ_FACT(int *lq_fact, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->lq_fact = *lq_fact;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_KKT_CHECK_MODE(int *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->kkt_check_mode = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_WARM_START(int *warm_start, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->warm_start = *warm_start;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_PRED_CORR(int *pred_corr, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->pred_corr = *pred_corr;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_COND_PRED_CORR(int *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->cond_pred_corr = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_COMP_DUAL_SOL_EQ(int *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->comp_dual_sol_eq = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_COMP_RES_EXIT(int *comp_res_exit, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->comp_res_exit = *comp_res_exit;
	if(*comp_res_exit!=0)
		arg->comp_dual_sol_eq = 1;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_LAM_MIN(REAL *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->lam_min = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_T_MIN(REAL *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->t_min = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_TAU_MIN(REAL *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->tau_min = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_LAM0_MIN(REAL *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->lam0_min = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_T0_MIN(REAL *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->t0_min = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_SPLIT_STEP(int *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->split_step = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_M_SAFE(REAL *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->m_safe = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_SET_T_LAM_MIN(int *value, struct TREE_OCP_QP_IPM_ARG *arg)
	{
	arg->t_lam_min = *value;
	return;
	}



void TREE_OCP_QP_IPM_ARG_GET(char *field, struct TREE_OCP_QP_IPM_ARG *arg, void *value)
	{
	if(hpipm_strcmp(field, "lam0_min"))
		{
		TREE_OCP_QP_IPM_ARG_GET_LAM0_MIN(arg, value);
		}
	else if(hpipm_strcmp(field, "t0_min"))
		{
		TREE_OCP_QP_IPM_ARG_GET_T0_MIN(arg, value);
		}
	else 
		{
#ifdef EXT_DEP
		printf("error: TREE_OCP_QP_IPM_ARG_GET: wrong field %s\n", field);
#endif
		exit(1);
		}
	return;
	}



void TREE_OCP_QP_IPM_ARG_GET_LAM0_MIN(struct TREE_OCP_QP_IPM_ARG *arg, REAL *value)
	{
	*value = arg->lam0_min;
	return;
	}



void TREE_OCP_QP_IPM_ARG_GET_T0_MIN(struct TREE_OCP_QP_IPM_ARG *arg, REAL *value)
	{
	*value = arg->t0_min;
	return;
	}



hpipm_size_t TREE_OCP_QP_IPM_WS_MEMSIZE(struct TREE_OCP_QP_DIM *dim, struct TREE_OCP_QP_IPM_ARG *arg)
	{

	// stat_max is at least as big as iter_max
	if(arg->iter_max > arg->stat_max)
		arg->stat_max = arg->iter_max;

	// loop index
	int ii;

	// extract ocp qp size
	int Nn = dim->Nn;
	int *nx = dim->nx;
	int *nu = dim->nu;
	int *nb = dim->nb;
	int *ng = dim->ng;
	int *ns = dim->ns;

	// compute core qp size and max size
	int nvt = 0;
	int net = 0;
	int nct = 0;
	int nxM = 0;
	int nuM = 0;
	int nbM = 0;
	int ngM = 0;
	int nsM = 0;
	for(ii=0; ii<Nn-1; ii++)
		{
		nvt += nx[ii]+nu[ii]+2*ns[ii];
		net += nx[ii+1];
		nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
		nxM = nx[ii]>nxM ? nx[ii] : nxM;
		nuM = nu[ii]>nuM ? nu[ii] : nuM;
		nbM = nb[ii]>nbM ? nb[ii] : nbM;
		ngM = ng[ii]>ngM ? ng[ii] : ngM;
		nsM = ns[ii]>nsM ? ns[ii] : nsM;
		}
	nvt += nx[ii]+nu[ii]+2*ns[ii];
	nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
	nxM = nx[ii]>nxM ? nx[ii] : nxM;
	nuM = nu[ii]>nuM ? nu[ii] : nuM;
	nbM = nb[ii]>nbM ? nb[ii] : nbM;
	ngM = ng[ii]>ngM ? ng[ii] : ngM;
	nsM = ns[ii]>nsM ? ns[ii] : nsM;

	hpipm_size_t size = 0;

	size += 1*sizeof(struct CORE_QP_IPM_WORKSPACE);
	size += 1*MEMSIZE_CORE_QP_IPM(nvt, net, nct);

	size += 1*sizeof(struct TREE_OCP_QP_RES_WS); // res_workspace
	size += 1*TREE_OCP_QP_RES_WS_MEMSIZE(dim); // res_workspace

	size += 2*sizeof(struct TREE_OCP_QP); // qp_step qp_itref

	size += 2*sizeof(struct TREE_OCP_QP_SOL); // sol_step sol_itref
	size += 1*TREE_OCP_QP_SOL_MEMSIZE(dim); // sol_itref

	size += 2*sizeof(struct TREE_OCP_QP_RES); // res res_itref
	size += 1*TREE_OCP_QP_RES_MEMSIZE(dim); // res_itref

	size += 9*Nn*sizeof(struct STRVEC); // res_g res_d res_m Gamma gamma Zs_inv sol_step(v,lam,t) 
	size += 3*(Nn-1)*sizeof(struct STRVEC); // res_b Pb sol_step(pi) 
	size += 6*sizeof(struct STRVEC); // tmp_nxM 4*tmp_nbgM tmp_m

	size += 1*Nn*sizeof(struct STRMAT); // L
	if(arg->lq_fact>0)
		size += 1*Nn*sizeof(struct STRMAT); // Lh
	size += 2*sizeof(struct STRMAT); // AL
	if(arg->lq_fact>0)
		size += 1*sizeof(struct STRMAT); // lq0

	size += 1*SIZE_STRVEC(nxM); // tmp_nxM
	size += 4*SIZE_STRVEC(nbM+ngM); // tmp_nbgM
	for(ii=0; ii<Nn-1; ii++) size += 1*SIZE_STRVEC(nx[ii+1]); // Pb
	for(ii=0; ii<Nn; ii++) size += 1*SIZE_STRVEC(2*ns[ii]); // Zs_inv
	for(ii=0; ii<Nn; ii++) size += 2*SIZE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii]); // L
	if(arg->lq_fact>0)
		for(ii=0; ii<Nn; ii++) size += 2*SIZE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii]); // Lh
	size += 2*SIZE_STRMAT(nuM+nxM+1, nxM+ngM>2 ? nxM+ngM : 2); // AL (at least 2 columns: scratch for shared slacks)
	if(arg->lq_fact>0)
		size += 1*SIZE_STRMAT(nuM+nxM, 2*nuM+3*nxM+ngM); // lq0
	size += 1*SIZE_STRVEC(nct); // tmp_m

	if(arg->lq_fact>0)
		size += 1*GELQF_WORKSIZE(nuM+nxM, 2*nuM+3*nxM+ngM); // lq_work0

	int stat_m = 20;
	size += stat_m*(1+arg->stat_max)*sizeof(REAL); // stat

	size += Nn*sizeof(int); // use_hess_fact
	size += 2*Nn*sizeof(int); // slack_cnt_off slack_n_shared
	for(ii=0; ii<Nn; ii++) size += ns[ii]*sizeof(int); // slack_cnt

	size += 1*64; // align once to typical cache line size
	size += 1*8; // align once to 8-byte boundary
	size = (size+63)/64*64; // make multiple of typical cache line size

	return size;

	}



void TREE_OCP_QP_IPM_WS_CREATE(struct TREE_OCP_QP_DIM *dim, struct TREE_OCP_QP_IPM_ARG *arg, struct TREE_OCP_QP_IPM_WS *workspace, void *mem)
	{

	// loop index
	int ii;

	// zero memory (to avoid corrupted memory like e.g. NaN)
	hpipm_size_t memsize = TREE_OCP_QP_IPM_WS_MEMSIZE(dim, arg);
	hpipm_zero_memset(memsize, mem);

	// extract ocp qp size
	int Nn = dim->Nn;
	int *nx = dim->nx;
	int *nu = dim->nu;
	int *nb = dim->nb;
	int *ng = dim->ng;
	int *ns = dim->ns;


	// compute core qp size and max size
	int nvt = 0;
	int net = 0;
	int nct = 0;
	int nxM = 0;
	int nuM = 0;
	int nbM = 0;
	int ngM = 0;
	int nsM = 0;
	for(ii=0; ii<Nn-1; ii++)
		{
		nvt += nx[ii]+nu[ii]+2*ns[ii];
		net += nx[ii+1];
		nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
		nxM = nx[ii]>nxM ? nx[ii] : nxM;
		nuM = nu[ii]>nuM ? nu[ii] : nuM;
		nbM = nb[ii]>nbM ? nb[ii] : nbM;
		ngM = ng[ii]>ngM ? ng[ii] : ngM;
		nsM = ns[ii]>nsM ? ns[ii] : nsM;
		}
	nvt += nx[ii]+nu[ii]+2*ns[ii];
	nct += 2*nb[ii]+2*ng[ii]+2*ns[ii];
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
	struct TREE_OCP_QP_RES *res_ptr = (struct TREE_OCP_QP_RES *) sr_ptr;
	workspace->res = res_ptr;
	res_ptr += 1;
	workspace->res_itref = res_ptr;
	res_ptr += 1;


	// res workspace struct
	struct TREE_OCP_QP_RES_WS *res_ws_ptr = (struct TREE_OCP_QP_RES_WS *) res_ptr;
	workspace->res_workspace = res_ws_ptr;
	res_ws_ptr += 1;


	// qp sol struct
	struct TREE_OCP_QP_SOL *qp_sol_ptr = (struct TREE_OCP_QP_SOL *) res_ws_ptr;

	workspace->sol_step = qp_sol_ptr;
	qp_sol_ptr += 1;
	workspace->sol_itref = qp_sol_ptr;
	qp_sol_ptr += 1;


	// qp struct
	struct TREE_OCP_QP *qp_ptr = (struct TREE_OCP_QP *) qp_sol_ptr;

	workspace->qp_step = qp_ptr;
	qp_ptr += 1;
	workspace->qp_itref = qp_ptr;
	qp_ptr += 1;


	// matrix struct
	struct STRMAT *sm_ptr = (struct STRMAT *) qp_ptr;

	workspace->L = sm_ptr;
	sm_ptr += Nn;
	if(arg->lq_fact>0)
		{
		workspace->Lh = sm_ptr;
		sm_ptr += Nn;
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

	workspace->sol_step->ux = sv_ptr;
	sv_ptr += Nn;
	workspace->sol_step->pi = sv_ptr;
	sv_ptr += Nn-1;
	workspace->sol_step->lam = sv_ptr;
	sv_ptr += Nn;
	workspace->sol_step->t = sv_ptr;
	sv_ptr += Nn;
	workspace->res->res_g = sv_ptr;
	sv_ptr += Nn;
	workspace->res->res_b = sv_ptr;
	sv_ptr += Nn-1;
	workspace->res->res_d = sv_ptr;
	sv_ptr += Nn;
	workspace->res->res_m = sv_ptr;
	sv_ptr += Nn;
	workspace->Gamma = sv_ptr;
	sv_ptr += Nn;
	workspace->gamma = sv_ptr;
	sv_ptr += Nn;
	workspace->Pb = sv_ptr;
	sv_ptr += Nn-1;
	workspace->Zs_inv = sv_ptr;
	sv_ptr += Nn;
	workspace->tmp_nxM = sv_ptr;
	sv_ptr += 1;
	workspace->tmp_nbgM = sv_ptr;
	sv_ptr += 4;
	workspace->tmp_m = sv_ptr;
	sv_ptr += 1;


	// align to 8-byte boundary
	hpipm_size_t s_ptr = (hpipm_size_t) sv_ptr;
	s_ptr = (s_ptr+7)/8*8;


	// double/float stuff
	REAL *d_ptr = (REAL *) s_ptr;

	workspace->stat = d_ptr;
	int stat_m = 20;
	d_ptr += stat_m*(1+arg->stat_max);

	// int stuff
	int *i_ptr = (int *) d_ptr;

	workspace->use_hess_fact = i_ptr;
	i_ptr += Nn;

	workspace->slack_cnt_off = i_ptr;
	i_ptr += Nn;

	workspace->slack_n_shared = i_ptr;
	i_ptr += Nn;

	workspace->slack_cnt = i_ptr;
	for(ii=0; ii<Nn; ii++)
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

	TREE_OCP_QP_SOL_CREATE(dim, workspace->sol_itref, c_ptr);
	c_ptr += workspace->sol_itref->memsize;

	TREE_OCP_QP_RES_CREATE(dim, workspace->res_itref, c_ptr);
	c_ptr += workspace->res_itref->memsize;

	TREE_OCP_QP_RES_WS_CREATE(dim, workspace->res_workspace, c_ptr);
	c_ptr += workspace->res_workspace->memsize;

	for(ii=0; ii<Nn; ii++)
		{
		CREATE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii], workspace->L+ii, c_ptr);
		c_ptr += (workspace->L+ii)->memsize;
		}

	if(arg->lq_fact>0)
		{
		for(ii=0; ii<Nn; ii++)
			{
			CREATE_STRMAT(nu[ii]+nx[ii]+1, nu[ii]+nx[ii], workspace->Lh+ii, c_ptr);
			c_ptr += (workspace->Lh+ii)->memsize;
			}
		}

	CREATE_STRMAT(nuM+nxM+1, nxM+ngM>2 ? nxM+ngM : 2, workspace->AL+0, c_ptr);
	c_ptr += (workspace->AL+0)->memsize;

	CREATE_STRMAT(nuM+nxM+1, nxM+ngM>2 ? nxM+ngM : 2, workspace->AL+1, c_ptr);
	c_ptr += (workspace->AL+1)->memsize;

	if(arg->lq_fact>0)
		{
		CREATE_STRMAT(nuM+nxM, 2*nuM+3*nxM+ngM, workspace->lq0, c_ptr);
		c_ptr += (workspace->lq0)->memsize;
		}

	for(ii=0; ii<Nn-1; ii++)
		{
		CREATE_STRVEC(nx[ii+1], workspace->Pb+ii, c_ptr);
		c_ptr += (workspace->Pb+ii)->memsize;
		}

	for(ii=0; ii<Nn; ii++)
		{
		CREATE_STRVEC(2*ns[ii], workspace->Zs_inv+ii, c_ptr);
		c_ptr += (workspace->Zs_inv+ii)->memsize;
		}

	CREATE_STRVEC(nxM, workspace->tmp_nxM, c_ptr);
	c_ptr += workspace->tmp_nxM->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+0, c_ptr);
	c_ptr += (workspace->tmp_nbgM+0)->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+1, c_ptr);
	c_ptr += (workspace->tmp_nbgM+1)->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+2, c_ptr);
	c_ptr += (workspace->tmp_nbgM+2)->memsize;

	CREATE_STRVEC(nbM+ngM, workspace->tmp_nbgM+3, c_ptr);
	c_ptr += (workspace->tmp_nbgM+3)->memsize;

	CREATE_STRVEC(nct, workspace->tmp_m, c_ptr);
	c_ptr += SIZE_STRVEC(nct);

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
	for(ii=0; ii<Nn; ii++)
		{
		CREATE_STRVEC(nu[ii]+nx[ii]+2*ns[ii], workspace->sol_step->ux+ii, c_ptr);
		c_ptr += (nu[ii]+nx[ii])*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->dpi;
	for(ii=0; ii<Nn-1; ii++)
		{
		CREATE_STRVEC(nx[ii+1], workspace->sol_step->pi+ii, c_ptr);
		c_ptr += (nx[ii+1])*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->dlam;
	for(ii=0; ii<Nn; ii++)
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
	for(ii=0; ii<Nn; ii++)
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
	for(ii=0; ii<Nn; ii++)
		{
		CREATE_STRVEC(nu[ii]+nx[ii]+2*ns[ii], workspace->res->res_g+ii, c_ptr);
		c_ptr += (nu[ii]+nx[ii])*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		c_ptr += ns[ii]*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->res_b;
	for(ii=0; ii<Nn-1; ii++)
		{
		CREATE_STRVEC(nx[ii+1], workspace->res->res_b+ii, c_ptr);
		c_ptr += (nx[ii+1])*sizeof(REAL);
		}
	//
	c_ptr = (char *) cws->res_d;
	for(ii=0; ii<Nn; ii++)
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
	for(ii=0; ii<Nn; ii++)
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
	for(ii=0; ii<Nn; ii++)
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
	for(ii=0; ii<Nn; ii++)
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
	for(ii=0; ii<Nn; ii++)
		workspace->use_hess_fact[ii] = 0;

	workspace->use_Pb = 0;

	// cache stuff
	workspace->lq_fact = arg->lq_fact;

	workspace->memsize = memsize; //MEMSIZE_TREE_OCP_QP_IPM(dim, arg);

#if defined(RUNTIME_CHECKS)
	if(c_ptr > ((char *) mem) + workspace->memsize)
		{
#ifdef EXT_DEP
		printf("\nCreate_tree_ocp_qp_ipm: outsize memory bounds!\n\n");
#endif
		exit(1);
		}
#endif


	return;

	}



void TREE_OCP_QP_IPM_GET_STATUS(struct TREE_OCP_QP_IPM_WS *ws, int *status)
	{
	*status = ws->status;
	return;
	}



void TREE_OCP_QP_IPM_GET_ITER(struct TREE_OCP_QP_IPM_WS *ws, int *iter)
	{
	*iter = ws->iter;
	return;
	}



void TREE_OCP_QP_IPM_GET_MAX_RES_STAT(struct TREE_OCP_QP_IPM_WS *ws, REAL *res_stat)
	{
	*res_stat = ws->qp_res[0];
	return;
	}



void TREE_OCP_QP_IPM_GET_MAX_RES_EQ(struct TREE_OCP_QP_IPM_WS *ws, REAL *res_eq)
	{
	*res_eq = ws->qp_res[1];
	return;
	}



void TREE_OCP_QP_IPM_GET_MAX_RES_INEQ(struct TREE_OCP_QP_IPM_WS *ws, REAL *res_ineq)
	{
	*res_ineq = ws->qp_res[2];
	return;
	}



void TREE_OCP_QP_IPM_GET_MAX_RES_COMP(struct TREE_OCP_QP_IPM_WS *ws, REAL *res_comp)
	{
	*res_comp = ws->qp_res[3];
	return;
	}



void TREE_OCP_QP_IPM_GET_DUAL_GAP(struct TREE_OCP_QP_IPM_WS *ws, REAL *dual_gap)
	{
	*dual_gap = ws->res->dual_gap;
	return;
	}



void TREE_OCP_QP_IPM_GET_OBJ(struct TREE_OCP_QP_IPM_WS *ws, REAL *obj)
	{
	*obj = ws->res->obj;
	}



void TREE_OCP_QP_IPM_GET_STAT(struct TREE_OCP_QP_IPM_WS *ws, REAL **stat)
	{
	*stat = ws->stat;
	}



void TREE_OCP_QP_IPM_GET_STAT_M(struct TREE_OCP_QP_IPM_WS *ws, int *stat_m)
	{
	*stat_m = ws->stat_m;
	}



void TREE_OCP_QP_INIT_VAR(struct TREE_OCP_QP *qp, struct TREE_OCP_QP_SOL *qp_sol, struct TREE_OCP_QP_IPM_ARG *arg, struct TREE_OCP_QP_IPM_WS *ws)
	{

//	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;
	
	// loop index
	int ii, jj, idx;

	//
	int Nn = qp->dim->Nn;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	REAL mu0 = arg->mu0;

	//
	REAL *ux, *pi, *d_lb, *d_ub, *d_lg, *d_ug, *lam_lb, *lam_ub, *lam_lg, *lam_ug, *t_lb, *t_ub, *t_lg, *t_ug, *d_lb_mask, *d_ub_mask, *d_lg_mask, *d_ug_mask;
	int *idxb;

	REAL thr0 = 1e-1;

	// hot start: keep initial solution as it is
	if(arg->warm_start>=3)
		{
		REAL lam0_min = arg->lam0_min;
		REAL t0_min = arg->t0_min;
		for(ii=0; ii<Nn; ii++)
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
		for(ii=0; ii<Nn; ii++)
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
		for(ii=0; ii<Nn; ii++)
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
//		// warm start (keep u and x in solution)
//		for(ii=0; ii<Nn; ii++)
//			{
//			ux = qp_sol->ux[ii].pa;
//			for(jj=nu[ii]+nx[ii]; jj<nu[ii]+nx[ii]+2*ns[ii]; jj++)
//				{
//				ux[jj] = 0.0;
//				}
//			}
//		}
	
	// pi
	for(ii=0; ii<Nn-1; ii++)
		{
		idx = ii+1;
		pi = qp_sol->pi[ii].pa;
		for(jj=0; jj<nx[idx]; jj++)
			{
			pi[jj] = 0.0;
			}
		}
	
	if(arg->t0_init==0) // sqrt(mu0)
		{
		REAL sqmu0 = sqrt(mu0);
		for(ii=0; ii<Nn; ii++)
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
		for(ii=0; ii<Nn; ii++)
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
		for(ii=0; ii<Nn; ii++)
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
	else //heuristic for primal feasibility
		{

		// box constraints
		for(ii=0; ii<Nn; ii++)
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
						ux[idxb[jj]] = 0.5*(d_lb0 + d_ub0);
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
			}

		// general constraints
		for(ii=0; ii<Nn; ii++)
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
			}

		// soft constraints
		for(ii=0; ii<Nn; ii++)
			{
			lam_lb = qp_sol->lam[ii].pa+2*nb[ii]+2*ng[ii];
			lam_ub = qp_sol->lam[ii].pa+2*nb[ii]+2*ng[ii]+ns[ii];
			t_lb = qp_sol->t[ii].pa+2*nb[ii]+2*ng[ii];
			t_ub = qp_sol->t[ii].pa+2*nb[ii]+2*ng[ii]+ns[ii];
			for(jj=0; jj<ns[ii]; jj++)
				{
				t_lb[jj] = 1.0; // thr0;
				t_ub[jj] = 1.0; // thr0;
				lam_lb[jj] = mu0/t_lb[jj];
				lam_ub[jj] = mu0/t_ub[jj];
				}
			}

		}

	return;

	}



void TREE_OCP_QP_IPM_ABS_STEP(int kk, struct TREE_OCP_QP *qp, struct TREE_OCP_QP_SOL *qp_sol, struct TREE_OCP_QP_IPM_ARG *arg, struct TREE_OCP_QP_IPM_WS *ws)
	{
	
	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	int Nn = qp->dim->Nn;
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
	TREE_OCP_QP_FACT_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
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
		//for(ii=0; ii<Nn; ii++)
		//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
		VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
		VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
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
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+3] = cws->sigma;

		COMPUTE_CENTERING_CORRECTION_QP(cws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
			}

		// fact and solve kkt
		ws->use_Pb = 1;
		TREE_OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);

		// compute step
		AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
		AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
		AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
		AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<Nn; ii++)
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
				TREE_OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
				// compute step
				AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
				AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
				AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				if(ws->mask_constr)
					{
					// mask out disregarded constraints
					//for(ii=0; ii<Nn; ii++)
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



void TREE_OCP_QP_IPM_DELTA_STEP(int kk, struct TREE_OCP_QP *qp, struct TREE_OCP_QP_SOL *qp_sol, struct TREE_OCP_QP_IPM_ARG *arg, struct TREE_OCP_QP_IPM_WS *ws)
	{

//d_ocp_qp_print(qp->dim, qp);
//d_ocp_qp_sol_print(qp->dim, qp_sol);
//exit(1);
	// dim
	int Nn = qp->dim->Nn;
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
		TREE_OCP_QP_FACT_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<Nn; ii++)
			//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			}
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+13] = 0;
		}
	else if(ws->lq_fact==1 & force_lq==0)
		{

		// syrk+chol, switch to lq when needed
		TREE_OCP_QP_FACT_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<Nn; ii++)
			//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			}

		// compute res of linear system
		if(arg->kkt_check_mode==1)
			{
			// only res_g and res_b: res_d and res_m hold by construction of the step, up to rounding
			TREE_OCP_QP_RES_COMPUTE_LIN_GB(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			ws->res_itref->res_max[2] = 0.0;
			ws->res_itref->res_max[3] = 0.0;
			}
		else
			{
			TREE_OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			}
		//if(ws->mask_constr)
		//	{
		//	// mask out disregarded constraints
		//	//for(ii=0; ii<Nn; ii++)
		//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
		//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
		//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
		//	}
		itref_qp_norm[0] = ws->res_itref->res_max[0];
		itref_qp_norm[1] = ws->res_itref->res_max[1];
		itref_qp_norm[2] = ws->res_itref->res_max[2];
		itref_qp_norm[3] = ws->res_itref->res_max[3];

		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+13] = 0;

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
			TREE_OCP_QP_FACT_LQ_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<Nn; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			// switch to lq
			force_lq = 1;

			if(kk+1<ws->stat_max)
				stat[stat_m*(kk+1)+13] = 1;

			}

		}
	else // ws->lq_fact==2
		{

		TREE_OCP_QP_FACT_LQ_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<Nn; ii++)
			//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
			VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			}
		if(kk+1<ws->stat_max)
			stat[stat_m*(kk+1)+13] = 1;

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
			if(arg->kkt_check_mode==1)
				{
				// only res_g and res_b: res_d and res_m hold by construction of the step, up to rounding
				TREE_OCP_QP_RES_COMPUTE_LIN_GB(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				ws->res_itref->res_max[2] = 0.0;
				ws->res_itref->res_max[3] = 0.0;
				}
			else
				{
				TREE_OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				}
			//if(ws->mask_constr)
			//	{
			//	// mask out disregarded constraints
			//	//for(ii=0; ii<=N; ii++)
			//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
			//	}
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

			if(arg->kkt_check_mode==1 & itref0==0)
				{
				// the refinement step needs the full residual: add res_d and res_m
				TREE_OCP_QP_RES_COMPUTE_LIN_DM(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				}

			ws->use_Pb = 0;
			TREE_OCP_QP_SOLVE_KKT_STEP(ws->qp_itref, ws->sol_itref, arg, ws);
			if(ws->mask_constr)
				{
				// mask out disregarded constraints
				//for(ii=0; ii<=N; ii++)
				//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
				VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				}

			for(ii=0; ii<Nn; ii++)
				AXPY(nu[ii]+nx[ii]+2*ns[ii], 1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
			for(ii=0; ii<Nn-1; ii++)
				AXPY(nx[ii+1], 1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
			for(ii=0; ii<Nn; ii++)
				AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
			for(ii=0; ii<Nn; ii++)
				AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

			itref_qp_norm0[0] = itref_qp_norm[0];
			itref_qp_norm0[1] = itref_qp_norm[1];
			itref_qp_norm0[2] = itref_qp_norm[2];
			itref_qp_norm0[3] = itref_qp_norm[3];
			REAL max_itref_qp_norm0 = max_itref_qp_norm;

			TREE_OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			//if(ws->mask_constr)
			//	{
			//	// mask out disregarded constraints
			//	//for(ii=0; ii<=N; ii++)
			//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
			//	}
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
				for(ii=0; ii<Nn; ii++)
					AXPY(nu[ii]+nx[ii]+2*ns[ii], -1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
				for(ii=0; ii<Nn-1; ii++)
					AXPY(nx[ii+1], -1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
				for(ii=0; ii<Nn; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], -1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
				for(ii=0; ii<Nn; ii++)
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
		stat[stat_m*(kk+1)+14] = itref0;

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

		COMPUTE_CENTERING_CORRECTION_QP(cws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
			}

		// fact and solve kkt
		ws->use_Pb = 1;
		TREE_OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
		if(ws->mask_constr)
			{
			// mask out disregarded constraints
			//for(ii=0; ii<Nn; ii++)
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

//				if(cws->mu_aff > 2.0*cws->mu)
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
				TREE_OCP_QP_SOLVE_KKT_STEP(ws->qp_step, ws->sol_step, arg, ws);
				if(ws->mask_constr)
					{
					// mask out disregarded constraints
					//for(ii=0; ii<Nn; ii++)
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

		iter_ref_step = 0;
		if(arg->itref_corr_max>0)
			{

			if(arg->kkt_check_mode==1)
				{
				// only res_g and res_b: res_d and res_m hold by construction of the step, up to rounding
				TREE_OCP_QP_RES_COMPUTE_LIN_GB(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				ws->res_itref->res_max[2] = 0.0;
				ws->res_itref->res_max[3] = 0.0;
				}
			else
				{
				TREE_OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				}
			//if(ws->mask_constr)
			//	{
			//	// mask out disregarded constraints
			//	//for(ii=0; ii<=N; ii++)
			//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
			//	}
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

				if(arg->kkt_check_mode==1 & itref1==0)
					{
					// the refinement step needs the full residual: add res_d and res_m
					TREE_OCP_QP_RES_COMPUTE_LIN_DM(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
					}

				ws->use_Pb = 0;
				TREE_OCP_QP_SOLVE_KKT_STEP(ws->qp_itref, ws->sol_itref, arg, ws);
				if(ws->mask_constr)
					{
					// mask out disregarded constraints
					//for(ii=0; ii<=N; ii++)
					//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii], ws->sol_step->ux+ii, nu[ii]+nx[ii]);
					VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);
					VECMUL(cws->nc, qp->d_mask, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
					}
				iter_ref_step = 1;

				for(ii=0; ii<Nn; ii++)
					AXPY(nu[ii]+nx[ii]+2*ns[ii], 1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
				for(ii=0; ii<Nn-1; ii++)
					AXPY(nx[ii+1], 1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
				for(ii=0; ii<Nn; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
				for(ii=0; ii<Nn; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

				itref_qp_norm0[0] = itref_qp_norm[0];
				itref_qp_norm0[1] = itref_qp_norm[1];
				itref_qp_norm0[2] = itref_qp_norm[2];
				itref_qp_norm0[3] = itref_qp_norm[3];
				REAL max_itref_qp_norm0 = max_itref_qp_norm;

				TREE_OCP_QP_RES_COMPUTE_LIN(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
				//if(ws->mask_constr)
				//	{
				//	// mask out disregarded constraints
				//	//for(ii=0; ii<=N; ii++)
				//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii], ws->res_itref->res_g+ii, nu[ii]+nx[ii]);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_d, 0, ws->res_itref->res_d, 0);
				//	VECMUL(cws->nc, qp->d_mask, 0, ws->res_itref->res_m, 0, ws->res_itref->res_m, 0);
				//	}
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
					for(ii=0; ii<Nn; ii++)
						AXPY(nu[ii]+nx[ii]+2*ns[ii], -1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
					for(ii=0; ii<Nn-1; ii++)
						AXPY(nx[ii+1], -1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
					for(ii=0; ii<Nn; ii++)
						AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], -1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
					for(ii=0; ii<Nn; ii++)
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
	UPDATE_VAR_QP(cws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		VECMUL(cws->nc, qp->d_mask, 0, qp_sol->lam, 0, qp_sol->lam, 0);
		}

	return;

	}



void TREE_OCP_QP_IPM_SOLVE(struct TREE_OCP_QP *qp, struct TREE_OCP_QP_SOL *qp_sol, struct TREE_OCP_QP_IPM_ARG *arg, struct TREE_OCP_QP_IPM_WS *ws)
	{

#if 0
	TREE_OCP_QP_DIM_PRINT(qp->dim);
	TREE_OCP_QP_PRINT(qp->dim, qp);
#endif

	// dim
	int Nn = qp->dim->Nn;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	struct CORE_QP_IPM_WORKSPACE *cws = ws->core_workspace;

	int kk, ii;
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
	for(ii=0; ii<Nn; ii++)
		{
		ws->use_hess_fact[ii] = 0;
		ws->slack_n_shared[ii] = -1; // recomputed at the first factorization of each node
		}
	ws->use_Pb = 0;
//	ws->valid_ric_vec = 0;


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
		cws->nc_mask_inv = 1.0/nc_mask;
		ws->res_workspace->nc_mask_inv = 1.0/nc_mask;
		}
	ws->res_workspace->valid_nc_mask = 1; // set to avoid mask_constr and nc_mask_inv recomputation in res


	// no constraints
	if(cws->nc==0 | mask_unconstr==1)
		{
//		ws->valid_ric_vec = 1;
		TREE_OCP_QP_FACT_SOLVE_KKT_UNCONSTR(qp, qp_sol, arg, ws);
		if(arg->comp_res_exit)
			{
			TREE_OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
			// XXX no constraints, so no mask
			//ws->res->res_mu = ws->res->res_mu_sum * cws->nc_mask_inv;
			cws->mu = ws->res->res_mu;
			if(0<ws->stat_max)
				{
				stat[6] = qp_res_max[0];
				stat[7] = qp_res_max[1];
				stat[8] = qp_res_max[2];
				stat[9] = qp_res_max[3];
				stat[10] = ws->res->obj;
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
	TREE_OCP_QP_INIT_VAR(qp, qp_sol, arg, ws);
	if(ws->mask_constr)
		{
		// mask out disregarded constraints
		//VECMUL(cws->nc, qp->d_mask, 0, qp_sol->t, 0, qp_sol->t, 0); // XXX keep for all components t>0
		VECMUL(cws->nc, qp->d_mask, 0, qp_sol->lam, 0, qp_sol->lam, 0);
		}
	// backup initial guess in core, for use in case it is already optimal
	BACKUP_VAR_QP(cws);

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
//		ws->qp_step->idxe = qp->idxe;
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

//		ws->valid_ric_vec = 1;


		//mu = VECMULDOT(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->tmp_m, 0);
		VECMUL(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->res->res_m, 0);
		AXPY(cws->nc, -1.0, qp->m, 0, ws->res->res_m, 0, ws->res->res_m, 0); // TODO not necessary if m is zero
		if(ws->mask_constr)
			VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0); // TODO not necessary if m is zero
		VECNRM_1(cws->nc, ws->res->res_m, 0, &mu);
		//mu /= cws->nc;
		mu *= cws->nc_mask_inv;
		cws->mu = mu;

		// IPM loop (absolute formulation)
		for(kk=0; \
				kk < arg->iter_max & \
				cws->alpha_prim > arg->alpha_min & \
				cws->alpha_dual > arg->alpha_min & \
				fabs(mu-tau_min) > arg->res_m_max \
				; kk++)
			{

			// compute delta step
			TREE_OCP_QP_IPM_ABS_STEP(kk, qp, qp_sol, arg, ws);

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
				stat[stat_m*(kk+1)+6] = mu;

			}

		if(arg->comp_res_exit & arg->comp_dual_sol_eq)
			{
			// compute residuals
			TREE_OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
			//if(ws->mask_constr)
			//	{
			//	// mask out disregarded constraints
			//	//for(ii=0; ii<Nn; ii++)
			//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res->res_g+ii, nu[ii]+nx[ii], ws->res->res_g+ii, nu[ii]+nx[ii]);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_d, 0, ws->res->res_d, 0);
			//	VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
			//	}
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
	TREE_OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
	//if(ws->mask_constr)
	//	{
	//	// mask out disregarded constraints
	//	//for(ii=0; ii<Nn; ii++)
	//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res->res_g+ii, nu[ii]+nx[ii], ws->res->res_g+ii, nu[ii]+nx[ii]);
	//	VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_d, 0, ws->res->res_d, 0);
	//	VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
	//	}
	///ws->res->res_mu = ws->res->res_mu_sum * cws->nc_mask_inv;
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
	for(kk=0; kk < arg->iter_max & \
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
		TREE_OCP_QP_IPM_DELTA_STEP(kk, qp, qp_sol, arg, ws);

		// compute residuals
		TREE_OCP_QP_RES_COMPUTE(qp, qp_sol, ws->res, ws->res_workspace);
		//if(ws->mask_constr)
		//	{
		//	// mask out disregarded constraints
		//	//for(ii=0; ii<Nn; ii++)
		//	//	VECMUL(2*ns[ii], qp->d_mask+ii, 2*nb[ii]+2*ng[ii], ws->res->res_g+ii, nu[ii]+nx[ii], ws->res->res_g+ii, nu[ii]+nx[ii]);
		//	VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_d, 0, ws->res->res_d, 0);
		//	VECMUL(cws->nc, qp->d_mask, 0, ws->res->res_m, 0, ws->res->res_m, 0);
		//	}
		//ws->res->res_mu = ws->res->res_mu_sum * cws->nc_mask_inv;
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

		}

set_status:

	// reset to guard against changes in d_mask
	ws->res_workspace->valid_nc_mask = 0;

	// save info before return
	ws->iter = kk;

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
	else if(cws->mu != cws->mu)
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

call_return:

	// TODO compute objective

	// return
	return;

	}



#if 0
int SOLVE_TREE_OCP_QP_IPM(struct TREE_OCP_QP *qp, struct TREE_OCP_QP_SOL *qp_sol, struct TREE_OCP_QP_IPM_ARG *arg, struct TREE_OCP_QP_IPM_WS *ws)
	{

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

	// alias members of qp_step
	ws->qp_step->dim = qp->dim;
	ws->qp_step->RSQrq = qp->RSQrq;
	ws->qp_step->BAbt = qp->BAbt;
	ws->qp_step->DCt = qp->DCt;
	ws->qp_step->Z = qp->Z;
	ws->qp_step->idxb = qp->idxb;
//	ws->qp_step->idxs = qp->idxs;
	ws->qp_step->idxs_rev = qp->idxs_rev;
	ws->qp_step->rqz = ws->res->res_g;
	ws->qp_step->b = ws->res->res_b;
	ws->qp_step->d = ws->res->res_d;
	ws->qp_step->m = ws->res->res_m;

	// alias members of qp_step
	ws->qp_itref->dim = qp->dim;
	ws->qp_itref->RSQrq = qp->RSQrq;
	ws->qp_itref->BAbt = qp->BAbt;
	ws->qp_itref->DCt = qp->DCt;
	ws->qp_itref->Z = qp->Z;
	ws->qp_itref->idxb = qp->idxb;
//	ws->qp_itref->idxs = qp->idxs;
	ws->qp_itref->idxs_rev = qp->idxs_rev;
	ws->qp_itref->rqz = ws->res_itref->res_g;
	ws->qp_itref->b = ws->res_itref->res_b;
	ws->qp_itref->d = ws->res_itref->res_d;
	ws->qp_itref->m = ws->res_itref->res_m;

	// alias members of qp_itref

	// no constraints
	if(cws->nc==0)
		{
		FACT_SOLVE_KKT_UNCONSTR_TREE_OCP_QP(qp, qp_sol, arg, ws);
		COMPUTE_RES_TREE_OCP_QP(qp, qp_sol, ws->res, ws->res_workspace);
		cws->mu = ws->res->res_mu;
		ws->iter = 0;
		return 0;
		}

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

	REAL *qp_res = ws->qp_res;
	qp_res[0] = 0;
	qp_res[1] = 0;
	qp_res[2] = 0;
	qp_res[3] = 0;

	int Nn = qp->dim->Nn;
	int *nx = qp->dim->nx;
	int *nu = qp->dim->nu;
	int *nb = qp->dim->nb;
	int *ng = qp->dim->ng;
	int *ns = qp->dim->ns;

	int kk, ii, itref0=0, itref1=0, iter_ref_step;
	REAL tmp;
	REAL mu_aff0, mu;

	// init solver
	INIT_VAR_TREE_OCP_QP(qp, qp_sol, arg, ws);

	cws->alpha = 1.0;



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
//		ws->qp_step->idxs = qp->idxs;
		ws->qp_step->idxs_rev = qp->idxs_rev;
		ws->qp_step->rqz = qp->rqz;
		ws->qp_step->b = qp->b;
		ws->qp_step->d = qp->d;
		ws->qp_step->m = ws->tmp_m;

		// alias core workspace
		cws->res_m = ws->qp_step->m->pa;
		cws->res_m_bkp = ws->qp_step->m->pa;

		mu = VECMULDOT(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->tmp_m, 0);
		mu /= cws->nc;
		cws->mu = mu;

		// IPM loop (absolute formulation)
		for(kk=0; \
				kk<arg->iter_max & \
				cws->alpha>arg->alpha_min & \
				mu>arg->res_m_max; kk++)
			{

			VECSC(cws->nc, -1.0, ws->tmp_m, 0);

			// fact solve
			FACT_SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);
//blasfeo_print_tran_dvec(cws->nv, ws->sol_step->ux, 0);

			// compute step
			AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
			AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
			AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
			AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);

			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk<ws->stat_max)
				ws->stat[5*kk+0] = cws->alpha;

			// Mehrotra's predictor-corrector
			if(arg->pred_corr==1)
				{
				// mu_aff
				COMPUTE_MU_AFF_QP(cws);
				if(kk<ws->stat_max)
					ws->stat[5*kk+1] = cws->mu_aff;

				tmp = cws->mu_aff/cws->mu;
				cws->sigma = tmp*tmp*tmp;
				if(kk<ws->stat_max)
					ws->stat[5*kk+2] = cws->sigma;

				COMPUTE_CENTERING_CORRECTION_QP(cws);

				// fact and solve kkt
				ws->use_Pb = 1;
				SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

				// compute step
				AXPY(cws->nv, -1.0, qp_sol->ux, 0, ws->sol_step->ux, 0, ws->sol_step->ux, 0);
				AXPY(cws->ne, -1.0, qp_sol->pi, 0, ws->sol_step->pi, 0, ws->sol_step->pi, 0);
				AXPY(cws->nc, -1.0, qp_sol->lam, 0, ws->sol_step->lam, 0, ws->sol_step->lam, 0);
				AXPY(cws->nc, -1.0, qp_sol->t, 0, ws->sol_step->t, 0, ws->sol_step->t, 0);

				// alpha
				COMPUTE_ALPHA_QP(cws);
				if(kk<ws->stat_max)
					ws->stat[5*kk+3] = cws->alpha;

				}

			//
			UPDATE_VAR_QP(cws);

			// compute mu
			mu = VECMULDOT(cws->nc, qp_sol->lam, 0, qp_sol->t, 0, ws->tmp_m, 0);
			mu /= cws->nc;
			cws->mu = mu;
			if(kk<ws->stat_max)
				ws->stat[5*kk+4] = mu;

	//		exit(1);

			}

		if(arg->comp_res_exit & arg->comp_dual_sol_eq)
			{
			// compute residuals
			COMPUTE_RES_TREE_OCP_QP(qp, qp_sol, ws->res, ws->res_workspace);

			// compute infinity norm of residuals
			VECNRM_INF(cws->nv, &str_res_g, 0, &qp_res[0]);
			VECNRM_INF(cws->ne, &str_res_b, 0, &qp_res[1]);
			VECNRM_INF(cws->nc, &str_res_d, 0, &qp_res[2]);
			VECNRM_INF(cws->nc, &str_res_m, 0, &qp_res[3]);
			}

		ws->iter = kk;

		// max iteration number reached
		if(kk == arg->iter_max)
			return 1;

		// min step lenght
		if(cws->alpha <= arg->alpha_min)
			return 2;

		// NaN in the solution
	#ifdef USE_C99_MATH
		if(isnan(cws->mu))
			return 3;
	#else
		if(cws->mu != cws->mu)
			return 3;
	#endif

		// normal return
		return 0;

		}



	// compute residuals
	COMPUTE_RES_TREE_OCP_QP(qp, qp_sol, ws->res, ws->res_workspace);
	BACKUP_RES_M(cws);
	cws->mu = ws->res->res_mu;

	// compute infinity norm of residuals
	VECNRM_INF(cws->nv, &str_res_g, 0, &qp_res[0]);
	VECNRM_INF(cws->ne, &str_res_b, 0, &qp_res[1]);
	VECNRM_INF(cws->nc, &str_res_d, 0, &qp_res[2]);
	VECNRM_INF(cws->nc, &str_res_m, 0, &qp_res[3]);

	REAL itref_qp_norm[4] = {0,0,0,0};
	REAL itref_qp_norm0[4] = {0,0,0,0};
	int ndp0, ndp1;

	int force_lq = 0;


	// IPM loop
	for(kk=0; kk<arg->iter_max & \
			cws->alpha>arg->alpha_min & \
			(qp_res[0]>arg->res_g_max | \
			qp_res[1]>arg->res_b_max | \
			qp_res[2]>arg->res_d_max | \
			qp_res[3]>arg->res_m_max); kk++)
		{

		// fact and solve kkt
		if(arg->lq_fact==0)
			{

			// syrk+cholesky
			FACT_SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

			}
		else if(arg->lq_fact==1 & force_lq==0)
			{

			// syrk+chol, switch to lq when needed
			FACT_SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

			// compute res of linear system
			COMPUTE_LIN_RES_TREE_OCP_QP(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);
			VECNRM_INF(cws->nv, ws->res_itref->res_g, 0, &itref_qp_norm[0]);
			VECNRM_INF(cws->ne, ws->res_itref->res_b, 0, &itref_qp_norm[1]);
			VECNRM_INF(cws->nc, ws->res_itref->res_d, 0, &itref_qp_norm[2]);
			VECNRM_INF(cws->nc, ws->res_itref->res_m, 0, &itref_qp_norm[3]);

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
				FACT_LQ_SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

				// switch to lq
				force_lq = 1;

				}

			}
		else // arg->lq_fact==2
			{

			FACT_LQ_SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

			}

		// iterative refinement on prediction step
		for(itref0=0; itref0<arg->itref_pred_max; itref0++)
			{

			COMPUTE_LIN_RES_TREE_OCP_QP(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);

			VECNRM_INF(cws->nv, ws->res_itref->res_g, 0, &itref_qp_norm[0]);
			VECNRM_INF(cws->ne, ws->res_itref->res_b, 0, &itref_qp_norm[1]);
			VECNRM_INF(cws->nc, ws->res_itref->res_d, 0, &itref_qp_norm[2]);
			VECNRM_INF(cws->nc, ws->res_itref->res_m, 0, &itref_qp_norm[3]);

			if(itref0==0)
				{
				itref_qp_norm0[0] = itref_qp_norm[0];
				itref_qp_norm0[1] = itref_qp_norm[1];
				itref_qp_norm0[2] = itref_qp_norm[2];
				itref_qp_norm0[3] = itref_qp_norm[3];
				}

			if( \
					(itref_qp_norm[0]<1e0*arg->res_g_max | itref_qp_norm[0]<1e-3*qp_res[0]) & \
					(itref_qp_norm[1]<1e0*arg->res_b_max | itref_qp_norm[1]<1e-3*qp_res[1]) & \
					(itref_qp_norm[2]<1e0*arg->res_d_max | itref_qp_norm[2]<1e-3*qp_res[2]) & \
					(itref_qp_norm[3]<1e0*arg->res_m_max | itref_qp_norm[3]<1e-3*qp_res[3]) )
//					(itref_qp_norm[0]<=arg->res_g_max) & \
					(itref_qp_norm[1]<=arg->res_b_max) & \
					(itref_qp_norm[2]<=arg->res_d_max) & \
					(itref_qp_norm[3]<=arg->res_m_max) )
				{
				break;
				}

			ws->use_Pb = 0;
			SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_itref, ws->sol_itref, arg, ws);

			for(ii=0; ii<Nn; ii++)
				AXPY(nu[ii]+nx[ii]+2*ns[ii], 1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
			for(ii=0; ii<Nn-1; ii++)
				AXPY(nx[ii+1], 1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
			for(ii=0; ii<Nn; ii++)
				AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
			for(ii=0; ii<Nn; ii++)
				AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

			}

		// alpha
		COMPUTE_ALPHA_QP(cws);
		if(kk<ws->stat_max)
			ws->stat[5*kk+0] = cws->alpha;

		// Mehrotra's predictor-corrector
		if(arg->pred_corr==1)
			{
			// mu_aff
			COMPUTE_MU_AFF_QP(cws);
			if(kk<ws->stat_max)
				ws->stat[5*kk+1] = cws->mu_aff;

			tmp = cws->mu_aff/cws->mu;
			cws->sigma = tmp*tmp*tmp;
			if(kk<ws->stat_max)
				ws->stat[5*kk+2] = cws->sigma;

			COMPUTE_CENTERING_CORRECTION_QP(cws);

			// fact and solve kkt
			ws->use_Pb = 1;
			SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

			// alpha
			COMPUTE_ALPHA_QP(cws);
			if(kk<ws->stat_max)
				ws->stat[5*kk+3] = cws->alpha;

			// conditional Mehrotra's predictor-corrector
			if(arg->cond_pred_corr==1)
				{

				// save mu_aff (from prediction step)
				mu_aff0 = cws->mu_aff;

				// compute mu for predictor-corrector-centering
				COMPUTE_MU_AFF_QP(cws);

//				if(cws->mu_aff > 2.0*cws->mu)
				if(cws->mu_aff > 2.0*mu_aff0)
					{

					// centering direction
					COMPUTE_CENTERING_QP(cws);

					// solve kkt
					ws->use_Pb = 1;
					SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_step, ws->sol_step, arg, ws);

					// alpha
					COMPUTE_ALPHA_QP(cws);
					if(kk<ws->stat_max)
						ws->stat[5*kk+3] = cws->alpha;

					}

				}

			iter_ref_step = 0;
			for(itref1=0; itref1<arg->itref_corr_max; itref1++)
				{

				COMPUTE_LIN_RES_TREE_OCP_QP(ws->qp_step, qp_sol, ws->sol_step, ws->res_itref, ws->res_workspace);

				VECNRM_INF(cws->nv, ws->res_itref->res_g, 0, &itref_qp_norm[0]);
				VECNRM_INF(cws->ne, ws->res_itref->res_b, 0, &itref_qp_norm[1]);
				VECNRM_INF(cws->nc, ws->res_itref->res_d, 0, &itref_qp_norm[2]);
				VECNRM_INF(cws->nc, ws->res_itref->res_m, 0, &itref_qp_norm[3]);

				if(itref1==0)
					{
					itref_qp_norm0[0] = itref_qp_norm[0];
					itref_qp_norm0[1] = itref_qp_norm[1];
					itref_qp_norm0[2] = itref_qp_norm[2];
					itref_qp_norm0[3] = itref_qp_norm[3];
					}

				if( \
						(itref_qp_norm[0]<1e0*arg->res_g_max | itref_qp_norm[0]<1e-3*qp_res[0]) & \
						(itref_qp_norm[1]<1e0*arg->res_b_max | itref_qp_norm[1]<1e-3*qp_res[1]) & \
						(itref_qp_norm[2]<1e0*arg->res_d_max | itref_qp_norm[2]<1e-3*qp_res[2]) & \
						(itref_qp_norm[3]<1e0*arg->res_m_max | itref_qp_norm[3]<1e-3*qp_res[3]) )
//						(itref_qp_norm[0]<=arg->res_g_max) & \
						(itref_qp_norm[1]<=arg->res_b_max) & \
						(itref_qp_norm[2]<=arg->res_d_max) & \
						(itref_qp_norm[3]<=arg->res_m_max) )
					{
					break;
					}

				ws->use_Pb = 0;
				SOLVE_KKT_STEP_TREE_OCP_QP(ws->qp_itref, ws->sol_itref, arg, ws);
				iter_ref_step = 1;

				for(ii=0; ii<Nn; ii++)
					AXPY(nu[ii]+nx[ii]+2*ns[ii], 1.0, ws->sol_itref->ux+ii, 0, ws->sol_step->ux+ii, 0, ws->sol_step->ux+ii, 0);
				for(ii=0; ii<Nn-1; ii++)
					AXPY(nx[ii+1], 1.0, ws->sol_itref->pi+ii, 0, ws->sol_step->pi+ii, 0, ws->sol_step->pi+ii, 0);
				for(ii=0; ii<Nn; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->lam+ii, 0, ws->sol_step->lam+ii, 0, ws->sol_step->lam+ii, 0);
				for(ii=0; ii<Nn; ii++)
					AXPY(2*nb[ii]+2*ng[ii]+2*ns[ii], 1.0, ws->sol_itref->t+ii, 0, ws->sol_step->t+ii, 0, ws->sol_step->t+ii, 0);

				}

			if(iter_ref_step)
				{
				// alpha
				COMPUTE_ALPHA_QP(cws);
				if(kk<ws->stat_max)
					ws->stat[5*kk+3] = cws->alpha;
				}

			}

		//
		UPDATE_VAR_QP(cws);

		// compute residuals
		COMPUTE_RES_TREE_OCP_QP(qp, qp_sol, ws->res, ws->res_workspace);
		BACKUP_RES_M(cws);
		cws->mu = ws->res->res_mu;
		if(kk<ws->stat_max)
			ws->stat[5*kk+4] = ws->res->res_mu;

		// compute infinity norm of residuals
		VECNRM_INF(cws->nv, &str_res_g, 0, &qp_res[0]);
		VECNRM_INF(cws->ne, &str_res_b, 0, &qp_res[1]);
		VECNRM_INF(cws->nc, &str_res_d, 0, &qp_res[2]);
		VECNRM_INF(cws->nc, &str_res_m, 0, &qp_res[3]);

		}

	ws->iter = kk;

	// max iteration number reached
	if(kk == arg->iter_max)
		return 1;

	// min step lenght
	if(cws->alpha <= arg->alpha_min)
		return 2;

	// NaN in the solution
#ifdef USE_C99_MATH
	if(isnan(cws->mu))
		return 3;
#else
	if(cws->mu != cws->mu)
		return 3;
#endif

	// normal return
	return 0;

	}
#endif



