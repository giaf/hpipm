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



#ifndef HPIPM_D_DENSE_QP_IPM_H_
#define HPIPM_D_DENSE_QP_IPM_H_



#include <blasfeo_target.h>
#include <blasfeo_common.h>

#include <hpipm_common.h>
#include <hpipm_d_dense_qp_dim.h>
#include <hpipm_d_dense_qp.h>
#include <hpipm_d_dense_qp_res.h>
#include <hpipm_d_dense_qp_sol.h>
#include <hpipm_d_dense_qp_seed.h>



#ifdef __cplusplus
extern "C" {
#endif



struct d_dense_qp_ipm_arg
	{
	double mu0; // initial value for duality measure
	double alpha_min; // exit cond on step length
	double res_g_max; // exit cond on inf norm of residuals
	double res_b_max; // exit cond on inf norm of residuals
	double res_d_max; // exit cond on inf norm of residuals
	double res_m_max; // exit cond on inf norm of residuals
	double dual_gap_max; // exit cond on duality gap
	double reg_prim; // reg of primal hessian
	double reg_dual; // reg of dual hessian
	double lam_min; // min value in lam vector
	double t_min; // min value in t vector
	double tau_min; // min value of barrier parameter
	double lam0_min; // min value in lam vector at hot start initialization
	double t0_min; // min value in t vector at hot start initialization
	double m_safe; // in [0,1], for m>0 it trades off aggressive step sizes with robustness for any starting point
	int iter_max; // exit cond in iter number
	int stat_max; // iterations saved in stat
	int pred_corr; // Mehrotra's predictor-corrector IPM algirthm
	int cond_pred_corr; // conditional Mehrotra's predictor-corrector
	int mehr_prob; // use Mehrotra probing: 0 no, 1 at iter with reg hessian, 2 always
	int scale; // scale hessian
	int itref_pred_max; // max number of iterative refinement steps for predictor step
	int itref_corr_max; // max number of iterative refinement steps for corrector step
	int warm_start; // 0 no warm start, 1 warm start primal sol, 2 warm start primal and dual sol, 3 hot start
	int lq_fact; // 0 syrk+potrf, 1 mix, 2 lq
	int abs_form; // absolute IPM formulation
	int comp_res_exit; // compute residuals on exit (only for abs_form==1)
	int comp_res_pred; // compute residuals of prediction
	int kkt_fact_alg; // 0 null-space, 1 schur-complement
	int remove_lin_dep_eq; // 0 do not, 1 do check and remove linearly dependent equality constraints
	int compute_obj; // compute obj on exit
	int split_step; // use different steps for primal and dual variables
	int t_lam_min; // clip t and lam: 0 no, 1 in Gamma computation, 2 in solution
	int t0_init; // initialization scheme of slacks t (with corresponding multiplier lam=mu0/t): 0 sqrt(mu0), 1 1.0, 2 heuristic for primal feasibility
	int update_fact_exit; // provide an updated factorization on exit (e.g. for use in sensitivity and feedback computation)
	int kkt_check_mode; // KKT solve accuracy checks (LQ fallback, iterative refinement): 0 full linear-system residual, 1 only res_g and res_b (RES_COMPUTE_LIN_GB)
	int mode;
	hpipm_size_t memsize;
	};



struct d_dense_qp_ipm_ws
	{
	double preg_last;
	double dreg_last;
	struct d_core_qp_ipm_workspace *core_workspace;
	struct d_dense_qp_res_ws *res_ws;
	struct d_dense_qp_sol *sol_step;
	struct d_dense_qp_sol *sol_itref;
	struct d_dense_qp *qp_step;
	struct d_dense_qp *qp_itref;
	struct d_dense_qp_res *res;
	struct d_dense_qp_res *res_itref;
	struct d_dense_qp_res *res_step;
	struct blasfeo_dvec *Gamma; //
	struct blasfeo_dvec *gamma; //
	struct blasfeo_dvec *Zs_inv; //
	struct blasfeo_dmat *Lv; //
	struct blasfeo_dmat *AL; //
	struct blasfeo_dmat *Le; //
	struct blasfeo_dmat *Ctx; //
	struct blasfeo_dvec *lv; //
	struct blasfeo_dvec *sv; // scale for Lv
	struct blasfeo_dvec *se; // scale for Le
	struct blasfeo_dvec *tmp_nbg; // work space of size nb+ng
	struct blasfeo_dmat *lq0;
	struct blasfeo_dmat *lq1;
	struct blasfeo_dvec *tmp_m;
	struct blasfeo_dmat *A_LQ;
	struct blasfeo_dmat *A_Q;
	struct blasfeo_dmat *Zt;
	struct blasfeo_dmat *ZtH;
	struct blasfeo_dmat *ZtHZ;
	struct blasfeo_dvec *xy;
	struct blasfeo_dvec *Yxy;
	struct blasfeo_dvec *xz;
	struct blasfeo_dvec *tmp_nv;
	struct blasfeo_dvec *tmp_2ns;
	struct blasfeo_dvec *tmp_nv2ns;
	struct blasfeo_dmat *A_li; // A of linearly independent equality constraints
	struct blasfeo_dvec *b_li; // b of linearly independent equality constraints
	struct blasfeo_dmat *A_bkp; // pointer to backup A
	struct blasfeo_dvec *b_bkp; // pointer to backup b
	struct blasfeo_dmat *Ab_LU;
	double *stat; // convergence statistics
	double *eig_V;
	double *eig_d;
	double *eig_e;
	int *ipiv_v;
	int *ipiv_e;
	int *ipiv_e1;
	int *d_mask_idxe; // encoding original d_mask indexed by idxe: 00 no bound, 01 lower, 10 upper, 11 both
	int *slack_cnt; // number of constraints per slack
	void *lq_work0;
	void *lq_work1;
	void *lq_work_null;
	void *orglq_work_null;
	int iter; // iteration number
	int stat_max; // iterations saved in stat
	int stat_m; // numer of recorded stat per ipm iter
	int scale;
	int use_hess_fact;
	int slack_n_shared; // number of shared slacks, -1 if not counted yet
	int use_A_fact;
	int status;
	int lq_fact; // cache from arg
	int last_lq_fact; // actual lq fact at last iter
	int mask_constr; // use constr mask
	int ne_li; // number of linearly independent equality constraints
	int ne_bkp; // ne backup
	int npd_reg_hess; // at last iter, number of times the hessian has been regularized to get positive (semi) definite
	int npd_reg_hess_sum; // sum of npd_reg_hess over all iter
	int npd_hess; // can be used to signal that hessian has been found to be not positive definite
	hpipm_size_t memsize; // memory size (in bytes) of workspace
	};


//
hpipm_size_t d_dense_qp_ipm_arg_strsize();
//
hpipm_size_t d_dense_qp_ipm_arg_memsize(struct d_dense_qp_dim *dim);
//
void d_dense_qp_ipm_arg_create(struct d_dense_qp_dim *dim, struct d_dense_qp_ipm_arg *arg, void *mem);
//
void d_dense_qp_ipm_arg_set_default(enum hpipm_mode mode, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set(char *field, void *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_iter_max(int *iter_max, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_alpha_min(double *alpha_min, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_mu0(double *mu0, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_tol_stat(double *tol_stat, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_tol_eq(double *tol_eq, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_tol_ineq(double *tol_ineq, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_tol_comp(double *tol_comp, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_tol_dual_gap(double *tol_dual_gap, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_reg_prim(double *reg, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_reg_dual(double *reg, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_warm_start(int *warm_start, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_pred_corr(int *pred_corr, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_itref_corr_max(int *itref_corr_max, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_lq_fact(int *lq_fact, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_cond_pred_corr(int *cond_pred_corr, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_mehr_prob(int *mehr_prob, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_comp_res_pred(int *comp_res_pred, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_comp_res_exit(int *comp_res_exit, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_lam_min(double *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_t_min(double *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_tau_min(double *value, struct d_dense_qp_ipm_arg *arg);
// min value of lam in the hot start initialization
void d_dense_qp_ipm_arg_set_lam0_min(double *value, struct d_dense_qp_ipm_arg *arg);
// min value of t in the hot start initialization
void d_dense_qp_ipm_arg_set_t0_min(double *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_kkt_fact_alg(int *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_remove_lin_dep_eq(int *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_compute_obj(int *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_split_step(int *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_m_safe(double *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_t_lam_min(int *value, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_set_t0_init(int *value, struct d_dense_qp_ipm_arg *arg);
// provide an updated factorization on exit (e.g. for use in sensitivity and feedback computation)
void d_dense_qp_ipm_arg_set_update_fact_exit(int *value, struct d_dense_qp_ipm_arg *arg);
// KKT solve accuracy checks (LQ fallback, iterative refinement): 0 full linear-system residual, 1 (default) only res_g and res_b (RES_COMPUTE_LIN_GB); res_d and res_m are added before a refinement step
void d_dense_qp_ipm_arg_set_kkt_check_mode(int *kkt_check_mode, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_arg_get(char *field, struct d_dense_qp_ipm_arg *arg, void *value);
//
void d_dense_qp_ipm_arg_get_lam0_min(struct d_dense_qp_ipm_arg *arg, double *value);
//
void d_dense_qp_ipm_arg_get_t0_min(struct d_dense_qp_ipm_arg *arg, double *value);

//
hpipm_size_t d_dense_qp_ipm_ws_strsize();
//
hpipm_size_t d_dense_qp_ipm_ws_memsize(struct d_dense_qp_dim *qp_dim, struct d_dense_qp_ipm_arg *arg);
//
void d_dense_qp_ipm_ws_create(struct d_dense_qp_dim *qp_dim, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws, void *mem);
//
void d_dense_qp_ipm_get(char *field, struct d_dense_qp_ipm_ws *ws, void *value);
//
void d_dense_qp_ipm_get_status(struct d_dense_qp_ipm_ws *ws, int *status);
//
void d_dense_qp_ipm_get_iter(struct d_dense_qp_ipm_ws *ws, int *iter);
//
void d_dense_qp_ipm_get_max_res_stat(struct d_dense_qp_ipm_ws *ws, double *res_stat);
//
void d_dense_qp_ipm_get_max_res_eq(struct d_dense_qp_ipm_ws *ws, double *res_eq);
//
void d_dense_qp_ipm_get_max_res_ineq(struct d_dense_qp_ipm_ws *ws, double *res_ineq);
//
void d_dense_qp_ipm_get_max_res_comp(struct d_dense_qp_ipm_ws *ws, double *res_comp);
//
void d_dense_qp_ipm_get_dual_gap(struct d_dense_qp_ipm_ws *ws, double *dual_gap);
//
void d_dense_qp_ipm_get_obj(struct d_dense_qp_ipm_ws *ws, double *obj);
//
void d_dense_qp_ipm_get_tau_iter(struct d_dense_qp_ipm_ws *ws, double *tau_iter);
//
void d_dense_qp_ipm_get_stat(struct d_dense_qp_ipm_ws *ws, double **stat);
//
void d_dense_qp_ipm_get_stat_m(struct d_dense_qp_ipm_ws *ws, int *stat_m);
//
void d_dense_qp_init_var(struct d_dense_qp *qp, struct d_dense_qp_sol *qp_sol, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_ipm_abs_step(int kk, struct d_dense_qp *qp, struct d_dense_qp_sol *qp_sol, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_ipm_delta_step(int kk, struct d_dense_qp *qp, struct d_dense_qp_sol *qp_sol, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_ipm_solve(struct d_dense_qp *qp, struct d_dense_qp_sol *qp_sol, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_ipm_predict(struct d_dense_qp *qp, struct d_dense_qp_sol *qp_sol, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_ipm_sens_frw(struct d_dense_qp *qp, struct d_dense_qp_seed *seed, struct d_dense_qp_sol *sens, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_ipm_sens_adj(struct d_dense_qp *qp, struct d_dense_qp_seed *seed, struct d_dense_qp_sol *sens, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);
//
void d_dense_qp_compute_step_length(struct d_dense_qp *qp, struct d_dense_qp_sol *qp_sol, struct d_dense_qp_ipm_arg *arg, struct d_dense_qp_ipm_ws *ws);


#ifdef __cplusplus
} /* extern "C" */
#endif



#endif // HPIPM_D_DENSE_QP_IPM_H_
