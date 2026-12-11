#include <R.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

extern SEXP parent_likelihood_cpp(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mendelian_conflict_cpp(SEXP, SEXP, SEXP);
extern SEXP ref_sib_ibs_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP topk_cpp(SEXP, SEXP, SEXP);
extern SEXP finite_row_max_cpp(SEXP);
extern SEXP family_predictive_scores_cpp(SEXP, SEXP, SEXP, SEXP, SEXP,
                                               SEXP, SEXP, SEXP, SEXP, SEXP,
                                               SEXP);

extern SEXP pair_scores_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP pair_openmp_cpp(void);
extern SEXP score_tests_block_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                       SEXP, SEXP);
extern SEXP parent_loglik_block_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP candidate_ld_meta_cpp(void);
extern SEXP sibswift_compile_fp_safe_cpp(void);
extern SEXP candidate_reduce_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP candidate_reduce_batch_cpp(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP parent_pair_usage_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP h3_primitive_cpp(SEXP, SEXP);
extern SEXP h3_compile_fp_safe_cpp(void);
extern SEXP h3_family_model_cpp(SEXP);
extern SEXP relative_pair_loglik_cpp(SEXP, SEXP, SEXP, SEXP, SEXP,
                                         SEXP, SEXP);
extern SEXP fs_reduction_cpp(SEXP);
extern SEXP fs_reduction_info_cpp(void);
extern SEXP fs_split_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP fs_split_info_cpp(void);
extern SEXP fs_pairs_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP fs_pair_info_cpp(void);
extern SEXP fs_pair_blas_probe_cpp(SEXP, SEXP);
extern SEXP sibswift_validate_chunk(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"pair_scores_cpp", (DL_FUNC) &pair_scores_cpp, 4},
  {"pair_openmp_cpp", (DL_FUNC) &pair_openmp_cpp, 0},
  {"score_tests_block_cpp", (DL_FUNC) &score_tests_block_cpp, 9},
  {"parent_loglik_block_cpp", (DL_FUNC) &parent_loglik_block_cpp, 4},
  {"parent_likelihood_cpp", (DL_FUNC) &parent_likelihood_cpp, 5},
  {"mendelian_conflict_cpp", (DL_FUNC) &mendelian_conflict_cpp, 3},
  {"ref_sib_ibs_cpp", (DL_FUNC) &ref_sib_ibs_cpp, 6},
  {"topk_cpp", (DL_FUNC) &topk_cpp, 3},
  {"finite_row_max_cpp", (DL_FUNC) &finite_row_max_cpp, 1},
  {"family_predictive_scores_cpp", (DL_FUNC) &family_predictive_scores_cpp, 11},
  {"candidate_ld_meta_cpp", (DL_FUNC) &candidate_ld_meta_cpp, 0},
  {"sibswift_compile_fp_safe_cpp", (DL_FUNC) &sibswift_compile_fp_safe_cpp, 0},
  {"candidate_reduce_cpp", (DL_FUNC) &candidate_reduce_cpp, 4},
  {"candidate_reduce_batch_cpp", (DL_FUNC) &candidate_reduce_batch_cpp, 5},
  {"parent_pair_usage_cpp", (DL_FUNC) &parent_pair_usage_cpp, 4},
  {"h3_primitive_cpp", (DL_FUNC) &h3_primitive_cpp, 2},
  {"h3_compile_fp_safe_cpp", (DL_FUNC) &h3_compile_fp_safe_cpp, 0},
  {"h3_family_model_cpp", (DL_FUNC) &h3_family_model_cpp, 1},
  {"relative_pair_loglik_cpp", (DL_FUNC) &relative_pair_loglik_cpp, 7},
  {"fs_reduction_cpp", (DL_FUNC) &fs_reduction_cpp, 1},
  {"fs_reduction_info_cpp", (DL_FUNC) &fs_reduction_info_cpp, 0},
  {"fs_split_cpp", (DL_FUNC) &fs_split_cpp, 6},
  {"fs_split_info_cpp", (DL_FUNC) &fs_split_info_cpp, 0},
  {"fs_pairs_cpp", (DL_FUNC) &fs_pairs_cpp, 9},
  {"fs_pair_info_cpp", (DL_FUNC) &fs_pair_info_cpp, 0},
  {"fs_pair_blas_probe_cpp", (DL_FUNC) &fs_pair_blas_probe_cpp, 2},
  {"sibswift_validate_chunk", (DL_FUNC) &sibswift_validate_chunk, 9},
  {NULL, NULL, 0}
};

void R_init_sibswift(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
