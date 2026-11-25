#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP dbreg_fe_demean_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP dbreg_fe_meat_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP dbreg_fe_demean_matrix_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP dbreg_glm_hdfe_irls_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"dbreg_fe_demean_cpp",        (DL_FUNC) &dbreg_fe_demean_cpp,        7},
  {"dbreg_fe_meat_cpp",          (DL_FUNC) &dbreg_fe_meat_cpp,          4},
  {"dbreg_fe_demean_matrix_cpp", (DL_FUNC) &dbreg_fe_demean_matrix_cpp, 6},
  {"dbreg_glm_hdfe_irls_cpp",    (DL_FUNC) &dbreg_glm_hdfe_irls_cpp,   13},
  {NULL, NULL, 0}
};

void R_init_dbreg(DllInfo* dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
