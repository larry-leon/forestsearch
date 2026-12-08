#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

/* The fixed-family maxeffCons scan. Rows stay in native order, so strict
 * improvement preserves the first maximum. NaN values or floors never pass. */
static SEXP mr_exp_forest_winners(SEXP beta, SEXP floors)
{
    if (!Rf_isMatrix(beta) || TYPEOF(beta) != REALSXP ||
        TYPEOF(floors) != REALSXP || Rf_nrows(beta) != XLENGTH(floors))
        Rf_error("Expected a numeric matrix with one row per native admission floor.");

    const int groups = Rf_nrows(beta), draws = Rf_ncols(beta);
    SEXP winner = PROTECT(Rf_allocVector(INTSXP, draws));
    const double *values = REAL(beta), *floor = REAL(floors);
    for (int draw = 0; draw < draws; ++draw) {
        const double *column = values + (R_xlen_t)draw * groups;
        int first = -1;
        double best = R_NegInf;
        for (int row = 0; row < groups; ++row) {
            const double value = column[row];
            if (value >= floor[row] && (first < 0 || value > best)) {
                first = row;
                best = value;
            }
        }
        INTEGER(winner)[draw] = first < 0 ? NA_INTEGER : first + 1;
    }
    UNPROTECT(1);
    return winner;
}

static const R_CallMethodDef call_methods[] = {
    {"mr_exp_forest_winners", (DL_FUNC) &mr_exp_forest_winners, 2},
    {NULL, NULL, 0}
};

void attribute_visible R_init_forestsearch(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
