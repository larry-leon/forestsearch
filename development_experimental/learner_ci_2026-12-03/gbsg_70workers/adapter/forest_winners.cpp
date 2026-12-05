#include <Rcpp.h>

// Column-major scan of the native which(beta >= floor) and first which.max.
// No row is removed from the native ledger. R's comparison with NA/NaN
// contributes no passing index, including when every row fails.
// [[Rcpp::export]]
Rcpp::IntegerVector forest_winners(const Rcpp::NumericMatrix& beta,
                                   const Rcpp::NumericVector& floor) {
    const int groups = beta.nrow();
    if (groups != floor.size()) Rcpp::stop("Candidate rows differ from the native floors.");
    Rcpp::IntegerVector winner(beta.ncol(), NA_INTEGER);
    for (int draw = 0; draw < beta.ncol(); ++draw) {
        const double* column = beta.begin() + static_cast<R_xlen_t>(draw) * groups;
        int first = -1;
        double best = R_NegInf;
        for (int row = 0; row < groups; ++row) {
            const double value = column[row];
            if (value >= floor[row] && (first < 0 || value > best)) {
                first = row;
                best = value;
            }
        }
        if (first >= 0) winner[draw] = first + 1;
    }
    return winner;
}
