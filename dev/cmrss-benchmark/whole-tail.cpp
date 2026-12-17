#define R_NO_REMAP
#include <Rinternals.h>
#include <algorithm>

// RIQITE stores one nonnegative sum per row, least significant digit
// first. Each base-2^32 digit fits exactly in a double, even above 2^31.
// Compare digits in place so we never round a sum to a single double.
static bool below(const double* sums, int n, int width, int row,
                  const double* cutoff, int cutoff_width) {
    for (int j = std::max(width, cutoff_width) - 1; j >= 0; --j) {
        // RIQITE can omit leading zeros on either side.
        const double a = j < width ? sums[row + R_xlen_t(j) * n] : 0;
        const double b = j < cutoff_width ? cutoff[j] : 0;
        if (a != b) {
            return a < b;
        }
    }
    return false;
}

static void check_whole(SEXP x) {
    if (!Rf_inherits(x, "whole") || TYPEOF(x) != REALSXP ||
        !Rf_isMatrix(x) || Rf_ncols(x) < 1 || Rf_nrows(x) < 1) {
        Rf_error("Expected a nonempty RIQITE whole-number matrix");
    }
}

// As in CMRSS::whole_share_at_least, CMRSS has already sorted the rows.
// Only discard sums strictly below the cutoff so all ties stay in the tail.
extern "C" SEXP whole_tail_count(SEXP sorted, SEXP observed) {
    check_whole(sorted);
    check_whole(observed);
    if (Rf_nrows(observed) != 1) {
        Rf_error("Expected one observed sum");
    }
    const int n = Rf_nrows(sorted);
    const int width = Rf_ncols(sorted);
    const int cutoff_width = Rf_ncols(observed);
    const double* sums = REAL(sorted);
    const double* cutoff = REAL(observed);
    int lo = 0;
    int hi = n;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (below(sums, n, width, mid, cutoff, cutoff_width)) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return Rf_ScalarInteger(n - lo);
}
