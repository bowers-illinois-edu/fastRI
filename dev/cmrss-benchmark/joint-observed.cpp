#define R_NO_REMAP
#include <Rinternals.h>
#include <algorithm>
#include <climits>
#include <cstdint>

// RIQITE stores each whole number in a row of base-2^32 digits.
// Each digit is below 2^32 and there are at most INT_MAX distinct
// ranks. Even including the carry, one column total fits in 64 bits.
static SEXP sum_score(SEXP score, const int* rows, int m, SEXP cls) {
    const int n = Rf_nrows(score);
    const int width = Rf_ncols(score);
    const double* digits = REAL(score);
    double* sum = reinterpret_cast<double*>(R_alloc(width + 1, sizeof(double)));
    std::uint64_t carry = 0;
    for (int j = 0; j < width; ++j) {
        const double* column = digits + R_xlen_t(j) * n;
        std::uint64_t total = carry;
        for (int i = 0; i < m; ++i) {
            const double digit = column[rows[i]];
            if (!(digit >= 0 && digit < 4294967296.0) ||
                digit != static_cast<std::uint32_t>(digit)) {
                Rf_error("Expected whole-number digits in base 2^32");
            }
            total += static_cast<std::uint32_t>(digit);
        }
        sum[j] = static_cast<std::uint32_t>(total);
        carry = total >> 32;
    }
    // A sum may need one more digit than any individual score.
    sum[width] = carry;
    const int size = width + (carry != 0);
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, 1, size));
    std::copy_n(sum, size, REAL(result));
    Rf_setAttrib(result, R_ClassSymbol, cls);
    UNPROTECT(1);
    return result;
}

extern "C" SEXP joint_observed(SEXP ranks, SEXP scores) {
    if (TYPEOF(scores) != VECSXP || XLENGTH(scores) == 0 ||
        (TYPEOF(ranks) != INTSXP && TYPEOF(ranks) != REALSXP)) {
        Rf_error("Expected numeric ranks and a list of score matrices");
    }
    const R_xlen_t count = XLENGTH(scores);
    int n = 0;
    for (R_xlen_t j = 0; j < count; ++j) {
        SEXP score = VECTOR_ELT(scores, j);
        if (TYPEOF(score) != REALSXP || !Rf_isMatrix(score) ||
            !Rf_inherits(score, "whole") || Rf_ncols(score) < 1 ||
            Rf_ncols(score) == INT_MAX || Rf_nrows(score) < 1 ||
            (j > 0 && Rf_nrows(score) != n)) {
            Rf_error("Expected RIQITE whole scores with a common number of ranks");
        }
        n = Rf_nrows(score);
    }
    if (XLENGTH(ranks) > n) {
        Rf_error("More treated ranks than units");
    }
    // Check once before reusing these row indices for every score.
    const int m = static_cast<int>(XLENGTH(ranks));
    int* rows = reinterpret_cast<int*>(R_alloc(m, sizeof(int)));
    char* seen = R_alloc(n, sizeof(char));
    std::fill_n(seen, n, 0);
    for (int i = 0; i < m; ++i) {
        const double r = TYPEOF(ranks) == INTSXP ? INTEGER(ranks)[i] : REAL(ranks)[i];
        if (!(r >= 1 && r <= n) || r != static_cast<int>(r)) {
            Rf_error("Treated ranks must be integers from 1 through n");
        }
        rows[i] = static_cast<int>(r) - 1;
        if (seen[rows[i]]) {
            Rf_error("Repeated treated rank");
        }
        seen[rows[i]] = 1;
    }
    SEXP result = PROTECT(Rf_allocVector(VECSXP, count));
    SEXP cls = PROTECT(Rf_mkString("whole"));
    for (R_xlen_t j = 0; j < count; ++j) {
        SEXP value = PROTECT(sum_score(VECTOR_ELT(scores, j), rows, m, cls));
        SET_VECTOR_ELT(result, j, value);
        UNPROTECT(1);
    }
    UNPROTECT(2);
    return result;
}
