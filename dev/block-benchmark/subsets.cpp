#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <vector>

// The R wrapper supplies one-based unit indices in factor-level order.
// Rcpp holds R's RNG state for this batch, including on interruption.
// [[Rcpp::export]]
Rcpp::NumericMatrix subset_columns(Rcpp::NumericVector fixed,
                                   Rcpp::IntegerVector rows,
                                   Rcpp::IntegerVector widths,
                                   Rcpp::IntegerVector counts,
                                   int size) {
  if (size < 0 || widths.size() != counts.size() || fixed.size() > INT_MAX) {
    Rcpp::stop("Invalid batch dimensions");
  }
  int largest = 0;
  R_xlen_t total = 0;
  for (R_xlen_t b = 0; b < widths.size(); ++b) {
    if (counts[b] < 1 || counts[b] >= widths[b]) {
      Rcpp::stop("Expected a varying block");
    }
    largest = std::max(largest, widths[b]);
    total += widths[b];
  }
  if (total != rows.size()) {
    Rcpp::stop("Block sizes do not match row indices");
  }
  for (int row : rows) {
    if (row < 1 || row > fixed.size()) {
      Rcpp::stop("Invalid row index");
    }
  }

  Rcpp::NumericMatrix out(fixed.size(), size);
  std::vector<int> pool(largest);
  for (int j = 0; j < size; ++j) {
    Rcpp::checkUserInterrupt();
    double* column = out.begin() + static_cast<R_xlen_t>(j) * fixed.size();
    std::copy(fixed.begin(), fixed.end(), column);
    R_xlen_t offset = 0;
    for (R_xlen_t b = 0; b < widths.size(); ++b) {
      int available = widths[b];
      std::copy_n(rows.begin() + offset, available, pool.begin());
      offset += available;
      // Match sample.int() without replacement. Replacing the chosen
      // entry with the last available row leaves every other row eligible.
      for (int i = 0; i < counts[b]; ++i) {
        int k = static_cast<int>(R_unif_index(available));
        column[pool[k] - 1] = 1.0;
        pool[k] = pool[--available];
      }
    }
  }
  return out;
}
