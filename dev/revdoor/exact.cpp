// Development benchmark only. See README.md for the upstream header.
#include <Rcpp.h>
#include <revdoor.hpp>
#include <chrono>
#include <sys/resource.h>
#include <vector>

// Each column holds one base-2^32 digit of a rank score. Subtract before
// adding so that even the intermediate sum has at most m terms. R checks
// the capacity before calling us and RIQITE carries the digits afterwards.
// [[Rcpp::export]]
Rcpp::List enumerate_pieces(int n, int m, Rcpp::List scores, int count) {
  if (m < 2 || m >= n || count < 1 || scores.size() == 0) {
    Rcpp::stop("Invalid dimensions for exact enumeration");
  }
  revdoor::combinations generator(n, m);
  const auto first = generator.state();
  Rcpp::List sums(scores.size());
  // Keep the input and output matrices in the two R lists. Updating
  // every column in the same loop preserves the pairs of sums for CMRSS.
  std::vector<const double*> input;
  std::vector<double*> output;
  for (int h = 0; h < scores.size(); ++h) {
    Rcpp::NumericMatrix x(scores[h]);
    if (x.nrow() != n || x.ncol() == 0 || TYPEOF(scores[h]) != REALSXP) {
      Rcpp::stop("Expected one row of score digits per unit");
    }
    Rcpp::NumericMatrix result(count, x.ncol());
    sums[h] = result;
    for (int j = 0; j < x.ncol(); ++j) {
      input.push_back(&x(0, j));
      output.push_back(&result(0, j));
      for (const int unit : first) {
        result(0, j) += x(unit, j);
      }
    }
  }

  int out, in;
  int row = 1;
  while (generator.step(&out, &in)) {
    if (row >= count) {
      Rcpp::stop("More assignments than expected");
    }
    if (row % 65536 == 0) {
      Rcpp::checkUserInterrupt();
    }
    for (std::size_t j = 0; j < input.size(); ++j) {
      output[j][row] = output[j][row - 1] - input[j][out] + input[j][in];
    }
    ++row;
  }
  if (row != count) {
    Rcpp::stop("Fewer assignments than expected");
  }
  return sums;
}

// Read the R process's own maximum before any checks or file output.
// [[Rcpp::export]]
double peak_mib() {
  struct rusage usage;
  if (getrusage(RUSAGE_SELF, &usage) != 0) {
    Rcpp::stop("Cannot measure resident memory");
  }
#ifdef __APPLE__
  return usage.ru_maxrss / 1048576.0;
#elif defined(__linux__)
  return usage.ru_maxrss / 1024.0;
#else
  Rcpp::stop("Benchmark memory units are defined only on macOS and Linux");
#endif
}

// [[Rcpp::export]]
double elapsed_seconds() {
  const auto now = std::chrono::steady_clock::now();
  return std::chrono::duration<double>(now.time_since_epoch()).count();
}
