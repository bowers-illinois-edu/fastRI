// Experimental exact arithmetic for the six centered scores. Use public
// GMP conversions rather than depending on the R package's raw layout.
#include <gmpxx.h>
#include <string>
#include <vector>
#include <stdexcept>
#define R_NO_REMAP
#include <Rinternals.h>

namespace {
using Strings = std::vector<std::string>;

// Keep R allocations outside the lifetime of the GMP temporaries. The
// cleanup callback also releases the output if R cannot allocate a string.
struct Job {
  int k;
  int rows;
  const char** columns[6];
  const char** weights = nullptr;
  const int* sizes = nullptr;
  const int* treated = nullptr;
  int blocks = 0;
  Strings* result = nullptr;
};

const char** strings(SEXP x, int n) {
  if (TYPEOF(x) != STRSXP || XLENGTH(x) != n) {
    Rf_error("Expected equally long character vectors");
  }
  auto ptr = reinterpret_cast<const char**>(R_alloc(n, sizeof(char*)));
  for (int i = 0; i < n; ++i) {
    SEXP value = STRING_ELT(x, i);
    if (value == NA_STRING) {
      Rf_error("Missing exact value");
    }
    ptr[i] = CHAR(value);
  }
  return ptr;
}

Job inputs(SEXP columns) {
  if (TYPEOF(columns) != VECSXP || XLENGTH(columns) < 1 || XLENGTH(columns) > 6) {
    Rf_error("Expected one to six score vectors");
  }
  Job job{};
  job.k = Rf_length(columns);
  job.rows = Rf_length(VECTOR_ELT(columns, 0));
  if (job.rows < 1) {
    Rf_error("Empty score vector");
  }
  for (int j = 0; j < job.k; ++j) {
    job.columns[j] = strings(VECTOR_ELT(columns, j), job.rows);
  }
  return job;
}

void covariance(const Job& job) {
  const int k = job.k;
  std::vector<mpq_class> total(k * k), x(k);
  int offset = 0;
  for (int b = 0; b < job.blocks; ++b) {
    int n = job.sizes[b], m = job.treated[b];
    int start = offset;
    offset += n;
    if (m == 0 || m == n) {
      continue;
    }
    // The scores already sum to zero within each block. Form the
    // cross-products locally before introducing other denominators.
    std::vector<mpq_class> block(k * k);
    for (int i = start; i < offset; ++i) {
      for (int a = 0; a < k; ++a) {
        if (x[a].set_str(job.columns[a][i], 10) || x[a].get_den() == 0) {
          throw std::invalid_argument("Invalid score");
        }
        x[a].canonicalize();
        for (int j = 0; j <= a; ++j) {
          block[a + k * j] += x[a] * x[j];
        }
      }
    }
    // Multiply in GMP even for counts. n*(n-1) can exceed INT_MAX.
    mpq_class weight(mpz_class(m) * (n - m), mpz_class(n) * (n - 1));
    weight.canonicalize();
    for (int j = 0; j < k; ++j) {
      for (int a = j; a < k; ++a) {
        total[a + k * j] += weight * block[a + k * j];
      }
    }
  }
  auto& out = *job.result;
  out.resize(k * k);
  for (int j = 0; j < k; ++j) {
    for (int a = j; a < k; ++a) {
      out[a + k * j] = total[a + k * j].get_str();
      out[j + k * a] = out[a + k * j];
    }
  }
}

void evaluate(const Job& job) {
  const int k = job.k;
  std::vector<mpz_class> weights(k * (k + 1) / 2), x(k);
  for (size_t j = 0; j < weights.size(); ++j) {
    if (weights[j].set_str(job.weights[j], 16)) {
      throw std::invalid_argument("Invalid weight");
    }
  }
  auto& out = *job.result;
  out.resize(job.rows);
  mpz_class q, product;
  for (int i = 0; i < job.rows; ++i) {
    for (int j = 0; j < k; ++j) {
      if (x[j].set_str(job.columns[j][i], 16)) {
        throw std::invalid_argument("Invalid numerator");
      }
    }
    // R supplies the lower triangle by columns and has already doubled
    // off-diagonal weights. Reuse one product across all terms and draws.
    q = 0;
    int term = 0;
    for (int j = 0; j < k; ++j) {
      for (int a = j; a < k; ++a) {
        product = x[a] * x[j];
        mpz_addmul(q.get_mpz_t(), product.get_mpz_t(), weights[term++].get_mpz_t());
      }
    }
    // R's as.bigz recognizes the prefix. Base 16 avoids an expensive
    // decimal conversion of every large quadratic numerator.
    out[i] = q < 0 ? "-0x" : "0x";
    if (q < 0) {
      q = -q;
    }
    out[i] += q.get_str(16);
  }
}

SEXP compute(void* data) {
  Job& job = *static_cast<Job*>(data);
  bool ok = false;
  try {
    job.result = new Strings;
    if (job.weights) {
      evaluate(job);
    } else {
      covariance(job);
    }
    ok = true;
  } catch (...) {
    // Signal R errors only after the C++ stack has unwound.
  }
  if (!ok) {
    Rf_error("Cannot compute exact covariance or quadratic");
  }
  SEXP result = PROTECT(Rf_allocVector(STRSXP, job.result->size()));
  for (size_t i = 0; i < job.result->size(); ++i) {
    SET_STRING_ELT(result, i, Rf_mkChar((*job.result)[i].c_str()));
  }
  UNPROTECT(1);
  return result;
}

void release(void* data) {
  delete static_cast<Job*>(data)->result;
}
}  // namespace

extern "C" SEXP exact_covariance(SEXP columns, SEXP sizes, SEXP counts) {
  Job job = inputs(columns);
  if (TYPEOF(sizes) != INTSXP || TYPEOF(counts) != INTSXP ||
      XLENGTH(sizes) != XLENGTH(counts)) {
    Rf_error("Invalid block counts");
  }
  job.blocks = Rf_length(sizes);
  job.sizes = INTEGER(sizes);
  job.treated = INTEGER(counts);
  int left = job.rows;
  for (int b = 0; b < job.blocks; ++b) {
    int n = job.sizes[b], m = job.treated[b];
    if (n < 1 || n > left || m < 0 || m > n) {
      Rf_error("Invalid block");
    }
    left -= n;
  }
  if (left) {
    Rf_error("Incomplete block membership");
  }
  return R_ExecWithCleanup(compute, &job, release, &job);
}

extern "C" SEXP exact_evaluate(SEXP columns, SEXP weights) {
  Job job = inputs(columns);
  job.weights = strings(weights, job.k * (job.k + 1) / 2);
  return R_ExecWithCleanup(compute, &job, release, &job);
}
