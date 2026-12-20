// Internal input only: scaled scores, one-based indices and quotas for
// varying blocks. R owns the workspace even if the user interrupts.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <algorithm>
#include <cmath>
#include <climits>

namespace {
// exp(y) - 1 - y, for |y| <= 1/8. The first omitted term is y^13/13!.
double remainder_exp(double y) {
    double factor = 1;
    for (int j = 12; j >= 3; --j) {
        factor = 1 + (y / j) * factor;
    }
    return (0.5 * y * y) * factor;
}

// Each cell describes the uniform k-subsets of the first i rows.
// Center at k times their prefix mean. Thus the two possible offsets
// are -p*delta and q*delta where p=k/i, q=1-p and delta is the new
// score minus the preceding prefix mean. There is no subtraction of
// log(choose(n,m)) from a nearly equal log weight at the end.
void update(double *mass, double *mu, double *var, double *distance,
            int k, int i, double delta, double theta, double advantage) {
    const double p = static_cast<double>(k) / i;
    const double q = static_cast<double>(i - k) / i;
    const double a = mass[k];
    const double b = mass[k - 1];
    const double shift = theta * delta;
    const double d = (b - a) + shift;
    double take, omit, change;
    if (std::abs(d) <= 0.125) {
        // Factor out exp(q*a + p*b). The linear terms in the
        // remaining two exponentials cancel, so never form them.
        mass[k] = q * a + p * b +
            std::log1p(q * remainder_exp(-p*d) + p * remainder_exp(q*d));
        const double diff = std::expm1(d);
        const double denom = 1 + p * diff;
        take = p * (1 + diff) / denom;
        omit = q / denom;
        change = p * q * diff / denom;
    } else {
        // Form the minority directly even if the majority rounds to one.
        const double left = a - p * shift + std::log(q);
        const double right = b + q * shift + std::log(p);
        const double ratio = std::exp(-std::abs(left - right));
        const double major = 1 / (1 + ratio);
        const double minor = ratio * major;
        mass[k] = std::max(left, right) + std::log1p(ratio);
        take = right > left ? major : minor;
        omit = right > left ? minor : major;
        change = q * take - p * omit;
    }
    // Keep the centered mean for the root search near zero.
    // For variance, measure each conditional mean down from the
    // largest attainable sum in the favored direction. If taking
    // the new row improves that sum, only the omit case falls behind.
    // Tied scores have zero advantage even at very large tilts.
    const double without = distance[k] + std::max(advantage, 0.0);
    const double with = distance[k - 1] + std::max(-advantage, 0.0);
    const double gap = without - with;
    distance[k] = omit * without + take * with;
    var[k] = omit * var[k] + take * var[k - 1] + (take * omit * gap) * gap;
    mu[k] = omit * mu[k] + take * mu[k - 1] + change * delta;
}
}

SEXP joint_tilt(SEXP th, SEXP scores, SEXP groups, SEXP counts) {
    if (TYPEOF(th) != REALSXP || XLENGTH(th) != 1 ||
        TYPEOF(scores) != REALSXP || TYPEOF(groups) != VECSXP ||
        TYPEOF(counts) != INTSXP || XLENGTH(counts) != XLENGTH(groups)) {
        Rf_error("Invalid inputs to joint_tilt");
    }
    const double theta = REAL(th)[0];
    if (!R_FINITE(theta)) {
        Rf_error("Expected a finite tilt");
    }
    const int *quota = INTEGER(counts);
    const double *x = REAL(scores);
    const R_xlen_t blocks = XLENGTH(groups);
    int largest = 0;
    for (R_xlen_t b = 0; b < blocks; ++b) {
        SEXP rows = VECTOR_ELT(groups, b);
        if (TYPEOF(rows) != INTSXP || XLENGTH(rows) >= INT_MAX ||
            quota[b] < 1 || quota[b] >= XLENGTH(rows)) {
            Rf_error("Invalid active block");
        }
        largest = std::max(largest, quota[b]);
    }
    double *mass = reinterpret_cast<double *>(R_alloc(largest + 1, sizeof(double)));
    double *mu = reinterpret_cast<double *>(R_alloc(largest + 1, sizeof(double)));
    double *var = reinterpret_cast<double *>(R_alloc(largest + 1, sizeof(double)));
    double *distance = reinterpret_cast<double *>(R_alloc(largest + 1, sizeof(double)));
    double *best = reinterpret_cast<double *>(R_alloc(largest + 1, sizeof(double)));
    // Negating the scores for this ordering makes the lowest sums
    // the most favored for a negative tilt.
    const double direction = theta > 0 ? 1.0 : -1.0;
    double log_mgf = 0, mean = 0, variance = 0;
    for (R_xlen_t b = 0; b < blocks; ++b) {
        if (b % 1024 == 0) {
            R_CheckUserInterrupt();
        }
        SEXP rows = VECTOR_ELT(groups, b);
        const int n = Rf_length(rows), m = quota[b];
        const int *index = INTEGER(rows);
        double sum = 0;
        mass[0] = mu[0] = var[0] = distance[0] = 0;
        for (int i = 1; i <= n; ++i) {
            if (i % 256 == 0) {
                R_CheckUserInterrupt();
            }
            const int row = index[i - 1];
            if (row < 1 || row > XLENGTH(scores)) {
                Rf_error("Invalid row index");
            }
            const double score = x[row - 1];
            if (!R_FINITE(score)) {
                Rf_error("Expected finite scaled scores");
            }
            // Taking all rows leaves a centered constant. Update
            // downwards so a row cannot enter the same subset twice.
            const double ranked = direction * score;
            if (i <= m) {
                mass[i] = mu[i] = var[i] = distance[i] = 0;
                best[i] = i == 1 ? ranked : std::min(ranked, best[i - 1]);
            }
            if (i > 1) {
                const double delta = score - sum / (i - 1);
                for (int k = std::min(m, i - 1); k > 0; --k) {
                    // Before insertion, best[k] is the kth largest
                    // favored score. The best sum including this row
                    // replaces exactly that score. Descending k keeps
                    // both old order statistics available for insertion.
                    update(mass, mu, var, distance, k, i, delta, theta,
                           ranked - best[k]);
                    if (ranked > best[k]) {
                        best[k] = k == 1 ? ranked : std::min(ranked, best[k - 1]);
                    }
                }
            }
            sum += score;
        }
        // Restore any residual mean in the supplied scaled scores.
        const double offset = (static_cast<double>(m) / n) * sum;
        log_mgf += mass[m] + theta * offset;
        mean += mu[m] + offset;
        variance += var[m];
    }
    SEXP result = PROTECT(Rf_allocVector(REALSXP, 3));
    REAL(result)[0] = log_mgf;
    REAL(result)[1] = mean;
    REAL(result)[2] = variance;
    UNPROTECT(1);
    return result;
}
