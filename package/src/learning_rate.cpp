#include "emeans.h"
#include <algorithm>
#include <cmath>

// Bessa et al., arXiv:2611.09501v1, Table 2. These empirical laws were
// fitted to Euclidean embeddings, not Harmony's batch-aware soft objective.
unsigned emeans_batch_size(unsigned n, unsigned k, unsigned epochs,
                          unsigned requested) {
  if (requested > 0) return std::min(n, requested);
  double batch = 0.035 * std::pow(k, 0.13) * std::pow(n, 0.88) *
    std::pow(epochs, 0.81);
  if (n > 2000000) batch /= 8.0;
  batch = std::pow(2.0, std::round(std::log2(batch)));
  return static_cast<unsigned>(std::max(1.0, std::min(double(n), batch)));
}

double emeans_step(unsigned n, unsigned k, unsigned epochs, unsigned batch,
                   unsigned step, unsigned steps, double peak_override,
                   double floor_ratio, bool cosine) {
  const double peak = peak_override > 0 ? peak_override :
    std::min(1.0, 0.824 * std::pow(k, -0.46) * std::pow(batch, 0.90) *
             std::pow(n, -0.45) * std::pow(epochs, -0.11));
  if (!cosine) return peak;

  const double phase = steps > 1 ? double(step) / (steps - 1) : 0.0;
  // Keep the original default expression to avoid floating-point drift.
  if (floor_ratio == 0.1)
    return peak * (0.1 + 0.45 * (1.0 + std::cos(arma::datum::pi * phase)));
  return peak * (floor_ratio + (1.0 - floor_ratio) / 2 *
                (1.0 + std::cos(arma::datum::pi * phase)));
}
