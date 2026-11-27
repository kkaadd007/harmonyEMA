#include "emeans.h"
#include <algorithm>
#include <cmath>
#include <progress.hpp>

namespace {

void assign_nearest(const MATTYPE& cells, const MATTYPE& centers,
                    MATTYPE& sums, VECTYPE& counts) {
  MATTYPE distances = -2 * centers.t() * cells;
  // The squared cell norm is constant across centers.
  distances.each_col() += arma::sum(arma::square(centers), 0).t();
  for (unsigned i = 0; i < cells.n_cols; ++i) {
    const unsigned cluster = distances.col(i).index_min();
    sums.col(cluster) += cells.col(i);
    counts(cluster) += 1;
  }
}

void revive_centers(MATTYPE& centers, MATTYPE& sums, VECTYPE& counts,
                    const EmeansControls& controls) {
  const unsigned k = centers.n_cols;
  const SCALAR threshold = controls.revive_threshold * arma::mean(counts);
  arma::uvec inactive = arma::find(counts < threshold);
  VECTYPE donors = counts;
  donors.elem(inactive).zeros();

  for (auto cluster : inactive) {
    const SCALAR total = arma::accu(donors);
    if (total <= 0) break;
    SCALAR target = arma::randu<SCALAR>() * total;
    unsigned donor = 0;
    while (donor + 1 < k && target >= donors(donor)) {
      target -= donors(donor++);
    }
    // A donor can be split at most once in this revival pass.
    donors(donor) = 0;
    VECTYPE center = centers.col(donor);
    counts(cluster) = counts(donor) *= 0.5;
    for (unsigned dim = 0; dim < centers.n_rows; ++dim) {
      const SCALAR jitter = dim % 2 == 0 ?
        controls.split_jitter : -controls.split_jitter;
      centers(dim, cluster) = center(dim) * (1 + jitter);
      centers(dim, donor) = center(dim) * (1 - jitter);
    }
    sums.col(cluster) = counts(cluster) * centers.col(cluster);
    sums.col(donor) = counts(donor) * centers.col(donor);
  }
}

} // namespace

MATTYPE emeans_centers(const MATTYPE& X, unsigned k, unsigned epochs,
                      unsigned batch_size, bool verbose,
                      const EmeansControls& controls) {
  const unsigned n = X.n_cols;
  const unsigned batch = emeans_batch_size(n, k, epochs, batch_size);
  const unsigned blocks = (n + batch - 1) / batch;
  arma::uvec order = arma::randperm(n);
  MATTYPE centers = X.cols(order.head(k));
  VECTYPE counts(k);
  counts.fill(1e-10);
  MATTYPE sums = centers * SCALAR(1e-10);
  MATTYPE final_sums(X.n_rows, k, arma::fill::zeros);
  VECTYPE final_counts(k, arma::fill::zeros);
  Progress progress(epochs, verbose);
  unsigned step = 0;

  for (unsigned epoch = 0; epoch < epochs; ++epoch) {
    order = arma::randperm(n);
    for (unsigned start = 0; start < n; start += batch, ++step) {
      Rcpp::checkUserInterrupt();
      MATTYPE cells = X.cols(order.subvec(start, std::min(n, start + batch) - 1));
      MATTYPE batch_sums(X.n_rows, k, arma::fill::zeros);
      VECTYPE batch_counts(k, arma::fill::zeros);
      assign_nearest(cells, centers, batch_sums, batch_counts);

      if (epoch + 1 == epochs) {
        final_sums += batch_sums;
        final_counts += batch_counts;
      }
      const SCALAR rate = emeans_step(n, k, epochs, batch, step,
                                     epochs * blocks, controls.init_learning_rate);
      sums = (1 - rate) * sums + rate * batch_sums;
      counts = (1 - rate) * counts + rate * batch_counts;
      for (unsigned cluster = 0; cluster < k; ++cluster) {
        if (counts(cluster) > 0)
          centers.col(cluster) = sums.col(cluster) / counts(cluster);
      }

      if (controls.revive_interval > 0 && k > 1 &&
          (step + 1) % controls.revive_interval == 0) {
        revive_centers(centers, sums, counts, controls);
      }
    }
    progress.increment();
  }

  // Preserve the research algorithm's last-epoch means; no extra Lloyd pass.
  for (unsigned cluster = 0; cluster < k; ++cluster) {
    if (final_counts(cluster) > 0)
      centers.col(cluster) = final_sums.col(cluster) / final_counts(cluster);
  }
  return centers;
}
