#include "harmony.h"
#include "emeans.h"
#include <limits>

void HarmonyEMA::configure_emeans(int mode, unsigned epochs, unsigned batch_size) {
  if (!ran_setup || ran_init) Rcpp::stop("Configure e-means after setup and before initialization");
  if (mode < 0 || mode > 2 || epochs < 1) Rcpp::stop("Invalid e-means configuration");
  emeans_mode = mode;
  emeans_epochs = epochs;
  emeans_batch = batch_size;
}

void HarmonyEMA::configure_emeans_controls(Rcpp::List controls) {
  if (!ran_setup || ran_init) Rcpp::stop("Configure e-means controls before initialization");
  emeans_controls.soft_batch_size = Rcpp::as<unsigned>(controls["soft_batch_size"]);
  emeans_controls.learning_rate = Rcpp::as<double>(controls["learning_rate"]);
  emeans_controls.init_learning_rate = Rcpp::as<double>(controls["init_learning_rate"]);
  emeans_controls.lr_floor = Rcpp::as<double>(controls["lr_floor"]);
  emeans_controls.cosine = Rcpp::as<bool>(controls["cosine"]);
  emeans_controls.revive_interval = Rcpp::as<unsigned>(controls["revive_interval"]);
  emeans_controls.revive_threshold = Rcpp::as<double>(controls["revive_threshold"]);
  emeans_controls.split_jitter = Rcpp::as<double>(controls["split_jitter"]);
}

MATTYPE HarmonyEMA::update_soft_assignments(const uvec& ids, const MATTYPE& cells) {
  SPMAT phi = Phi.cols(ids);
  MATTYPE old_R = R.cols(ids);
  E -= sum(old_R, 1) * Pr_b.t();
  O -= old_R * phi.t();
  E = arma::clamp(E, SCALAR(0), std::numeric_limits<SCALAR>::max());
  O = arma::clamp(O, SCALAR(0), std::numeric_limits<SCALAR>::max());

  MATTYPE log_weights = -2 * (1 - Y.t() * cells);
  log_weights.each_col() /= sigma;
  MATTYPE log_diversity = log((2 * E + 1) / (O + E + 1));
  log_diversity.each_row() %= theta.t();
  log_weights += log_diversity * phi;
  log_weights.each_row() -= max(log_weights, 0);
  MATTYPE weights = exp(log_weights);
  weights.each_row() /= sum(weights, 0);

  R.cols(ids) = weights;
  E += sum(weights, 1) * Pr_b.t();
  O += weights * phi.t();
  return weights;
}

void HarmonyEMA::finalize_soft_centers() {
  MATTYPE final_sums = Z_corr * R.t();
  for (unsigned cluster = 0; cluster < K; ++cluster) {
    if (arma::norm(final_sums.col(cluster), 2) > 0)
      Y.col(cluster) = arma::normalise(final_sums.col(cluster));
  }
}


int HarmonyEMA::cluster_emeans() {
  emeans_previous = objective_harmony.size() == 1 ? Z_orig : Z_corr;
  Z_corr = arma::normalise(Z_corr, 2, 0);
  const unsigned requested = emeans_controls.soft_batch_size > 0 ?
    emeans_controls.soft_batch_size : emeans_batch;
  const unsigned horizon = 4;
  const unsigned batch = emeans_batch_size(N, K, horizon, requested);
  const double paper_peak = emeans_step(N, K, horizon, batch, 0, 2,
    emeans_controls.learning_rate, emeans_controls.lr_floor, false);
  // A minimum quarter-pass half-life prevents a rate=1 memory wipe.
  // It is a Harmony-specific safeguard, not an empirical law from the paper.
  const double peak = std::min(paper_peak,
    -std::expm1(-std::log(2.0) * double(batch) / (0.25 * N)));
  VECTYPE counts(K); counts.fill(1e-10);
  MATTYPE sums = Y * SCALAR(1e-10);
  if (adaptive_counts.n_elem == K) {
    counts = adaptive_counts; sums = adaptive_sums;
    VECTYPE mass = sum(R, 1);
    MATTYPE mean = Z_corr * R.t();
    for (unsigned k=0; k<K; ++k) {
      if (mass(k) <= 1e-10) continue;
      mean.col(k) /= mass(k);
      VECTYPE shift = mean.col(k) - adaptive_reference_mean.col(k);
      // Approximate transport: current-membership mean shift translates the
      // historical mean. Unlike exact transport, this needs no extra K x N array.
      sums.col(k) += counts(k) * shift;
      const SCALAR keep = std::exp(-arma::norm(shift, 2) /
                                  std::max(double(sigma(k)), 1e-8));
      sums.col(k) *= keep; counts(k) *= keep;
    }
  }
  if (adaptive_empty_streak.n_elem != K) adaptive_empty_streak.zeros(K);
  double previous_objective = std::numeric_limits<double>::quiet_NaN();
  bool inner_stopped = false;
  unsigned completed = 0;
  Progress progress(max_iter_kmeans, verbose);

  for (unsigned epoch=0; epoch<max_iter_kmeans; ++epoch) {
    uvec order = arma::randperm(N);
    arma::uvec winners(K, arma::fill::zeros);
    for (unsigned start=0; start<N; start+=batch) {
      Rcpp::checkUserInterrupt();
      uvec ids = order.subvec(start, std::min(N, start+batch)-1);
      MATTYPE cells = Z_corr.cols(ids);
      MATTYPE weights = update_soft_assignments(ids, cells);
      for (unsigned i=0; i<weights.n_cols; ++i) ++winners(weights.col(i).index_max());
      const double phase = std::min(adaptive_passes / double(horizon), 1.0);
      const double cosine = emeans_controls.cosine ?
        emeans_controls.lr_floor + (1-emeans_controls.lr_floor) *
        (1+std::cos(arma::datum::pi*phase))/2 : 1.0;
      // Adjust the last, partial batch by the fraction of a nominal batch.
      const SCALAR rate = -std::expm1(std::log1p(-peak*cosine) *
                                      double(ids.n_elem)/batch);
      adaptive_last_rate = rate;
      sums = (1-rate)*sums + rate*cells*weights.t();
      counts = (1-rate)*counts + rate*sum(weights,1);
      for (unsigned k=0; k<K; ++k)
        if (counts(k)>0 && arma::norm(sums.col(k),2)>0)
          Y.col(k)=arma::normalise(sums.col(k)/counts(k));
      adaptive_passes += double(ids.n_elem)/N;
    }
    E = sum(R,1)*Pr_b.t(); O = R*Phi_t;
    VECTYPE mass = sum(R,1);
    MATTYPE final_sums = Z_corr*R.t();
    MATTYPE full_centers = arma::normalise(final_sums,2,0);
    adaptive_last_residual = arma::accu(mass % arma::sum(arma::square(Y-full_centers),0).t())/N;
    dist_mat = 2*(1-Y.t()*Z_corr);
    compute_objective();
    const double objective = objective_kmeans.back();
    const double change = std::abs(objective-previous_objective) /
      std::max(std::abs(previous_objective),1e-12);
    previous_objective = objective;
    bool revived = false;
    // Protect rare clusters: low relative mass alone is NOT enough to revive.
    for (unsigned k=0;k<K;++k) {
      adaptive_empty_streak(k) = mass(k)<1 && winners(k)==0 ?
        adaptive_empty_streak(k)+1 : 0;
    }
    if (epoch+1<max_iter_kmeans && emeans_controls.revive_interval>0 && K>1) {
      VECTYPE donors=mass;
      for (unsigned k=0;k<K;++k) if(adaptive_empty_streak(k)>=2) donors(k)=0;
      for (unsigned k=0;k<K;++k) {
        if(adaptive_empty_streak(k)<2 || counts(k)>=emeans_controls.revive_threshold*arma::mean(counts)) continue;
        const SCALAR total=arma::accu(donors); if(total<=0) break;
        SCALAR target=arma::randu<SCALAR>()*total; unsigned donor=0;
        while(donor+1<K && target>=donors(donor)) target-=donors(donor++);
        donors(donor)=0;
        VECTYPE center=Y.col(donor);
        counts(k)=counts(donor)*SCALAR(.5); counts(donor)=counts(k);
        for(unsigned dim=0;dim<d;++dim) {
          const SCALAR jitter=dim%2==0 ? emeans_controls.split_jitter : -emeans_controls.split_jitter;
          Y(dim,k)=center(dim)*(1+jitter);Y(dim,donor)=center(dim)*(1-jitter);
        }
        Y.col(k)=arma::normalise(Y.col(k));Y.col(donor)=arma::normalise(Y.col(donor));
        sums.col(k)=counts(k)*Y.col(k);sums.col(donor)=counts(donor)*Y.col(donor);
        adaptive_empty_streak(k)=0; ++adaptive_revived; revived=true;
      }
    }
    inner_stopped = epoch>=1 && !revived && epsilon_kmeans>=0 &&
      change<epsilon_kmeans && adaptive_last_residual<epsilon_kmeans;
    ++completed;progress.increment();
    if(inner_stopped || epoch+1==max_iter_kmeans) {
      // Last-pass means finalize the centers actually sent to regression.
      for(unsigned k=0;k<K;++k) if(arma::norm(final_sums.col(k),2)>0)
        Y.col(k)=full_centers.col(k);
      // Final centers must influence the responsibilities used by regression.
      // A deterministic soft-assignment sweep connects finalization to correction.
      // This extra traversal is reported separately, never hidden as free work.
      for(unsigned start=0;start<N;start+=batch) {
        Rcpp::checkUserInterrupt();
        uvec ids=arma::regspace<arma::uvec>(start,std::min(N,start+batch)-1);
        update_soft_assignments(ids,Z_corr.cols(ids));
      }
      ++adaptive_finalization_passes;
      E=sum(R,1)*Pr_b.t();O=R*Phi_t;
      mass=sum(R,1);final_sums=Z_corr*R.t();
      // Replace this epoch's pre-finalization objective, preserving API lengths.
      objective_kmeans.pop_back();objective_kmeans_dist.pop_back();
      objective_kmeans_entropy.pop_back();objective_kmeans_cross.pop_back();
      dist_mat=2*(1-Y.t()*Z_corr);compute_objective();
      adaptive_reference_mean=final_sums;
      for(unsigned k=0;k<K;++k) adaptive_reference_mean.col(k)/=std::max(mass(k),SCALAR(1e-10));
      break;
    }
  }
  adaptive_sums=sums;adaptive_counts=counts;
  adaptive_inner_stopped.push_back(inner_stopped ? 1 : 0);
  kmeans_rounds.push_back(completed);
  objective_harmony.push_back(objective_kmeans.back());
  return 0;
}
