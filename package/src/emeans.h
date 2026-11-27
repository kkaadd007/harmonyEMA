#pragma once
#include "types.h"

struct EmeansControls {
  unsigned soft_batch_size = 0;
  double learning_rate = -1;
  double init_learning_rate = -1;
  double lr_floor = 0.1;
  bool cosine = true;
  unsigned revive_interval = 5;
  double revive_threshold = 0.1;
  double split_jitter = 1.0 / 128;
};

unsigned emeans_batch_size(unsigned n, unsigned k, unsigned epochs,
                          unsigned requested);
double emeans_step(unsigned n, unsigned k, unsigned epochs, unsigned batch,
                   unsigned step, unsigned steps, double peak_override = -1,
                   double floor_ratio = 0.1, bool cosine = true);
MATTYPE emeans_centers(const MATTYPE& X, unsigned k, unsigned epochs,
                      unsigned batch_size, bool verbose,
                      const EmeansControls& controls = EmeansControls());
