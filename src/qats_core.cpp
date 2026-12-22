#include "qats_core.h"

namespace qats {

void decode(const Model& M, const Options& opts, const std::vector<int>& init_left,
            Workspace& ws, Segmentation& out) {
  if (M.has_zeros()) {
    decode_t<Zeros>(M, opts, init_left, ws, ws.zeros, out);
  } else {
    decode_t<Plain>(M, opts, init_left, ws, ws.plain, out);
  }
}

void expand(const Segmentation& seg, int n, int* xx) {
  const std::size_t U = seg.left.size();
  for (std::size_t u = 0; u < U; u++) {
    const int r = (u + 1 < U) ? seg.left[u + 1] : n;
    std::fill(xx + seg.left[u], xx + r, seg.state[u]);
  }
}

double path_logp(const Model& M, const int* xx, long long* n_zero) {
  Score res = Zeros::factor(M.logPi[xx[0]]);
  int start = 0;
  for (int k = 1; k <= M.n; k++) {
    if (k == M.n || xx[k] != xx[start]) {
      res = res + M.seg<Zeros>(xx[start], start, k - 1);
      if (k < M.n) res = res + M.q<Zeros>(xx[start], xx[k]);
      start = k;
    }
  }
  if (n_zero != nullptr) *n_zero = res.z;
  return Zeros::logp(res);
}

}  // namespace qats
