// Quick Adaptive Ternary Segmentation (QATS): scores, searches and decoder.
//
// The core is free of R and Armadillo types: it reads the model through raw
// pointers into memory owned by the caller (no copies) and keeps its own
// buffers in a Workspace that can be reused across calls.
//
// Conventions (0-based throughout):
//  * observations y_0, ..., y_{n-1} and states 0, ..., m-1;
//  * a window is {l, ..., r}, together with the state x0 of observation l - 1
//    (unused when l = 0, where the initial distribution applies);
//  * a 2-segment path on a window has a change point k with l < k <= r:
//    state i1 on l..k-1 and i2 != i1 on k..r;
//  * a 3-segment path has change points l < k1 < k2 <= r and states i1 on
//    l..k1-1, i2 on k1..k2-1 and i3 on k2..r, with i1 != i2 and i2 != i3.
//
// Zero probabilities. When the model has none, a score is the log-likelihood
// of a path (a double). Otherwise a score is the pair (z, v) of the number z
// of zero-probability factors of the path (vanishing emission densities,
// initial probabilities or transitions) and the sum v of the logarithms of
// its other factors; its log-likelihood is v if z = 0 and -Inf otherwise.
// Pairs are compared lexicographically: fewer zero factors first, then larger
// v. This agrees with comparing log-likelihoods whenever one of the two paths
// is possible, and still ranks paths that are both impossible, so that the
// search keeps a direction when no short path is possible on a window. Zero
// emission densities are counted through the matrix ZZ (the matrix F-bar of
// Section 2.3 of the article). Both score types share all code below through
// the template parameter T (Plain or Zeros).
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

namespace qats {

constexpr double NEG_INF = -std::numeric_limits<double>::infinity();

// Scores are compared with a relative tolerance: a beats b only if a exceeds b
// by more than kTol * (1 + |b|). Exact ties, and differences at the level of
// rounding errors, are therefore ties, which are resolved by the order in
// which the candidates are visited. The R reference implementation uses the
// same rule, so that R and C++ resolve ties identically.
constexpr double kTol = 1e-12;
inline bool better(double a, double b) {
  if (b == NEG_INF) return a > NEG_INF;
  return a > b + kTol * (1.0 + std::fabs(b));
}

// Score with zero factors counted separately
struct Score {
  long long z = 0;
  double v = 0.0;
};
inline Score operator+(const Score& a, const Score& b) { return {a.z + b.z, a.v + b.v}; }
inline bool better(const Score& a, const Score& b) {
  if (a.z != b.z) return a.z < b.z;
  return better(a.v, b.v);
}

// Score type for models without zero probabilities: the log-likelihood
struct Plain {
  using S = double;
  static S none() { return NEG_INF; }                // worse than every path
  static S zero() { return 0.0; }                    // empty product
  static S factor(double x) { return x; }            // one factor, log x
  static S stay(double qii, int steps) { return steps * qii; }  // steps > 0
  static S emis(double g, int) { return g; }         // emissions, zero count
  static double logp(S s) { return s; }
  static long long zeros(S) { return 0; }
  static bool same_zeros(S, S) { return true; }
  static double value(S s) { return s; }
  static S tilt(S s, double d) { return s - d; }
};

// Score type for models with zero probabilities: (zero count, log of the rest)
struct Zeros {
  using S = Score;
  static S none() { return {std::numeric_limits<long long>::max() / 4, 0.0}; }
  static S zero() { return {0, 0.0}; }
  static S factor(double x) { return x == NEG_INF ? S{1, 0.0} : S{0, x}; }
  static S stay(double qii, int steps) {
    return qii == NEG_INF ? S{steps, 0.0} : S{0, steps * qii};
  }
  static S emis(double g, int z) { return {z, g}; }
  static double logp(S s) { return s.z == 0 ? s.v : NEG_INF; }
  static long long zeros(S s) { return s.z; }
  static bool same_zeros(S a, S b) { return a.z == b.z; }
  static double value(S s) { return s.v; }
  static S tilt(S s, double d) { s.v -= d; return s; }
};

// The hidden Markov model and the cumulative sums of the log-emission
// densities, as a view on memory owned by the caller.
struct Model {
  int n = 0;                      // number of observations
  int m = 0;                      // number of states
  const double* logPi = nullptr;  // length m: log initial distribution
  const double* qq = nullptr;     // m x m, column-major: log transition matrix
  const double* GG = nullptr;     // m x n, column-major: GG(i, k) = sum over
                                  //   t <= k of log f_i(y_t), where terms equal
                                  //   to -Inf are replaced by 0 if ZZ is given
  const int* ZZ = nullptr;        // m x n or nullptr: ZZ(i, k) = number of
                                  //   t <= k with f_i(y_t) = 0

  std::size_t idx(int i, int k) const {
    return static_cast<std::size_t>(i) + static_cast<std::size_t>(m) * k;
  }
  double lq(int i, int j) const { return qq[idx(i, j)]; }

  // Whether some probability vanishes, which requires the Zeros score type
  bool has_zeros() const {
    if (ZZ != nullptr) return true;
    for (int i = 0; i < m; i++) {
      if (logPi[i] == NEG_INF) return true;
      for (int j = 0; j < m; j++) if (lq(i, j) == NEG_INF) return true;
    }
    return false;
  }

  // Transition i -> j
  template <class T> typename T::S q(int i, int j) const { return T::factor(lq(i, j)); }
  // Emissions of state i at observations a, ..., b (requires a <= b)
  template <class T> typename T::S emis(int i, int a, int b) const {
    const std::size_t ib = idx(i, b);
    const double g = GG[ib] - (a > 0 ? GG[ib - static_cast<std::size_t>(m) * (b - a + 1)] : 0.0);
    int z = 0;
    if (ZZ != nullptr) z = ZZ[ib] - (a > 0 ? ZZ[ib - static_cast<std::size_t>(m) * (b - a + 1)] : 0);
    return T::emis(g, z);
  }
  // Segment in state i on a..b: emissions and the b - a self-transitions
  template <class T> typename T::S seg(int i, int a, int b) const {
    return b > a ? T::stay(lq(i, i), b - a) + emis<T>(i, a, b) : emis<T>(i, a, b);
  }
  // Entering state i at observation l, coming from state x0
  template <class T> typename T::S entry(int i, int l, int x0) const {
    return T::factor(l == 0 ? logPi[i] : lq(x0, i));
  }
};

struct Window {
  int l, r, x0;
  int size() const { return r - l + 1; }
};

// Best path found on a window: score h, change points k and states i. Unused
// entries hold valid placeholders, so that they can never index out of range.
template <class T>
struct Best {
  typename T::S h = T::none();
  std::array<int, 2> k{{0, 0}};
  std::array<int, 3> i{{0, 0, 0}};
  int n_cp = 0;  // number of change points: 0, 1 or 2
};

struct Options {
  int d0 = 3;          // OS scans exhaustively once at most d0 + 1 points remain
  int n_seeds = 3;     // starting points of the alternating search for H3
  bool rotate = false; // tilt the searched functions (Appendix B of the article)
  int v0 = 20;         // maximal number of rounds of the alternating search
  bool pairwise = false; // search the 2-segment split separately for each
                         //   ordered pair of states (one search per pair)
  int check = 256;     // before accepting a window as constant, look for a
                       //   segment of another state on a grid of `check`
                       //   points (0: no check, the algorithm of the article)
};

// Buffers of length m used by the score maps
template <class T>
struct Scratch {
  std::vector<typename T::S> a, c;
  void resize(int m) { a.assign(m, T::zero()); c.assign(m, T::zero()); }
};

// ── Score maps ──────────────────────────────────────────────────────────────
// H1 = best 1-segment path, H2(k) = best 2-segment path with change point k,
// H3(k1, k2) = best 3-segment path with change points k1 < k2, each maximised
// over the states. Ties go to the first candidate in the order i1 (H1),
// (i1, i2) (H2) and (i2, i1, i3) (H3).

template <class T>
Best<T> arg_h1(const Model& M, const Window& w) {
  Best<T> b;
  for (int i = 0; i < M.m; i++) {
    const auto v = M.entry<T>(i, w.l, w.x0) + M.seg<T>(i, w.l, w.r);
    if (better(v, b.h)) { b.h = v; b.i[0] = i; }
  }
  b.i[1] = b.i[2] = b.i[0];
  return b;
}

template <class T>
Best<T> arg_h2(const Model& M, const Window& w, int k, Scratch<T>& s) {
  Best<T> b;
  b.n_cp = 1;
  b.k[0] = b.k[1] = k;
  if (M.m < 2) return b;
  b.i = {{0, 1, 1}};
  auto* a = s.a.data();
  auto* c = s.c.data();
  for (int i = 0; i < M.m; i++) {
    a[i] = M.entry<T>(i, w.l, w.x0) + M.seg<T>(i, w.l, k - 1);
    c[i] = M.seg<T>(i, k, w.r);
  }
  for (int i1 = 0; i1 < M.m; i1++) {
    for (int i2 = 0; i2 < M.m; i2++) {
      if (i2 == i1) continue;
      const auto v = a[i1] + M.q<T>(i1, i2) + c[i2];
      if (better(v, b.h)) { b.h = v; b.i[0] = i1; b.i[1] = i2; b.i[2] = i2; }
    }
  }
  return b;
}

// The 3-segment score is a chain a(i1) + q(i1, i2) + mid(i2) + q(i2, i3) +
// c(i3). For m >= 4 its maximum over the states is found in O(m^2) operations,
// maximising over i1 and over i3 separately for each middle state i2; for
// m <= 3 the m (m - 1)^2 <= 12 triples are enumerated directly, in the same
// order (i2, then i1, then i3), which gives the same result on ties.
template <class T>
Best<T> arg_h3(const Model& M, const Window& w, int k1, int k2, Scratch<T>& s) {
  Best<T> b;
  b.n_cp = 2;
  b.k = {{k1, k2}};
  if (M.m < 2) return b;
  b.i = {{1, 0, 1}};
  auto* a = s.a.data();
  auto* c = s.c.data();
  for (int i = 0; i < M.m; i++) {
    a[i] = M.entry<T>(i, w.l, w.x0) + M.seg<T>(i, w.l, k1 - 1);
    c[i] = M.seg<T>(i, k2, w.r);
  }
  if (M.m <= 3) {
    for (int i2 = 0; i2 < M.m; i2++) {
      const auto mid = M.seg<T>(i2, k1, k2 - 1);
      for (int i1 = 0; i1 < M.m; i1++) {
        if (i1 == i2) continue;
        const auto u = a[i1] + M.q<T>(i1, i2) + mid;
        for (int i3 = 0; i3 < M.m; i3++) {
          if (i3 == i2) continue;
          const auto t = u + M.q<T>(i2, i3) + c[i3];
          if (better(t, b.h)) { b.h = t; b.i = {{i1, i2, i3}}; }
        }
      }
    }
    return b;
  }
  for (int i2 = 0; i2 < M.m; i2++) {
    int j1 = (i2 == 0) ? 1 : 0, j3 = j1;
    auto A = T::none(), C = T::none();
    for (int j = 0; j < M.m; j++) {
      if (j == i2) continue;
      const auto u = a[j] + M.q<T>(j, i2);
      if (better(u, A)) { A = u; j1 = j; }
      const auto v = M.q<T>(i2, j) + c[j];
      if (better(v, C)) { C = v; j3 = j; }
    }
    const auto t = A + M.seg<T>(i2, k1, k2 - 1) + C;
    if (better(t, b.h)) { b.h = t; b.i = {{j1, i2, j3}}; }
  }
  return b;
}

// Values only, for the probes of the searches: the maxima over the states of
// the 2- and 3-segment scores, without the maximising states. They use plain
// comparisons, and for H3 the maximum over the outer states for each middle
// state (O(m^2), also for m <= 3), which makes a probe up to three times
// cheaper than arg_h2 or arg_h3. Those keep the first maximiser within the
// tolerance of better(), so the values can differ by rounding and by at most
// that tolerance; the searches compare probes with better(), and the point a
// search returns is evaluated again with arg_h2 or arg_h3.
inline void take_max(double& b, double v) { if (v > b) b = v; }
inline void take_max(Score& b, const Score& v) {
  if (v.z < b.z || (v.z == b.z && v.v > b.v)) b = v;
}

template <class T>
typename T::S h2_value(const Model& M, const Window& w, int k, Scratch<T>& s) {
  auto b = T::none();
  auto* a = s.a.data();
  auto* c = s.c.data();
  for (int i = 0; i < M.m; i++) {
    a[i] = M.entry<T>(i, w.l, w.x0) + M.seg<T>(i, w.l, k - 1);
    c[i] = M.seg<T>(i, k, w.r);
  }
  for (int i1 = 0; i1 < M.m; i1++)
    for (int i2 = 0; i2 < M.m; i2++)
      if (i2 != i1) take_max(b, a[i1] + M.q<T>(i1, i2) + c[i2]);
  return b;
}

template <class T>
typename T::S h3_value(const Model& M, const Window& w, int k1, int k2, Scratch<T>& s) {
  auto b = T::none();
  auto* a = s.a.data();
  auto* c = s.c.data();
  for (int i = 0; i < M.m; i++) {
    a[i] = M.entry<T>(i, w.l, w.x0) + M.seg<T>(i, w.l, k1 - 1);
    c[i] = M.seg<T>(i, k2, w.r);
  }
  for (int i2 = 0; i2 < M.m; i2++) {
    auto A = T::none(), C = T::none();
    for (int j = 0; j < M.m; j++) {
      if (j == i2) continue;
      take_max(A, a[j] + M.q<T>(j, i2));
      take_max(C, M.q<T>(i2, j) + c[j]);
    }
    take_max(b, A + M.seg<T>(i2, k1, k2 - 1) + C);
  }
  return b;
}

// ── Optimistic search ───────────────────────────────────────────────────────
// Optimistic search (Kovacs et al., 2024) for a local maximum of `final_f` on
// {L, ..., R}, with step ratio nu = 1/2, first probe M (the default probe if M
// lies outside [L, R]) and an exhaustive scan once at most d0 + 1 points
// remain. The bracket is narrowed with `probe_f`, which equals `final_f` unless
// the function is tilted. The final scan starts at the best probe M and moves
// only on a strict improvement, so that on ties M is kept and the result is a
// local maximum of final_f. Returns the maximiser; its value is in f_best.
template <class S, class FP, class FF>
int optimistic_search(int L, int R, int M, int d0, FP&& probe_f, FF&& final_f,
                      bool same, S& f_best) {
  const double nu = 0.5;
  if (M < L || M > R) M = static_cast<int>(std::floor((L + nu * R) / (1.0 + nu)));
  S HM = probe_f(M);
  while (R - L > d0) {
    const bool right_larger = (R - M > M - L);
    const int W = right_larger
                    ? static_cast<int>(std::ceil(R - nu * (R - M)))
                    : static_cast<int>(std::ceil(L + nu * (M - L)));
    if (W == L || W == R) break;
    const S HW = probe_f(W);
    if (better(HW, HM)) {
      if (right_larger) L = M; else R = M;
      M = W; HM = HW;
    } else {
      if (right_larger) R = W; else L = W;
    }
  }
  int k_best = M;
  f_best = same ? HM : final_f(M);
  for (int k = L; k <= R; k++) {
    if (k == M) continue;
    const S v = final_f(k);
    if (better(v, f_best)) { k_best = k; f_best = v; }
  }
  return k_best;
}

// One-dimensional search of f on {L, ..., R} with first probe M: optimistic
// search of f, or of the tilted f(k) - a k when opts.rotate is set, where a is
// the slope between the end points (no tilt if their numbers of zero factors
// differ). Returns the maximiser, value in f_best.
template <class T, class F>
int search_1d(int L, int R, int M, const Options& opts, F&& f, typename T::S& f_best) {
  double a = 0.0;
  if (opts.rotate && L < R) {
    const auto fR = f(R), fL = f(L);
    if (T::same_zeros(fR, fL)) a = (T::value(fR) - T::value(fL)) / (R - L);
    if (!std::isfinite(a)) a = 0.0;
  }
  if (a == 0.0) return optimistic_search(L, R, M, opts.d0, f, f, true, f_best);
  auto tilted = [&](int k) { return T::tilt(f(k), a * k); };
  return optimistic_search(L, R, M, opts.d0, tilted, f, false, f_best);
}

// Best 2-segment path on a window of size >= 3, by optimistic search
template <class T>
Best<T> search_h2(const Model& M, const Window& w, const Options& opts, Scratch<T>& s) {
  typename T::S hk;
  if (!opts.pairwise) {
    // One search over k of H2(k), the maximum over the pairs of states
    auto f = [&](int k) { return h2_value<T>(M, w, k, s); };
    const int k = search_1d<T>(w.l + 1, w.r, -1, opts, f, hk);
    return arg_h2<T>(M, w, k, s);
  }
  // One search over k for each ordered pair (a, b), a != b: for fixed states
  // the score is c_ab + D_ab(k), with D_ab a random walk in k, which has
  // fewer local maxima than the maximum over the pairs.
  auto best = T::none();
  int bk = w.r;
  for (int a = 0; a < M.m; a++) {
    const auto ea = M.entry<T>(a, w.l, w.x0);
    for (int b = 0; b < M.m; b++) {
      if (b == a) continue;
      const auto qab = M.q<T>(a, b);
      auto f = [&](int k) { return ea + M.seg<T>(a, w.l, k - 1) + qab + M.seg<T>(b, k, w.r); };
      const int k = search_1d<T>(w.l + 1, w.r, -1, opts, f, hk);
      if (better(hk, best)) { best = hk; bk = k; }
    }
  }
  return arg_h2<T>(M, w, bk, s);
}

// Alternating search of H3 from the seed (k1, k2) = (undefined, seed): search
// k1 with k2 fixed, then k2 with k1 fixed, and so on, while the score
// increases (at most opts.v0 rounds). When the pair reaches the diagonal
// k2 = k1 + 1, search along the diagonal.
template <class T>
typename T::S alternate(const Model& M, const Window& w, int seed, const Options& opts,
                        Scratch<T>& s, int& k1, int& k2) {
  using S = typename T::S;
  k1 = -1;
  k2 = seed;
  S h_old = T::none(), h_new = T::none(), hk;
  int tau = 0, v = 1;
  while ((better(h_new, h_old) && v < opts.v0) || v == 1) {
    h_old = h_new;
    if (tau == 0) {
      const int kk2 = k2;
      k1 = search_1d<T>(w.l + 1, kk2 - 1, k1, opts,
                        [&](int k) { return h3_value<T>(M, w, k, kk2, s); }, hk);
    } else {
      const int kk1 = k1;
      k2 = search_1d<T>(kk1 + 1, w.r, k2, opts,
                        [&](int k) { return h3_value<T>(M, w, kk1, k, s); }, hk);
    }
    if (k1 + 1 == k2) {
      k1 = search_1d<T>(w.l + 1, w.r - 1, k1, opts,
                        [&](int k) { return h3_value<T>(M, w, k, k + 1, s); }, hk);
      k2 = k1 + 1;
    }
    h_new = hk;  // = H3(k1, k2): the value of the last search's result
    tau = 1 - tau;
    v++;
  }
  return h_new;
}

// Best 3-segment path on a window of size >= 3: alternating searches from
// opts.n_seeds seeds if the window has more than d0 + 1 points, full search
// otherwise.
template <class T>
Best<T> search_h3(const Model& M, const Window& w, const Options& opts, Scratch<T>& s) {
  int b1 = w.l + 1, b2 = w.l + 2;
  auto bh = T::none();
  if (w.r - w.l > opts.d0) {
    int prev_seed = -1;
    for (int j = 1; j <= opts.n_seeds; j++) {
      const int seed = static_cast<int>(std::floor(
        w.l + 2 + static_cast<double>(j) / (opts.n_seeds + 1) * (w.r - w.l - 1.0)));
      if (seed == prev_seed) continue;  // duplicate seeds give the same result
      prev_seed = seed;
      int k1, k2;
      const auto h = alternate<T>(M, w, seed, opts, s, k1, k2);
      if (better(h, bh)) { bh = h; b1 = k1; b2 = k2; }
    }
  } else {
    for (int k1 = w.l + 1; k1 < w.r; k1++) {
      for (int k2 = k1 + 1; k2 <= w.r; k2++) {
        const auto h = arg_h3<T>(M, w, k1, k2, s).h;
        if (better(h, bh)) { bh = h; b1 = k1; b2 = k2; }
      }
    }
  }
  return arg_h3<T>(M, w, b1, b2, s);
}

// Check before accepting the window w as constant in state a. For each state
// b != a, a segment of state b on k1..k2-1 changes the score of the constant
// path by D(k2) - D(k1) plus transition terms, where
//   D(k) = GG(b, k - 1) - GG(a, k - 1) + k (q_bb - q_aa).
// The largest increase of D between two points of a grid of G + 1 points
// l = p_0 < ... < p_G = r + 1 (a running minimum, O(G)) gives a candidate,
// whose exact score (best states for those change points) is returned. A
// segment longer than about 2 |w| / G overlaps a grid interval. Cost
// O(m min(G, |w|) + m^3) per window: for each of the m - 1 states b, a scan of
// at most min(G, |w|) grid points and one exact score in O(m^2).
inline Best<Plain> grid_check(const Model& M, const Window& w, int a, int G,
                              Scratch<Plain>& s) {
  Best<Plain> best;
  const int L = w.size();
  if (G > L) G = L;
  auto cum = [&](int i, int k) { return k > 0 ? M.GG[M.idx(i, k - 1)] : 0.0; };
  for (int b = 0; b < M.m; b++) {
    if (b == a) continue;
    const double slope = M.lq(b, b) - M.lq(a, a);
    auto D = [&](int k) { return cum(b, k) - cum(a, k) + slope * k; };
    double dmin = D(w.l), gain = NEG_INF;
    int kmin = w.l, c1 = -1, c2 = -1;
    for (int g = 1; g <= G; g++) {
      const int k = w.l + static_cast<int>((static_cast<long long>(g) * L) / G);
      const double d = D(k);
      // Compared with the tolerance of better(), so that exact ties (common
      // with discrete emissions) go to the first pair in both engines.
      if (better(d - dmin, gain)) { gain = d - dmin; c1 = kmin; c2 = k; }
      if (better(dmin, d)) { dmin = d; kmin = k; }
    }
    if (c1 < 0 || (c1 == w.l && c2 == w.r + 1)) continue;  // none, or constant b
    Best<Plain> c;
    if (c1 == w.l) {
      c = arg_h2<Plain>(M, w, c2, s);
    } else if (c2 == w.r + 1) {
      c = arg_h2<Plain>(M, w, c1, s);
    } else {
      c = arg_h3<Plain>(M, w, c1, c2, s);
    }
    if (better(c.h, best.h)) best = c;
  }
  return best;
}

// The same check for models with zero probabilities. Scores are pairs (number
// of zero factors, log of the other factors), compared lexicographically: they
// form a totally ordered group, so the largest increase of D between two grid
// points is again found with a running minimum. The comparisons use better(),
// as in the plain case.
inline Best<Zeros> grid_check(const Model& M, const Window& w, int a, int G,
                              Scratch<Zeros>& s) {
  Best<Zeros> best;
  const int L = w.size();
  if (G > L) G = L;
  auto cum = [&](int i, int k) { return k > 0 ? M.emis<Zeros>(i, 0, k - 1) : Zeros::zero(); };
  for (int b = 0; b < M.m; b++) {
    if (b == a) continue;
    auto D = [&](int k) {
      const Score u = cum(b, k) + Zeros::stay(M.lq(b, b), k);
      const Score v = cum(a, k) + Zeros::stay(M.lq(a, a), k);
      return Score{u.z - v.z, u.v - v.v};
    };
    Score dmin = D(w.l), gain = Zeros::none();
    int kmin = w.l, c1 = -1, c2 = -1;
    for (int g = 1; g <= G; g++) {
      const int k = w.l + static_cast<int>((static_cast<long long>(g) * L) / G);
      const Score d = D(k);
      const Score inc{d.z - dmin.z, d.v - dmin.v};
      if (better(inc, gain)) { gain = inc; c1 = kmin; c2 = k; }
      if (better(dmin, d)) { dmin = d; kmin = k; }
    }
    if (c1 < 0 || (c1 == w.l && c2 == w.r + 1)) continue;  // none, or constant b
    Best<Zeros> c;
    if (c1 == w.l) {
      c = arg_h2<Zeros>(M, w, c2, s);
    } else if (c2 == w.r + 1) {
      c = arg_h2<Zeros>(M, w, c1, s);
    } else {
      c = arg_h3<Zeros>(M, w, c1, c2, s);
    }
    if (better(c.h, best.h)) best = c;
  }
  return best;
}

// First observation t in l..r with f_i(y_t) = 0, or -1 if there is none, by
// binary search on the non-decreasing counts ZZ(i, .)
inline int first_zero(const Model& M, int i, int l, int r) {
  if (M.ZZ == nullptr) return -1;
  const int base = l > 0 ? M.ZZ[M.idx(i, l - 1)] : 0;
  if (M.ZZ[M.idx(i, r)] == base) return -1;
  int lo = l, hi = r;  // invariant: ZZ(i, hi) > base
  while (lo < hi) {
    const int mid = lo + (hi - lo) / 2;
    if (M.ZZ[M.idx(i, mid)] > base) hi = mid; else lo = mid + 1;
  }
  return lo;
}

// ── Decoder ─────────────────────────────────────────────────────────────────

// Result: the final partition of {0, ..., n-1} into intervals with their
// states, the log-likelihood log P(X = x, Y = y) of the decoded path and its
// number of zero-probability factors (logp = -Inf if positive).
struct Segmentation {
  std::vector<int> left;   // left end point of each interval, increasing
  std::vector<int> state;  // state of each interval
  double logp = 0.0;
  long long n_zero = 0;
  std::size_t n_windows = 0;  // number of windows examined
};

struct Workspace {
  std::vector<std::array<int, 2>> pending;  // stack of windows still to examine
  Scratch<Plain> plain;
  Scratch<Zeros> zeros;
};

// Runs QATS from the initial partition with left end points init_left
// (increasing, init_left[0] = 0). Windows are examined from left to right;
// a window is split when its best 2- or 3-segment path beats its best
// constant path, and otherwise accepted with the best constant path.
template <class T>
void decode_t(const Model& M, const Options& opts, const std::vector<int>& init_left,
              Workspace& ws, Scratch<T>& s, Segmentation& out) {
  s.resize(M.m);
  ws.pending.clear();
  out.left.clear();
  out.state.clear();
  out.n_windows = 0;
  auto total = T::zero();
  // Pending windows are kept on a stack with the leftmost window on top, so
  // that windows are examined from left to right and the state x0 preceding
  // the current window is always that of the last accepted window.
  const int U = static_cast<int>(init_left.size());
  for (int u = U - 1; u >= 0; u--) {
    const int r = (u + 1 < U) ? init_left[u + 1] - 1 : M.n - 1;
    ws.pending.push_back({{init_left[u], r}});
  }
  while (!ws.pending.empty()) {
    const auto lr = ws.pending.back();
    ws.pending.pop_back();
    const Window w{lr[0], lr[1], out.state.empty() ? 0 : out.state.back()};
    out.n_windows++;
    const Best<T> one = arg_h1<T>(M, w);
    Best<T> split;
    if (M.m >= 2 && w.size() == 2) {
      split = arg_h2<T>(M, w, w.r, s);
    } else if (M.m >= 2 && w.size() >= 3) {
      const Best<T> b2 = search_h2<T>(M, w, opts, s);
      const Best<T> b3 = search_h3<T>(M, w, opts, s);
      split = better(b3.h, b2.h) ? b3 : b2;  // ties: fewer change points
    }
    if constexpr (std::is_same<T, Zeros>::value) {
      // The best constant path has vanishing emission densities: also try the
      // splits that isolate its first impossible observation t, which the
      // searches can miss (a single observation is a spike on the diagonal).
      const int t = (one.h.z > 0 && M.m >= 2 && w.size() >= 2)
                      ? first_zero(M, one.i[0], w.l, w.r) : -1;
      if (t >= 0) {
        if (t > w.l) {
          const Best<T> c = arg_h2<T>(M, w, t, s);
          if (better(c.h, split.h)) split = c;
        }
        if (t < w.r) {
          const Best<T> c = arg_h2<T>(M, w, t + 1, s);
          if (better(c.h, split.h)) split = c;
        }
        if (t > w.l && t < w.r) {
          const Best<T> c = arg_h3<T>(M, w, t, t + 1, s);
          if (better(c.h, split.h)) split = c;
        }
      }
    }
    if (opts.check > 0 && M.m >= 2 && w.size() >= 3 &&
        !(split.n_cp > 0 && better(split.h, one.h))) {
      const Best<T> c = grid_check(M, w, one.i[0], opts.check, s);
      if (c.n_cp > 0 && better(c.h, one.h)) split = c;
    }
    if (split.n_cp > 0 && better(split.h, one.h)) {
      if (split.n_cp == 1) {
        ws.pending.push_back({{split.k[0], w.r}});
        ws.pending.push_back({{w.l, split.k[0] - 1}});
      } else {
        ws.pending.push_back({{split.k[1], w.r}});
        ws.pending.push_back({{split.k[0], split.k[1] - 1}});
        ws.pending.push_back({{w.l, split.k[0] - 1}});
      }
    } else {
      out.left.push_back(w.l);
      out.state.push_back(one.i[0]);
      total = total + one.h;  // entry into the interval and its segment
    }
  }
  out.logp = T::logp(total);
  out.n_zero = T::zeros(total);
}

// Decodes with the score type the model needs
void decode(const Model& M, const Options& opts, const std::vector<int>& init_left,
            Workspace& ws, Segmentation& out);

// Writes the path of a segmentation into xx[0..n-1]
void expand(const Segmentation& seg, int n, int* xx);

// Log-likelihood of an arbitrary path x and its number of zero factors
double path_logp(const Model& M, const int* xx, long long* n_zero = nullptr);

}  // namespace qats
