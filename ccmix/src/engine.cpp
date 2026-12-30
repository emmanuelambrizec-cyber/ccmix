// ccmix C++ engine: exact L2 integrals of weighted empirical (step) copulas.
// Compiled automatically when the package is installed (R CMD INSTALL); see README, section "C++ toolchain".
// All integrals are exact for the step functions; no interpolation is involved.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

namespace {
struct Event { double x, y; long double w; };

// A range-add tree maintains integral F(y) dy and integral F(y)^2 dy.
// All accumulation is in long double. Each leaf is an actual step interval.
class SquareTree {
  std::vector<long double> width, first, second, lazy;
  const std::vector<double>& breaks;
  int count;
  void build(int node, int lo, int hi) {
    width[node] = static_cast<long double>(breaks[hi+1]) - breaks[lo];
    if (lo < hi) {
      int mid = (lo + hi)/2;
      build(node*2, lo, mid); build(node*2+1, mid+1, hi);
    }
  }
  void apply(int node, long double delta) {
    second[node] += delta * (2*first[node] + delta*width[node]);
    first[node] += delta*width[node];
    lazy[node] += delta;
  }
  void add(int node, int lo, int hi, int from, long double delta) {
    if (hi < from) return;
    if (from <= lo) { apply(node, delta); return; }
    int mid = (lo+hi)/2;
    if (lazy[node] != 0) {
      apply(node*2, lazy[node]); apply(node*2+1, lazy[node]);
      lazy[node] = 0;
    }
    add(node*2, lo, mid, from, delta);
    add(node*2+1, mid+1, hi, from, delta);
    first[node] = first[node*2] + first[node*2+1];
    second[node] = second[node*2] + second[node*2+1];
  }
public:
  explicit SquareTree(const std::vector<double>& b): breaks(b), count(b.size()-1) {
    width.assign(4*count+8,0); first=width; second=width; lazy=width;
    build(1,0,count-1);
  }
  void add_suffix(int from, long double delta) { add(1,0,count-1,from,delta); }
  long double square_integral() const { return second[1]; }
};

void append_events(std::vector<Event>& events, const NumericMatrix& a, int sign) {
  if (a.ncol()!=3) stop("Point matrices must have columns u, v, weight.");
  for (int k=0;k<a.nrow();++k) {
    double x=a(k,0), y=a(k,1), w=a(k,2);
    if (!std::isfinite(x)||!std::isfinite(y)||!std::isfinite(w)||
        x<0||x>1||y<0||y>1||w<0) stop("Invalid empirical-copula point.");
    // Jumps on x=1 or y=1 contribute zero Lebesgue area.
    if (w>0 && x<1 && y<1) events.push_back({x,y,sign*static_cast<long double>(w)});
  }
}

double exact_l2_squared(const NumericMatrix& a,const NumericMatrix& b) {
  std::vector<Event> events;
  events.reserve(a.nrow()+b.nrow());
  append_events(events,a,1); append_events(events,b,-1);
  if (events.empty()) return 0;
  std::sort(events.begin(),events.end(),[](const Event& a,const Event& b){
    return a.x<b.x || (a.x==b.x && a.y<b.y);
  });
  // Combine identical jumps before integrating, including exact cancellation.
  std::vector<Event> merged;
  for (size_t k=0;k<events.size();) {
    size_t end=k+1; long double w=events[k].w;
    while (end<events.size() && events[end].x==events[k].x && events[end].y==events[k].y) {
      w+=events[end].w; ++end;
    }
    if (w!=0) merged.push_back({events[k].x,events[k].y,w});
    k=end;
  }
  if (merged.empty()) return 0;
  std::vector<double> ys;
  ys.reserve(merged.size()+2); ys.push_back(0); ys.push_back(1);
  long double total_abs_weight=0;
  for (const Event& e:merged) {ys.push_back(e.y);total_abs_weight+=std::abs(e.w);}
  std::sort(ys.begin(),ys.end());
  ys.erase(std::unique(ys.begin(),ys.end()),ys.end());
  SquareTree tree(ys);
  long double area=0;
  const long double roundoff=256*std::numeric_limits<long double>::epsilon()*
    static_cast<long double>(merged.size()+1)*total_abs_weight*total_abs_weight;
  for (size_t k=0;k<merged.size();) {
    double x=merged[k].x; size_t end=k;
    while (end<merged.size() && merged[end].x==x) {
      int iy=std::lower_bound(ys.begin(),ys.end(),merged[end].y)-ys.begin();
      tree.add_suffix(iy,merged[end].w); ++end;
    }
    long double q=tree.square_integral();
    if (q < -roundoff) stop("Negative squared integral beyond roundoff tolerance.");
    if (q<0) q=0;
    double next_x=(end<merged.size()?merged[end].x:1.0);
    area+=(static_cast<long double>(next_x)-x)*q;
    k=end;
  }
  return static_cast<double>(area);
}

std::vector<double> weighted_margins(const std::vector<double>& w,
                                   const IntegerVector& order,
                                   const IntegerVector& ends) {
  const int n=w.size();
  if (order.size()!=n || ends.size()<1 || ends[ends.size()-1]!=n)
    stop("Invalid cached margin order.");
  long double sum=0;for (double v:w) sum+=v;
  const double denominator=static_cast<double>(sum);
  if (!(denominator>0)) stop("Zero weight mass.");
  std::vector<double> result(n);
  long double cumulative=0; int from=0;
  for (int g=0;g<ends.size();++g) {
    int end=ends[g];
    for (int j=from;j<end;++j) cumulative+=w[order[j]];
    // Match R's cumsum (double output) followed by division and pmin(1,...).
    double value=std::min(1.0,static_cast<double>(cumulative)/denominator);
    for (int j=from;j<end;++j) result[order[j]]=value;
    from=end;
  }
  return result;
}

// Weighted points (margin_x, margin_y, weight) of the local copula defined by
// raw kernel column `col` of K, with rows in `ex1`, `ex2` removed (0-based, -1 = none).
// Separate normalization; empty kernel -> uniform weights over the retained rows.
std::vector<double> loo_weights(const NumericMatrix& K, int col, int ex1, int ex2) {
  const int n = K.nrow();
  std::vector<double> w(n);
  long double mass = 0;
  for (int k = 0; k < n; ++k) {
    double v = (k == ex1 || k == ex2) ? 0.0 : K(k, col);
    w[k] = v; mass += v;
  }
  if (!(mass > 0)) {
    int kept = 0;
    for (int k = 0; k < n; ++k) if (k != ex1 && k != ex2) ++kept;
    for (int k = 0; k < n; ++k) w[k] = (k == ex1 || k == ex2) ? 0.0 : 1.0 / kept;
    return w;
  }
  double d = static_cast<double>(mass);
  for (int k = 0; k < n; ++k) w[k] /= d;
  return w;
}

NumericMatrix points_from_weights(const std::vector<double>& w,
                                  const IntegerVector& ox, const IntegerVector& ex,
                                  const IntegerVector& oy, const IntegerVector& ey) {
  const int n = w.size();
  std::vector<double> x = weighted_margins(w, ox, ex);
  std::vector<double> y = weighted_margins(w, oy, ey);
  int active = 0;
  for (int k = 0; k < n; ++k) if (w[k] > 0) ++active;
  NumericMatrix P(active, 3); int r = 0;
  for (int k = 0; k < n; ++k) if (w[k] > 0) { P(r,0) = x[k]; P(r,1) = y[k]; P(r,2) = w[k]; ++r; }
  return P;
}
}

// [[Rcpp::export]]
double cpp_l2_squared(NumericMatrix a, NumericMatrix b) {
  return exact_l2_squared(a, b);
}

// [[Rcpp::export]]
NumericMatrix cpp_points(NumericMatrix K, int col, int ex1, int ex2,
                            IntegerVector ox, IntegerVector ex, IntegerVector oy, IntegerVector ey) {
  // col, ex1, ex2 are 1-based; ex = 0 means no exclusion.
  std::vector<double> w = loo_weights(K, col - 1, ex1 - 1, ex2 - 1);
  return points_from_weights(w, ox, ex, oy, ey);
}

// Candidate-copula dissimilarity for pairs of anchors: for each column k, anchors pairs(0,k), pairs(1,k) (1-based columns of K),
// excluded rows excl(0,k), excl(1,k) (1-based, 0 = none).
// Returns d_a = ||C_a - C_ab||, d_b = ||C_b - C_ab||, Dstar = max(d_a, d_b).
// [[Rcpp::export]]
NumericMatrix cpp_dissim_pairs(NumericMatrix K, IntegerMatrix pairs, IntegerMatrix excl,
                               IntegerVector ox, IntegerVector ex, IntegerVector oy, IntegerVector ey) {
  if (pairs.nrow() != 2 || excl.nrow() != 2 || pairs.ncol() != excl.ncol())
    stop("pairs and excl must be 2 x m.");
  const int n = K.nrow();
  NumericMatrix out(pairs.ncol(), 3);
  for (int k = 0; k < pairs.ncol(); ++k) {
    if ((k & 255) == 0) checkUserInterrupt();
    int a = pairs(0,k) - 1, b = pairs(1,k) - 1, e1 = excl(0,k) - 1, e2 = excl(1,k) - 1;
    if (a < 0 || b < 0 || a >= K.ncol() || b >= K.ncol() || e1 >= n || e2 >= n)
      stop("Index out of range.");
    std::vector<double> wa = loo_weights(K, a, e1, e2);
    std::vector<double> wb = loo_weights(K, b, e1, e2);
    std::vector<double> wc(n);
    for (int r = 0; r < n; ++r) wc[r] = 0.5 * wa[r] + 0.5 * wb[r];
    NumericMatrix Pa = points_from_weights(wa, ox, ex, oy, ey);
    NumericMatrix Pb = points_from_weights(wb, ox, ex, oy, ey);
    NumericMatrix Pc = points_from_weights(wc, ox, ex, oy, ey);
    double da = exact_l2_squared(Pa, Pc), db = exact_l2_squared(Pb, Pc);
    out(k,0) = std::sqrt(da); out(k,1) = std::sqrt(db); out(k,2) = std::sqrt(std::max(da, db));
  }
  colnames(out) = CharacterVector::create("d_a", "d_b", "Dstar");
  return out;
}

// Integrated Brier score of local copulas at anchor columns `cols` (1-based) of K,
// using only rows with keep == 1 (separate normalization; empty kernel -> uniform on kept rows),
// evaluated at test points (W1[k], W2[k]).
// S = int C^2 - 2 sum_j a_j (1 - x_j1 v W1)(1 - x_j2 v W2) + (1 - W1)(1 - W2).
// [[Rcpp::export]]
NumericVector cpp_brier_local(NumericMatrix K, IntegerVector cols, IntegerMatrix keep,
                                 NumericVector W1, NumericVector W2,
                                 IntegerVector ox, IntegerVector ex, IntegerVector oy, IntegerVector ey) {
  // keep: n x m matrix (one column of 0/1 per evaluation)
  const int n = K.nrow(), m = cols.size();
  if (keep.nrow() != n || keep.ncol() != m || W1.size() != m || W2.size() != m) stop("Bad dimensions.");
  NumericVector out(m);
  NumericMatrix empty(0, 3);
  for (int k = 0; k < m; ++k) {
    if ((k & 63) == 0) checkUserInterrupt();
    int c = cols[k] - 1;
    std::vector<double> w(n); long double mass = 0; int kept = 0;
    for (int r = 0; r < n; ++r) { if (keep(r,k)) { w[r] = K(r,c); mass += w[r]; ++kept; } else w[r] = 0; }
    if (kept == 0) stop("No rows kept.");
    if (!(mass > 0)) { for (int r = 0; r < n; ++r) w[r] = keep(r,k) ? 1.0 / kept : 0.0; }
    else { double d = static_cast<double>(mass); for (int r = 0; r < n; ++r) w[r] /= d; }
    NumericMatrix P = points_from_weights(w, ox, ex, oy, ey);
    double sq = exact_l2_squared(P, empty);
    long double cr = 0;
    for (int j = 0; j < P.nrow(); ++j)
      cr += P(j,2) * (1 - std::max(P(j,0), (double)W1[k])) * (1 - std::max(P(j,1), (double)W2[k]));
    out[k] = sq - 2 * static_cast<double>(cr) + (1 - W1[k]) * (1 - W2[k]);
  }
  return out;
}
