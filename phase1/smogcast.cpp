// SmogCast serial baseline (CC425 CCP-1, Phase 1, A1.3) -- C++17 port
// 2D advection-diffusion-decay of PM2.5, 5-point stencil, first-order upwind,
// double-buffered, halo width 1. Synthetic stand-in generator (fixed seeds).
// Build: g++ -O3 -march=native -ffp-contract=off -std=c++17 smogcast.cpp -o smogcast
// Usage: ./smogcast <tier S|M|L|XL> <members> [outdir] [test]
// With no arguments (e.g. an online compiler) it runs tier S with 1 member.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#if defined(_MSC_VER)
#define RESTRICT __restrict
#else
#define RESTRICT __restrict__
#endif

namespace {

constexpr double kPi      = 3.14159265358979323846;
constexpr double L_DOMAIN = 120000.0;
constexpr double UMAX     = 3.0;
constexpr double KDIFF    = 50.0;
constexpr double LAMBDA   = 1.0 / 86400.0;
constexpr int    HOURS    = 48;
constexpr int    NDIST    = 9;
constexpr int    NTOP     = 20;
constexpr std::array<double, 2> THR{150.0, 250.0};

double now() {
  using clk = std::chrono::steady_clock;
  return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

struct Grid { int n; double dx, dt; int sph, steps; };

Grid make_grid(const std::string& tier) {
  const double dx = tier == "S" ? 1000 : tier == "M" ? 250 : tier == "L" ? 100 : 50;
  Grid g{};
  g.dx = dx;
  g.n  = static_cast<int>(L_DOMAIN / dx);
  const double dtmax = 0.9 / ((UMAX + UMAX) / dx + 4 * KDIFF / (dx * dx));
  g.sph   = static_cast<int>(std::ceil(3600.0 / dtmax));
  g.dt    = 3600.0 / g.sph;
  g.steps = HOURS * g.sph;
  return g;
}

// i = x (west->east), j = y; haloed array of (n+2)^2
inline std::size_t IDX(int n, int i, int j) { return std::size_t(j) * (n + 2) + i; }

// ---------- synthetic stand-in generator (deterministic) ----------
struct XorShift64 {
  std::uint64_t s = 88172645463325252ULL;
  void seed(std::uint64_t v) { s = v; }
  double uniform() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return (s >> 11) * (1.0 / 9007199254740992.0);
  }
};
XorShift64 rng;

void gen_static(int n, double dx, std::vector<double>& S, std::vector<double>& pop,
                std::vector<int>& dist) {
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++) {
      const double x = (i + 0.5) * dx / 1000, y = (j + 0.5) * dx / 1000;   // km
      const double r2 = (x - 60) * (x - 60) + (y - 60) * (y - 60);
      double s = 0.004 * std::exp(-r2 / (2 * 15 * 15));                   // urban traffic, ug/m3/s
      if (std::fabs(y - 60) < 0.6 * dx / 1000 + 0.3 ||
          std::fabs(x - 55) < 0.6 * dx / 1000 + 0.3) s += 0.01;            // two road corridors
      const std::size_t q = std::size_t(j) * n + i;
      S[q]   = s;
      pop[q] = 20000 * std::exp(-r2 / (2 * 12 * 12)) + 200;                // persons/km2
      int dxi = static_cast<int>(x / 40.0), dyi = static_cast<int>(y / 40.0);
      if (dxi > 2) dxi = 2;
      if (dyi > 2) dyi = 2;
      dist[q] = dyi * 3 + dxi;
    }
  rng.seed(12345);  // kilns / point industries: 40 fixed points
  for (int k = 0; k < 40; k++) {
    const int i = static_cast<int>(rng.uniform() * n);
    const int j = static_cast<int>(rng.uniform() * n);
    S[std::size_t(j) * n + i] += 0.5 * (1000.0 / dx) * (1000.0 / dx);
  }
}

// hourly winds for member m: base easterly + diurnal turn + member perturbation, |u|,|v|<=3
void gen_wind(int n, double dx, int m, int h, std::vector<double>& u, std::vector<double>& v) {
  const double a  = 0.6 * std::sin(2 * kPi * h / 24.0) + 0.15 * m / 32.0;
  const double pu = 0.3 * std::cos(1.7 * m + 0.3 * h);
  const double pv = 0.3 * std::sin(2.3 * m + 0.2 * h);
  for (int j = 0; j < n; j++) {
    const double y = (j + 0.5) * dx / L_DOMAIN;
    for (int i = 0; i < n; i++) {
      const double x = (i + 0.5) * dx / L_DOMAIN;
      double uu = -1.8 * std::cos(a) + pu * std::sin(2 * kPi * y) + 0.4 * std::sin(2 * kPi * (x + y) + m);
      double vv =  1.2 * std::sin(a) + pv * std::cos(2 * kPi * x);
      if (uu > UMAX) uu = UMAX;
      if (uu < -UMAX) uu = -UMAX;
      if (vv > UMAX) vv = UMAX;
      if (vv < -UMAX) vv = -UMAX;
      const std::size_t q = std::size_t(j) * n + i;
      u[q] = uu; v[q] = vv;
    }
  }
}

// crop-burning inflow at the eastern boundary, time-varying band (y in 20..80 km)
inline double inflow(double y_km, double t_h) {
  return (y_km > 20 && y_km < 80) ? (180 + 120 * std::sin(2 * kPi * (t_h - 18) / 24.0)) : 40;
}

// ---------- the stencil (hot loop) ----------
void halo(int n, double dx, double* C, double t_h) {
  for (int j = 1; j <= n; j++) {
    C[IDX(n, 0, j)]     = C[IDX(n, 1, j)];
    C[IDX(n, n + 1, j)] = inflow((j - 0.5) * dx / 1000, t_h);
  }
  for (int i = 0; i <= n + 1; i++) {
    C[IDX(n, i, 0)]     = C[IDX(n, i, 1)];
    C[IDX(n, i, n + 1)] = C[IDX(n, i, n)];
  }
}

void closed_halo(int n, double* C) {  // tests: zero-gradient boundaries everywhere
  for (int j = 1; j <= n; j++) {
    C[IDX(n, 0, j)]     = C[IDX(n, 1, j)];
    C[IDX(n, n + 1, j)] = C[IDX(n, n, j)];
  }
  for (int i = 0; i <= n + 1; i++) {
    C[IDX(n, i, 0)]     = C[IDX(n, i, 1)];
    C[IDX(n, i, n + 1)] = C[IDX(n, i, n)];
  }
}

void step(int n, double dx, double dt, const double* RESTRICT C, double* RESTRICT Cn,
          const double* RESTRICT u, const double* RESTRICT v, const double* RESTRICT S,
          double kd, double lam, bool src) {
  const double idx = 1.0 / dx, kdx2 = kd / (dx * dx);
  for (int j = 1; j <= n; j++) {
    const double* uj = u + std::size_t(j - 1) * n;
    const double* vj = v + std::size_t(j - 1) * n;
    const double* Sj = S + std::size_t(j - 1) * n;
    for (int i = 1; i <= n; i++) {
      const double c  = C[IDX(n, i, j)],     cw = C[IDX(n, i - 1, j)], ce = C[IDX(n, i + 1, j)];
      const double cs = C[IDX(n, i, j - 1)], cn = C[IDX(n, i, j + 1)];
      const double uu = uj[i - 1], vv = vj[i - 1];
      const double adx = uu > 0 ? uu * (c - cw) * idx : uu * (ce - c) * idx;
      const double ady = vv > 0 ? vv * (c - cs) * idx : vv * (cn - c) * idx;
      const double dif = kdx2 * (ce + cw + cn + cs - 4 * c);
      Cn[IDX(n, i, j)] = c + dt * (-adx - ady + dif - lam * c + (src ? Sj[i - 1] : 0.0));
    }
  }
}

// Same kernel without restrict, so C and Cn may alias (INPLACE experiment)
void step_inplace(int n, double dx, double dt, const double* C, double* Cn,
                  const double* u, const double* v, const double* S,
                  double kd, double lam, bool src) {
  const double idx = 1.0 / dx, kdx2 = kd / (dx * dx);
  for (int j = 1; j <= n; j++) {
    const double* uj = u + std::size_t(j - 1) * n;
    const double* vj = v + std::size_t(j - 1) * n;
    const double* Sj = S + std::size_t(j - 1) * n;
    for (int i = 1; i <= n; i++) {
      const double c  = C[IDX(n, i, j)],     cw = C[IDX(n, i - 1, j)], ce = C[IDX(n, i + 1, j)];
      const double cs = C[IDX(n, i, j - 1)], cn = C[IDX(n, i, j + 1)];
      const double uu = uj[i - 1], vv = vj[i - 1];
      const double adx = uu > 0 ? uu * (c - cw) * idx : uu * (ce - c) * idx;
      const double ady = vv > 0 ? vv * (c - cs) * idx : vv * (cn - c) * idx;
      const double dif = kdx2 * (ce + cw + cn + cs - 4 * c);
      Cn[IDX(n, i, j)] = c + dt * (-adx - ady + dif - lam * c + (src ? Sj[i - 1] : 0.0));
    }
  }
}

// ---------- hourly reductions ----------
struct Stats {
  std::array<double, NDIST> mean{}, max{};
  double popexp = 0;
  std::array<long, 2> cnt{};
  std::array<int, NTOP> topi{};
  std::array<double, NTOP> topv{};
};

void reduce(int n, const double* C, const std::vector<double>& pop, const std::vector<int>& dist,
            const std::array<long, NDIST>& dcount, Stats& s) {
  std::array<double, NDIST> sum{};
  double pw = 0, pt = 0;
  s.max.fill(-1e300);
  s.cnt = {0, 0};
  s.topv.fill(-1e300);
  s.topi.fill(-1);
  for (int j = 1; j <= n; j++)
    for (int i = 1; i <= n; i++) {
      const double c = C[IDX(n, i, j)];
      const std::size_t q = std::size_t(j - 1) * n + (i - 1);
      const int d = dist[q];
      sum[d] += c;
      if (c > s.max[d]) s.max[d] = c;
      pw += pop[q] * c;
      pt += pop[q];
      if (c >= THR[0]) s.cnt[0]++;
      if (c >= THR[1]) s.cnt[1]++;
      if (c > s.topv[NTOP - 1]) {  // insertion into sorted top-N
        int k = NTOP - 1;
        while (k > 0 && s.topv[k - 1] < c) {
          s.topv[k] = s.topv[k - 1];
          s.topi[k] = s.topi[k - 1];
          k--;
        }
        s.topv[k] = c;
        s.topi[k] = static_cast<int>(q);
      }
    }
  for (int d = 0; d < NDIST; d++) s.mean[d] = sum[d] / dcount[d];
  s.popexp = pw / pt;
}

// 1 km exceedance accumulation: block mean over each 1 km cell
void exceed1km(int n, int b, const double* C, unsigned short* cnt) {
  const int nk = n / b;
  for (int J = 0; J < nk; J++)
    for (int I = 0; I < nk; I++) {
      double m = 0;
      for (int j = 0; j < b; j++)
        for (int i = 0; i < b; i++) m += C[IDX(n, I * b + i + 1, J * b + j + 1)];
      m /= b * b;
      for (int t = 0; t < 2; t++)
        if (m >= THR[t]) cnt[(std::size_t(t) * nk + J) * nk + I]++;
    }
}

// ---------- file helpers ----------
struct FileCloser { void operator()(std::FILE* f) const { if (f) std::fclose(f); } };
using FilePtr = std::unique_ptr<std::FILE, FileCloser>;

FilePtr open_file(const std::string& path, const char* mode) {
  FilePtr f(std::fopen(path.c_str(), mode));
  if (!f) throw std::runtime_error("cannot open " + path);
  return f;
}

}  // namespace

int main(int argc, char** argv) try {
  // No arguments given (e.g. an online compiler): default to tier S, 1 member.
  if (argc < 3) {
    static const char* def[] = {argv[0], "S", "1", nullptr};
    argv = const_cast<char**>(def);
    argc = 3;
  }
  const std::string tier = argv[1];
  const Grid g = make_grid(tier);
  const int M = std::atoi(argv[2]);
  const std::string od   = argc > 3 ? argv[3] : ".";
  const std::string test = argc > 4 ? argv[4] : "";
  const bool testing = !test.empty();
  const bool inplace = std::getenv("INPLACE") != nullptr;

  const int n = g.n;
  const std::size_t NN = std::size_t(n) * n, NH = std::size_t(n + 2) * (n + 2);
  const int b  = static_cast<int>(1000 / g.dx);
  const int nk = n / b;

  const double t0 = now();
  double tin = 0, tst = 0, tred = 0, tout = 0, t;

  std::vector<double> C(NH, 0.0), Cn(NH, 0.0), u(NN), v(NN), S(NN), pop(NN);
  std::vector<int> dist(NN);
  std::array<long, NDIST> dcount{};
  std::vector<unsigned short> ex(std::size_t(HOURS) * 2 * nk * nk, 0);
  std::vector<Stats> st(std::size_t(HOURS) * M);

  t = now();
  gen_static(n, g.dx, S, pop, dist);
  for (std::size_t q = 0; q < NN; q++) dcount[dist[q]]++;
  tin += now() - t;

  double kd = KDIFF, lam = LAMBDA;
  bool src = true;
  if (test == "decay")   { kd = 0; src = false; }
  if (test == "diffuse") { src = false; lam = 0; }

  double checksum = 0;
  for (int m = 0; m < M; m++) {
    const double c0 = (test == "decay") ? 100.0 : 40.0;
    std::fill(C.begin(), C.end(), c0);
    std::fill(Cn.begin(), Cn.end(), c0);
    if (test == "diffuse") {
      std::fill(C.begin(), C.end(), 0.0);
      C[IDX(n, n / 2, n / 2)] = 1e6;
    }
    for (int h = 0; h < HOURS; h++) {
      t = now();
      if (testing) {
        std::fill(u.begin(), u.end(), 0.0);
        std::fill(v.begin(), v.end(), 0.0);
      } else {
        gen_wind(n, g.dx, m, h, u, v);
      }
      tin += now() - t;

      t = now();
      for (int s = 0; s < g.sph; s++) {
        if (testing) closed_halo(n, C.data());
        else         halo(n, g.dx, C.data(), h + double(s) / g.sph);
        if (inplace) {
          step_inplace(n, g.dx, g.dt, C.data(), C.data(), u.data(), v.data(), S.data(), kd, lam, src);
        } else {
          step(n, g.dx, g.dt, C.data(), Cn.data(), u.data(), v.data(), S.data(), kd, lam, src);
          std::swap(C, Cn);  // O(1) buffer swap
        }
      }
      tst += now() - t;

      t = now();
      reduce(n, C.data(), pop, dist, dcount, st[std::size_t(m) * HOURS + h]);
      exceed1km(n, b, C.data(), ex.data() + std::size_t(h) * 2 * nk * nk);
      tred += now() - t;
    }
    for (int j = 1; j <= n; j++)
      for (int i = 1; i <= n; i++) checksum += C[IDX(n, i, j)];
  }

  // ---------- outputs ----------
  t = now();
  const std::string suffix = tier + "_" + std::to_string(M);
  {
    FilePtr f = open_file(od + "/stats_" + suffix + ".csv", "w");
    std::fprintf(f.get(), "member,hour,district,mean,max,popexp,cnt150,cnt250\n");
    for (int m = 0; m < M; m++)
      for (int h = 0; h < HOURS; h++) {
        const Stats& s = st[std::size_t(m) * HOURS + h];
        for (int d = 0; d < NDIST; d++)
          std::fprintf(f.get(), "%d,%d,%d,%.12e,%.12e,%.12e,%ld,%ld\n", m, h + 1, d + 1,
                       s.mean[d], s.max[d], s.popexp, s.cnt[0], s.cnt[1]);
      }
  }
  {
    FilePtr f = open_file(od + "/hotspots_" + suffix + ".csv", "w");
    std::fprintf(f.get(), "member,hour,rank,cell_i,cell_j,value\n");
    for (int m = 0; m < M; m++)
      for (int h = 0; h < HOURS; h++) {
        const Stats& s = st[std::size_t(m) * HOURS + h];
        for (int k = 0; k < NTOP; k++)
          std::fprintf(f.get(), "%d,%d,%d,%d,%d,%.12e\n", m, h + 1, k + 1,
                       s.topi[k] % n, s.topi[k] / n, s.topv[k]);
      }
  }
  {
    FilePtr f = open_file(od + "/exceed1km_" + suffix + ".bin", "wb");
    std::vector<float> p(ex.size());
    for (std::size_t q = 0; q < ex.size(); q++) p[q] = static_cast<float>(ex[q]) / M;
    std::fwrite(p.data(), sizeof(float), p.size(), f.get());
  }
  tout += now() - t;
  const double tt = now() - t0;

  const double upd = double(NN) * g.steps * M;
  std::printf("tier=%s n=%d dx=%.0f dt=%.4f steps/h=%d steps=%d members=%d test=%s\n",
              tier.c_str(), n, g.dx, g.dt, g.sph, g.steps, M, testing ? test.c_str() : "none");
  std::printf("updates=%.4e total=%.3f s  input=%.3f stencil=%.3f reduce=%.3f output=%.3f\n",
              upd, tt, tin, tst, tred, tout);
  std::printf("stencil_rate=%.4e upd/s  ns_per_update=%.3f\n", upd / tst, 1e9 * tst / upd);
  std::printf("checksum=%.15e\n", checksum);

  if (test == "decay") {
    const double ex_ = 100 * std::pow(1 - LAMBDA * g.dt, g.steps);
    const double cf  = C[IDX(n, n / 3, n / 3)];
    std::printf("decay_test: C_final=%.15e expected=%.15e relerr=%.3e\n",
                cf, ex_, std::fabs(cf - ex_) / ex_);
  }
  if (test == "diffuse") {
    double mass = 0, mx = 0, my = 0, var = 0;
    for (int j = 1; j <= n; j++)
      for (int i = 1; i <= n; i++) {
        const double c = C[IDX(n, i, j)];
        mass += c; mx += c * i; my += c * j;
      }
    mx /= mass; my /= mass;
    for (int j = 1; j <= n; j++)
      for (int i = 1; i <= n; i++) {
        const double c = C[IDX(n, i, j)];
        var += c * ((i - mx) * (i - mx));
      }
    var /= mass;
    const double T = g.steps * g.dt, sig_exp = std::sqrt(2 * KDIFF * T) / g.dx;
    std::printf("diffuse_test: mass=%.15e (initial 1e6) relerr=%.3e centroid=(%.6f,%.6f) "
                "sigma_x=%.4f cells expected=%.4f\n",
                mass, std::fabs(mass - 1e6) / 1e6, mx, my, std::sqrt(var), sig_exp);
  }
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "error: %s\n", e.what());
  return 1;
}
