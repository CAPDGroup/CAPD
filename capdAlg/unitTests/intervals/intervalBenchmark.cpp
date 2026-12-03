/// @file intervalBenchmark.cpp
///
/// Speed of the interval arithmetic selected at compile time (CAPD_INTERVAL_TYPE: TIGHT, FILIB, CXSC
/// or NATIVE) in typical CAPD computations, as opposed to IntervalCompare, which times single operations.
///
/// Workloads (all use capd::interval through the usual CAPD types):
///   matmul        - IMatrix * IMatrix (n x n), only + and *
///   gaussInverse  - gaussInverseMatrix (n x n), + * /
///   mapEval       - IMap with sin, cos, exp, log, sqrt, ^-1.5 evaluated on a box
///   mapDerivative - the same map: value and derivative (automatic differentiation)
///   lorenzC0      - Lorenz system, C0Rect2Set (doubleton), Taylor order 20 (polynomial vector field)
///   rosslerC1     - Rossler system, C1Rect2Set (variational equations)
///   pcr3bpC0      - planar circular restricted 3 body problem (^-1.5 in the vector field)
///   pcr3bpC1      - the same with variational equations
///
/// All ODE integrations use a fixed time step, so every interval type performs exactly the same
/// number of steps and the times are directly comparable. All arguments are exact dyadic numbers,
/// so the input data do not depend on the rounding mode or on the interval library.
///
/// For every workload the program reports the median time of one run [ms] and the maximal diameter
/// of the result (the quality of the enclosure - smaller is better).
///
/// Usage:  IntervalBenchmark [--quick|--full] [--csv file] [--runs N]
///
/// Each interval type is a separate build of CAPD; compare_benchmark.py puts the CSV files of several
/// builds side by side.

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "capd/capdlib.h"
#include "capd/matrixAlgorithms/floatMatrixAlgorithms.hpp"

#if defined(__USE_TIGHT__)
#define BACKEND "tight"
#elif defined(__USE_FILIB__)
#define BACKEND "filib"
#elif defined(__USE_CXSC__)
#define BACKEND "cxsc"
#else
#define BACKEND "native"
#endif

using namespace capd;
using capd::autodiff::Node;

// ---------------------------------------------------------------------------------------------
// Printing and statistics must run in the round-to-nearest mode (TIGHT keeps the FPU in round-up).
struct NearestRounding {
  int old;
  NearestRounding() : old(std::fegetround()) { std::fesetround(FE_TONEAREST); }
  ~NearestRounding() { std::fesetround(old); }
};

// deterministic dyadic numbers k/2^20, k in [-2^20, 2^20] - exact in any rounding mode
struct Rng {
  unsigned long long s;
  explicit Rng(unsigned long long seed) : s(seed) {}
  unsigned long long next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }
  double dyadic() { long long k = static_cast<long long>(next() % (2ULL * 1048576ULL + 1ULL)) - 1048576LL; return std::ldexp(static_cast<double>(k), -20); }
};

static double maxDiam(const IVector& v) {
  double r = 0.0;
  for (int i = 0; i < (int)v.dimension(); ++i) r = std::max(r, diam(v[i]).rightBound());
  return r;
}
static double maxDiam(const IMatrix& m) {
  double r = 0.0;
  for (int i = 1; i <= (int)m.numberOfRows(); ++i)
    for (int j = 1; j <= (int)m.numberOfColumns(); ++j) r = std::max(r, diam(m(i, j)).rightBound());
  return r;
}

// ---------------------------------------------------------------------------------------------
// vector fields

void lorenz(Node, Node in[], int, Node out[], int, Node p[], int) {
  out[0] = p[0] * (in[1] - in[0]);
  out[1] = in[0] * (p[1] - in[2]) - in[1];
  out[2] = in[0] * in[1] - p[2] * in[2];
}

void rossler(Node, Node in[], int, Node out[], int, Node p[], int) {
  out[0] = -(in[1] + in[2]);
  out[1] = in[0] + p[0] * in[1];
  out[2] = p[1] + in[2] * (in[0] - p[2]);
}

void pcr3bp(Node, Node in[], int, Node out[], int, Node p[], int) {
  Node mj = 1 - p[0];
  Node xMu = in[0] + p[0];
  Node xMj = in[0] - mj;
  Node y2 = in[1] ^ 2;
  Node f1 = mj * (((xMu ^ 2) + y2) ^ -1.5);
  Node f2 = p[0] * (((xMj ^ 2) + y2) ^ -1.5);
  out[0] = in[2];
  out[1] = in[3];
  out[2] = in[0] - xMu * f1 - xMj * f2 + 2 * in[3];
  out[3] = in[1] * (1 - f1 - f2) - 2 * in[2];
}

// a map with all elementary functions used by CAPD users
void elementary(Node, Node in[], int, Node out[], int, Node[], int) {
  Node r2 = (in[0] ^ 2) + (in[1] ^ 2) + 1;
  out[0] = sin(in[0]) * exp(in[1]) + cos(in[2] * in[3]);
  out[1] = log(r2) + sqrt(r2 + (in[2] ^ 2));
  out[2] = atan(in[1] * in[2]) + (r2 ^ -1.5);
  out[3] = exp(-(in[3] ^ 2)) * sin(in[0] + in[1]) - cos(in[2]);
}

// ---------------------------------------------------------------------------------------------

struct Result {
  std::string name;
  double ms;       // median time of one run
  double width;    // max diameter of the result
  int runs;
};

// work() returns the max diameter of its result; it is run once to warm up and then `runs` times
static Result measure(const std::string& name, int runs, const std::function<double()>& work) {
  double width = work();  // warm up (and the quality of the result)
  std::vector<double> t;
  for (int r = 0; r < runs; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    volatile double w = work();
    (void)w;
    auto t1 = std::chrono::steady_clock::now();
    t.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
  }
  NearestRounding nearest;
  std::sort(t.begin(), t.end());
  Result res{name, t[t.size() / 2], width, runs};
  std::printf("%-14s %12.3f ms   max diam %.3e\n", name.c_str(), res.ms, res.width);
  std::fflush(stdout);
  return res;
}

int main(int argc, char** argv) {
  bool full = false;
  int runs = 0;
  std::string csv;
  for (int i = 1; i < argc; ++i) {
    if (!std::strcmp(argv[i], "--full")) full = true;
    else if (!std::strcmp(argv[i], "--quick")) full = false;
    else if (!std::strcmp(argv[i], "--csv") && i + 1 < argc) csv = argv[++i];
    else if (!std::strcmp(argv[i], "--runs") && i + 1 < argc) runs = std::atoi(argv[++i]);
    else { std::cerr << "Usage: " << argv[0] << " [--quick|--full] [--csv file] [--runs N]\n"; return 1; }
  }
  if (runs <= 0) runs = full ? 15 : 5;
  const int scale = full ? 4 : 1;   // the full version repeats every workload 4 times (same arguments, same integration times)

  {
    NearestRounding nearest;
    std::printf("Interval benchmark, backend: %s (%s, %d runs, median time)\n", BACKEND, full ? "full" : "quick", runs);
  }

  std::vector<Result> results;

  // ---------------------------------------------------------------- linear algebra
  const int n = 40;
  Rng rng(12345);
  IMatrix A(n, n), B(n, n);
  for (int i = 1; i <= n; ++i)
    for (int j = 1; j <= n; ++j) {
      double a = rng.dyadic(), b = rng.dyadic();
      A(i, j) = interval(a, a + std::ldexp(1.0, -40));
      B(i, j) = interval(b, b + std::ldexp(1.0, -40));
    }
  for (int i = 1; i <= n; ++i) A(i, i) += interval(double(n));  // well conditioned

  results.push_back(measure("matmul", runs, [&]() {
    IMatrix C(n, n);
    for (int k = 0; k < 200 * scale; ++k) C = A * B;
    return maxDiam(C);
  }));

  results.push_back(measure("gaussInverse", runs, [&]() {
    IMatrix Ainv(n, n);
    for (int k = 0; k < 80 * scale; ++k) Ainv = capd::matrixAlgorithms::gaussInverseMatrix(A);
    return maxDiam(Ainv);
  }));

  // ---------------------------------------------------------------- maps
  IMap f(elementary, 4, 4, 0);
  std::vector<IVector> boxes;
  for (int k = 0; k < 200; ++k) {
    IVector x(4);
    for (int i = 0; i < 4; ++i) { double c = rng.dyadic(); x[i] = interval(c, c + std::ldexp(1.0, -30)); }
    boxes.push_back(x);
  }

  results.push_back(measure("mapEval", runs, [&]() {
    double w = 0.0;
    for (int k = 0; k < 200 * scale; ++k)
      for (const IVector& x : boxes) w = std::max(w, maxDiam(f(x)));
    return w;
  }));

  results.push_back(measure("mapDerivative", runs, [&]() {
    double w = 0.0;
    IMatrix D(4, 4);
    for (int k = 0; k < 100 * scale; ++k)
      for (const IVector& x : boxes) { IVector y = f(x, D); w = std::max(w, std::max(maxDiam(y), maxDiam(D))); }
    return w;
  }));

  // ---------------------------------------------------------------- ODEs (fixed step)
  {
    IMap vf(lorenz, 3, 3, 3);
    vf.setParameter(0, interval(10.0));
    vf.setParameter(1, interval(28.0));
    vf.setParameter(2, interval(8.0) / 3);
    IOdeSolver solver(vf, 20);
    solver.setStep(interval(1.0 / 256));
    ITimeMap tm(solver);
    IVector u{0.25, 1.0, 20.0};
    const interval T(4.0);
    results.push_back(measure("lorenzC0", runs, [&]() {
      double w = 0.0;
      for (int k = 0; k < scale; ++k) { C0Rect2Set s(u); w = maxDiam(tm(T, s)); }
      return w;
    }));
  }
  {
    IMap vf(rossler, 3, 3, 3);
    vf.setParameter(0, interval(0.125));
    vf.setParameter(1, interval(0.25));
    vf.setParameter(2, interval(5.5));
    IOdeSolver solver(vf, 16);
    solver.setStep(interval(1.0 / 64));
    ITimeMap tm(solver);
    IVector u{0.0, -8.25, 0.03125};
    const interval T(20.0);
    results.push_back(measure("rosslerC1", runs, [&]() {
      double w = 0.0;
      for (int k = 0; k < scale; ++k) { C1Rect2Set s(u); IMatrix D(3, 3); IVector y = tm(T, s, D); w = std::max(maxDiam(y), maxDiam(D)); }
      return w;
    }));
  }
  {
    IMap vf(pcr3bp, 4, 4, 1);
    const interval mu = interval(9537.0) / 10000000;
    vf.setParameter(0, mu);
    IOdeSolver solver(vf, 20);
    solver.setStep(interval(1.0 / 128));
    ITimeMap tm(solver);
    IVector u{0.9208034913207400196, 0.0, 0.0, 0.1044476727069};
    const interval T(4.0);
    results.push_back(measure("pcr3bpC0", runs, [&]() {
      double w = 0.0;
      for (int k = 0; k < scale; ++k) { C0Rect2Set s(u); w = maxDiam(tm(T, s)); }
      return w;
    }));
    results.push_back(measure("pcr3bpC1", runs, [&]() {
      double w = 0.0;
      for (int k = 0; k < scale; ++k) { C1Rect2Set s(u); IMatrix D(4, 4); IVector y = tm(T, s, D); w = std::max(maxDiam(y), maxDiam(D)); }
      return w;
    }));
  }

  // ---------------------------------------------------------------- output
  NearestRounding nearest;
  double total = 0.0;
  for (const Result& r : results) total += r.ms;
  std::printf("%-14s %12.3f ms\n", "total", total);

  if (!csv.empty()) {
    std::ofstream out(csv);
    out << "backend,workload,time_ms,max_diam,runs\n";
    out.precision(6);
    for (const Result& r : results)
      out << BACKEND << ',' << r.name << ',' << r.ms << ',' << std::scientific << r.width << std::defaultfloat << ',' << r.runs << '\n';
    if (!out) { std::cerr << "cannot write " << csv << "\n"; return 1; }
    std::printf("results written to %s\n", csv.c_str());
  }
  return 0;
}
