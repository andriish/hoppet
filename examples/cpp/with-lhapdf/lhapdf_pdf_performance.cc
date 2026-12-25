/// Compare the time per evaluation of the same PDF with
///   LHAPDF::PDF       the LHAPDF library
///   hoppet::PDF       the grid of the set, read by hoppet_lhagrid
///   hoppet::TablePDF  hoppet's table, filled from that grid
/// All three are used in the same way.
///
/// Usage: lhapdf_pdf_performance [PDFsetName [member]]
#include "LHAPDF/LHAPDF.h"
#include "hoppet_lhagrid_table.hh"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

/// n points from lo to hi, evenly spaced in the logarithm
static std::vector<double> log_spaced(double lo, double hi, int n) {
  std::vector<double> points(n);
  for (int i = 0; i < n; ++i) points[i] = lo * std::pow(hi/lo, i/(n - 1.0));
  return points;
}

volatile double sink;  // results go here, so that the calls are not optimised away

/// Average time in ns of f(x, Q2) for all combinations of 800 values each
template <class F> static double time_ns(F f) {
  const std::vector<double> xs = log_spaced(1e-5, 0.9, 800), qs = log_spaced(1.5, 7000.0, 800);
  double sum = f(xs[0], qs[0]*qs[0]);              // the first call can be slower
  const auto start = std::chrono::steady_clock::now();
  for (double x : xs) for (double q : qs) sum += f(x, q*q);
  const std::chrono::duration<double, std::nano> time = std::chrono::steady_clock::now() - start;
  sink = sum;
  return time.count() / (xs.size()*qs.size());
}

template <class PDF> static void benchmark(const std::string& name, const PDF& pdf) {
  std::vector<double> res(13);
  const double all = time_ns([&](double x, double q2) { pdf.xfxQ2(x, q2, res); return res[6]; });
  const double gluon = time_ns([&](double x, double q2) { return pdf.xfxQ2(21, x, q2); });
  std::cout << name << ": " << all << " ns for all flavours, " << gluon << " ns for the gluon\n";
}

int main(int argc, char* argv[]) {
  const std::string set_name = argc > 1 ? argv[1] : "PDF4LHC21_40";
  const int member = argc > 2 ? std::atoi(argv[2]) : 0;

  const std::unique_ptr<LHAPDF::PDF> lhapdf(LHAPDF::mkPDF(set_name, member));
  const std::unique_ptr<hoppet::PDF> grid(hoppet::mkPDF(set_name, member));
  const hoppet::TablePDF table(set_name, member);

  benchmark("LHAPDF::PDF     ", *lhapdf);
  benchmark("hoppet::PDF     ", *grid);
  benchmark("hoppet::TablePDF", table);
}
