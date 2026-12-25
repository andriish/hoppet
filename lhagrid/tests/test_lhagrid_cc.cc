// The C++ interface, on the synthetic set written by test_lhagrid
#include "hoppet_lhagrid.hh"
#include <cmath>
#include <cstdio>
#include <utility>

static int failures = 0;
#define CHECK(c) do { if (!(c)) { std::printf("FAILED: %s\n", #c); ++failures; } } while (0)

template <class F> static std::string error(F f) {
  try { f(); } catch (const std::runtime_error& e) { return e.what(); }
  return "";
}

int main() {
  using hoppet::PDF;
  PDF first("Syn", 1);
  const PDF pdf(std::move(first));
  std::vector<double> res;
  pdf.xfxQ2(0.01, 100., res);
  CHECK(res.size() == 13);
  const std::unique_ptr<PDF> made(hoppet::mkPDF("Syn", 1));
  CHECK(made->xfxQ2(21, 0.01, 100.) == res[6]);
  CHECK(res[6] == hoppet_lhagrid_eval_pid(pdf.handle(), 21, 0.01, 100.) && res[6] > 0);
  CHECK(res[6] == pdf.xfxQ2(21, 0.01, 100.) && res[8] == pdf.xfxQ(2, 0.01, 10.));
  CHECK(pdf.hasFlavor(22) && !pdf.hasFlavor(5));
  CHECK(pdf.hasAlphaS() && std::fabs(pdf.alphasQ(2.) - 0.4) < 1e-14);
  CHECK(pdf.quarkMass(1) == 0.005 && pdf.quarkMass(2) == 0.002);
  CHECK(pdf.orderQCD() == 1 && pdf.xMin() == 1e-4 && pdf.qMax() == 5000);
  CHECK(!error([&] { pdf.xMax(); }).empty());                  // not in this set
  CHECK(pdf.entry("PdfType") == "error" && !pdf.hasEntry("Nothing"));
  CHECK(!error([&] { pdf.entry("Nothing"); }).empty() && !error([&] { pdf.number("PdfType"); }).empty());
  CHECK(error([] { PDF("NoSuchSet"); }).find("NoSuchSet: ") == 0);
  if (!failures) std::printf("all checks passed\n");
  return failures != 0;
}
