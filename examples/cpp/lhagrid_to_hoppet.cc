/// An example in C++ that reads a PDF set in the LHAPDF format with
/// hoppet_lhagrid, without the LHAPDF library, and tabulates it with hoppet
///
/// Usage (from CMake build directory):
///
///   examples/cpp/lhagrid_to_hoppet [PDFsetName [member]]
///
/// The set must be installed, for example in a directory in LHAPDF_DATA_PATH.
/// See with-lhapdf/lhapdf_to_hoppet.cc for the same with LHAPDF.
///
#include "hoppet_lhagrid_table.hh"
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

int main(int argc, char* argv[]) {
  const std::string set_name = argc > 1 ? argv[1] : "PDF4LHC21_40";
  const int member = argc > 2 ? std::atoi(argv[2]) : 0;
  const double x = 0.01, Q = 13.0;
  try {
    // reads the set, starts hoppet and fills its table
    const hoppet::lhagrid::TablePDF pdf(set_name, member);
    const hoppet::lhagrid::PDF& grid = pdf.grid();
    std::printf("%s\n", grid.entry("SetDesc").c_str());
    std::printf("x = %g ... %g, Q = %g ... %g GeV, order of QCD %d\n",
                grid.xMin(), grid.xMax(), grid.qMin(), grid.qMax(), grid.orderQCD());

    std::printf("\nx*f at x = %g, Q = %g GeV\n%8s %14s %14s\n", x, Q, "PDG id", "set", "hoppet");
    for (int id = -5; id <= 5; ++id) {
      std::printf("%8d %14.8f %14.8f\n", id, grid.xfxQ2(id, x, Q*Q), pdf.xfxQ2(id, x, Q*Q));
    }
    std::printf("%8s %14.8f %14.8f\n", "alpha_s", grid.alphasQ(Q), pdf.alphasQ(Q));
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
  hoppetDeleteAll();
}
