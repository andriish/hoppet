/// Fill hoppet's table with a PDF set read by hoppet_lhagrid. Header only.
/// Unlike hoppet_lhagrid.hh this needs the hoppet library.
///
///   hoppet::lhagrid::TablePDF pdf("PDF4LHC21_40", 0);
///   pdf.xfxQ2(x, Q*Q, res);          // same as hoppetEval(x, Q, res)
#ifndef HOPPET_LHAGRID_TABLE_HH
#define HOPPET_LHAGRID_TABLE_HH

#include "hoppet.h"
#include "hoppet_lhagrid.hh"

#include <cmath>
#include <string>
#include <vector>

namespace hoppet {
namespace lhagrid {

/// Start hoppet for the x and Q range of a PDF and tabulate it. The PDF is
/// not needed any more afterwards. dy is the spacing of the table in ln(1/x);
/// the orders are those of the interpolation in ln(1/x) and lnlnQ.
inline void fill_table(const PDF& pdf, double dy = 0.05, int yorder = 2, int lnlnQorder = 2) {
  static const PDF* current;                       // hoppetAssign takes a plain function
  const double Qmin = pdf.qMin(), Qmax = pdf.qMax();
  const int nloop = pdf.orderQCD() + 1;
  const double ymax = std::ceil(std::log(1/pdf.xMin()));
  const double dlnlnQ = ymax > 15 ? dy/8 : dy/4;   // large ymax needs a finer grid in Q
  // without top quarks in the PDF, keep their threshold out of the table
  const double mt = pdf.hasFlavor(6) ? pdf.quarkMass(6) : 2*Qmax;
  hoppetSetPoleMassVFN(pdf.quarkMass(4), pdf.quarkMass(5), mt);
  hoppetSetYLnlnQInterpOrders(yorder, lnlnQorder);
  hoppetStartExtended(ymax, dy, Qmin, Qmax, dlnlnQ, nloop, -6, factscheme_MSbar);
  hoppetSetCoupling(pdf.alphasQ(Qmin), Qmin, nloop);
  current = &pdf;
  hoppetAssign([](const double& x, const double& Q, double* res) { current->xfxQ2(x, Q*Q, res); });
  current = nullptr;
}

/// A PDF evaluated with hoppet's table. hoppet has one such table per
/// program, so all objects of this class return the PDF loaded last. alpha_s
/// is hoppet's own running, from the value of the set at its lowest Q.
class TablePDF {
public:
  explicit TablePDF(const std::string& set_name, int member = 0) : pdf_(set_name, member) { fill_table(pdf_); }

  void xfxQ2(double x, double q2, double* res) const { hoppetEval(x, std::sqrt(q2), res); }
  void xfxQ2(double x, double q2, std::vector<double>& res) const { res.resize(13); xfxQ2(x, q2, res.data()); }
  /// PDG ids of quarks and the gluon (0 or 21); 0 for others
  double xfxQ2(int id, double x, double q2) const {
    if (id == 21) id = 0;
    return id < -6 || id > 6 ? 0 : hoppetEvalIFlv(x, std::sqrt(q2), id + 6);
  }
  double alphasQ(double q) const { return hoppetAlphaS(q); }
  double alphasQ2(double q2) const { return alphasQ(std::sqrt(q2)); }

  /// The PDF in its original grid, also for metadata
  const PDF& grid() const { return pdf_; }

private:
  PDF pdf_;
};

} // namespace lhagrid
} // namespace hoppet
#endif
