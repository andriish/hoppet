/// C++ interface to hoppet_lhagrid, which reads LHAPDF6 sets without LHAPDF.
/// Header only, on top of hoppet_lhagrid.h. The member functions have the
/// names and conventions of LHAPDF::PDF, so little changes in existing code:
///
///   hoppet::PDF pdf("PDF4LHC21_40", 0);
///   double g = pdf.xfxQ2(21, x, Q*Q);
///
/// hoppet_lhagrid_table.hh has the same for PDFs tabulated by hoppet, which
/// are faster to evaluate.
#ifndef HOPPET_LHAGRID_HH
#define HOPPET_LHAGRID_HH

#include "hoppet_lhagrid.h"

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace hoppet {

/// One member of a set, interpolated in its grid as LHAPDF does by default.
/// It can be moved but not copied. Evaluating it from several threads is safe.
class PDF {
public:
  /// Throws std::runtime_error with the reason if the member is not usable
  explicit PDF(const std::string& set_name, int member = 0)
      : handle_(hoppet_lhagrid_open(set_name.c_str(), member), hoppet_lhagrid_close) {
    if (hoppet_lhagrid_status(handle()) != 0) {
      throw std::runtime_error(read([this](char* buf, int n) {
        return hoppet_lhagrid_message(handle(), buf, n);
      }));
    }
  }

  /// x*f for a PDG id; 0 and 21 are both the gluon
  double xfxQ2(int id, double x, double q2) const { return hoppet_lhagrid_eval_pid(handle(), id, x, q2); }
  double xfxQ(int id, double x, double q) const { return xfxQ2(id, x, q*q); }
  /// x*f for tbar..dbar, g, d..t
  void xfxQ2(double x, double q2, double* res) const { hoppet_lhagrid_eval(handle(), x, q2, res); }
  void xfxQ2(double x, double q2, std::vector<double>& res) const { res.resize(13); xfxQ2(x, q2, res.data()); }
  void xfxQ(double x, double q, std::vector<double>& res) const { xfxQ2(x, q*q, res); }
  bool hasFlavor(int id) const { return hoppet_lhagrid_has_flavour(handle(), id) != 0; }

  /// From the table of the set; NaN if it has none, see hasAlphaS
  double alphasQ2(double q2) const { return hoppet_lhagrid_alphas(handle(), q2); }
  double alphasQ(double q) const { return alphasQ2(q*q); }
  bool hasAlphaS() const { return hoppet_lhagrid_has_alphas(handle()) != 0; }

  int orderQCD() const { return static_cast<int>(number("OrderQCD")); }
  double xMin() const { return number("XMin"); }
  double xMax() const { return number("XMax"); }
  double qMin() const { return number("QMin"); }
  double qMax() const { return number("QMax"); }
  /// id = 1 (d), 2 (u), 3 (s) ... 6 (t); -1 if not given
  double quarkMass(int id) const { return hoppet_lhagrid_quark_mass(handle(), id); }

  /// Metadata from the member file, the .info file or lhapdf.conf, in this
  /// order. Throw std::runtime_error if there is no such entry, or no number.
  std::string entry(const std::string& key) const {
    if (!hasEntry(key)) throw std::runtime_error("PDF set: no entry " + key);
    return read([&](char* buf, int n) { return hoppet_lhagrid_get_string(handle(), key.c_str(), buf, n); });
  }
  double number(const std::string& key) const {
    double val = 0;
    if (!hoppet_lhagrid_get_real(handle(), key.c_str(), &val)) {
      throw std::runtime_error("PDF set: no number for " + key);
    }
    return val;
  }
  bool hasEntry(const std::string& key) const {
    char c;
    return hoppet_lhagrid_get_string(handle(), key.c_str(), &c, 1) >= 0;
  }

  /// For the functions of hoppet_lhagrid.h
  void* handle() const { return handle_.get(); }

private:
  /// The C functions return the full length, so ask for that first
  template <class F> static std::string read(F f) {
    char c;
    std::vector<char> buf(f(&c, 1) + 1);
    f(buf.data(), static_cast<int>(buf.size()));
    return std::string(buf.data());
  }
  std::unique_ptr<void, void (*)(void*)> handle_;
};

/// Like LHAPDF::mkPDF: the caller owns the result
inline PDF* mkPDF(const std::string& set_name, int member = 0) { return new PDF(set_name, member); }

} // namespace hoppet
#endif
