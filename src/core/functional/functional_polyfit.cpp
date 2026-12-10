#include "functional_polyfit.h"

#include <minimize.h>
#include <xml_io_stream_functional_definition.h>

template struct xml_io_stream_function_declaration<MatrixTransformFunctional>;

void polyfit(VectorView param, const ConstVectorView x, const ConstVectorView y) {
  if (param.size() < 1) arts::user_error("Must have atleast one fit-parameter.");

  using namespace Minimize;
  auto fit = polyfit(x, y, param.size() - 1);

  if (not fit)
    arts::user_error(R"(Could not fit polynomial:

  x:     {:B,},
  y:     {:B,},
  order: {}
)",
                     x,
                     y,
                     param.size() - 1);
  if (static_cast<Size>(fit->size()) != param.size())
    arts::user_error("Bad size. fit.size(): {}, param.size(): {}", fit->size(), param.size());

  param = *fit;
}

Vector polyfit_t::operator()(ConstVectorView y) const {
  if (not st) arts::user_error("No t-vector provided for polyfit.");
  const Vector& t = *st;

  if (y.size() != t.size())
    arts::user_error("Mismatched y and t sizes. y.size() vs t.size(): {} vs {}", y.size(), t.size());

  Vector p(polyorder + 1);

  polyfit(p, t, y);

  return p;
}

Vector polyfit_t::operator()(ConstVectorView y, ConstVectorView) const { return this->operator()(y); }

Vector polyinv_t::operator()(ConstVectorView x, ConstVectorView y) const {
  if (not st) arts::user_error("No t-vector provided for polyinv.");
  const Vector& t = *st;

  if (y.size() != t.size())
    arts::user_error("Mismatched y and t sizes. y.size() vs t.size(): {} vs {}", y.size(), t.size());

  if ((polyorder + 1) != x.size())
    arts::user_error("Mismatched polyorder and x sizes. polyorder + 1 vs x.size(): {} vs {}", polyorder + 1, x.size());

  Vector out{y};

  for (Size j = 0; j < t.size(); j++) {
    const Numeric tj = t[j];
    Numeric       xn = 1.0;
    for (Size i = 0; i <= polyorder; i++) {
      out[j] += x[i] * xn;
      xn     *= tj;
    }
  }

  return out;
}

Matrix polyinv_t::operator()() const {
  if (not st) arts::user_error("No t-vector provided for polyinv.");
  const Vector& t = *st;

  Matrix out(t.size(), polyorder + 1);

  for (Size j = 0; j < t.size(); j++) {
    const Numeric tj = t[j];
    Numeric       xn = 1.0;
    for (Size i = 0; i <= polyorder; i++) {
      out[j, i]  = xn;
      xn        *= tj;
    }
  }

  return out;
}

Matrix polyinv_t::operator()(ConstMatrixView, ConstVectorView, ConstVectorView) const { return this->operator()(); }
