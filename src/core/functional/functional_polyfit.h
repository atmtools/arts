#pragma once

#include <matpack.h>
#include <xml.h>
#include <xml_io_stream_functional.h>

#include <functional>
#include <memory>
#include <variant>

//! A matrix from a matrix and two vectors, such as the inverse Jacobian of a transformation of x given y
using MatrixTransformFunctional = std::function<Matrix(ConstMatrixView, ConstVectorView, ConstVectorView)>;

void polyfit(VectorView param, const ConstVectorView x, const ConstVectorView y);

struct polyfit_t {
  std::shared_ptr<const Vector> st;
  Size                          polyorder;

  Vector operator()(ConstVectorView y) const;
  Vector operator()(ConstVectorView y, ConstVectorView) const;
};

struct polyinv_t {
  std::shared_ptr<const Vector> st;
  Size                          polyorder;

  Vector operator()(ConstVectorView x, ConstVectorView y) const;

  Matrix operator()(ConstMatrixView, ConstVectorView x, ConstVectorView y) const;
  Matrix operator()() const;
};

template <> struct xml_io_stream_name<polyfit_t> {
  constexpr static std::string_view name = "polyfit_t";
};

template <> struct xml_io_stream_aggregate<polyfit_t> {
  constexpr static bool value = true;
};

template <> struct xml_io_stream_name<polyinv_t> {
  constexpr static std::string_view name = "polyinv_t";
};

template <> struct xml_io_stream_aggregate<polyinv_t> {
  constexpr static bool value = true;
};

template <> struct xml_io_stream_functional<MatrixTransformFunctional> {
  using func_t    = Matrix (*)(ConstMatrixView, ConstVectorView, ConstVectorView);
  using structs_t = std::variant<polyinv_t>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_polyfit.cpp, the only place it is instantiated
template <> struct xml_io_stream<MatrixTransformFunctional>
    : xml_io_stream_function_declaration<MatrixTransformFunctional> {};
extern template struct xml_io_stream_function_declaration<MatrixTransformFunctional>;
