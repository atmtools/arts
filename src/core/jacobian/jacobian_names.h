#pragma once

#include <atm.h>
#include <lbl.h>
#include <sensor.h>
#include <subsurf.h>
#include <surf.h>
#include <xml_io_stream_functional.h>

#include <concepts>
#include <functional>

struct ErrorKey;

//! The transformations of the targets, see jac_rel.h, jac_log.h, jac_logrel.h, jac_rh.h, and jac_polyfit.h
struct relfwd;
struct relinv;
struct logfwd;
struct loginv;
struct logrelfwd;
struct logrelinv;
struct rhfwd;
struct rhinv;
struct polyfit_sensor_offset_t;
struct polyinv_sensor_offset_t;

namespace Jacobian {
struct AtmTarget;
struct SurfaceTarget;
struct SubsurfaceTarget;
struct LineTarget;
struct SensorTarget;
struct ErrorTarget;

using cv = ConstVectorView;
using cm = ConstMatrixView;

//! The fields whose targets can be relative or logarithmic
template <typename T>
concept transformable_field =
    std::same_as<T, AtmField> or std::same_as<T, SurfaceField> or std::same_as<T, SubsurfaceField>;
}  // namespace Jacobian

/* The transformations that the transform operators of the targets, see operators.h, can hold, by XML
 *
 * The XML IO of their function types is declared here, next to the structs, and
 * defined in jacobian_names.cc, the only place where the transformation structs
 * must be complete.  Each function type lists its structs, and those that hold
 * no transformation yet list none, so the place to add one is clear.  The error
 * targets' VectorTransformOperator and MatrixTransformOperator hold polyfit_t and
 * polyinv_t, which are listed with them in functional_numeric_binary.h and
 * functional_polyfit.h.
 */

template <> struct xml_io_stream_functional<AtmVectorTransformOperator::func_t> {
  using func_t    = Vector (*)(ConstVectorView, const AtmField&);
  using structs_t = std::variant<relinv, relfwd, loginv, logfwd, logrelfwd, logrelinv, rhfwd, rhinv>;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream_functional<AtmMatrixTransformOperator::func_t> {
  using func_t    = Matrix (*)(ConstMatrixView, ConstVectorView, const AtmField&);
  using structs_t = std::variant<relinv, loginv, logrelinv, rhinv>;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream_functional<SurfaceVectorTransformOperator::func_t> {
  using func_t    = Vector (*)(ConstVectorView, const SurfaceField&);
  using structs_t = std::variant<relinv, relfwd, loginv, logfwd, logrelfwd, logrelinv>;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream_functional<SurfaceMatrixTransformOperator::func_t> {
  using func_t    = Matrix (*)(ConstMatrixView, ConstVectorView, const SurfaceField&);
  using structs_t = std::variant<relinv, loginv, logrelinv>;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream_functional<SubsurfaceVectorTransformOperator::func_t> {
  using func_t    = Vector (*)(ConstVectorView, const SubsurfaceField&);
  using structs_t = std::variant<relinv, relfwd, loginv, logfwd, logrelfwd, logrelinv>;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream_functional<SubsurfaceMatrixTransformOperator::func_t> {
  using func_t    = Matrix (*)(ConstMatrixView, ConstVectorView, const SubsurfaceField&);
  using structs_t = std::variant<relinv, loginv, logrelinv>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! Line targets hold no transformation yet, so their functions are always empty
template <> struct xml_io_stream_functional<LineVectorTransformOperator::func_t> {
  using func_t    = Vector (*)(ConstVectorView, const AbsorptionBands&);
  using structs_t = void;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! Line targets hold no transformation yet, so their functions are always empty
template <> struct xml_io_stream_functional<LineMatrixTransformOperator::func_t> {
  using func_t    = Matrix (*)(ConstMatrixView, ConstVectorView, const AbsorptionBands&);
  using structs_t = void;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream_functional<SensorVectorTransformOperator::func_t> {
  using func_t    = Vector (*)(ConstVectorView, const ArrayOfSensor&);
  using structs_t = std::variant<polyfit_sensor_offset_t, polyinv_sensor_offset_t>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The sensor polynomial offset perturbs its coefficients directly, so no inverse Jacobian is held yet
template <> struct xml_io_stream_functional<SensorMatrixTransformOperator::func_t> {
  using func_t    = Matrix (*)(ConstMatrixView, ConstVectorView, const ArrayOfSensor&);
  using structs_t = void;
  static constexpr std::array<func_t*, 0> funcs{};
};

template <> struct xml_io_stream<AtmVectorTransformOperator::func_t>
    : xml_io_stream_function_declaration<AtmVectorTransformOperator::func_t> {};
template <> struct xml_io_stream<AtmMatrixTransformOperator::func_t>
    : xml_io_stream_function_declaration<AtmMatrixTransformOperator::func_t> {};
template <> struct xml_io_stream<SurfaceVectorTransformOperator::func_t>
    : xml_io_stream_function_declaration<SurfaceVectorTransformOperator::func_t> {};
template <> struct xml_io_stream<SurfaceMatrixTransformOperator::func_t>
    : xml_io_stream_function_declaration<SurfaceMatrixTransformOperator::func_t> {};
template <> struct xml_io_stream<SubsurfaceVectorTransformOperator::func_t>
    : xml_io_stream_function_declaration<SubsurfaceVectorTransformOperator::func_t> {};
template <> struct xml_io_stream<SubsurfaceMatrixTransformOperator::func_t>
    : xml_io_stream_function_declaration<SubsurfaceMatrixTransformOperator::func_t> {};
template <> struct xml_io_stream<LineVectorTransformOperator::func_t>
    : xml_io_stream_function_declaration<LineVectorTransformOperator::func_t> {};
template <> struct xml_io_stream<LineMatrixTransformOperator::func_t>
    : xml_io_stream_function_declaration<LineMatrixTransformOperator::func_t> {};
template <> struct xml_io_stream<SensorVectorTransformOperator::func_t>
    : xml_io_stream_function_declaration<SensorVectorTransformOperator::func_t> {};
template <> struct xml_io_stream<SensorMatrixTransformOperator::func_t>
    : xml_io_stream_function_declaration<SensorMatrixTransformOperator::func_t> {};

extern template struct xml_io_stream_function_declaration<AtmVectorTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<AtmMatrixTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<SurfaceVectorTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<SurfaceMatrixTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<SubsurfaceVectorTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<SubsurfaceMatrixTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<LineVectorTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<LineMatrixTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<SensorVectorTransformOperator::func_t>;
extern template struct xml_io_stream_function_declaration<SensorMatrixTransformOperator::func_t>;
