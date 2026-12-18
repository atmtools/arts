#pragma once

#include <array.h>
#include <functional.h>

#include <unordered_map>

#include "field_model.h"

#ifndef _MSC_VER
#if defined(__clang__)
#elif defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wnon-template-friend"
#endif
#endif

//! The python interface is too fragile to handle void return types
template <typename T>
concept not_void = not std::is_void_v<T>;

template <not_void R, typename... Args> struct CustomOperator {
  using func_t = std::function<R(Args...)>;
  func_t f;

  R operator()(Args... args) const {
    if (f) return f(args...);
    arts::user_error("bad operator");
  }
};

#ifndef _MSC_VER
#if defined(__clang__)
#elif defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#endif

/* Operators called with lists, which return the values v with v[i] = f(x[i]...) of every point i
 *
 * A function of single numbers is one of these by the number-to-list structs of functional.h, which call it at each
 * point of the lists.
 */

//! v[i] = f(x[i])
using NumericUnaryOperator = CustomOperator<Vector, ConstVectorView>;

//! v[i] = f(lat[i], lon[i])
using Geodetic2Operator = CustomOperator<Vector, ConstVectorView, ConstVectorView>;

//! v[i] = f(alt[i], lat[i], lon[i]), or of any three coordinates, such as f(frq[i], lat[i], lon[i])
using Geodetic3Operator = CustomOperator<Vector, ConstVectorView, ConstVectorView, ConstVectorView>;

//! v[i] = f(frq[i], alt[i], lat[i], lon[i])
using SpectralGeodetic3Operator =
    CustomOperator<Vector, ConstVectorView, ConstVectorView, ConstVectorView, ConstVectorView>;

/* Operators that transform a vector, or the matrix of its Jacobian, given what it is the vector of
 *
 * Such as the transformations of the retrieval targets between their field values and their state, x = f(y, field),
 * y = f(x, field), and the inverse Jacobian J = f(J, x, field).
 */

namespace Atm {
struct Field;
}  // namespace Atm

namespace Surf {
struct Field;
}  // namespace Surf

namespace Subsurface {
struct Field;
}  // namespace Subsurface

namespace Quantum {
struct Identifier;
}  // namespace Quantum

namespace lbl {
struct band_data;
}  // namespace lbl

namespace sensor {
struct Sensor;
}  // namespace sensor

//! Of the atmospheric field
using AtmVectorTransformOperator = CustomOperator<Vector, ConstVectorView, const Atm::Field &>;
using AtmMatrixTransformOperator = CustomOperator<Matrix, ConstMatrixView, ConstVectorView, const Atm::Field &>;

//! Of the surface field
using SurfaceVectorTransformOperator = CustomOperator<Vector, ConstVectorView, const Surf::Field &>;
using SurfaceMatrixTransformOperator = CustomOperator<Matrix, ConstMatrixView, ConstVectorView, const Surf::Field &>;

//! Of the subsurface field
using SubsurfaceVectorTransformOperator = CustomOperator<Vector, ConstVectorView, const Subsurface::Field &>;
using SubsurfaceMatrixTransformOperator =
    CustomOperator<Matrix, ConstMatrixView, ConstVectorView, const Subsurface::Field &>;

//! Of the absorption bands
using LineVectorTransformOperator =
    CustomOperator<Vector, ConstVectorView, const std::unordered_map<Quantum::Identifier, lbl::band_data> &>;
using LineMatrixTransformOperator = CustomOperator<Matrix,
                                                   ConstMatrixView,
                                                   ConstVectorView,
                                                   const std::unordered_map<Quantum::Identifier, lbl::band_data> &>;

//! Of the sensors
using SensorVectorTransformOperator = CustomOperator<Vector, ConstVectorView, const Array<sensor::Sensor> &>;
using SensorMatrixTransformOperator =
    CustomOperator<Matrix, ConstMatrixView, ConstVectorView, const Array<sensor::Sensor> &>;

//! Of another vector, the same type as Geodetic2Operator
using VectorTransformOperator = CustomOperator<Vector, ConstVectorView, ConstVectorView>;
using MatrixTransformOperator = CustomOperator<Matrix, ConstMatrixView, ConstVectorView, ConstVectorView>;

/* Operators of models that give the data of a field from other data of the same field, see field_model.h
 *
 * model(coords..., field, derivatives) gives the values at the points, point i at the coordinates of index i, and, if
 * derivatives, their derivatives with respect to the stored values of the data the model reads.
 */

//! Of the atmospheric field, model(alt, lat, lon, field, derivatives), see Atm::ModelField
using AtmModelOperator = CustomOperator<field_model::ModelValues,
                                        ConstVectorView,
                                        ConstVectorView,
                                        ConstVectorView,
                                        const Atm::Field &,
                                        bool>;

//! Of the surface field, model(lat, lon, field, derivatives), see Surf::ModelField
using SurfaceModelOperator =
    CustomOperator<field_model::ModelValues, ConstVectorView, ConstVectorView, const Surf::Field &, bool>;

//! Of the subsurface field, model(alt, lat, lon, field, derivatives), see Subsurface::ModelField
using SubsurfaceModelOperator = CustomOperator<field_model::ModelValues,
                                               ConstVectorView,
                                               ConstVectorView,
                                               ConstVectorView,
                                               const Subsurface::Field &,
                                               bool>;

template <typename... WTs> struct std::formatter<CustomOperator<WTs...>> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const CustomOperator<WTs...> &, FmtContext &ctx) const {
    return tags.format(ctx, tags.quote(), "functional-data"sv, tags.quote());
  }
};

template <typename R, typename... Args> requires(arts_xml_ioable<std::function<R(Args...)>>)
struct xml_io_stream<CustomOperator<R, Args...>> {
  static constexpr std::string_view type_name = "CustomOperator"sv;

  static void write(std::ostream                     &os,
                    const CustomOperator<R, Args...> &x,
                    bofstream                        *pbofs = nullptr,
                    std::string_view                  name  = ""sv) {
    XMLTag tag(type_name, "name", name);
    tag.write_to_stream(os);

    xml_write_to_stream(os, x.f, pbofs);

    tag.write_to_end_stream(os);
  }

  static void read(std::istream &is, CustomOperator<R, Args...> &x, bifstream *pbifs = nullptr) {
    XMLTag tag;
    tag.read_from_stream(is);
    tag.check_name(type_name);

    xml_read_from_stream(is, x.f, pbifs);

    tag.read_from_stream(is);
    tag.check_end_name(type_name);
  }
};
