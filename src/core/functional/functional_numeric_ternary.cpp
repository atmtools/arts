#include "functional_numeric_ternary.h"

#include <functional_list.h>
#include <xml_io_stream_functional_definition.h>

#include "functional_atm_field.h"
#include "functional_atm_mag_field.h"

template struct xml_io_stream_function_declaration<NumericTernary>;

template struct xml_io_stream_function_declaration<Geodetic3Functional>;

namespace ternary {
Vector Geodetic3FunctionalNumeric::operator()(ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const {
  if (not f) arts::user_error("Geodetic3FunctionalNumeric: no function");

  Vector v(list_size("Geodetic3FunctionalNumeric", alt, lat, lon));
  for (Size i = 0; i < v.size(); ++i) v[i] = f(alt[i], lat[i], lon[i]);
  return v;
}

namespace {
template <typename T>
concept jacable = requires(T a) {
  { a.x() } -> std::same_as<VectorView>;
} and requires(const T a) {
  { a.x() } -> std::same_as<ConstVectorView>;
} and requires(const T a) {
  { a.w(Numeric{}, Numeric{}, Numeric{}) } -> std::same_as<std::vector<std::pair<Index, Numeric>>>;
};

using var_t      = xml_io_stream_functional<NumericTernary>::structs_t;
using list_var_t = xml_io_stream_functional<Geodetic3Functional>::structs_t;

template <typename Var, Size I = 0, typename F> ConstVectorView get_x_tmpl(const F& f) {
  if constexpr (I < std::variant_size_v<Var>) {
    using T = std::variant_alternative_t<I, Var>;

    if constexpr (jacable<T>) {
      if (const T* ptr = f.template target<T>(); ptr != nullptr) return ptr->x();
    }

    return get_x_tmpl<Var, I + 1>(f);
  } else {
    return ConstVectorView{};
  }
}

template <typename Var, Size I = 0, typename F> VectorView get_x_tmpl(F& f) {
  if constexpr (I < std::variant_size_v<Var>) {
    using T = std::variant_alternative_t<I, Var>;

    if constexpr (jacable<T>) {
      if (T* ptr = f.template target<T>(); ptr != nullptr) return ptr->x();
    }

    return get_x_tmpl<Var, I + 1>(f);
  } else {
    return VectorView{};
  }
}

template <typename Var, Size I = 0, typename F> std::vector<std::pair<Index, Numeric>> get_w_tmpl(
    const F& f, Numeric alt [[maybe_unused]], Numeric lat [[maybe_unused]], Numeric lon [[maybe_unused]]) {
  if constexpr (I < std::variant_size_v<Var>) {
    using T = std::variant_alternative_t<I, Var>;

    if constexpr (jacable<T>) {
      if (const T* ptr = f.template target<T>(); ptr != nullptr) return ptr->w(alt, lat, lon);
    }

    return get_w_tmpl<Var, I + 1>(f, alt, lat, lon);
  } else {
    return {};
  }
}

static_assert(jacable<Atm::SchmidthLegendre>);
static_assert(jacable<Atm::MagnitudeField>);
}  // namespace

ConstVectorView get_xc(const NumericTernary& f) { return get_x_tmpl<var_t>(f); }

VectorView get_xm(NumericTernary& f) { return get_x_tmpl<var_t>(f); }

std::vector<std::pair<Index, Numeric>> get_w(const NumericTernary& f, Numeric alt, Numeric lat, Numeric lon) {
  return get_w_tmpl<var_t>(f, alt, lat, lon);
}

ConstVectorView get_xc(const Geodetic3Functional& f) {
  if (const auto* numeric = f.target<Geodetic3FunctionalNumeric>(); numeric != nullptr) return get_xc(numeric->f);
  return get_x_tmpl<list_var_t>(f);
}

VectorView get_xm(Geodetic3Functional& f) {
  if (auto* numeric = f.target<Geodetic3FunctionalNumeric>(); numeric != nullptr) return get_xm(numeric->f);
  return get_x_tmpl<list_var_t>(f);
}

std::vector<std::pair<Index, Numeric>> get_w(const Geodetic3Functional& f, Numeric alt, Numeric lat, Numeric lon) {
  if (const auto* numeric = f.target<Geodetic3FunctionalNumeric>(); numeric != nullptr)
    return get_w(numeric->f, alt, lat, lon);
  return get_w_tmpl<list_var_t>(f, alt, lat, lon);
}
}  // namespace ternary
