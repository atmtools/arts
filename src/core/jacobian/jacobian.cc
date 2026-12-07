#include "jacobian.h"

#include <compare.h>
#include <sensor.h>

#include <algorithm>
#include <format>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>

namespace Jacobian {
void Targets::clear() {
  for_each_list([](auto& targets) { targets.clear(); });

  finalized = false;
}

bool Targets::is_finalized() const {
  //! Targets may be added without resetting the flag, e.g., by appending to the lists from Python
  return finalized and target_count() == finalized_count;
}

Size Targets::x_size() const {
  if (target_count() != 0 and not is_finalized())
    arts::user_error("The Jacobian targets are not finalized.  Call jac_targetsFinalize after adding targets.");

  Size n = 0;
  for_each_list([&n](const auto& targets) {
    for (auto& t : targets) {
      if (not is_overlap(t)) n += t.x_size;
    }
  });
  return n;
}

Size Targets::target_count() const {
  Size n = 0;
  for_each_list([&n](const auto& targets) { n += targets.size(); });
  return n;
}

bool Targets::empty() const { return target_count() == 0; }

void Targets::throwing_check(Size xsize) const {
  const auto t_size = target_count();

  if (xsize != x_size()) {
    throw std::runtime_error(
        arts::format("The x-vector has {} elements, but the Jacobian targets need {}", xsize, x_size()));
  }

  const auto check = [xsize, t_size](const auto& targets, const std::string_view kind) {
    for (auto& a : targets) {
      if ((a.x_start + a.x_size) > xsize) {
        throw std::runtime_error(
            arts::format("A {} Jacobian target covers the x-vector range [{}, {}), but the x-vector has {} elements",
                         kind,
                         a.x_start,
                         a.x_start + a.x_size,
                         xsize));
      }
      if (t_size <= a.target_pos) {
        throw std::runtime_error(arts::format(
            "A {} Jacobian target has position {}, but there are only {} targets", kind, a.target_pos, t_size));
      }
    }
  };

  check(atm, "atmospheric");
  check(atm_spectral, "spectral atmospheric");
  check(surf, "surface");
  check(surf_spectral, "spectral surface");
  check(subsurf, "subsurface");
  check(subsurf_spectral, "spectral subsurface");
  check(line, "line");
  check(sensor, "sensor");
  check(error, "error");
}

std::vector<AtmTarget>::const_iterator Targets::find(const AtmKeyVal& t) const {
  return stdr::find_if(atm, [&t](const auto& target) { return target.type == t; });
}

std::vector<SurfaceTarget>::const_iterator Targets::find(const SurfaceKeyVal& t) const {
  return stdr::find_if(surf, [&t](const auto& target) { return target.type == t; });
}

void Targets::state_weights(FlatWeights& weights, const SurfaceKeyedFlatWeights& derivatives) const {
  weights.clear();
  for (const auto& [key, index, weight] : derivatives) {
    const auto target = find(key);
    if (target == surf.end()) continue;

    if (index < 0 or static_cast<Size>(index) >= target->x_size)
      arts::user_error("A derivative is with respect to stored value {} of {}, which has {} stored values",
                       index,
                       key,
                       target->x_size);

    weights.emplace_back(static_cast<Index>(target->x_start) + index, weight);
  }
}

std::vector<SubsurfaceTarget>::const_iterator Targets::find(const SubsurfaceKeyVal& t) const {
  return stdr::find_if(subsurf, [&t](const auto& target) { return target.type == t; });
}

std::vector<AtmSpectralTarget>::const_iterator Targets::find(const AtmSpectralPropertyTag& t) const {
  return stdr::find_if(atm_spectral, [&t](const auto& target) { return target.type == t; });
}

std::vector<SurfaceSpectralTarget>::const_iterator Targets::find(const SurfaceSpectralPropertyTag& t) const {
  return stdr::find_if(surf_spectral, [&t](const auto& target) { return target.type == t; });
}

std::vector<SubsurfaceSpectralTarget>::const_iterator Targets::find(const SubsurfaceSpectralPropertyTag& t) const {
  return stdr::find_if(subsurf_spectral, [&t](const auto& target) { return target.type == t; });
}

std::vector<LineTarget>::const_iterator Targets::find(const LblLineKey& t) const {
  return stdr::find_if(line, [&t](const auto& target) { return target.type == t; });
}

std::vector<SensorTarget>::const_iterator Targets::find(const SensorKey& t) const {
  return stdr::find_if(sensor, [&t](const auto& target) { return target.type == t; });
}

std::vector<ErrorTarget>::const_iterator Targets::find(const ErrorKey& t) const {
  return stdr::find_if(error, [&t](const auto& target) { return target.type == t; });
}

Index Targets::target_position(const AtmKeyVal& t) const {
  const auto it = find(t);
  return it != atm.end() ? it->target_pos : -1;
}

Index Targets::target_position(const SurfaceKeyVal& t) const {
  const auto it = find(t);
  return it != surf.end() ? it->target_pos : -1;
}

Index Targets::target_position(const SubsurfaceKeyVal& t) const {
  const auto it = find(t);
  return it != subsurf.end() ? it->target_pos : -1;
}

Index Targets::target_position(const AtmSpectralPropertyTag& t) const {
  const auto it = find(t);
  return it != atm_spectral.end() ? it->target_pos : -1;
}

Index Targets::target_position(const SurfaceSpectralPropertyTag& t) const {
  const auto it = find(t);
  return it != surf_spectral.end() ? it->target_pos : -1;
}

Index Targets::target_position(const SubsurfaceSpectralPropertyTag& t) const {
  const auto it = find(t);
  return it != subsurf_spectral.end() ? it->target_pos : -1;
}

Index Targets::target_position(const LblLineKey& t) const {
  const auto it = find(t);
  return it != line.end() ? it->target_pos : -1;
}

Index Targets::target_position(const SensorKey& t) const {
  const auto it = find(t);
  return it != sensor.end() ? it->target_pos : -1;
}

Index Targets::target_position(const ErrorKey& t) const {
  const auto it = find(t);
  return it != error.end() ? it->target_pos : -1;
}

bool TargetType::operator==(const TargetType&) const = default;

std::string TargetType::type() const {
  return apply([](auto&) { return "AtmKeyVal"s; },
               [](auto&) { return "AtmSpectralPropertyTag"s; },
               [](auto&) { return "SurfaceKeyVal"s; },
               [](auto&) { return "SurfaceSpectralPropertyTag"s; },
               [](auto&) { return "SubsurfaceKeyVal"s; },
               [](auto&) { return "SubsurfaceSpectralPropertyTag"s; },
               [](auto&) { return "LblLineKey"s; },
               [](auto&) { return "SensorKey"s; },
               [](auto&) { return "ErrorKey"s; });
}

////////////////////////////////////////////////////////////////////////
/// Templates for doing the common work of updating fields, model state vectors, and Jacobians
////////////////////////////////////////////////////////////////////////

namespace {
//! The transformation of a target that has none, which is empty
template <typename Field> using no_transformation = CustomOperator<Vector, ConstVectorView, const Field&>;

template <typename Func, typename Key, typename Field>
void update_x(VectorView x, ConstVectorView y, Func&& transform_state, const Key& type, const Field& field) {
  if (transform_state.f) {
    const Vector x_from_y = transform_state(y, field);

    if (x_from_y.size() not_eq x.size())
      arts::user_error(R"(Size mismatch in transformation for target {}.

Cannot set the model state vector from the transformation of the field.

The size of the target field is       : {}.
The size of the transformed target is : {}.
The expected size of the target is    : {}.
)",
                       type,
                       y.size(),
                       x_from_y.size(),
                       x.size());

    x = x_from_y;
  } else {
    if (y.size() not_eq x.size())
      arts::user_error(R"(Size mismatch in Jacobian target for {}.

Cannot set the model state vector from the field.

The size of the target field is    : {}.
The expected size of the target is : {}.
)",
                       type,
                       y.size(),
                       x.size());

    x = y;
  }
}

template <typename Func, typename Key, typename Field>
void update_dy(StridedMatrixView dy, ConstVectorView x, Func&& inverse_jacobian, const Key& type, const Field& y) {
  const Matrix dy_transformed = inverse_jacobian(Matrix{dy}, x, y);

  if (dy_transformed.shape() != dy.shape())
    arts::user_error(R"(Size mismatch in Jacobian transformation for target {}.

Cannot transform the Jacobian matrix.

The original shape is                 : {:B,}.
The size of the transformed target is : {:B,}.
)",
                     type,
                     dy.shape(),
                     dy_transformed.shape());

  dy = dy_transformed;
}

template <typename Func, typename Key, typename Field>
void update_field(VectorView y, ConstVectorView x, Func&& inverse_state, const Key& type, const Field& field) {
  if (inverse_state.f) {
    const Vector y_of_x = inverse_state(x, field);

    if (y_of_x.size() != y.size())
      arts::user_error(R"(Size mismatch in inverse transformation for target {}.

Cannot set the field from the inverse transformation of the model state vector.

The original size of the target is            : {}.
The size of the inverse transformed target is : {}.
The expected size of the target is            : {}.
)",
                       type,
                       y.size(),
                       y_of_x.size(),
                       x.size());

    y = y_of_x;
  } else {
    if (y.size() not_eq x.size())
      arts::user_error(R"(Size mismatch for target {}.

Cannot set the field from the model state vector.

The size of the target is          : {}.
The expected size of the target is : {}.
)",
                       type,
                       y.size(),
                       x.size());

    y = x;
  }
}
}  // namespace

////////////////////////////////////////////////////////////////////////
/// Update the fields
////////////////////////////////////////////////////////////////////////

void ErrorTarget::update_model(VectorView y, ConstVectorView x) const {
  if (x.size() < (x_start + x_size) or y.size() < (type.y_start + type.y_size))
    arts::user_error(R"(Measurement vector or model state vector too small.

Expected minimum sizes: [{}, {}]
Got sizes:              [{}, {}]
)",
                     type.y_start + type.y_size,
                     x_start + x_size,
                     y.size(),
                     x.size());

  update_field(y[Range(type.y_start, type.y_size)],
               x[Range(x_start, x_size)],
               inverse_state,
               type,
               y[Range(type.y_start, type.y_size)]);
}

void AtmTarget::update_model(AtmField& atm, ConstVectorView x) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not atm.contains(type)) arts::user_error("Atmosphere does not contain key value {}", type);

  update_field(atm[type].flat_view(), x[Range(x_start, x_size)], inverse_state, type, atm);
}

void SurfaceTarget::update_model(SurfaceField& surf, ConstVectorView x) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not surf.contains(type)) arts::user_error("Surface does not contain key value {}", type);

  update_field(surf[type].flat_view(), x[Range(x_start, x_size)], inverse_state, type, surf);
}

void SubsurfaceTarget::update_model(SubsurfaceField& subsurf, ConstVectorView x) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not subsurf.contains(type)) arts::user_error("Subsurface does not contain key value {}", type);

  update_field(subsurf[type].flat_view(), x[Range(x_start, x_size)], inverse_state, type, subsurf);
}

template <typename Tag, typename Field>
void SpectralTarget<Tag, Field>::update_model(Field& field, ConstVectorView x) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not field.contains(type)) arts::user_error("The spectral field does not contain {}", type);

  update_field(field[type].flat_view(), x[Range(x_start, x_size)], no_transformation<Field>{}, type, field);
}

void LineTarget::update_model(AbsorptionBands& bands, ConstVectorView x) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  update_field(VectorView{type.get_value(bands)}, x[Range(x_start, x_size)], inverse_state, type, bands);
}

void SensorTarget::update_model(ArrayOfSensor& sens, ConstVectorView x) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  ConstVectorView x_state = x[Range(x_start, x_size)];

  Sensor&    v = sens.at(type.sensor_elem);
  const Size N = v.flat_size(type.type);

  if (inverse_state.f) {
    const Vector x_inverse = inverse_state(Vector{x_state}, sens);

    if (x_inverse.size() not_eq N)
      arts::user_error(R"(Sensor "{}": size mismatch in inverse transformation for target {}.

Cannot set the field from the inverse transformation of the model state vector.

The original size of the target is            : {}.
The size of the inverse transformed target is : {}.
The expected size of the target is            : {}.
)",
                       v.name(),
                       type,
                       N,
                       x_inverse.size(),
                       x_state.size());
    v.unflatten(x_inverse, type.type);
  } else {
    if (N not_eq x_state.size())
      arts::user_error(R"(Sensor "{}": size mismatch for target {}.

Cannot set the field from the model state vector.

The size of the target is          : {}.
The expected size of the target is : {}.
)",
                       v.name(),
                       type,
                       N,
                       x_state.size());

    v.unflatten(x_state, type.type);
  }
}

////////////////////////////////////////////////////////////////////////
/// Update the model state vector
///
/// Overlapping targets share the model state of their original target, which alone updates it
////////////////////////////////////////////////////////////////////////

void ErrorTarget::update_state(VectorView x, ConstVectorView y) const {
  if (overlap) return;

  if (x.size() < (x_start + x_size) or y.size() < (type.y_start + type.y_size))
    arts::user_error(R"(Measurement vector or model state vector too small.

Expected minimum sizes: [{}, {}]
Got sizes:              [{}, {}]
)",
                     type.y_start + type.y_size,
                     x_start + x_size,
                     y.size(),
                     x.size());

  update_x(x[Range(x_start, x_size)],
           y[Range(type.y_start, type.y_size)],
           transform_state,
           type,
           y[Range(type.y_start, type.y_size)]);
}

void AtmTarget::update_state(VectorView x, const AtmField& atm) const {
  if (overlap) return;

  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not atm.contains(type)) arts::user_error("Atmosphere does not contain key value {}", type);

  update_x(x[Range(x_start, x_size)], atm[type].flat_view(), transform_state, type, atm);
}

void SurfaceTarget::update_state(VectorView x, const SurfaceField& surf) const {
  if (overlap) return;

  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not surf.contains(type)) arts::user_error("Surface does not contain key value {}", type);

  update_x(x[Range(x_start, x_size)], surf[type].flat_view(), transform_state, type, surf);
}

void SubsurfaceTarget::update_state(VectorView x, const SubsurfaceField& subsurf) const {
  if (overlap) return;

  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not subsurf.contains(type)) arts::user_error("Subsurface does not contain key value {}", type);

  update_x(x[Range(x_start, x_size)], subsurf[type].flat_view(), transform_state, type, subsurf);
}

template <typename Tag, typename Field>
void SpectralTarget<Tag, Field>::update_state(VectorView x, const Field& field) const {
  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  if (not field.contains(type)) arts::user_error("The spectral field does not contain {}", type);

  update_x(x[Range(x_start, x_size)], field[type].flat_view(), no_transformation<Field>{}, type, field);
}

template struct SpectralTarget<AtmSpectralPropertyTag, AtmSpectralField>;
template struct SpectralTarget<SurfaceSpectralPropertyTag, SurfaceSpectralField>;
template struct SpectralTarget<SubsurfaceSpectralPropertyTag, SubsurfaceSpectralField>;

void LineTarget::update_state(VectorView x, const AbsorptionBands& bands) const {
  if (overlap) return;

  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  update_x(x[Range(x_start, x_size)], ConstVectorView{type.get_value(bands)}, transform_state, type, bands);
}

void SensorTarget::update_state(VectorView x, const ArrayOfSensor& sens) const {
  if (overlap) return;

  if (x.size() < (x_start + x_size)) arts::user_error("Model state vector is too small.");

  const Sensor& v = sens.at(type.sensor_elem);
  const Size    N = v.flat_size(type.type);

  const auto call = [&](VectorView x_field) {
    v.flat(x_field, type.type);

    update_x(x[Range(x_start, x_size)], x_field, transform_state, type, sens);
  };

  if (N == x_size) {
    call(x[Range(x_start, x_size)]);
  } else {
    Vector x_field(N);
    call(x_field);
  }
}

////////////////////////////////////////////////////////////////////////
/// Update the Jacobian
///
/// Overlapping targets share the model state of their original target, which alone updates it
////////////////////////////////////////////////////////////////////////

void ErrorTarget::update_jac(MatrixView dy, ConstVectorView x, ConstVectorView y) const {
  if (overlap) return;

  if (static_cast<Size>(dy.ncols()) < (x_start + x_size) or
      static_cast<Size>(dy.nrows()) < (type.y_start + type.y_size))
    arts::user_error(R"(Measurement Jacobian too small.

Expected minimum shape: [{}, {}]
Got shape:              {:B,}
)",
                     type.y_start + type.y_size,
                     x_start + x_size,
                     dy.shape());

  if (inverse_jacobian.f) {
    update_dy(dy[Range(type.y_start, type.y_size), Range(x_start, x_size)],
              x[Range(x_start, x_size)],
              inverse_jacobian,
              type,
              y[Range(type.y_start, type.y_size)]);
  }
}

void AtmTarget::update_jac(MatrixView dy, ConstVectorView x, const AtmField& atm) const {
  if (overlap) return;

  if (static_cast<Size>(dy.ncols()) < (x_start + x_size))
    arts::user_error("Model state vector dimension of the Jacobian is too small.");

  if (inverse_jacobian.f) {
    update_dy(dy[joker, Range(x_start, x_size)], x[Range(x_start, x_size)], inverse_jacobian, type, atm);
  }
}

void SurfaceTarget::update_jac(MatrixView dy, ConstVectorView x, const SurfaceField& surf) const {
  if (overlap) return;

  if (static_cast<Size>(dy.ncols()) < (x_start + x_size))
    arts::user_error("Model state vector dimension of the Jacobian is too small.");

  if (inverse_jacobian.f) {
    update_dy(dy[joker, Range(x_start, x_size)], x[Range(x_start, x_size)], inverse_jacobian, type, surf);
  }
}

void SubsurfaceTarget::update_jac(MatrixView dy, ConstVectorView x, const SubsurfaceField& subsurf) const {
  if (overlap) return;

  if (static_cast<Size>(dy.ncols()) < (x_start + x_size))
    arts::user_error("Model state vector dimension of the Jacobian is too small.");

  if (inverse_jacobian.f) {
    update_dy(dy[joker, Range(x_start, x_size)], x[Range(x_start, x_size)], inverse_jacobian, type, subsurf);
  }
}

void LineTarget::update_jac(MatrixView dy, ConstVectorView x, const AbsorptionBands& bands) const {
  if (overlap) return;

  if (static_cast<Size>(dy.ncols()) < (x_start + x_size))
    arts::user_error("Model state vector dimension of the Jacobian is too small.");

  if (inverse_jacobian.f) {
    update_dy(dy[joker, Range(x_start, x_size)], x[Range(x_start, x_size)], inverse_jacobian, type, bands);
  }
}

void SensorTarget::update_jac(MatrixView dy, ConstVectorView x, const ArrayOfSensor& sens) const {
  if (overlap) return;

  if (static_cast<Size>(dy.ncols()) < (x_start + x_size))
    arts::user_error("Model state vector dimension of the Jacobian is too small.");

  if (inverse_jacobian.f) {
    update_dy(dy[joker, Range(x_start, x_size)], x[Range(x_start, x_size)], inverse_jacobian, type, sens);
  }
}

void Targets::finalize(const AtmField&                atm_field,
                       const AtmSpectralField&        atm_spectral_field,
                       const SurfaceField&            surf_field,
                       const SurfaceSpectralField&    surf_spectral_field,
                       const SubsurfaceField&         subsurf_field,
                       const SubsurfaceSpectralField& subsurf_spectral_field,
                       const AbsorptionBands&         abs_bands,
                       const ArrayOfSensor&           measurement_sensors) {
  for_each_list([](const auto& targets) {
    for (auto& t : targets) {
      if (overlaps(targets, t) and has_transformation(t))
        arts::user_error("Overlapping targets cannot be transformed (e.g., to relative or logarithmic), but {} is",
                         t.type);
    }
  });

  if (stdr::any_of(atm, Cmp::eq(AtmKey::rot_u), &AtmTarget::type))
    arts::user_error(R"(rot_u cannot be a target.

The rotation of the planet is added to the wind for the Doppler shift, but it
is not retrieved.  Retrieve the wind, which is relative to the rotation.
)");

  for (auto& t : atm) {
    if (not overlaps(atm, t)) continue;

    if (not atm_field.contains(t.type)) arts::user_error("The target {} has no data in atm_field", t.type);
    const auto* f = atm_field[t.type].get_if<AtmFunctionalData>();
    if (f == nullptr or ternary::target<Atm::MagnitudeField>(f->f) == nullptr)
      arts::user_error(R"(Overlapping target {} is not a magnitude field.

Overlapping targets retrieve the magnitude of a vector field.  Call
atm_fieldAbsoluteMagneticField or atm_fieldAbsoluteWindField first.
)",
                       t.type);
  }

  // The data of a model cannot be retrieved, and an internal target must be the data of a model with a retrieved input.
  // The data of a model with a retrieved input gets an internal target, so that the derivatives by it are computed.
  // It has no state of its own, the derivatives of the model carry them to its inputs.
  const auto models = [this]<typename Target, typename Field>(
                          const std::vector<Target>& targets, const Field& field, std::string_view name) {
    using KeyVal = decltype(Target::type);

    //! The model of the data of the key, or nullptr if the key is not the data of a model of the field
    const auto key_model = [&field](const KeyVal& key) { return field.contains(key) ? model_of(field[key]) : nullptr; };

    //! True if the key is retrieved, i.e., a target that is not internal
    const auto retrieved = [&targets](const KeyVal& key) {
      return stdr::any_of(targets, [&key](const Target& t) { return not t.internal_only and t.type == key; });
    };

    for (const Target& t : targets) {
      const auto* model = key_model(t.type);

      if (t.internal_only) {
        if (model == nullptr or stdr::none_of(model->inputs, retrieved))
          arts::user_error(R"(Internal target {} of the {} field is not the data of a model with a retrieved input.

Warning: the targets were finalized before, and an earlier finalization added
this target.  Initialize the targets again with jac_targetsInit, add them, and
finalize them only once.
)",
                           t.type,
                           name);
      } else if (model != nullptr) {
        arts::user_error(R"(Target {} of the {} field is the data of a model, which cannot be retrieved.

Retrieve the inputs of the model instead: {:B,}
)",
                         t.type,
                         name,
                         model->inputs);
      }
    }

    for (const KeyVal& key : field.keys()) {
      const auto* model = key_model(key);
      if (model == nullptr or stdr::any_of(targets, Cmp::eq(key), &Target::type) or
          stdr::none_of(model->inputs, retrieved))
        continue;

      // The perturbation of the methods that cannot compute its derivatives analytically, as the default of the targets
      this->emplace_back(KeyVal{key}, 0.1).internal_only = true;
    }
  };

  models(atm, atm_field, "atmospheric"sv);
  models(surf, surf_field, "surface"sv);
  models(subsurf, subsurf_field, "subsurface"sv);

  for (auto& t : line) {
    try {
      std::ignore = t.type.get_value(abs_bands);
    } catch (const std::exception& e) {
      throw std::runtime_error(arts::format("Line target {} is not in abs_bands:\n{}", t.type, e.what()));
    }
  }

  for (auto& t : sensor) {
    if (t.type.sensor_elem < 0 or static_cast<Size>(t.type.sensor_elem) >= measurement_sensors.size())
      arts::user_error("Bad sensor {}, out-of-bounds", t);
  }

  const auto same = []<typename T>(const T& a, const T& b) -> bool { return a.type == b.type; };

  for_each_list([&same](const auto& targets) {
    for (Size i = 0; i < targets.size(); i++) {
      if (stdr::any_of(targets | stdv::drop(i + 1), [&](const auto& t) { return same(targets[i], t); }))
        arts::user_error("Multiple targets of the same type: {}", targets[i].type);
    }
  });

  Size last_size = 0;

  const auto position = [&last_size](auto& targets, const auto& field_size) {
    for (Size i = 0; i < targets.size(); i++) {
      auto& t = targets[i];

      if constexpr (requires { t.overlap_key; }) {
        if (t.overlap) {
          const auto f = stdr::find(targets, t.overlap_key, &std::remove_cvref_t<decltype(t)>::type);
          if (static_cast<Index>(i) <= stdr::distance(targets.begin(), f))
            arts::user_error("Overlap target {} not found prior in targets.", t.overlap_key);
          t.x_start = f->x_start;
          t.x_size  = f->x_size;
          continue;
        }
      }

      {
        t.x_start  = last_size;
        t.x_size   = field_size(t);
        last_size += t.x_size;
      }
    }
  };

  //! The size of the data of a target in its field, which must have it
  const auto data_size = [](const auto& field, const auto& t, std::string_view field_name) -> Size {
    if (not field.contains(t.type)) arts::user_error("The target {} has no data in {}", t.type, field_name);
    return field[t.type].flat_view().size();
  };

  position(atm, [&](const AtmTarget& t) { return data_size(atm_field, t, "atm_field"); });
  position(atm_spectral,
           [&](const AtmSpectralTarget& t) { return data_size(atm_spectral_field, t, "atm_spectral_field"); });
  position(surf, [&](const SurfaceTarget& t) { return data_size(surf_field, t, "surf_field"); });
  position(surf_spectral,
           [&](const SurfaceSpectralTarget& t) { return data_size(surf_spectral_field, t, "surf_spectral_field"); });
  position(subsurf, [&](const SubsurfaceTarget& t) { return data_size(subsurf_field, t, "subsurf_field"); });
  position(subsurf_spectral, [&](const SubsurfaceSpectralTarget& t) {
    return data_size(subsurf_spectral_field, t, "subsurf_spectral_field");
  });
  position(line, [](const LineTarget&) -> Size { return 1; });

  //! Sensor and error targets get their sizes from their polynomial models
  position(sensor, [](const SensorTarget& t) { return t.x_size; });
  position(error, [](const ErrorTarget& t) { return t.x_size; });

  const Size ny = measurement_size(measurement_sensors);
  for (auto& t : error) {
    if (t.type.y_start + t.type.y_size > ny)
      arts::user_error(R"(An error target is out of bounds of the y-vector.

The error target is defined to operator on the measurement_vec in the range {},
but the measurement_vec will only have {} element by the measurement_sensors.
)",
                       t.type,
                       ny);
  }

  finalized       = true;
  finalized_count = target_count();

  throwing_check(last_size);
}

AtmTarget& Targets::emplace_back(AtmKeyVal&& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return atm.emplace_back(std::move(t), d, n);
}

SurfaceTarget& Targets::emplace_back(SurfaceKeyVal&& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return surf.emplace_back(std::move(t), d, n);
}

SubsurfaceTarget& Targets::emplace_back(SubsurfaceKeyVal&& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return subsurf.emplace_back(std::move(t), d, n);
}

AtmSpectralTarget& Targets::emplace_back(const AtmSpectralPropertyTag& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return atm_spectral.emplace_back(t, d, n);
}

SurfaceSpectralTarget& Targets::emplace_back(const SurfaceSpectralPropertyTag& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return surf_spectral.emplace_back(t, d, n);
}

SubsurfaceSpectralTarget& Targets::emplace_back(const SubsurfaceSpectralPropertyTag& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return subsurf_spectral.emplace_back(t, d, n);
}

LineTarget& Targets::emplace_back(LblLineKey&& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return line.emplace_back(std::move(t), d, n);
}

SensorTarget& Targets::emplace_back(SensorKey&& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return sensor.emplace_back(std::move(t), d, n);
}

ErrorTarget& Targets::emplace_back(ErrorKey&& t, Numeric d) {
  const auto n = target_count();
  finalized    = false;
  return error.emplace_back(std::move(t), d, n);
}

AtmTarget& Targets::emplace_back(const AtmKeyVal& t, Numeric d) { return emplace_back(AtmKeyVal{t}, d); }

SurfaceTarget& Targets::emplace_back(const SurfaceKeyVal& t, Numeric d) { return emplace_back(SurfaceKeyVal{t}, d); }

SubsurfaceTarget& Targets::emplace_back(const SubsurfaceKeyVal& t, Numeric d) {
  return emplace_back(SubsurfaceKeyVal{t}, d);
}

LineTarget& Targets::emplace_back(const LblLineKey& t, Numeric d) { return emplace_back(LblLineKey{t}, d); }

SensorTarget& Targets::emplace_back(const SensorKey& t, Numeric d) { return emplace_back(SensorKey{t}, d); }

ErrorTarget& Targets::emplace_back(const ErrorKey& t, Numeric d) { return emplace_back(ErrorKey{t}, d); }
}  // namespace Jacobian

void xml_io_stream<JacobianTargetType>::write(std::ostream&             os,
                                              const JacobianTargetType& x,
                                              bofstream*                pbofs,
                                              std::string_view          name) {
  xml_write_to_stream(os, x.target, pbofs, name);
}

void xml_io_stream<JacobianTargetType>::read(std::istream& is, JacobianTargetType& x, bifstream* pbifs) {
  xml_read_from_stream(is, x.target, pbifs);
}

void xml_io_stream<JacobianTargets>::write(std::ostream&          os,
                                           const JacobianTargets& x,
                                           bofstream*             pbofs,
                                           std::string_view       name) {
  XMLTag tag(type_name, "name", name, "final", Index{x.finalized});
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.atm, pbofs, "atm");
  xml_write_to_stream(os, x.atm_spectral, pbofs, "atm_spectral");
  xml_write_to_stream(os, x.surf, pbofs, "surf");
  xml_write_to_stream(os, x.surf_spectral, pbofs, "surf_spectral");
  xml_write_to_stream(os, x.subsurf, pbofs, "subsurf");
  xml_write_to_stream(os, x.subsurf_spectral, pbofs, "subsurf_spectral");
  xml_write_to_stream(os, x.line, pbofs, "line");
  xml_write_to_stream(os, x.sensor, pbofs, "sensor");
  xml_write_to_stream(os, x.error, pbofs, "error");

  tag.write_to_end_stream(os);
}

void xml_io_stream<JacobianTargets>::read(std::istream& is, JacobianTargets& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  Index fin{};
  tag.get_attribute_value("final", fin);

  x.finalized = fin != 0;

  xml_read_from_stream(is, x.atm, pbifs);
  xml_read_from_stream(is, x.atm_spectral, pbifs);
  xml_read_from_stream(is, x.surf, pbifs);
  xml_read_from_stream(is, x.surf_spectral, pbifs);
  xml_read_from_stream(is, x.subsurf, pbifs);
  xml_read_from_stream(is, x.subsurf_spectral, pbifs);
  xml_read_from_stream(is, x.line, pbifs);
  xml_read_from_stream(is, x.sensor, pbifs);
  xml_read_from_stream(is, x.error, pbifs);

  x.finalized_count = x.target_count();

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}