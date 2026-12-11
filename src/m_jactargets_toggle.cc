#include <debug.h>
#include <jac_log.h>
#include <jac_logrel.h>
#include <jac_rel.h>
#include <jac_rh.h>
#include <operators.h>
#include <workspace.h>

namespace {
//! Removes the transformation with inverse Inv from the target, or replaces any transformation by calling make
template <typename Inv, typename T>
void toggle(std::vector<T>& targets, const decltype(T::type)& key, const auto& make) {
  ARTS_TIME_REPORT

  const auto t = stdr::find(targets, key, &T::type);
  if (t == targets.end()) arts::user_error("Could not find target {}", key);

  if (t->inverse_jacobian.f.template target<Inv>() != nullptr) {
    t->inverse_jacobian = {};
    t->inverse_state    = {};
    t->transform_state  = {};
  } else {
    if (Jacobian::overlaps(targets, *t))
      arts::user_error("Overlapping targets cannot be transformed (e.g., to relative or logarithmic), but {} is", key);
    make(*t);
  }
}

//! Marks the target of key to have its derivative computed by perturbing its field by d
template <typename T> void set_manual(std::vector<T>& targets, const decltype(T::type)& key, const Numeric d) {
  ARTS_TIME_REPORT

  const auto t = stdr::find(targets, key, &T::type);
  if (t == targets.end()) arts::user_error("Could not find target {}", key);

  if constexpr (requires { t->overlap_key; }) {
    if (t->overlap)
      arts::user_error("Target {0} shares the model state of {1}.  Set {1} as manual instead.", key, t->overlap_key);
  }

  t->manual = true;
  t->d      = d;
}
}  // namespace

// Relative

void jac_targetsToggleRelativeAtmTarget(JacobianTargets&                    jac_targets,
                                        const AtmField&                     f,
                                        const Generic<const AtmKey,
                                                      const QuantumLevelIdentifier,
                                                      const ScatteringSpeciesProperty,
                                                      const SpeciesEnum,
                                                      const SpeciesIsotope> key) {
  std::visit(
      [&](const auto& selected) { toggle<relinv>(jac_targets.atm, *selected, [&f](auto& t) { make_relfit(t, f); }); },
      key);
}

void jac_targetsToggleRelativeSurfaceTarget(JacobianTargets&                                          jac_targets,
                                            const SurfaceField&                                       f,
                                            const Generic<const SurfaceKey, const SurfacePropertyTag> key) {
  std::visit(
      [&](const auto& selected) { toggle<relinv>(jac_targets.surf, *selected, [&f](auto& t) { make_relfit(t, f); }); },
      key);
}

void jac_targetsToggleRelativeSubsurfaceTarget(JacobianTargets&       jac_targets,
                                               const SubsurfaceField& f,
                                               const SubsurfaceKey&   key) {
  toggle<relinv>(jac_targets.subsurf, key, [&f](auto& t) { make_relfit(t, f); });
}

// Logarithmic

void jac_targetsToggleLogarithmicAtmTarget(JacobianTargets&                    jac_targets,
                                           const AtmField&                     f,
                                           const Generic<const AtmKey,
                                                         const QuantumLevelIdentifier,
                                                         const ScatteringSpeciesProperty,
                                                         const SpeciesEnum,
                                                         const SpeciesIsotope> key) {
  std::visit(
      [&](const auto& selected) { toggle<loginv>(jac_targets.atm, *selected, [&f](auto& t) { make_logfit(t, f); }); },
      key);
}

void jac_targetsToggleLogarithmicSurfaceTarget(JacobianTargets&                                          jac_targets,
                                               const SurfaceField&                                       f,
                                               const Generic<const SurfaceKey, const SurfacePropertyTag> key) {
  std::visit(
      [&](const auto& selected) { toggle<loginv>(jac_targets.surf, *selected, [&f](auto& t) { make_logfit(t, f); }); },
      key);
}

void jac_targetsToggleLogarithmicSubsurfaceTarget(JacobianTargets&       jac_targets,
                                                  const SubsurfaceField& f,
                                                  const SubsurfaceKey&   key) {
  toggle<loginv>(jac_targets.subsurf, key, [&f](auto& t) { make_logfit(t, f); });
}

// Logarithmic relative

void jac_targetsToggleLogRelAtmTarget(JacobianTargets&                    jac_targets,
                                      const AtmField&                     f,
                                      const Generic<const AtmKey,
                                                    const QuantumLevelIdentifier,
                                                    const ScatteringSpeciesProperty,
                                                    const SpeciesEnum,
                                                    const SpeciesIsotope> key) {
  std::visit(
      [&](const auto& selected) {
        toggle<logrelinv>(jac_targets.atm, *selected, [&f](auto& t) { make_logrelfit(t, f); });
      },
      key);
}

void jac_targetsToggleLogRelSurfaceTarget(JacobianTargets&                                          jac_targets,
                                          const SurfaceField&                                       f,
                                          const Generic<const SurfaceKey, const SurfacePropertyTag> key) {
  std::visit(
      [&](const auto& selected) {
        toggle<logrelinv>(jac_targets.surf, *selected, [&f](auto& t) { make_logrelfit(t, f); });
      },
      key);
}

void jac_targetsToggleLogRelSubsurfaceTarget(JacobianTargets&       jac_targets,
                                             const SubsurfaceField& f,
                                             const SubsurfaceKey&   key) {
  toggle<logrelinv>(jac_targets.subsurf, key, [&f](auto& t) { make_logrelfit(t, f); });
}

// Relative humidity

void jac_targetsToggleRelativeHumidityAtmTarget(JacobianTargets&                    jac_targets,
                                                const AtmField&                     f,
                                                const NumericUnaryOperator&         psat,
                                                const Generic<const AtmKey,
                                                              const QuantumLevelIdentifier,
                                                              const ScatteringSpeciesProperty,
                                                              const SpeciesEnum,
                                                              const SpeciesIsotope> key,
                                                const Index&                        nonnegative) {
  std::visit(
      [&](const auto& selected) {
        toggle<rhinv>(jac_targets.atm, *selected, [&](auto& t) { make_rhfit(t, f, psat, nonnegative != 0); });
      },
      key);
}

// Manual derivatives

void jac_targetsSetManualAtmTarget(JacobianTargets&                    jac_targets,
                                   const Generic<const AtmKey,
                                                 const QuantumLevelIdentifier,
                                                 const ScatteringSpeciesProperty,
                                                 const SpeciesEnum,
                                                 const SpeciesIsotope> key,
                                   const Numeric&                      d) {
  std::visit([&](const auto& selected) { set_manual(jac_targets.atm, AtmKeyVal{*selected}, d); }, key);
}

void jac_targetsSetManualSurfaceTarget(JacobianTargets&                                          jac_targets,
                                       const Generic<const SurfaceKey, const SurfacePropertyTag> key,
                                       const Numeric&                                            d) {
  std::visit([&](const auto& selected) { set_manual(jac_targets.surf, SurfaceKeyVal{*selected}, d); }, key);
}

void jac_targetsSetManualSubsurfaceTarget(JacobianTargets&                                                jac_targets,
                                          const Generic<const SubsurfaceKey, const SubsurfacePropertyTag> key,
                                          const Numeric&                                                  d) {
  std::visit([&](const auto& selected) { set_manual(jac_targets.subsurf, SubsurfaceKeyVal{*selected}, d); }, key);
}

void jac_targetsSetManualAtmSpectralTarget(JacobianTargets&              jac_targets,
                                           const AtmSpectralPropertyTag& key,
                                           const Numeric&                d) {
  set_manual(jac_targets.atm_spectral, key, d);
}

void jac_targetsSetManualSurfaceSpectralTarget(JacobianTargets&                  jac_targets,
                                               const SurfaceSpectralPropertyTag& key,
                                               const Numeric&                    d) {
  set_manual(jac_targets.surf_spectral, key, d);
}

void jac_targetsSetManualSubsurfaceSpectralTarget(JacobianTargets&                     jac_targets,
                                                  const SubsurfaceSpectralPropertyTag& key,
                                                  const Numeric&                       d) {
  set_manual(jac_targets.subsurf_spectral, key, d);
}
