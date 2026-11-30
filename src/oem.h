/**
  @file   oem.h

  @brief Agenda adapters connecting the OEM solver (oem_solver.h) to the workspace.
*/
#ifndef _ARTS_OEM_H_
#define _ARTS_OEM_H_

#include <oem_solver.h>

#include <algorithm>
#include <exception>
#include <string>
#include <vector>

#include "jacobian.h"

namespace oem {

////////////////////////////////////////////////////////////////////////////////
//  Exception Handling
////////////////////////////////////////////////////////////////////////////////

/** Handle exception encountered within the OEM solver.
 *
 * During OEM iteration the solver executes the ARTS inversion_iterate_agenda
 * multiple times during which error can occur. This function converts
 * nested exceptions to a vector of strings suitable for printing.
 *
 * @tparam E The exception type which to handle
 * @param[in] e The specific exception type to handle
 * @param The nesting level, should be 0 when called.
 */
template <typename E> std::vector<std::string> handle_nested_exception(const E &e, int level = 0) {
  const std::exception    *re;
  std::vector<std::string> errors{};

  re = dynamic_cast<const std::exception *>(&e);
  if (re) {
    std::string s{};

    // If solver level, extend error description.
    if (level == 0) { s = "Run-time error in oem computation: "; }

    s += re->what();
    errors.push_back(s);
  }

  try {
    std::rethrow_if_nested(e);
  } catch (const std::exception &ne) {
    std::vector<std::string> sv(handle_nested_exception(ne, level + 1));
    errors.insert(errors.end(), sv.begin(), sv.end());
  } catch (...) {}
  return errors;
}

////////////////////////////////////////////////////////////////////////////////
// Forward model interface
////////////////////////////////////////////////////////////////////////////////

/** Forward model executing the ARTS inversion_iterate_agenda. */
class AgendaWrapper final : public ForwardModel {
 public:
  /** Create inversion_iterate_agendaExecute wrapper.
   *
   * The wrapper borrows the workspace fit and Jacobian storage, and all physical
   * inputs, which must outlive it.
   *
   * \param[in] ws Pointer to the current ARTS workspace.
   * \param[in] measurement_space_dimension Dimension of the measurement space
   * \param[in] state_space_dimension Dimension of the state space
   * \param[in] arts_jacobian Reference to the jacobian WSV of the workspace.
   * \param[in] arts_y Reference to the arts y WSV.
   * \param[in] initial_state State described by arts_y and arts_jacobian, if they have matching sizes.
   * \param[in] inversion_iterate_agenda Pointer to the agenda.
   */
  AgendaWrapper(const Workspace *const   ws,
                Index                    measurement_space_dimension,
                Index                    state_space_dimension,
                ::Matrix                &arts_jacobian,
                ::Vector                &arts_y,
                const ::Vector          &initial_state,
                AtmField                *atm_field,
                AbsorptionBands         *abs_bands,
                ArrayOfSensor           *measurement_sensors,
                SurfaceField            *surf_field,
                SubsurfaceField         *subsurf_field,
                AtmSpectralField        *atm_spectral_field,
                SurfaceSpectralField    *surf_spectral_field,
                SubsurfaceSpectralField *subsurf_spectral_field,
                const JacobianTargets   *jac_targets,
                const Agenda            *inversion_iterate_agenda)
      : m(measurement_space_dimension),
        n(state_space_dimension),
        inversion_iterate_agenda_(inversion_iterate_agenda),
        jacs(jac_targets),
        atm(atm_field),
        absdata(abs_bands),
        sensor(measurement_sensors),
        surf(surf_field),
        subsurf(subsurf_field),
        atm_spectral(atm_spectral_field),
        surf_spectral(surf_spectral_field),
        subsurf_spectral(subsurf_spectral_field),
        jacobian_(arts_jacobian),
        ws_(ws),
        yi_(arts_y),
        measurement_state_(initial_state),
        jacobian_state_(initial_state),
        measurement_valid_(static_cast<Index>(arts_y.size()) == m),
        jacobian_valid_(measurement_valid_ && arts_jacobian.nrows() == m && arts_jacobian.ncols() == n) {}

  [[nodiscard]] Index measurement_size() const override { return m; }
  [[nodiscard]] Index state_size() const override { return n; }

  /** Return most recently simulated measurement vector. */
  [[nodiscard]] const ::Vector &get_measurement_vec() const { return yi_; }

  /** Simulated measurement and Jacobian at xi, reusing the most recent results where current. */
  [[nodiscard]] const ::Matrix &jacobian(const ::Vector &xi, ::Vector &yi) override {
    ensure_jacobian(xi);
    yi = yi_;
    return jacobian_;
  }

  /** Ensure that the Jacobian and physical model describe xi.
   * A value-only trial preserves the previous Jacobian, but may change the
   * atmosphere or other inouts. Restore those before returning a cached matrix.
   */
  void ensure_jacobian(const ::Vector &xi) {
    if (!jacobian_valid_ || !same_state(jacobian_state_, xi)) {
      execute(xi, true);
    } else if (!measurement_valid_ || !same_state(measurement_state_, xi)) {
      execute(xi, false);
    }
  }

  /** Evaluate the forward model, reusing only the most recent successful state.
   * Results from before a failed or rejected trial cannot restore physical
   * inouts; those require another agenda execution at the accepted state.
   */
  [[nodiscard]] ::Vector evaluate(const ::Vector &xi) override {
    ensure_measurement(xi);
    return yi_;
  }

  void ensure_measurement(const ::Vector &xi) {
    if (!measurement_valid_ || !same_state(measurement_state_, xi)) execute(xi, false);
  }

 private:
  static bool same_state(const ::Vector &cached, const ::Vector &state) {
    return cached.size() == state.size() && std::equal(cached.elem_begin(), cached.elem_end(), state.elem_begin());
  }

  void execute(const ::Vector &xi, bool with_jacobian) {
    // The agenda can partially modify its outputs before throwing. Invalidate
    // first, and publish a new state tag only after all output checks succeed.
    measurement_valid_ = false;
    if (with_jacobian) jacobian_valid_ = false;
    ::Matrix               dummy;
    ::Matrix              &jacobian = with_jacobian ? jacobian_ : dummy;
    const JacobianTargets  no_targets{};
    const JacobianTargets &derivative_targets = with_jacobian ? *jacs : no_targets;
    inversion_iterate_agendaExecute(*ws_,
                                    *atm,
                                    *absdata,
                                    *sensor,
                                    *surf,
                                    *subsurf,
                                    *atm_spectral,
                                    *surf_spectral,
                                    *subsurf_spectral,
                                    yi_,
                                    jacobian,
                                    *jacs,
                                    derivative_targets,
                                    xi,
                                    *inversion_iterate_agenda_);
    if (static_cast<Index>(yi_.size()) != m)
      arts::user_error("inversion_iterate_agenda must return {} measurements; got {}.", m, yi_.size());
    if (with_jacobian) {
      if (jacobian.nrows() != m || jacobian.ncols() != n)
        arts::user_error("inversion_iterate_agenda must return an {} by {} Jacobian.", m, n);
      jacobian_state_ = xi;
      jacobian_valid_ = true;
    }
    measurement_state_ = xi;
    measurement_valid_ = true;
  }

  const Index              m;
  const Index              n;
  const Agenda            *inversion_iterate_agenda_;
  const JacobianTargets   *jacs;
  AtmField                *atm;
  AbsorptionBands         *absdata;
  ArrayOfSensor           *sensor;
  SurfaceField            *surf;
  SubsurfaceField         *subsurf;
  AtmSpectralField        *atm_spectral;
  SurfaceSpectralField    *surf_spectral;
  SubsurfaceSpectralField *subsurf_spectral;
  // Borrow the workspace outputs rather than copying them into and out of the adapter.
  ::Matrix              &jacobian_;
  const Workspace *const ws_;
  ::Vector              &yi_;
  // O(n) state tags; the potentially much larger Jacobian stays in its original storage.
  ::Vector measurement_state_, jacobian_state_;
  bool     measurement_valid_, jacobian_valid_;
};

/** Reduce only solver coordinates; the physical agenda always sees full targets.
 * B expands states, C projects measurements. Both are validated at the boundary.
 */
class ReducedAgendaWrapper final : public ForwardModel {
 public:
  ReducedAgendaWrapper(AgendaWrapper       &forward,
                       const ::Vector      &prior,
                       const ::BlockMatrix &state_reduction,
                       const ::BlockMatrix &measurement_reduction,
                       const ::Matrix      &full_jacobian,
                       bool                 state_identity)
      : m(measurement_reduction.nrows()),
        n(state_reduction.ncols()),
        forward_(forward),
        prior_(prior),
        B_(state_reduction),
        C_(measurement_reduction),
        full_jacobian_(full_jacobian),
        state_identity_(state_identity),
        full_state_(prior),
        state_jacobian_(state_identity ? 0 : measurement_reduction.ncols(), state_identity ? 0 : n),
        jacobian_(m, n) {}

  [[nodiscard]] Index measurement_size() const override { return m; }
  [[nodiscard]] Index state_size() const override { return n; }

  const ::Vector &expand(const ::Vector &z) {
    if (state_identity_)
      full_state_ = z;
    else
      B_.multiply_left(full_state_, z);
    full_state_ += prior_;
    return full_state_;
  }

  [[nodiscard]] const ::Matrix &jacobian(const ::Vector &z, ::Vector &y) override {
    ensure_jacobian(z);
    y.resize(m);
    C_.multiply_left(y, forward_.get_measurement_vec());
    return jacobian_;
  }

  void ensure_jacobian(const ::Vector &z) {
    forward_.ensure_jacobian(expand(z));
    if (jacobian_state_.size() != z.size() ||
        !std::equal(jacobian_state_.begin(), jacobian_state_.end(), z.elem_begin())) {
      if (state_identity_)
        C_.multiply_left(jacobian_, full_jacobian_);
      else {
        B_.multiply_right(state_jacobian_, full_jacobian_);
        C_.multiply_left(jacobian_, state_jacobian_);
      }
      jacobian_state_ = z;
    }
  }

  [[nodiscard]] ::Vector evaluate(const ::Vector &z) override {
    forward_.ensure_measurement(expand(z));
    ::Vector y(m);
    C_.multiply_left(y, forward_.get_measurement_vec());
    return y;
  }

  [[nodiscard]] const ::Matrix &get_jacobian() const { return jacobian_; }

 private:
  const Index          m, n;
  AgendaWrapper       &forward_;
  const ::Vector      &prior_;
  const ::BlockMatrix &B_;
  const ::BlockMatrix &C_;
  const ::Matrix      &full_jacobian_;
  const bool           state_identity_;
  ::Vector             full_state_;
  ::Matrix             state_jacobian_, jacobian_;
  ::Vector             jacobian_state_;
};
}  // namespace oem

#endif  // _ARTS_OEM_H_
