#pragma once

/** Maximum a posteriori (optimal estimation) solver.
 *
 * Ported from invlib by Simon Pfreundschuh (MIT license, see
 * 3rdparty/invlib/LICENSE.txt) onto ARTS matrix and covariance types.
 * doc/arts/dev.oem.rst describes the algorithm contracts; the workspace
 * interface is in src/m_oem.cc and the agenda adapters in src/oem.h.
 */

#include <covariance_matrix.h>
#include <matpack.h>
#include <oem_settings.h>

#include <chrono>
#include <functional>
#include <limits>
#include <optional>
#include <utility>

namespace oem {

/** Forward model seen by the solver: m measurements of an n-element state. */
class ForwardModel {
 public:
  ForwardModel()                               = default;
  ForwardModel(const ForwardModel&)            = delete;
  ForwardModel& operator=(const ForwardModel&) = delete;
  virtual ~ForwardModel()                      = default;

  [[nodiscard]] virtual Index measurement_size() const = 0;
  [[nodiscard]] virtual Index state_size() const       = 0;

  /** Simulated measurement at state x. */
  [[nodiscard]] virtual Vector evaluate(const Vector& x) = 0;

  /** Simulated measurement y and m-by-n Jacobian at state x.
   *
   * The returned matrix belongs to the model and stays valid until its next call.
   */
  [[nodiscard]] virtual const Matrix& jacobian(const Vector& x, Vector& y) = 0;
};

/** Cost function minimized by the Levenberg-Marquardt optimizer. */
class Objective {
 public:
  virtual ~Objective() = default;

  /** Cost at x. A robust call returns the largest finite value instead of throwing. */
  [[nodiscard]] virtual Numeric cost(const Vector& x, bool robust) = 0;

  /** Ratio of the reported cost to the quadratic model of the normal equations. */
  [[nodiscard]] virtual Numeric model_cost_scale() const { return 1.0; }
};

enum class CGStopReason : bool { Converged, IterationLimit };

/** Conjugate gradient solver for a matrix-free symmetric positive-definite operator. */
class ConjugateGradient {
 public:
  using Operator = std::function<Vector(const Vector&)>;

  /** Stops at relative residual |r|/|b| below tolerance; max_iterations zero selects max(1000, 2 d). */
  ConjugateGradient(Numeric tolerance, Index max_iterations = 0);

  /** Solve A x = b, starting from zero. An exhausted budget returns the current iterate. */
  [[nodiscard]] Vector solve(const Operator& A, const Vector& b);

  [[nodiscard]] CGStopReason stop_reason() const { return stop; }

  /** Called on budget exhaustion, before returning the current iterate. */
  std::function<void()> iteration_limit_warning;

 private:
  Numeric      tolerance;
  Index        max_iterations;
  CGStopReason stop = CGStopReason::Converged;
};

/** How the linear system of each optimizer step is solved. */
struct LinearSolverSettings {
  bool    conjugate_gradient = false;
  Numeric cg_tolerance       = 1e-10;
  Index   cg_max_iterations  = 0;

  /** Called once for each CG solve that exhausts its budget. */
  std::function<void()> cg_iteration_limit_warning{};

  /** Empty, or n scales s: CG iterates on diag(s) H diag(s). The direct solver ignores them. */
  Vector state_scales{};

  /** Empty, or m scales d: measurement-space systems are solved as diag(1/d) M diag(1/d). */
  Vector measurement_scales{};
};

/** Linear system of one optimizer step: symmetric positive-definite H and optional damping D. */
class StepSystem {
 public:
  virtual ~StepSystem() = default;

  /** H v, without damping. */
  [[nodiscard]] virtual Vector apply(const Vector& v) const = 0;

  /** Solution x of (H + lambda D) x = b. */
  [[nodiscard]] virtual Vector solve(const Vector& b, Numeric lambda) = 0;

  /** Whether the last solve met its convergence criterion; iterative solves can be truncated. */
  [[nodiscard]] virtual bool solved() const = 0;
};

/** H v = Sa^-1 v + K^T Se^-1 K v, the state-space normal-equation matrix applied without forming it. */
[[nodiscard]] Vector normal_equations_apply(const Matrix&           K,
                                            const CovarianceMatrix& Se,
                                            const CovarianceMatrix& Sa,
                                            const Vector&           v);

/** Lower triangle of H = K^T Se^-1 K + Sa^-1; the strict upper triangle is unspecified.
 *
 * Sa must be prepared with explicit precision. A diagonal Se uses a symmetric rank-k update.
 */
[[nodiscard]] Matrix normal_equations_matrix(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa);

/** Gain G = (K^T Se^-1 K + Sa^-1)^-1 K^T Se^-1, by one Cholesky solve.
 *
 * precision_factor may supply cholesky_inplace(normal_equations_matrix(K, Se, Sa)) for this K.
 */
[[nodiscard]] Matrix state_gain(const Matrix&           K,
                                const CovarianceMatrix& Se,
                                const CovarianceMatrix& Sa,
                                const Matrix*           precision_factor = nullptr);

/** Gain G = Sa K^T (K Sa K^T + Se)^-1, equal to state_gain but cheaper when m < n. */
[[nodiscard]] Matrix measurement_gain(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa);

/** Whether measurement_gain needs fewer operations than state_gain for an m-by-n Jacobian.
 *
 * Compares the leading dense operation counts: 3 n^2 m + n^3 / 3 for state_gain, or
 * 2 n^2 m with a reused precision factor, against 4 m^2 n + m^3 / 3 for measurement_gain.
 */
[[nodiscard]] bool measurement_gain_is_cheaper(Index m, Index n, bool reused_factor);

/** The gain by whichever of measurement_gain and state_gain needs fewer operations.
 *
 * Sa must be prepared with explicit precision unless
 * measurement_gain_is_cheaper(m, n, precision_factor != nullptr) holds.
 */
[[nodiscard]] Matrix gain(const Matrix&           K,
                          const CovarianceMatrix& Se,
                          const CovarianceMatrix& Sa,
                          const Matrix*           precision_factor = nullptr);

/** State-space normal equations H = K^T Se^-1 K + Sa^-1 with damping D (Rodgers 5.8). */
class StateSystem final : public StepSystem {
 public:
  /** All references must outlive the system. damping may be null if lambda stays zero. */
  StateSystem(const Matrix&               K,
              const CovarianceMatrix&     Se,
              const CovarianceMatrix&     Sa,
              const CovarianceMatrix*     damping,
              const LinearSolverSettings& settings);

  [[nodiscard]] Vector apply(const Vector& v) const override;
  [[nodiscard]] Vector solve(const Vector& b, Numeric lambda) override;
  [[nodiscard]] bool   solved() const override { return converged; }

  /** Cholesky factor of the undamped H, if a direct solve formed one; leaves none behind. */
  [[nodiscard]] std::optional<Matrix> take_precision_factor() { return std::exchange(precision_factor, std::nullopt); }

 private:
  const Matrix&               K;
  const CovarianceMatrix&     Se;
  const CovarianceMatrix&     Sa;
  const CovarianceMatrix*     damping;
  const LinearSolverSettings& settings;
  // Dense H, D and the undamped factor are formed on the first direct solve that needs
  // them and reused by later trials of a step.
  std::optional<Matrix> dense_hessian, dense_damping, precision_factor;
  bool                  converged = true;
};

/** Measurement-space system M = K Sa K^T + Se of the m-form (Rodgers 5.10); never damped. */
class MeasurementSystem final : public StepSystem {
 public:
  /** All references must outlive the system. */
  MeasurementSystem(const Matrix&               K,
                    const CovarianceMatrix&     Se,
                    const CovarianceMatrix&     Sa,
                    const LinearSolverSettings& settings);

  [[nodiscard]] Vector apply(const Vector& v) const override;
  [[nodiscard]] Vector solve(const Vector& b, Numeric lambda) override;
  [[nodiscard]] bool   solved() const override { return converged; }

  /** Sa K^T u, mapping a measurement-space solution to the state space. */
  [[nodiscard]] Vector to_state(const Vector& u) const;

 private:
  const Matrix&               K;
  const CovarianceMatrix&     Se;
  const CovarianceMatrix&     Sa;
  const LinearSolverSettings& settings;
  // Sa K^T, formed by the direct solve and reused by to_state.
  std::optional<Matrix> covariance_jacobian;
  bool                  converged = true;
};

/** Iterative minimizer driven by the MAP loop. */
class Optimizer {
 public:
  virtual ~Optimizer() = default;

  /** Proposed state change at x, given gradient g of half the cost and step system B. */
  [[nodiscard]] virtual Vector step(const Vector& x, const Vector& g, StepSystem& B, Objective& J) = 0;

  /** Whether the last step may be applied. */
  [[nodiscard]] virtual bool step_accepted() const { return true; }

  /** Whether the optimizer itself ends the iteration. */
  [[nodiscard]] virtual bool stop_iteration() const = 0;

  /** Whether an optimizer stop is a successful termination. */
  [[nodiscard]] virtual bool converged() const { return false; }

  /** Threshold for the convergence criterion; compared strictly. */
  [[nodiscard]] virtual Numeric tolerance() const = 0;

  [[nodiscard]] virtual Index maximum_iterations() const = 0;

  [[nodiscard]] virtual const char* name() const = 0;

  /** Current damping, if the optimizer is damped. */
  [[nodiscard]] virtual std::optional<Numeric> damping() const { return std::nullopt; }
};

/** Undamped Gauss-Newton steps. A truncated linear solve is rejected and stops the iteration. */
class GaussNewton final : public Optimizer {
 public:
  GaussNewton(Numeric tolerance, Index maximum_iterations);

  [[nodiscard]] Vector step(const Vector& x, const Vector& g, StepSystem& B, Objective& J) override;

  [[nodiscard]] bool        step_accepted() const override { return accepted; }
  [[nodiscard]] bool        stop_iteration() const override { return not accepted; }
  [[nodiscard]] Numeric     tolerance() const override { return tol; }
  [[nodiscard]] Index       maximum_iterations() const override { return max_iter; }
  [[nodiscard]] const char* name() const override { return "Gauss-Newton"; }

 private:
  Numeric tol;
  Index   max_iter;
  bool    accepted = true;
};

enum class LMStopReason : char {
  None,
  Stationary,
  DampingLimit,
  TrialLimit,
  DampingStalled,
  LinearSolverFailure,
  LinearSolverLimit,
  NumericalFailure
};

/** Levenberg-Marquardt damping with explicit stop reasons; see dev.oem.rst for the acceptance rules. */
class LevenbergMarquardt final : public Optimizer {
 public:
  /** Takes the damping controls from settings; maximum_trials must be positive. */
  LevenbergMarquardt(const LevenbergMarquardtSettings& settings, Numeric tolerance, Index maximum_iterations);

  [[nodiscard]] Vector step(const Vector& x, const Vector& g, StepSystem& B, Objective& J) override;

  [[nodiscard]] bool stop_iteration() const override { return stop != LMStopReason::None; }
  [[nodiscard]] bool converged() const override { return stop == LMStopReason::Stationary; }
  /** Zero while the damping exceeds the convergence damping limit, so no state change can converge. */
  [[nodiscard]] Numeric                tolerance() const override;
  [[nodiscard]] Index                  maximum_iterations() const override { return max_iter; }
  [[nodiscard]] const char*            name() const override { return "Levenberg-Marquardt"; }
  [[nodiscard]] std::optional<Numeric> damping() const override { return lambda; }

  [[nodiscard]] LMStopReason stop_reason() const { return stop; }

 private:
  Numeric      tol, lambda, lambda_maximum, lambda_increase, lambda_decrease, lambda_threshold, lambda_constraint;
  Index        max_iter, maximum_trials;
  Numeric      current_cost = 0.0;
  Index        step_count   = 0;
  LMStopReason stop         = LMStopReason::None;
};

enum class Formulation : char { State, Measurement };

/** Console output and damping history of one MAP computation. */
struct LogSettings {
  /** Zero is silent; one or more prints the iteration table. */
  Index verbosity = 0;
  /** Receives the damping of each logged iteration, if non-null and the optimizer is damped. */
  Vector* damping_history = nullptr;
  /** A linear retrieval finishing without convergence is reported as finished. */
  bool linear = false;
};

/** Maximum a posteriori estimator for Gaussian prior and measurement errors.
 *
 * The state formulation uses convergence criterion Rodgers 5.31, the measurement formulation 5.30.
 */
class MAP final : public Objective {
 public:
  /** All references must outlive the estimator. */
  MAP(ForwardModel& model, const Vector& xa, const CovarianceMatrix& Sa, const CovarianceMatrix& Se);

  /** Full cost (y - F(x))^T Se^-1 (y - F(x)) + (x - xa)^T Sa^-1 (x - xa) for the measurement of compute(). */
  [[nodiscard]] Numeric cost(const Vector& x, bool robust) override;

  /** The normal equations use the gradient and Hessian of half the reported cost. */
  [[nodiscard]] Numeric model_cost_scale() const override { return 2.0; }

  /** Iterate from x (the prior if x is empty) towards the estimate for measurement y.
   *
   * damping is the LM damping matrix in inverse (precision) form; it may be null for Gauss-Newton.
   * Returns whether the iteration converged. Costs and iterations describe the last accepted state.
   */
  bool compute(Vector&                     x,
               const Vector&               y,
               Optimizer&                  optimizer,
               Formulation                 formulation,
               const LinearSolverSettings& solver,
               const CovarianceMatrix*     damping,
               const LogSettings&          log);

  /** NaN until the initial Jacobian has been evaluated. */
  Numeric cost_total = std::numeric_limits<Numeric>::quiet_NaN();
  Numeric cost_x     = std::numeric_limits<Numeric>::quiet_NaN();
  Numeric cost_y     = std::numeric_limits<Numeric>::quiet_NaN();
  Index   iterations = 0;

  /** Cholesky factor of K^T Se^-1 K + Sa^-1 from the last state-space step, if its direct solve
   * formed one. It describes that step's Jacobian, which a linear retrieval keeps.
   */
  std::optional<Matrix> precision_factor;

 private:
  [[nodiscard]] Vector        evaluate(const Vector& x);
  [[nodiscard]] const Matrix& jacobian(const Vector& x, Vector& y);
  [[nodiscard]] Numeric       state_cost(const Vector& x) const;
  [[nodiscard]] Numeric       measurement_cost(const Vector& y, const Vector& yi) const;

  ForwardModel&           model;
  const Vector&           xa;
  const CovarianceMatrix& Sa;
  const CovarianceMatrix& Se;
  const Vector*           measurement = nullptr;

  std::chrono::duration<double> evaluate_time{}, jacobian_time{};
};
}  // namespace oem
