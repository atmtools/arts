#include "oem_solver.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <exception>
#include <format>
#include <print>
#include <stdexcept>
#include <string>

namespace oem {
namespace {
using Clock = std::chrono::steady_clock;

/** S^-1 v for a covariance S. */
Vector covariance_solve(const CovarianceMatrix& S, const Vector& v) {
  Vector w(v.size());
  mult_inv(w.view_as(w.size(), 1), S, v.view_as(v.size(), 1));
  return w;
}

/** S v for a covariance S. */
Vector covariance_multiply(const CovarianceMatrix& S, const Vector& v) {
  Vector w(S.nrows());
  mult(w, S, v);
  return w;
}

/** A v for a dense or strided matrix A. */
Vector matrix_multiply(const StridedConstMatrixView& A, const Vector& v) {
  Vector w(A.nrows());
  mult(w, A, v);
  return w;
}

bool finite(const Vector& v) {
  return std::ranges::all_of(v, [](Numeric value) { return std::isfinite(value); });
}

ConjugateGradient make_cg(const LinearSolverSettings& settings) {
  ConjugateGradient cg(settings.cg_tolerance, settings.cg_max_iterations);
  cg.iteration_limit_warning = settings.cg_iteration_limit_warning;
  return cg;
}

/** An optimizer's explicit stop outcome takes precedence over a small criterion; rejected trials return zero. */
bool optimizer_converged(const Optimizer& M, Numeric criterion) {
  if (M.stop_iteration()) return M.converged();
  return std::isfinite(criterion) and criterion < M.tolerance();
}

/** Iteration table on standard output, and the damping history independent of verbosity.
 *
 * The table is 80 characters wide; numbers use six significant digits.
 */
class Log {
 public:
  Log(const LogSettings& settings_, const Optimizer& optimizer_, Formulation formulation, Size measurements)
      : settings(settings_), optimizer(optimizer_), scaling(1.0 / static_cast<Numeric>(measurements)) {
    if (settings.verbosity < 1) return;
    std::println(
        "\n{:^80}\n"
        "Formulation: {}\n"
        "Method:      {}\n\n"
        "{:>5}{:>15}{:>15}{:>15}{:>15}{:>15}\n"
        "{:-<80}",
        "MAP Computation",
        formulation == Formulation::State ? "Standard" : "M-Form",
        optimizer.name(),
        "Step",
        "Total Cost",
        "x-Cost",
        "y-Cost",
        "Conv. Crit.",
        optimizer.damping() ? "Gamma Factor" : "",
        "");
  }

  Log(const Log&)            = delete;
  Log& operator=(const Log&) = delete;

  ~Log() try {
    if (settings.verbosity >= 1 and not finalized)
      std::println("{:-<80}\n\nError during OEM computation.\n\n{:^80}\n", "", "----");
  } catch (...) {
    // A failed console write must not terminate the program while an exception unwinds.
  }

  void step(Index iteration, Numeric cost, Numeric cost_x, Numeric cost_y, Numeric criterion) {
    const auto damping = optimizer.damping();
    // The history is an output of OEM, independent of console verbosity.
    if (damping and settings.damping_history and iteration < static_cast<Index>(settings.damping_history->size()))
      (*settings.damping_history)[iteration] = *damping;
    if (settings.verbosity < 1) return;

    std::println("{:>5}{:>15.6g}{:>15.6g}{:>15.6g}{:>15}{}",
                 iteration,
                 scaling * cost,
                 scaling * cost_x,
                 scaling * cost_y,
                 std::isnan(criterion) ? std::string{} : std::format("{:.6g}", criterion),
                 damping ? std::format("{:>15.6f}", *damping) : std::string{});
  }

  void finalize(bool converged, Index iterations, Numeric cost) {
    if (settings.verbosity >= 1) {
      std::println(
          "{:-<80}\n\n"
          "Total number of steps:            {}\n"
          "Final scaled cost function value: {:.6g}\n"
          "{}",
          "",
          iterations,
          cost * scaling,
          converged         ? "OEM computation converged."
          : settings.linear ? "Linear OEM computation finished."
                            : "OEM computation DID NOT converge!");
    }
    finalized = true;
  }

  void time(double total, double evaluate, double jacobian) const {
    if (settings.verbosity < 1) return;
    std::println(
        "\nElapsed Time for Retrieval:                       {:.6g}\n"
        "Time in inversion_iterate Agenda (No Jacobian):   {:.6g}\n"
        "Time in inversion_iterate Agenda (With Jacobian): {:.6g}\n\n"
        "{:^80}\n",
        total,
        evaluate,
        jacobian,
        "----");
  }

 private:
  const LogSettings& settings;
  const Optimizer&   optimizer;
  Numeric            scaling;
  bool               finalized = false;
};
}  // namespace

////////////////////////////////////////////////////////////////////////////////
// Conjugate gradient
////////////////////////////////////////////////////////////////////////////////

ConjugateGradient::ConjugateGradient(Numeric tolerance_, Index max_iterations_)
    : tolerance(tolerance_), max_iterations(max_iterations_) {
  assert(std::isfinite(tolerance) and tolerance > 0.0);
  assert(max_iterations >= 0);
}

Vector ConjugateGradient::solve(const Operator& A, const Vector& b) {
  stop               = CGStopReason::Converged;
  const Index budget = max_iterations == 0 ? std::max<Index>(1000, 2 * static_cast<Index>(b.size())) : max_iterations;

  const Numeric vnorm = hypot(b);
  assert(std::isfinite(vnorm) && "right-hand side norm");
  Vector x(b.size(), 0.0);
  Vector r       = A(x);
  r             -= b;
  Vector p       = r;
  p             *= -1.0;
  Numeric rnorm  = hypot(r);
  assert(std::isfinite(rnorm) && "residual norm");

  const auto converged = [&] { return rnorm == 0.0 or (vnorm > 0.0 and rnorm / vnorm < tolerance); };

  // The safety limit belongs to the solver. An exact solution also stops
  // before a subsequent iteration could divide zero by zero.
  Vector step(b.size());
  Index  i = 0;
  while (rnorm != 0.0 and not converged()) {
    if (i >= budget) {
      stop = CGStopReason::IterationLimit;
      if (iteration_limit_warning) iteration_limit_warning();
      break;
    }
    const Numeric rr = dot(r, r);
    assert(std::isfinite(rr) && rr > 0.0 && "squared residual norm");
    Vector        ap        = A(p);
    const Numeric curvature = dot(p, ap);
    if (not std::isfinite(curvature) or curvature <= 0.0) {
      throw std::runtime_error(std::format(
          "Conjugate gradient numerical breakdown at iteration {}: p^T A p must be finite and positive, got {}.",
          i,
          curvature));
    }
    const Numeric alpha = rr / curvature;
    assert(std::isfinite(alpha) && alpha > 0.0 && "step length");

    // x += alpha p and r += alpha A p in place; p is updated last since x needs it.
    step   = p;
    step  *= alpha;
    x     += step;
    ap    *= alpha;
    r     += ap;
    rnorm  = hypot(r);
    assert(std::isfinite(rnorm) && "residual norm");
    const Numeric beta = dot(r, r) / rr;
    assert(std::isfinite(beta) && "direction coefficient");
    p *= beta;
    p -= r;
    ++i;
  }
  return x;
}

////////////////////////////////////////////////////////////////////////////////
// Step systems
////////////////////////////////////////////////////////////////////////////////

Vector normal_equations_apply(const Matrix&           K,
                              const CovarianceMatrix& Se,
                              const CovarianceMatrix& Sa,
                              const Vector&           v) {
  Vector w  = covariance_solve(Sa, v);
  w        += matrix_multiply(transpose(K), covariance_solve(Se, matrix_multiply(K, v)));
  return w;
}

Matrix normal_equations_matrix(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa) {
  const Index m = K.nrows(), n = K.ncols();
  Matrix      H(n, n, 0.0);
  // Supplied inverse blocks are applied as given, so only a covariance without them takes the update.
  const auto variances = Se.get_inverse_blocks().empty() ? Se.diagonal_if_diagonal() : std::nullopt;
  if (variances) {
    // K^T Se^-1 K = W^T W with W = Se^-1/2 K needs only one triangle.
    Matrix W = K;
    for (Index i = 0; i < m; ++i) W[i] *= 1.0 / std::sqrt((*variances)[i]);
    gram_lower(H, W);
  } else {
    Matrix weighted(m, n);
    mult_inv(weighted, Se, K);
    mult(H, transpose(K), weighted);
  }
  add_inv(H, Sa);
  return H;
}

Matrix state_gain(const Matrix&           K,
                  const CovarianceMatrix& Se,
                  const CovarianceMatrix& Sa,
                  const Matrix*           precision_factor) {
  const Index m = K.nrows(), n = K.ncols();

  // The columns of K^T Se^-1 are the right-hand sides; the solve overwrites it with G.
  Matrix G(n, m);
  mult_inv(G, transpose(K), Se);
  if (precision_factor) {
    cholesky_solve_columns_inplace(G, *precision_factor);
  } else {
    Matrix factor = normal_equations_matrix(K, Se, Sa);
    cholesky_inplace(factor);
    cholesky_solve_columns_inplace(G, factor);
  }
  return G;
}

bool measurement_gain_is_cheaper(Index m, Index n, bool reused_factor) {
  const auto    M = static_cast<Numeric>(m), N = static_cast<Numeric>(n);
  const Numeric state       = reused_factor ? 2 * N * N * M : 3 * N * N * M + N * N * N / 3;
  const Numeric measurement = 4 * M * M * N + M * M * M / 3;
  return measurement < state;
}

Matrix gain(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa, const Matrix* precision_factor) {
  return measurement_gain_is_cheaper(K.nrows(), K.ncols(), precision_factor != nullptr)
             ? measurement_gain(K, Se, Sa)
             : state_gain(K, Se, Sa, precision_factor);
}

Matrix measurement_gain(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa) {
  const Index m = K.nrows(), n = K.ncols();

  // Each row of Sa K^T times M^-1 is a row of G, so the solve overwrites Sa K^T with G.
  Matrix G(n, m);
  mult(G, Sa, transpose(K));
  Matrix M(m, m, 0.0);
  StridedMatrixView{M} += Se;
  mult(M, K, G, 1.0, 1.0);
  cholesky_inplace(M);
  cholesky_solve_rows_inplace(G, M);
  return G;
}

StateSystem::StateSystem(const Matrix&               K_,
                         const CovarianceMatrix&     Se_,
                         const CovarianceMatrix&     Sa_,
                         const CovarianceMatrix*     damping_,
                         const LinearSolverSettings& settings_)
    : K(K_), Se(Se_), Sa(Sa_), damping(damping_), settings(settings_) {}

Vector StateSystem::apply(const Vector& v) const { return normal_equations_apply(K, Se, Sa, v); }

Vector StateSystem::solve(const Vector& b, Numeric lambda) {
  if (lambda != 0.0 and not damping) throw std::logic_error("A damped state-space solve requires a damping matrix.");

  if (settings.conjugate_gradient) {
    // (H + lambda D) v; D is held in inverse form, so mult_inv applies D itself.
    const auto damped = [&](const Vector& v) {
      Vector w = apply(v);
      if (lambda != 0.0) {
        Vector dv  = covariance_solve(*damping, v);
        dv        *= lambda;
        w         += dv;
      }
      return w;
    };

    auto   cg = make_cg(settings);
    Vector x;
    if (settings.state_scales.empty()) {
      x = cg.solve(damped, b);
    } else {
      // CG iterates on diag(s) (H + lambda D) diag(s) with right-hand side diag(s) b.
      const Vector& s    = settings.state_scales;
      Vector        rhs  = b;
      rhs               *= s;
      x                  = cg.solve(
          [&](const Vector& p) {
            Vector q  = p;
            q        *= s;
            Vector w  = damped(q);
            w        *= s;
            return w;
          },
          rhs);
      x *= s;
    }
    converged = cg.stop_reason() == CGStopReason::Converged;
    return x;
  }

  converged = true;
  if (std::ranges::all_of(b, [](Numeric value) { return value == 0.0; })) return b;

  // H and H + lambda D are symmetric positive definite: Cholesky factors use the lower triangle.
  if (not dense_hessian) dense_hessian = normal_equations_matrix(K, Se, Sa);
  Vector x = b;
  if (lambda == 0.0) {
    if (not precision_factor) {
      precision_factor = *dense_hessian;
      cholesky_inplace(*precision_factor);
    }
    cholesky_solve_inplace(x, *precision_factor);
    return x;
  }
  if (not dense_damping) dense_damping = damping->get_inverse();
  Matrix A  = *dense_damping;
  A        *= lambda;
  A        += *dense_hessian;
  cholesky_inplace(A);
  cholesky_solve_inplace(x, A);
  return x;
}

MeasurementSystem::MeasurementSystem(const Matrix&               K_,
                                     const CovarianceMatrix&     Se_,
                                     const CovarianceMatrix&     Sa_,
                                     const LinearSolverSettings& settings_)
    : K(K_), Se(Se_), Sa(Sa_), settings(settings_) {}

Vector MeasurementSystem::apply(const Vector& v) const {
  Vector w  = matrix_multiply(K, covariance_multiply(Sa, matrix_multiply(transpose(K), v)));
  w        += covariance_multiply(Se, v);
  return w;
}

Vector MeasurementSystem::solve(const Vector& b, Numeric lambda) {
  if (lambda != 0.0) throw std::logic_error("Measurement-space systems are not damped.");
  const Vector& d = settings.measurement_scales;

  if (settings.conjugate_gradient) {
    auto   cg = make_cg(settings);
    Vector x;
    if (d.empty()) {
      x = cg.solve([this](const Vector& v) { return apply(v); }, b);
    } else {
      // CG iterates on diag(1/d) M diag(1/d) with right-hand side diag(1/d) b.
      Vector rhs  = b;
      rhs        /= d;
      x           = cg.solve(
          [&](const Vector& v) {
            Vector u  = v;
            u        /= d;
            Vector w  = apply(u);
            w        /= d;
            return w;
          },
          rhs);
      x /= d;
    }
    converged = cg.stop_reason() == CGStopReason::Converged;
    return x;
  }

  // Materialize Sa K^T once; it is reused by to_state. One GEMM adds K Sa K^T to Se.
  converged = true;
  if (not covariance_jacobian) {
    covariance_jacobian.emplace(K.ncols(), K.nrows());
    mult(*covariance_jacobian, Sa, transpose(K));
  }
  const Index m = K.nrows();
  Matrix      A(m, m, 0.0);
  StridedMatrixView{A} += Se;
  mult(A, K, *covariance_jacobian, 1.0, 1.0);

  // M is symmetric positive definite, and so is its symmetric scaling.
  Vector x = b;
  if (not d.empty()) {
    x /= d;
    for (Index i = 0; i < m; ++i)
      for (Index j = 0; j <= i; ++j) A[i, j] = (A[i, j] / d[i]) / d[j];
  }
  cholesky_inplace(A);
  cholesky_solve_inplace(x, A);
  if (not d.empty()) x /= d;
  return x;
}

Vector MeasurementSystem::to_state(const Vector& u) const {
  if (covariance_jacobian) return matrix_multiply(*covariance_jacobian, u);
  return covariance_multiply(Sa, matrix_multiply(transpose(K), u));
}

////////////////////////////////////////////////////////////////////////////////
// Optimizers
////////////////////////////////////////////////////////////////////////////////

GaussNewton::GaussNewton(Numeric tolerance_, Index maximum_iterations_)
    : tol(tolerance_), max_iter(maximum_iterations_) {}

Vector GaussNewton::step(const Vector&, const Vector& g, StepSystem& B, Objective&) try {
  Vector dx  = B.solve(g, 0.0);
  dx        *= -1.0;
  accepted   = B.solved();
  // Callers must check step_accepted() before applying a capped solve.
  if (not accepted) dx *= 0.0;
  return dx;
} catch (...) { std::throw_with_nested(std::runtime_error("Linear System Solution Error in Gauss-Newton Method.")); }

LevenbergMarquardt::LevenbergMarquardt(const LevenbergMarquardtSettings& settings,
                                       Numeric                           tolerance_,
                                       Index                             maximum_iterations_)
    : tol(tolerance_),
      lambda(settings.initial_damping),
      lambda_maximum(settings.maximum_damping),
      lambda_increase(settings.increase_factor),
      lambda_decrease(settings.decrease_factor),
      lambda_threshold(settings.damping_threshold),
      lambda_constraint(settings.convergence_damping_limit),
      max_iter(maximum_iterations_),
      maximum_trials(settings.maximum_trials) {
  if (maximum_trials <= 0) throw std::invalid_argument("Levenberg-Marquardt maximum trials must be positive.");
}

Numeric LevenbergMarquardt::tolerance() const {
  // The caller uses a strict comparison. Even a rounded zero state
  // change must not pass while the damping constraint is unsatisfied.
  return lambda > lambda_constraint ? 0.0 : tol;
}

Vector LevenbergMarquardt::step(const Vector& x, const Vector& g, StepSystem& B, Objective& J) {
  if (stop_iteration()) throw std::logic_error("Levenberg-Marquardt step requested after termination.");
  if (step_count == 0) current_cost = J.cost(x, false);
  if (not std::isfinite(current_cost)) {
    stop = LMStopReason::NumericalFailure;
    throw std::runtime_error("Levenberg-Marquardt current cost is not finite.");
  }

  const Numeric cost_scale = J.model_cost_scale();
  if (not finite(x) or not finite(g)) {
    stop = LMStopReason::NumericalFailure;
    throw std::runtime_error("Levenberg-Marquardt state or gradient is not finite.");
  }

  Vector zero(x.size(), 0.0);
  if (std::ranges::all_of(g, [](Numeric value) { return value == 0.0; })) {
    lambda = 0.0;
    stop   = LMStopReason::Stationary;
    ++step_count;
    return zero;
  }

  Index      trials                 = 0;
  bool       linear_solve_converged = true;
  const auto solve                  = [&](Numeric damping_value) -> Vector {
    if (trials == maximum_trials) {
      stop = LMStopReason::TrialLimit;
      throw std::runtime_error(
          std::format("Levenberg-Marquardt trial limit reached after {} solves in one step.", trials));
    }
    ++trials;
    Vector result;
    try {
      result                  = B.solve(g, damping_value);
      result                 *= -1.0;
      linear_solve_converged  = B.solved();
    } catch (...) {
      stop = LMStopReason::LinearSolverFailure;
      std::throw_with_nested(std::runtime_error("Linear System Solution Error in Levenberg-Marquardt Method."));
    }
    if (not finite(result)) {
      stop = LMStopReason::NumericalFailure;
      throw std::runtime_error("Levenberg-Marquardt linear solution is not finite.");
    }
    return result;
  };
  const auto predicted_reduction = [&](const Vector& step) {
    return cost_scale * (-dot(g, step) - 0.5 * dot(step, B.apply(step)));
  };
  const auto roundoff = [](Numeric old_cost, Numeric new_cost) {
    return (32.0 * std::numeric_limits<Numeric>::epsilon()) * std::max(std::abs(old_cost), std::abs(new_cost));
  };
  bool       first_step           = true;
  bool       stationarity_checked = false;
  const auto increase_damping     = [&] {
    // Keep lambda physical: maximum+1 is not representable at large maxima.
    if (lambda >= lambda_maximum) {
      stop = linear_solve_converged ? LMStopReason::DampingLimit : LMStopReason::LinearSolverLimit;
      ++step_count;
      return false;
    }
    const Numeric previous_lambda = lambda;
    if (lambda < lambda_threshold) {
      lambda = lambda_threshold;
    } else if (lambda >= lambda_maximum / lambda_increase) {
      lambda = lambda_maximum;
    } else {
      lambda *= lambda_increase;
    }
    if (not std::isfinite(lambda) or lambda <= previous_lambda) {
      stop = LMStopReason::DampingStalled;
      throw std::runtime_error(
          "Levenberg-Marquardt damping did not increase to a finite value "
          "after a rejected trial; check the damping threshold and increase factor.");
    }
    first_step = false;
    return true;
  };

  while (true) {
    Vector dx = solve(lambda);
    if (not linear_solve_converged) {
      // A smaller residual is not a solved normal equation. Retry with
      // stronger damping without evaluating or applying the partial step.
      if (not increase_damping()) return zero;
      continue;
    }
    Vector xnew  = x;
    xnew        += dx;
    const Numeric new_cost =
        finite(xnew) ? J.cost(xnew, lambda < lambda_maximum) : std::numeric_limits<Numeric>::infinity();
    const Numeric predicted = predicted_reduction(dx);
    const Numeric actual    = current_cost - new_cost;
    const Numeric noise     = roundoff(current_cost, new_cost);

    // Do this BEFORE forming a ratio: a rounded zero (or a tiny random
    // decrease) divided by a vanishing prediction cannot prove progress.
    const bool ambiguous = std::isfinite(new_cost) and std::isfinite(predicted) and
                           (std::abs(predicted) <= noise or std::abs(actual) <= noise);
    if (ambiguous and not stationarity_checked) {
      stationarity_checked = true;
      // A strongly damped step can be tiny far from the solution. Only
      // the undamped normal equations measure remaining state error.
      const Vector  gn            = lambda == 0.0 ? dx : solve(0.0);
      const Numeric decrement     = -dot(g, gn);
      const Numeric gn_prediction = predicted_reduction(gn);
      if (linear_solve_converged and std::isfinite(decrement) and decrement >= 0.0 and
          decrement / static_cast<Numeric>(x.size()) < tol and std::isfinite(gn_prediction) and gn_prediction >= 0.0 and
          gn_prediction <= roundoff(current_cost, current_cost)) {
        Vector candidate  = x;
        candidate        += gn;
        const Numeric candidate_cost =
            lambda == 0.0 ? new_cost
                          : (finite(candidate) ? J.cost(candidate, true) : std::numeric_limits<Numeric>::infinity());
        if (std::isfinite(candidate_cost) and
            std::abs(candidate_cost - current_cost) <= roundoff(current_cost, candidate_cost)) {
          current_cost = candidate_cost;
          lambda       = 0.0;
          stop         = LMStopReason::Stationary;
          ++step_count;
          return gn;
        }
      }
    }

    // Require resolved, finite descent. In particular, NaN must never
    // escape the retry loop as an implicitly accepted trial.
    if (not ambiguous and std::isfinite(new_cost) and std::isfinite(predicted) and std::isfinite(actual) and
        predicted > 0.0 and actual > 0.0) {
      const Numeric ratio = actual / predicted;
      if (std::isfinite(ratio) and ratio >= 0.5) {
        if (ratio > 0.75 and first_step) {
          const Numeric decreased = lambda / lambda_decrease;
          lambda                  = decreased >= lambda_threshold ? decreased : 0.0;
        }
        current_cost = new_cost;
        ++step_count;
        return dx;
      }
    }

    // A failed trial is never applied, regardless of the reduction sign.
    if (not increase_damping()) return zero;
  }
}

////////////////////////////////////////////////////////////////////////////////
// MAP
////////////////////////////////////////////////////////////////////////////////

MAP::MAP(ForwardModel& model_, const Vector& xa_, const CovarianceMatrix& Sa_, const CovarianceMatrix& Se_)
    : model(model_), xa(xa_), Sa(Sa_), Se(Se_) {}

Vector MAP::evaluate(const Vector& x) try {
  const auto start  = Clock::now();
  Vector     y      = model.evaluate(x);
  evaluate_time    += Clock::now() - start;
  return y;
} catch (...) { std::throw_with_nested(std::runtime_error("Forward Model Evaluation Error")); }

const Matrix& MAP::jacobian(const Vector& x, Vector& y) try {
  const auto    start  = Clock::now();
  const Matrix& K      = model.jacobian(x, y);
  jacobian_time       += Clock::now() - start;
  return K;
} catch (...) { std::throw_with_nested(std::runtime_error("Forward Model Evaluation Error")); }

Numeric MAP::state_cost(const Vector& x) const {
  Vector dx  = xa;
  dx        -= x;
  return dot(dx, covariance_solve(Sa, dx));
}

Numeric MAP::measurement_cost(const Vector& y, const Vector& yi) const {
  Vector dy  = y;
  dy        -= yi;
  return dot(dy, covariance_solve(Se, dy));
}

Numeric MAP::cost(const Vector& x, bool robust) {
  if (measurement == nullptr) throw std::logic_error("MAP cost requires the measurement of a running computation.");
  try {
    // evaluate() returns owned storage: reuse it for the residual.
    Vector dy  = evaluate(x);
    dy        -= *measurement;
    return dot(dy, covariance_solve(Se, dy)) + state_cost(x);
  } catch (...) {
    if (robust) return std::numeric_limits<Numeric>::max();
    throw;
  }
}

bool MAP::compute(Vector&                     x,
                  const Vector&               y,
                  Optimizer&                  M,
                  Formulation                 formulation,
                  const LinearSolverSettings& solver,
                  const CovarianceMatrix*     damping,
                  const LogSettings&          log_settings) {
  Log        log(log_settings, M, formulation, y.size());
  const auto start = Clock::now();

  measurement   = &y;
  const Index n = model.state_size();
  const Index m = model.measurement_size();
  if (static_cast<Index>(x.size()) != n) x = xa;
  precision_factor.reset();

  Vector        yi(m);
  const Matrix* K = &jacobian(x, yi);
  cost_x          = state_cost(x);
  cost_y          = measurement_cost(y, yi);
  cost_total      = cost_x + cost_y;

  bool    converged = false;
  Numeric criterion = std::numeric_limits<Numeric>::quiet_NaN();
  iterations        = 0;
  log.step(iterations, cost_total, cost_x, cost_y, criterion);

  // Both convergence criteria compare successive states.
  Vector previous = x;
  while (iterations < M.maximum_iterations() and not M.stop_iteration() and not converged) {
    if (formulation == Formulation::State) {
      // g = K^T Se^-1 (yi - y) + Sa^-1 (x - xa), half the cost gradient.
      Vector residual   = yi;
      residual         -= y;
      Vector deviation  = x;
      deviation        -= xa;
      Vector g          = matrix_multiply(transpose(*K), covariance_solve(Se, residual));
      g                += covariance_solve(Sa, deviation);

      StateSystem  B(*K, Se, Sa, damping, solver);
      const Vector dx  = M.step(x, g, B, *this);
      precision_factor = B.take_precision_factor();
      if (not M.step_accepted()) {
        ++iterations;
        break;
      }
      x += dx;

      // Rodgers 5.31; g is the gradient, so the order is reversed compared to Rodgers.
      Vector change  = previous;
      change        -= x;
      criterion      = std::abs(dot(change, g) / static_cast<Numeric>(n));
    } else {
      // g = y - yi + K (x - xa); the solution maps back as x = xa - Sa K^T u.
      Vector deviation  = x;
      deviation        -= xa;
      Vector g          = y;
      g                -= yi;
      g                += matrix_multiply(*K, deviation);

      MeasurementSystem B(*K, Se, Sa, solver);
      const Vector      du = M.step(xa, g, B, *this);
      if (not M.step_accepted()) {
        ++iterations;
        break;
      }
      x  = xa;
      x -= B.to_state(du);

      // Rodgers 5.30 in the state-space metric, valid when m differs from n.
      Vector change  = x;
      change        -= previous;
      criterion      = dot(change, normal_equations_apply(*K, Se, Sa, change)) / static_cast<Numeric>(n);
    }
    previous = x;

    // A continuing iteration obtains its fit and Jacobian together; the
    // last one needs only the fit for its costs.
    converged = optimizer_converged(M, criterion);
    if (not converged and not M.stop_iteration() and iterations + 1 < M.maximum_iterations())
      K = &jacobian(x, yi);
    else
      yi = evaluate(x);

    ++iterations;
    cost_x     = state_cost(x);
    cost_y     = measurement_cost(y, yi);
    cost_total = cost_x + cost_y;
    log.step(iterations, cost_total, cost_x, cost_y, criterion);
  }

  log.finalize(converged, iterations, cost_total);
  log.time(std::chrono::duration<double>(Clock::now() - start).count(), evaluate_time.count(), jacobian_time.count());
  return converged;
}
}  // namespace oem
