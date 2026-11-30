/*===========================================================================
  === File description
  ===========================================================================*/

/*!
  \file   m_oem.cc
  \author Patrick Eriksson <patrick.eriksson@chalmers.se>
  \date   2015-09-08

  \brief  Workspace functions related to making OEM inversions.

  These functions are listed in the doxygen documentation as entries of the
  file auto_md.h.
*/

/*===========================================================================
  === External declarations
  ===========================================================================*/

#include <array.h>
#include <atm.h>
#include <config.h>
#include <debug.h>
#include <jacobian.h>
#include <matpack_sparse_eigen.h>
#include <oem_settings.h>
#include <workspace.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <print>
#include <sstream>
#include <string>

#ifndef _MSC_VER
#pragma GCC diagnostic ignored "-Wconversion"
#endif

#ifdef OEM_SUPPORT
#include "oem.h"
#endif

namespace {
enum class OEMAlgorithm : char { Linear, GaussNewton, LevenbergMarquardt };

struct OEMMethod {
  OEMAlgorithm algorithm;
  bool         conjugate_gradient = false;
  bool         measurement_space  = false;

  bool linear() const { return algorithm == OEMAlgorithm::Linear; }
  bool damped() const { return algorithm == OEMAlgorithm::LevenbergMarquardt; }
};

OEMMethod parse_oem_method(OptimalEstimationMethod method) {
  if (method == OptimalEstimationMethod::li) return {.algorithm = OEMAlgorithm::Linear};
  if (method == OptimalEstimationMethod::li_cg) return {.algorithm = OEMAlgorithm::Linear, .conjugate_gradient = true};
  if (method == OptimalEstimationMethod::li_cg_m)
    return {.algorithm = OEMAlgorithm::Linear, .conjugate_gradient = true, .measurement_space = true};
  if (method == OptimalEstimationMethod::gn) return {.algorithm = OEMAlgorithm::GaussNewton};
  if (method == OptimalEstimationMethod::gn_cg)
    return {.algorithm = OEMAlgorithm::GaussNewton, .conjugate_gradient = true};
  if (method == OptimalEstimationMethod::gn_cg_m)
    return {.algorithm = OEMAlgorithm::GaussNewton, .conjugate_gradient = true, .measurement_space = true};
  if (method == OptimalEstimationMethod::lm) return {.algorithm = OEMAlgorithm::LevenbergMarquardt};
  if (method == OptimalEstimationMethod::lm_cg)
    return {.algorithm = OEMAlgorithm::LevenbergMarquardt, .conjugate_gradient = true};
  if (method == OptimalEstimationMethod::li_m) return {.algorithm = OEMAlgorithm::Linear, .measurement_space = true};
  if (method == OptimalEstimationMethod::gn_m)
    return {.algorithm = OEMAlgorithm::GaussNewton, .measurement_space = true};
  arts::user_error(
      "Unknown OEM method '{}'. Supported methods: li, li_m, li_cg, li_cg_m, gn, gn_m, gn_cg, gn_cg_m, lm, lm_cg; aliases: ml, ml_cg.",
      method);
}

// Validation must not run the user's forward model or invert a covariance.
void check_oem_inputs(const Vector&           x,
                      const Vector&           yf,
                      const Matrix&           jacobian,
                      const Vector&           xa,
                      const CovarianceMatrix& covmat_sx,
                      const Vector&           y,
                      const CovarianceMatrix& covmat_se,
                      const OEMMethod&        method,
                      const Vector&           normalization) {
  const Size n = xa.size();
  const Size m = y.size();
  if (stdr::any_of(y, [](Numeric value) { return !std::isfinite(value); }))
    arts::user_error("measurement_vec values must be finite.");

  if ((x.size() != n) && (x.size() != 0))
    arts::user_error(
        "The length of *model_state_vec* must be either the same as *model_state_vec_apriori* or 0. x.size(): {}, xa.size(): {}",
        x.size(),
        xa.size());
  if (covmat_sx.ncols() != covmat_sx.nrows())
    arts::user_error(
        "*model_state_covmat* must be a square matrix. covmat_sx shape: {}x{}", covmat_sx.nrows(), covmat_sx.ncols());
  if (static_cast<Size>(covmat_sx.ncols()) != n)
    arts::user_error(
        "Inconsistency in size between *model_state_vec* and *model_state_covmat*. x.size(): {}, covmat_sx size: {}x{}",
        x.size(),
        covmat_sx.nrows(),
        covmat_sx.ncols());
  if ((yf.size() != m) && (yf.size() != 0))
    arts::user_error(
        "The length of *measurement_vec_fit* must be either the same as *measurement_vec* or 0. yf.size(): {}, y.size(): {}",
        yf.size(),
        y.size());
  if (covmat_se.ncols() != covmat_se.nrows())
    arts::user_error("*measurement_vec_error_covmat* must be a square matrix. covmat_se shape: {}x{}",
                     covmat_se.nrows(),
                     covmat_se.ncols());
  if (static_cast<Size>(covmat_se.ncols()) != m)
    arts::user_error(
        "Inconsistency in size between *measurement_vec* and *measurement_vec_error_covmat*. y.size(): {}, covmat_se size: {}x{}",
        y.size(),
        covmat_se.nrows(),
        covmat_se.ncols());
  if ((static_cast<Size>(jacobian.nrows()) != m) && (!jacobian.empty()))
    arts::user_error(
        "The number of rows of the jacobian must be either the number of elements in *measurement_vec* or 0. jacobian.nrows(): {}, y.size(): {}",
        jacobian.nrows(),
        y.size());
  if ((static_cast<Size>(jacobian.ncols()) != n) && (!jacobian.empty()))
    arts::user_error(
        "The number of cols of the jacobian must be either the number of elements in *model_state_vec_apriori* or 0. jacobian.ncols(): {}, xa.size(): {}",
        jacobian.ncols(),
        xa.size());

  if (n == 0 || m == 0) arts::user_error("OEM requires nonempty state and measurement vectors.");
  if (!normalization.empty() && normalization.size() != n)
    arts::user_error("model_state_covmat_normalization must be empty or have {} elements.", n);
  if (stdr::any_of(normalization, [](Numeric v) { return !std::isfinite(v) || v <= 0; }))
    arts::user_error("model_state_covmat_normalization values must be finite and > 0.");
  if (method.measurement_space && !normalization.empty())
    arts::user_error(
        "model_state_covmat_normalization is not supported for measurement-space methods; use li_cg or gn_cg with normalization.");
}

// Shared iteration dispatch for full and reduced forward-model adapters. Returns the
// Cholesky factor of the posterior precision from the last direct state-space step, if any.
std::optional<Matrix> oem_compute(oem::ForwardModel&               model,
                                  Vector&                          x,
                                  OptimalEstimationDiagnostics&    oem_diagnostics,
                                  const Vector&                    model_state_vec_apriori,
                                  const Vector&                    measurement_vec,
                                  const CovarianceMatrix&          model_state_covmat,
                                  const CovarianceMatrix&          measurement_vec_error_covmat,
                                  const OEMMethod&                 selected,
                                  const Vector&                    model_state_covmat_normalization,
                                  const Vector&                    measurement_vec_normalization,
                                  const OptimalEstimationSettings& settings,
                                  const BlockMatrix*               projected_damping = nullptr) {
  const auto& [method,
               max_iter,
               stop_dx,
               max_start_cost,
               cg_tolerance,
               cg_max_iter,
               lm_ga_settings,
               display_progress,
               clear_matrices] = settings;
  const Index n = model_state_vec_apriori.size(), m = measurement_vec.size();
  auto&       errors = oem_diagnostics.errors;

  bool                            warned = false;
  const oem::LinearSolverSettings solver{
      .conjugate_gradient = selected.conjugate_gradient,
      .cg_tolerance       = cg_tolerance,
      .cg_max_iterations  = cg_max_iter,
      .cg_iteration_limit_warning =
          [&] {
            if (not warned) {
              errors.emplace_back("Warning: CG iteration limit reached; the unconverged step was rejected.");
              warned = true;
            }
          },
      .state_scales       = model_state_covmat_normalization,
      .measurement_scales = measurement_vec_normalization};

  // D = diag(Sa^-1), not diag(Sa)^-1 when the prior is correlated. Held in inverse form.
  CovarianceMatrix damping;
  if (selected.damped()) {
    if (projected_damping) {
      damping.add_correlation_inverse(Block(Range(0, n), Range(0, n), {0, 0}, *projected_damping));
    } else {
      damping.add_correlation_inverse(
          Block(Range(0, n),
                Range(0, n),
                std::make_pair(0, 0),
                std::make_shared<Sparse>(Sparse::diagonal(model_state_covmat.inverse_diagonal()))));
    }
  }

  oem::MAP   retrieval(model, model_state_vec_apriori, model_state_covmat, measurement_vec_error_covmat);
  const auto formulation = selected.measurement_space ? oem::Formulation::Measurement : oem::Formulation::State;
  const oem::LogSettings log{
      .verbosity = display_progress, .damping_history = &oem_diagnostics.lm_ga_history, .linear = selected.linear()};
  const Index iterations = selected.linear() ? 1 : max_iter;

  // Read diagnostics from the formulation that actually ran, including when
  // the forward model throws. Costs always use the same measurement scaling.
  const auto record = [&] {
    oem_diagnostics.final_cost       = retrieval.cost_total / static_cast<Numeric>(m);
    oem_diagnostics.measurement_cost = retrieval.cost_y / static_cast<Numeric>(m);
    oem_diagnostics.iterations       = retrieval.iterations;
  };
  const auto run = [&](oem::Optimizer& optimizer) {
    try {
      const bool converged = retrieval.compute(
          x, measurement_vec, optimizer, formulation, solver, selected.damped() ? &damping : nullptr, log);
      oem_diagnostics.status = converged ? OptimalEstimationStatus::Converged : OptimalEstimationStatus::IterationLimit;
    } catch (...) {
      record();
      throw;
    }
    record();
  };

  if (selected.damped()) {
    oem::LevenbergMarquardt optimizer(lm_ga_settings, stop_dx, iterations);
    run(optimizer);
    if (optimizer.stop_reason() == oem::LMStopReason::DampingLimit)
      oem_diagnostics.status = OptimalEstimationStatus::DampingLimit;
    else if (optimizer.stop_reason() == oem::LMStopReason::LinearSolverLimit)
      oem_diagnostics.status = OptimalEstimationStatus::LinearSolverLimit;
  } else {
    oem::GaussNewton optimizer(stop_dx, iterations);
    run(optimizer);
    // Gauss-Newton rejects a truncated CG solve and stops.
    if (not optimizer.step_accepted()) oem_diagnostics.status = OptimalEstimationStatus::LinearSolverLimit;
  }
  return std::move(retrieval.precision_factor);
}
}  // namespace

void measurement_vec_fitFromMeasurement(Vector& yf, const Vector& y) {
  ARTS_TIME_REPORT

  yf = y;
}

namespace {
static void measurement_covariance_normalization(Vector& normalization, const CovarianceMatrix& covariance) {
  covariance.validate(covariance.nrows());
  Vector scales = covariance.diagonal();
  for (auto& value : scales) {
    if (not std::isfinite(value) or value <= 0)
      arts::user_error(
          "Measurement noise variances must be finite and strictly positive.\n"
          "A zero variance means a channel with no assumed noise, which cannot be normalized.");
    value = std::sqrt(value);
  }
  normalization = std::move(scales);
}
}  // namespace

void oemCalc(const Workspace&                 ws,
             OptimalEstimationData&           data,
             AtmField&                        atm_field,
             AbsorptionBands&                 abs_bands,
             ArrayOfSensor&                   measurement_sensors,
             SurfaceField&                    surf_field,
             SubsurfaceField&                 subsurf_field,
             AtmSpectralField&                atm_spectral_field,
             SurfaceSpectralField&            surf_spectral_field,
             SubsurfaceSpectralField&         subsurf_spectral_field,
             const JacobianTargets&           jac_targets,
             const Agenda&                    inversion_iterate_agenda,
             const OptimalEstimationSettings& settings) {
  ARTS_TIME_REPORT
  settings.validate();
  const auto& [method,
               max_iter,
               stop_dx,
               max_start_cost,
               cg_tolerance,
               cg_max_iter,
               lm_ga_settings,
               display_progress,
               clear_matrices] = settings;

  data.ensure_checked(jac_targets);
  auto&       model_state_vec                    = data.model_state_vec;
  auto&       measurement_vec_fit                = data.measurement_vec_fit;
  auto&       measurement_jac                    = data.measurement_jac;
  auto&       measurement_gain_mat               = data.measurement_gain_mat;
  auto&       oem_diagnostics                    = data.diagnostics;
  const auto& model_state_vec_apriori            = data.model_state_vec_apriori;
  const auto& model_state_covmat_input           = data.model_state_covmat;
  const auto& measurement_vec                    = data.measurement_vec;
  const auto& measurement_vec_error_covmat_input = data.measurement_vec_error_covmat;
  const auto& model_state_covmat_normalization   = data.model_state_covmat_normalization;
  const auto& measurement_vec_normalization      = data.measurement_vec_normalization;

  const OEMMethod selected = parse_oem_method(method);
  // Freeze covariance values and finish cache preparation before iteration. Explicit prior
  // precision serves state-space iterations and a gain formed in state space.
  const bool state_space_gain =
      clear_matrices == 0 and
      not oem::measurement_gain_is_cheaper(measurement_vec.size(), model_state_covmat_input.nrows(), false);
  const auto  state_snapshot = model_state_covmat_input.prepared(not selected.measurement_space or state_space_gain);
  const auto  measurement_snapshot         = measurement_vec_error_covmat_input.prepared();
  const auto& model_state_covmat           = *state_snapshot;
  const auto& measurement_vec_error_covmat = *measurement_snapshot;

  if (not measurement_vec_normalization.empty() and not selected.measurement_space)
    arts::user_error("measurement_vec_normalization is only supported for measurement-space methods.");
  if (not measurement_vec_normalization.empty() and measurement_vec_normalization.size() != measurement_vec.size())
    arts::user_error("measurement_vec_normalization must be empty or have {} elements.", measurement_vec.size());
  for (const auto scale : measurement_vec_normalization) {
    if (not std::isfinite(scale) or scale <= 0)
      arts::user_error("measurement_vec_normalization values must be finite and > 0.");
  }

  check_oem_inputs(model_state_vec,
                   measurement_vec_fit,
                   measurement_jac,
                   model_state_vec_apriori,
                   model_state_covmat,
                   measurement_vec,
                   measurement_vec_error_covmat,
                   selected,
                   model_state_covmat_normalization);

  const Index n = model_state_covmat.nrows();
  const Index m = measurement_vec.size();
  // Covariance snapshots are prepared before iteration. Explicit precision
  // consumers still request inverse storage when needed.

  data.measurement_averaging_kernel = Matrix{};
  data.observation_error_covmat     = Matrix{};
  data.smoothing_error_covmat       = Matrix{};
  measurement_gain_mat.resize(0, 0);
  oem_diagnostics     = {};
  auto& lm_ga_history = oem_diagnostics.lm_ga_history;
  auto& errors        = oem_diagnostics.errors;
  lm_ga_history.resize(selected.damped() ? max_iter + 1 : 0);
  lm_ga_history = NAN;

  // A cached simulation/Jacobian pair must correspond to the supplied start.
  if (model_state_vec.empty()) {
    model_state_vec = model_state_vec_apriori;
    measurement_vec_fit.resize(0);
    measurement_jac.resize(0, 0);
  }
  if (measurement_vec_fit.empty() || measurement_jac.empty()) {
    inversion_iterate_agendaExecute(ws,
                                    atm_field,
                                    abs_bands,
                                    measurement_sensors,
                                    surf_field,
                                    subsurf_field,
                                    atm_spectral_field,
                                    surf_spectral_field,
                                    subsurf_spectral_field,
                                    measurement_vec_fit,
                                    measurement_jac,
                                    jac_targets,
                                    jac_targets,
                                    model_state_vec,
                                    inversion_iterate_agenda);
  }
  if (measurement_jac.nrows() != m || measurement_jac.ncols() != n)
    arts::user_error("inversion_iterate_agenda must return an {} by {} measurement_jac; got {} by {}.",
                     m,
                     n,
                     measurement_jac.nrows(),
                     measurement_jac.ncols());

  if (measurement_vec_fit.size() not_eq measurement_vec.size())
    arts::user_error(
        "Mismatch between simulated y and input y.\n"
        "Input y is size {}"
        " but simulated y is {}"
        "\n"
        "Use your frequency grid vector and your sensor response matrix to match simulations with measurements.\n",
        measurement_vec.size(),
        measurement_vec_fit.size());

  // Start value of cost function
  Numeric cost_start = NAN;
  if (selected.damped() || display_progress || max_start_cost > 0) {
    Vector dy   = measurement_vec;
    dy         -= measurement_vec_fit;
    Vector sdy  = measurement_vec;
    mult_inv(sdy.view_as(sdy.size(), 1), measurement_vec_error_covmat, dy.view_as(dy.size(), 1));
    Vector dx   = model_state_vec;
    dx         -= model_state_vec_apriori;
    Vector sdx  = model_state_vec;
    mult_inv(sdx.view_as(sdx.size(), 1), model_state_covmat, dx.view_as(dx.size(), 1));
    cost_start  = dot(dx, sdx) + dot(dy, sdy);
    cost_start /= static_cast<Numeric>(m);
  }
  oem_diagnostics.initial_cost = cost_start;

  // Handle cases with too large start cost
  if (max_start_cost > 0 && cost_start > max_start_cost) {
    // No inversion; retain the starting state and its simulated measurement.
    oem_diagnostics.status = OptimalEstimationStatus::StartCostLimit;
    if (clear_matrices) measurement_jac.resize(0, 0);
    //
    if (display_progress) {
      std::println(
          "\n   No OEM inversion, too high start cost:\n"
          "        Set limit : {:.6g}\n"
          "      Found value : {:.6g}\n",
          max_start_cost,
          cost_start);
    }
  }
  // Otherwise do inversion
  else {
    Vector                x_oem = model_state_vec;
    oem::AgendaWrapper    aw(&ws,
                             m,
                             n,
                             measurement_jac,
                             measurement_vec_fit,
                             model_state_vec,
                             &atm_field,
                             &abs_bands,
                             &measurement_sensors,
                             &surf_field,
                             &subsurf_field,
                             &atm_spectral_field,
                             &surf_spectral_field,
                             &subsurf_spectral_field,
                             &jac_targets,
                             &inversion_iterate_agenda);
    std::optional<Matrix> precision_factor;
    try {
      precision_factor = oem_compute(aw,
                                     x_oem,
                                     oem_diagnostics,
                                     model_state_vec_apriori,
                                     measurement_vec,
                                     model_state_covmat,
                                     measurement_vec_error_covmat,
                                     selected,
                                     model_state_covmat_normalization,
                                     measurement_vec_normalization,
                                     settings);
      // Ensure that the returned gain/Jacobian describe the retrieved state.
      // An already current Jacobian needs neither an agenda call nor a fit copy.
      if (!selected.linear() && !clear_matrices) aw.ensure_jacobian(x_oem);
    } catch (const std::exception& e) {
      oem_diagnostics.status = OptimalEstimationStatus::Error;
      x_oem                  = NAN;
      for (const auto& message : oem::handle_nested_exception(e)) {
        std::stringstream stream{message};
        for (std::string line; std::getline(stream, line);) errors.push_back(line);
      }
    }

    model_state_vec = x_oem;

    // Shall empty jacobian and dxdy be returned?
    if (clear_matrices) {
      measurement_jac.resize(0, 0);
      measurement_gain_mat.resize(0, 0);
    } else if ((oem_diagnostics.status == OptimalEstimationStatus::Converged or
                oem_diagnostics.status == OptimalEstimationStatus::IterationLimit or
                oem_diagnostics.status == OptimalEstimationStatus::DampingLimit)) {
      // A linear retrieval keeps its Jacobian, so its direct solve already factored this posterior precision.
      const Matrix* factor = selected.linear() and precision_factor ? &*precision_factor : nullptr;
      measurement_gain_mat = oem::gain(measurement_jac, measurement_vec_error_covmat, model_state_covmat, factor);
    }
  }
}

namespace {
// Apply diagonal precision without changing basis storage.
BlockMatrix scale_basis_rows(const BlockMatrix& basis, const Vector& scale) {
  return std::visit(
      [&]<typename T>(const std::shared_ptr<T>& matrix) -> BlockMatrix {
        auto out = std::make_shared<T>(*matrix);
        if constexpr (std::same_as<T, Sparse>) {
          for (auto [row, col, value] : *out | by_elem) value *= scale[row];
        } else {
          for (Index row = 0; row < out->nrows(); ++row)
            for (Index col = 0; col < out->ncols(); ++col) (*out)[row, col] *= scale[row];
        }
        return out;
      },
      basis.data);
}

BlockMatrix basis_precision(const BlockMatrix& basis, const BlockMatrix& weighted) {
  const Index r = basis.ncols();
  if (weighted.is_sparse()) {
    assert(basis.is_sparse());
    return std::make_shared<Sparse>(
        matpack::from_eigen(matpack::eigen_map(basis.sparse()).transpose() * matpack::eigen_map(weighted.sparse())));
  }
  auto out = std::make_shared<Matrix>(r, r);
  basis.multiply_right(transpose(*out), transpose(weighted.dense()));
  return out;
}

CovarianceMatrix basis_covariance(BlockMatrix values) {
  const Index      size = values.nrows();
  CovarianceMatrix out;
  out.add_correlation(Block(Range(0, size), Range(0, size), {0, 0}, std::move(values)));
  return out;
}

// This is preparation, never an operation in an OEM iteration. Keep sparse
// projections and sparse/diagonal noise sparse all the way to the factor cache.
CovarianceMatrix measurement_covariance_projection(const BlockMatrix& C, const CovarianceMatrix& noise) {
  const Index m = C.ncols(), q = C.nrows();
  BlockMatrix values;
  if (C.is_sparse()) {
    Sparse weighted;
    if (const auto diagonal = noise.diagonal_if_diagonal()) {
      weighted = C.sparse();
      for (auto [row, col, value] : weighted | by_elem) value *= (*diagonal)[col];
    } else if (stdr::all_of(noise.get_blocks(), [](const auto& block) { return block.is_sparse(); })) {
      std::vector<Eigen::Triplet<Numeric>> entries;
      for (const auto& block : noise.get_blocks()) {
        const auto r0 = block.get_row_range().offset, c0 = block.get_column_range().offset;
        const auto [i, j] = block.get_indices();
        for (const auto [row, col, value] : block.get_sparse() | by_elem) {
          entries.emplace_back(static_cast<int>(r0 + row), static_cast<int>(c0 + col), value);
          if (i != j) entries.emplace_back(static_cast<int>(c0 + col), static_cast<int>(r0 + row), value);
        }
      }
      matpack::eigen_sparse matrix_eigen(m, m);
      matrix_eigen.setFromTriplets(entries.begin(), entries.end());
      const Sparse matrix = matpack::from_eigen(std::move(matrix_eigen));
      weighted.resize(q, m);
      mult(weighted, C.sparse(), matrix);
    }
    if (weighted.nrows() == q) {
      values = std::make_shared<Sparse>(
          matpack::from_eigen(matpack::eigen_map(weighted) * matpack::eigen_map(C.sparse()).transpose()));
    }
  }
  if (not values.not_null()) {
    Matrix weighted(m, q);
    if (C.is_dense())
      mult(weighted, noise, transpose(C.dense()));
    else {
      Matrix ct(m, q, 0.);
      for (const auto [row, col, value] : C.sparse() | by_elem) ct[col, row] = value;
      mult(weighted, noise, ct);
    }
    auto dense = std::make_shared<Matrix>(q, q);
    C.multiply_left(*dense, weighted);
    values = std::move(dense);
  }
  CovarianceMatrix result;
  result.add_correlation(Block(Range(0, q), Range(0, q), {0, 0}, std::move(values)));
  return result;
}
}  // namespace

void oemMeasurementBasisCalc(OptimalEstimationData& data) {
  auto&       measurement_basis_mat        = data.measurement_basis_mat;
  const auto& measurement_jac              = data.measurement_jac;
  const auto& measurement_vec_error_covmat = data.measurement_vec_error_covmat;
  ARTS_TIME_REPORT
  const auto& J = measurement_jac;
  const Index m = J.nrows(), n = J.ncols();
  if (m <= 0 or n <= 0 or measurement_vec_error_covmat.nrows() != m)
    arts::user_error("A nonempty measurement_jac and matching measurement covariance are required.");
  if (stdr::any_of(J | by_elem, [](Numeric v) { return not std::isfinite(v); }))
    arts::user_error("measurement_jac must be finite.");
  const auto                            noise = measurement_vec_error_covmat.prepared();
  std::map<std::vector<Numeric>, Index> directions;
  ArrayOfIndex                          group(m);
  Vector                                amplitude(m);
  // Canonicalize the complete row, retaining the sign in its amplitude.
  // Exact keys deliberately do not merge merely similar sensitivities.
  for (Index i = 0; i < m; ++i) {
    Index pivot = 0;
    for (Index k = 1; k < n; ++k)
      if (std::abs(J[i, k]) > std::abs(J[i, pivot])) pivot = k;
    amplitude[i] = J[i, pivot] == 0 ? 1 : J[i, pivot];
    std::vector<Numeric> row(n);
    for (Index k = 0; k < n; ++k) {
      row[k] = J[i, k] / amplitude[i];
      if ((row[k] == 0 and J[i, k] != 0))
        arts::user_error("Jacobian row {} spans too many orders of magnitude to group reliably.", i);
    }
    const auto [it, inserted] = directions.try_emplace(std::move(row), directions.size());
    group[i]                  = it->second;
  }
  const Index q = directions.size();
  // No grouping: an identity projection avoids any noise solve or dense basis.
  if (q == m) {
    auto identity = std::make_shared<Sparse>(m, m);
    id_mat(*identity);
    data.uncheck();
    measurement_basis_mat = std::move(identity);
    return;
  }
  Vector scale(q, 0.);
  for (Index i = 0; i < m; ++i) scale[group[i]] = std::max(scale[group[i]], std::abs(amplitude[i]));
  for (Index i = 0; i < m; ++i) {
    amplitude[i] /= scale[group[i]];
    if (amplitude[i] == 0) arts::user_error("Channel scaling underflow during measurement grouping.");
  }
  if (const auto diagonal = noise->diagonal_if_diagonal()) {
    Vector norm(q, 0.);
    for (Index i = 0; i < m; ++i) norm[group[i]] = std::hypot(norm[group[i]], amplitude[i] / std::sqrt((*diagonal)[i]));
    std::vector<Eigen::Triplet<Numeric>> entries;
    entries.reserve(m);
    for (Index i = 0; i < m; ++i) {
      const Numeric sigma = std::sqrt((*diagonal)[i]);
      const Numeric value = (amplitude[i] / sigma / norm[group[i]]) / sigma;
      if (not std::isfinite(value)) arts::user_error("Measurement basis exceeds numerical range.");
      entries.emplace_back(static_cast<int>(group[i]), static_cast<int>(i), value);
    }
    matpack::eigen_sparse sparse(q, m);
    sparse.setFromTriplets(entries.begin(), entries.end());
    data.uncheck();
    measurement_basis_mat = std::make_shared<Sparse>(matpack::from_eigen(std::move(sparse)));
  } else {
    // J = T R. C = T^T Se^-1 retains all state-dependent likelihood terms,
    // including information carried by noise correlations outside each group.
    Matrix T(m, q, 0.), weighted(m, q);
    for (Index i = 0; i < m; ++i) T[i, group[i]] = amplitude[i];
    mult_inv(weighted, *noise, T);
    if (stdr::any_of(weighted | by_elem, [](Numeric v) { return not std::isfinite(v); }))
      arts::user_error("Measurement basis exceeds numerical range.");
    auto basis = std::make_shared<Matrix>(transpose(weighted));
    data.uncheck();
    measurement_basis_mat = std::move(basis);
  }
}

/* Workspace method: Doxygen documentation will be auto-generated */
void oemBasisCalc(OptimalEstimationData& data, const Index& full_matrices) {
  if (full_matrices != 0 and full_matrices != 1)
    arts::user_error("full_matrices is {}; it must be 0 or 1.", full_matrices);
  auto&       model_state_basis_mat        = data.model_state_basis_mat;
  auto&       measurement_basis_mat        = data.measurement_basis_mat;
  auto&       oem_basis_singular_values    = data.basis_singular_values;
  const auto& measurement_jac              = data.measurement_jac;
  const auto& model_state_covmat           = data.model_state_covmat;
  const auto& measurement_vec_error_covmat = data.measurement_vec_error_covmat;
  ARTS_TIME_REPORT
  const Index m = measurement_jac.nrows(), n = measurement_jac.ncols();
  if (m <= 0 or n <= 0) arts::user_error("oemBasisCalc requires a nonempty measurement_jac.");
  if (model_state_covmat.nrows() != n or measurement_vec_error_covmat.nrows() != m)
    arts::user_error("Covariance sizes must match the {} measurement_jac columns and {} rows.", n, m);
  if (stdr::any_of(measurement_jac | by_elem, [](auto v) { return not std::isfinite(v); }))
    arts::user_error("measurement_jac must be finite.");

  const CovarianceSquareRoot prior(model_state_covmat);
  const CovarianceSquareRoot noise(measurement_vec_error_covmat);
  Matrix                     scaled(m, n), whitened(m, n);
  prior.multiply_left(transpose(scaled), transpose(measurement_jac), true);
  noise.solve_left(whitened, scaled);
  if (stdr::any_of(whitened | by_elem, [](auto v) { return not std::isfinite(v); }))
    arts::user_error("Whitened Jacobian is not finite; check covariance and Jacobian scales.");

  Matrix u, v;
  Vector singular_values;
  // Full bases preserve both null spaces; economical bases omit the extra
  // null-space vectors on the larger side of a rectangular Jacobian.
  svd(u, singular_values, v, whitened, full_matrices != 0);
  if (stdr::any_of(singular_values, [](auto x) { return not std::isfinite(x); }))
    arts::user_error("Information spectrum exceeds numerical range.");

  Matrix B(n, v.ncols()), C(u.ncols(), m);
  prior.multiply_left(B, v);
  noise.solve_left(transpose(C), u, true);
  if (stdr::any_of(B | by_elem, [](auto x) { return not std::isfinite(x); }) or
      stdr::any_of(C | by_elem, [](auto x) { return not std::isfinite(x); }))
    arts::user_error("Basis matrices exceed numerical range.");

  // Publish the matched bases and spectrum only after all transformations succeed.
  data.uncheck();
  model_state_basis_mat            = std::make_shared<Matrix>(std::move(B));
  measurement_basis_mat            = std::make_shared<Matrix>(std::move(C));
  oem_basis_singular_values        = std::move(singular_values);
  data.basis_lost_dofs             = 0;
  data.basis_lost_information_bits = 0;
}

/* Workspace method: Doxygen documentation will be auto-generated */
void oemBasisReduce(OptimalEstimationData& data,
                    const Index&           rank,
                    const Numeric&         max_lost_dofs,
                    const Numeric&         max_lost_information_bits) {
  auto&       model_state_basis_mat           = data.model_state_basis_mat;
  auto&       measurement_basis_mat           = data.measurement_basis_mat;
  auto&       oem_basis_lost_dofs             = data.basis_lost_dofs;
  auto&       oem_basis_lost_information_bits = data.basis_lost_information_bits;
  const auto& oem_basis_singular_values       = data.basis_singular_values;
  ARTS_TIME_REPORT
  const auto& B               = model_state_basis_mat;
  const auto& C               = measurement_basis_mat;
  const auto& singular_values = oem_basis_singular_values;
  const Index n = B.nrows(), m = C.ncols(), p = std::min(m, n);
  if (n <= 0 or m <= 0 or B.ncols() <= 0 or B.ncols() > n or C.nrows() <= 0 or C.nrows() > m)
    arts::user_error(
        "Basis matrices must be nonempty with at most the original number of modes; use oemBasisCalc first.");
  if (singular_values.size() != static_cast<std::size_t>(p))
    arts::user_error(
        "oem_basis_singular_values holds {} values but the bases describe {} modes "
        "(min of {} measurements and {} state variables).\n"
        "The spectrum and the bases must come from the same oemBasisCalc call.",
        singular_values.size(),
        p,
        m,
        n);
  if (stdr::any_of(singular_values, [](auto x) { return not std::isfinite(x) or x < 0; }) or
      not std::is_sorted(singular_values.begin(), singular_values.end(), std::greater<>{}))
    arts::user_error(
        "oem_basis_singular_values must be finite, nonnegative and in descending order.\n"
        "The spectrum and the bases must come from the same oemBasisCalc call.");
  // At most p = min(m, n) modes exist, so a rank in (p, n] is unsatisfiable even
  // on a freshly computed basis. Bounding by n instead sent such a request to the
  // "already removed" error below, which blames the user for a state they never
  // reached. B.ncols() is the stricter bound once a reduction has been applied.
  if (rank != -1 and (rank < 1 or rank > B.ncols()))
    arts::user_error(
        "rank is {}, but must be -1 for automatic selection or between 1 and {}.\n"
        "The basis holds {} of the {} modes that oemBasisCalc can produce for {} "
        "measurements and {} state variables.{}",
        rank,
        B.ncols(),
        B.ncols(),
        p,
        m,
        n,
        B.ncols() < p ? "\nRerun oemBasisCalc to restore the discarded modes." : "");

  const auto valid_loss = [](Numeric value) { return value == -1 or (std::isfinite(value) and value >= 0); };
  if (not valid_loss(max_lost_dofs) or not valid_loss(max_lost_information_bits))
    arts::user_error(
        "Information-loss limits must be finite and nonnegative, or -1 to leave a limit unset.\n"
        "Got max_lost_dofs={} and max_lost_information_bits={}.",
        max_lost_dofs,
        max_lost_information_bits);
  if (rank != -1 and (max_lost_dofs != -1 or max_lost_information_bits != -1))
    arts::user_error("Supply either an explicit rank or information-loss limits, not both.");

  const auto contribution = [](Numeric s) {
    const Numeric fraction = s / std::hypot(1, s);
    const Numeric bits =
        (s <= 1 ? .5 * std::log1p(s * s) : std::log(s) + .5 * std::log1p((1 / s) * (1 / s))) / std::log(2.);
    return std::pair{fraction * fraction, bits};
  };
  Index   retained  = rank;
  Numeric lost_dofs = 0, lost_bits = 0;
  if (retained == -1) {
    const Numeric dofs_limit = max_lost_dofs == -1 ? std::numeric_limits<Numeric>::infinity() : max_lost_dofs;
    const Numeric bits_limit = max_lost_information_bits == -1
                                   ? (max_lost_dofs == -1 ? 0 : std::numeric_limits<Numeric>::infinity())
                                   : max_lost_information_bits;
    retained                 = p;
    // Sum from the weakest end: subtracting from a large total loses weak tails.
    // Keep one coefficient even when no mode is informative, as required by ReducedOEM.
    while (retained > 1) {
      const auto [dofs, bits] = contribution(singular_values[retained - 1]);
      const Numeric next_dofs = lost_dofs + dofs;
      const Numeric next_bits = lost_bits + bits;
      if (next_dofs > dofs_limit or next_bits > bits_limit) break;
      lost_dofs = next_dofs;
      lost_bits = next_bits;
      --retained;
    }
  } else {
    for (Index i = p; i > retained; --i) {
      const auto [dofs, bits]  = contribution(singular_values[i - 1]);
      lost_dofs               += dofs;
      lost_bits               += bits;
    }
  }

  const Index q = std::min(retained, m);
  // Reachable from automatic selection, which starts at the full p modes: an
  // earlier oemBasisReduce may have discarded modes this call now wants back.
  if (retained > B.ncols() or q > C.nrows())
    arts::user_error(
        "Selected {} state modes and {} measurement modes, but the bases only hold {} and {}.\n"
        "An earlier oemBasisReduce discarded them, and the spectrum still describes all {} modes.\n"
        "Rerun oemBasisCalc to rebuild the full bases before loosening the loss limits.",
        retained,
        q,
        B.ncols(),
        C.nrows(),
        p);
  const auto leading = [](const BlockMatrix& basis, Index rows, Index cols) {
    return std::visit(
        [&]<typename T>(const std::shared_ptr<T>& matrix) -> BlockMatrix {
          if constexpr (std::same_as<T, Matrix>)
            return std::make_shared<Matrix>((*matrix)[Range(0, rows), Range(0, cols)]);
          else {
            return std::make_shared<Sparse>(matpack::from_eigen(matpack::eigen_map(*matrix).topLeftCorner(rows, cols)));
          }
        },
        basis.data);
  };
  BlockMatrix reduced_B = leading(B, n, retained);
  BlockMatrix reduced_C = leading(C, q, m);
  // Materialize both slices before replacing either input; retain the full spectrum for total losses.
  data.uncheck();
  model_state_basis_mat           = std::move(reduced_B);
  measurement_basis_mat           = std::move(reduced_C);
  oem_basis_lost_dofs             = lost_dofs;
  oem_basis_lost_information_bits = lost_bits;
}

void oemCalcReduced(const Workspace&                 ws,
                    OptimalEstimationData&           data,
                    AtmField&                        atm_field,
                    AbsorptionBands&                 abs_bands,
                    ArrayOfSensor&                   measurement_sensors,
                    SurfaceField&                    surf_field,
                    SubsurfaceField&                 subsurf_field,
                    AtmSpectralField&                atm_spectral_field,
                    SurfaceSpectralField&            surf_spectral_field,
                    SubsurfaceSpectralField&         subsurf_spectral_field,
                    const JacobianTargets&           jac_targets,
                    const Agenda&                    inversion_iterate_agenda,
                    const OptimalEstimationSettings& settings) {
  ARTS_TIME_REPORT
  settings.validate();
  const auto& [method,
               max_iter,
               stop_dx,
               max_start_cost,
               cg_tolerance,
               cg_max_iter,
               lm_ga_settings,
               display_progress,
               clear_matrices] = settings;

  data.ensure_checked(jac_targets);

  auto&       model_state_vec                    = data.model_state_vec;
  auto&       measurement_vec_fit                = data.measurement_vec_fit;
  auto&       measurement_jac                    = data.measurement_jac;
  auto&       measurement_gain_mat               = data.measurement_gain_mat;
  auto&       oem_diagnostics                    = data.diagnostics;
  const auto& model_state_vec_apriori            = data.model_state_vec_apriori;
  const auto& model_state_covmat_input           = data.model_state_covmat;
  const auto& measurement_vec                    = data.measurement_vec;
  const auto& measurement_vec_error_covmat_input = data.measurement_vec_error_covmat;
  const auto& model_state_basis_mat              = data.model_state_basis_mat;
  const auto& measurement_basis_mat              = data.measurement_basis_mat;
  const auto& model_state_covmat_normalization   = data.model_state_covmat_normalization;
  const auto& measurement_vec_normalization      = data.measurement_vec_normalization;

  const auto  selected = parse_oem_method(method);
  const auto& B        = model_state_basis_mat;
  const auto& C        = measurement_basis_mat;
  const Index n = model_state_vec_apriori.size(), m = measurement_vec.size();
  const Index r = B.ncols(), q = C.nrows();
  if (B.nrows() != n or r <= 0 or r > n)
    arts::user_error("model_state_basis_mat must have {} rows and between 1 and {} columns.", n, n);
  if (C.ncols() != m or q <= 0 or q > m)
    arts::user_error("measurement_basis_mat must have {} columns and between 1 and {} rows.", m, m);
  if (not B.is_finite()) arts::user_error("model_state_basis_mat contains a non-finite value; rerun oemBasisCalc.");
  if (not C.is_finite()) arts::user_error("measurement_basis_mat contains a non-finite value; rerun oemBasisCalc.");
  if (stdr::any_of(model_state_vec_apriori, [](auto v) { return not std::isfinite(v); }))
    arts::user_error("ReducedOEM prior state must be finite.");

  const bool state_identity = B.is_identity();
  // The reduced gain needs explicit reduced prior precision when formed in state space.
  const bool reduced_state_space_gain = clear_matrices == 0 and not oem::measurement_gain_is_cheaper(q, r, false);
  const auto prior                    = model_state_covmat_input.prepared(
      state_identity ? not selected.measurement_space or reduced_state_space_gain : selected.damped());
  const auto noise = measurement_vec_error_covmat_input.prepared();
  check_oem_inputs(model_state_vec,
                   measurement_vec_fit,
                   measurement_jac,
                   model_state_vec_apriori,
                   *prior,
                   measurement_vec,
                   *noise,
                   selected,
                   {});

  std::shared_ptr<const CovarianceMatrix> reduced_prior, reduced_noise;
  Vector                                  za(r, 0), start(r, 0), reduced_y(q);
  BlockMatrix                             damping;
  {
    // Factor and validate once; release preparation scratch before iteration.
    BlockMatrix weighted;
    if (state_identity) {
      reduced_prior = prior;
    } else {
      const auto diagonal = B.is_sparse() ? prior->diagonal_if_diagonal() : std::nullopt;
      if (diagonal) {
        Vector inverse = *diagonal;
        for (auto& value : inverse) value = 1 / value;
        weighted = scale_basis_rows(B, inverse);
      } else {
        auto values = std::make_shared<Matrix>(n, r);
        std::visit(
            [&]<typename T>(const std::shared_ptr<T>& matrix) {
              if constexpr (std::same_as<T, Matrix>)
                mult_inv(*values, *prior, *matrix);
              else
                mult_inv(*values, *prior, Matrix(*matrix));
            },
            B.data);
        weighted = std::move(values);
      }
      const auto  reduced_precision = basis_covariance(basis_precision(B, weighted)).prepared();
      BlockMatrix covariance;
      if (auto diagonal = reduced_precision->diagonal_if_diagonal()) {
        for (auto& value : *diagonal) value = 1 / value;
        covariance = std::make_shared<Sparse>(Sparse::diagonal(*diagonal));
      } else {
        Matrix identity(r, r);
        id_mat(identity);
        auto values = std::make_shared<Matrix>(r, r);
        mult_inv(*values, *reduced_precision, identity);
        covariance = std::move(values);
      }
      reduced_prior =
          basis_covariance(std::move(covariance)).prepared(not selected.measurement_space or reduced_state_space_gain);
    }

    reduced_noise = measurement_covariance_projection(C, *noise).prepared();

    C.multiply_left(reduced_y, measurement_vec);
    if (not model_state_vec.empty()) {
      Vector delta  = model_state_vec;
      delta        -= model_state_vec_apriori;
      Vector rhs(r), represented(n);
      if (state_identity) {
        start       = delta;
        represented = delta;
      } else {
        weighted.multiply_right(rhs.view_as(1, r), delta.view_as(1, n));
        mult(start, *reduced_prior, rhs);
        B.multiply_left(represented, start);
      }
      for (Index i = 0; i < n; ++i) {
        if (not std::isfinite(delta[i]) or not std::isfinite(represented[i]) or
            std::abs(represented[i] - delta[i]) > 1e-8 * (1 + std::abs(delta[i])))
          arts::user_error(
              "ReducedOEM starting state must lie in the affine subspace "
              "model_state_vec_apriori + span(model_state_basis_mat).\n"
              "Either start from the prior (clear model_state_vec) or widen the basis.");
      }
    }
    check_oem_inputs(
        start, {}, {}, za, *reduced_prior, reduced_y, *reduced_noise, selected, model_state_covmat_normalization);
    if (not measurement_vec_normalization.empty() and
        (not selected.measurement_space or measurement_vec_normalization.size() != static_cast<Size>(q)))
      arts::user_error("ReducedOEM measurement_vec_normalization requires a measurement-space method and {} elements.",
                       q);
    if (stdr::any_of(measurement_vec_normalization, [](auto v) { return not std::isfinite(v) or v <= 0; }))
      arts::user_error("measurement_vec_normalization values must be finite and > 0.");

    if (selected.damped() and not state_identity)
      damping = basis_precision(B, scale_basis_rows(B, prior->inverse_diagonal()));
  }

  data.measurement_averaging_kernel = Matrix{};
  data.observation_error_covmat     = Matrix{};
  data.smoothing_error_covmat       = Matrix{};
  measurement_gain_mat.resize(0, 0);
  oem_diagnostics = {};
  oem_diagnostics.lm_ga_history.resize(selected.damped() ? max_iter + 1 : 0);
  oem_diagnostics.lm_ga_history = NAN;
  if (model_state_vec.empty()) {
    model_state_vec = model_state_vec_apriori;
    measurement_vec_fit.resize(0);
    measurement_jac.resize(0, 0);
  }
  oem::AgendaWrapper        full(&ws,
                                 m,
                                 n,
                                 measurement_jac,
                                 measurement_vec_fit,
                                 model_state_vec,
                                 &atm_field,
                                 &abs_bands,
                                 &measurement_sensors,
                                 &surf_field,
                                 &subsurf_field,
                                 &atm_spectral_field,
                                 &surf_spectral_field,
                                 &subsurf_spectral_field,
                                 &jac_targets,
                                 &inversion_iterate_agenda);
  oem::ReducedAgendaWrapper reduced(full, model_state_vec_apriori, B, C, measurement_jac, state_identity);
  Vector                    z = start;
  model_state_vec             = reduced.expand(z);
  reduced.ensure_jacobian(z);

  // Keep diagnostics in the original measurement space, including discarded residuals.
  const auto full_cost = [&] {
    Vector dx = model_state_vec, dy = measurement_vec;
    dx -= model_state_vec_apriori;
    dy -= measurement_vec_fit;
    Vector sx(n), sy(m);
    mult_inv(sx.view_as(n, 1), *prior, dx.view_as(n, 1));
    mult_inv(sy.view_as(m, 1), *noise, dy.view_as(m, 1));
    const Numeric measurement_cost = dot(dy, sy) / static_cast<Numeric>(m);
    return std::pair{dot(dx, sx) / static_cast<Numeric>(m) + measurement_cost, measurement_cost};
  };
  oem_diagnostics.initial_cost = full_cost().first;
  if (max_start_cost > 0 and oem_diagnostics.initial_cost > max_start_cost) {
    oem_diagnostics.status = OptimalEstimationStatus::StartCostLimit;
    if (clear_matrices) measurement_jac.resize(0, 0);
    return;
  }

  try {
    oem_compute(reduced,
                z,
                oem_diagnostics,
                za,
                reduced_y,
                *reduced_prior,
                *reduced_noise,
                selected,
                model_state_covmat_normalization,
                measurement_vec_normalization,
                settings,
                damping.not_null() ? &damping : nullptr);
    model_state_vec = reduced.expand(z);
    // LI and rejected LM trials also need the physical outputs at the returned state.
    if (clear_matrices) {
      full.ensure_measurement(reduced.expand(z));
    } else {
      reduced.ensure_jacobian(z);
      const auto&  jac  = reduced.get_jacobian();
      const Matrix gain = oem::gain(jac, *reduced_noise, *reduced_prior);
      measurement_gain_mat.resize(n, m);
      if (state_identity)
        C.multiply_right(measurement_gain_mat, gain);
      else {
        Matrix expanded_gain(n, q);
        B.multiply_left(expanded_gain, gain);
        C.multiply_right(measurement_gain_mat, expanded_gain);
      }
    }
    const auto [cost, measurement_cost] = full_cost();
    oem_diagnostics.final_cost          = cost;
    oem_diagnostics.measurement_cost    = measurement_cost;
  } catch (const std::exception& error) {
    oem_diagnostics.status           = OptimalEstimationStatus::Error;
    oem_diagnostics.final_cost       = NAN;
    oem_diagnostics.measurement_cost = NAN;
    model_state_vec                  = NAN;
    measurement_jac.resize(0, 0);
    measurement_gain_mat.resize(0, 0);
    for (const auto& message : oem::handle_nested_exception(error)) {
      std::stringstream stream{message};
      for (std::string line; std::getline(stream, line);) oem_diagnostics.errors.push_back(line);
    }
  }
  if (clear_matrices) measurement_jac.resize(0, 0);
}

void oemObservationErrorCalc(OptimalEstimationData& data) {
  auto&       measurement_vec_error_covmat_observation_system = data.observation_error_covmat;
  const auto& measurement_gain_mat                            = data.measurement_gain_mat;
  const auto& measurement_vec_error_covmat                    = data.measurement_vec_error_covmat;
  ARTS_TIME_REPORT

  Index  n(measurement_gain_mat.nrows()), m(measurement_gain_mat.ncols());
  Matrix tmp1(m, n);

  if ((m == 0) || (n == 0))
    arts::user_error(
        "The gain matrix *measurement_gain_mat* is required to compute the observation error covariance matrix.");

  measurement_vec_error_covmat_observation_system.resize(n, n);
  mult(tmp1, measurement_vec_error_covmat, transpose(measurement_gain_mat));
  mult(measurement_vec_error_covmat_observation_system, measurement_gain_mat, tmp1);
}

void oemSmoothingErrorCalc(OptimalEstimationData& data) {
  auto&       model_state_covmat_smoothing_error = data.smoothing_error_covmat;
  const auto& measurement_averaging_kernel       = data.measurement_averaging_kernel;
  const auto& model_state_covmat                 = data.model_state_covmat;
  ARTS_TIME_REPORT

  Index  n(measurement_averaging_kernel.ncols());
  Matrix tmp1(n, n), tmp2(n, n);

  if (n == 0)
    arts::user_error(
        "The averaging kernel matrix *measurement_gain_mat* is required to compute the smoothing error covariance matrix.");

  model_state_covmat_smoothing_error.resize(n, n);

  // Sign doesn't matter since we're dealing with a quadratic form.
  id_mat(tmp1);
  tmp1 -= measurement_averaging_kernel;

  mult(tmp2, model_state_covmat, transpose(tmp1));
  mult(model_state_covmat_smoothing_error, tmp1, tmp2);
}

void oemAveragingKernelCalc(OptimalEstimationData& data) {
  auto&       measurement_averaging_kernel = data.measurement_averaging_kernel;
  const auto& measurement_gain_mat         = data.measurement_gain_mat;
  const auto& measurement_jac              = data.measurement_jac;
  ARTS_TIME_REPORT

  Index n(measurement_jac.ncols());

  if (measurement_jac.empty()) arts::user_error("The Jacobian matrix is empty.");

  measurement_averaging_kernel.resize(n, n);
  mult(measurement_averaging_kernel, measurement_gain_mat, measurement_jac);
}

void oemInitFromData(OptimalEstimationData& data,
                     Vector&                model_state_vec,
                     Vector&                measurement_vec,
                     CovarianceMatrix&      model_state_covmat,
                     CovarianceMatrix&      measurement_vec_error_covmat) {
  const Index n = model_state_vec.size();
  const Index m = measurement_vec.size();
  if (n == 0 or m == 0) arts::user_error("oemInitFromData requires a nonempty prior and measurement vector.");
  if (model_state_covmat.nrows() != n)
    arts::user_error("State covariance size must match the {} prior elements consumed by oemInitFromData.", n);
  if (measurement_vec_error_covmat.nrows() != m)
    arts::user_error("Measurement covariance size must match the {} measurements consumed by oemInitFromData.", m);

  // Check dimensions before consuming anything. Build separately so inputs may
  // also refer to members of the object being replaced.
  OptimalEstimationData next;
  next.model_state_vec_apriori      = std::exchange(model_state_vec, Vector{});
  next.measurement_vec              = std::exchange(measurement_vec, Vector{});
  next.model_state_covmat           = std::exchange(model_state_covmat, CovarianceMatrix{});
  next.measurement_vec_error_covmat = std::exchange(measurement_vec_error_covmat, CovarianceMatrix{});
  data                              = std::move(next);
}

void oemCheck(OptimalEstimationData& data, const JacobianTargets& jac_targets) { data.check(&jac_targets); }

namespace {
// oemCheck validates size *and* finiteness, so a replacement may only inherit
// the checked flag if it satisfies both. Rechecking unconditionally would redo
// the Cholesky factorizations of both covariances, which this replacement
// cannot invalidate; scanning the new vector keeps that cost at O(size).
bool preserves_check(const Vector& old_value, const Vector& new_value) {
  return old_value.size() == new_value.size() and
         stdr::all_of(new_value, [](Numeric value) { return std::isfinite(value); });
}
}  // namespace

void oemSetMeasurement(OptimalEstimationData& data, Vector& measurement_vec) {
  if (not preserves_check(data.measurement_vec, measurement_vec)) data.uncheck();
  data.measurement_vec = std::exchange(measurement_vec, Vector{});
}

void oemSetApriori(OptimalEstimationData& data, Vector& model_state_vec) {
  if (not preserves_check(data.model_state_vec_apriori, model_state_vec)) data.uncheck();
  data.model_state_vec_apriori = std::exchange(model_state_vec, Vector{});
}

void oemRestoreApriori(AbsorptionBands&             abs_bands,
                       SurfaceField&                surf_field,
                       SurfaceSpectralField&        surf_spectral_field,
                       SubsurfaceField&             subsurf_field,
                       SubsurfaceSpectralField&     subsurf_spectral_field,
                       AtmField&                    atm_field,
                       AtmSpectralField&            atm_spectral_field,
                       ArrayOfSensor&               measurement_sensors,
                       const OptimalEstimationData& data,
                       const JacobianTargets&       jac_targets) {
  if (not jac_targets.is_finalized() or data.model_state_vec_apriori.empty() or
      data.model_state_vec_apriori.size() != jac_targets.x_size())
    arts::user_error("Restoring the prior requires initialized OEM data and matching finalized targets.");
  UpdateModelStates(abs_bands,
                    surf_field,
                    surf_spectral_field,
                    subsurf_field,
                    subsurf_spectral_field,
                    atm_field,
                    atm_spectral_field,
                    measurement_sensors,
                    jac_targets,
                    data.model_state_vec_apriori);
}

void oemMeasurementCovmatNormalization(OptimalEstimationData& data) {
  measurement_covariance_normalization(data.measurement_vec_normalization, data.measurement_vec_error_covmat);
  data.uncheck();
}

void oemClearAuxiliary(OptimalEstimationData& data) { data.clear_auxiliary(); }
