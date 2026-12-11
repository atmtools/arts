#include <arts_omp.h>
#include <configtypes.h>
#include <debug.h>
#include <enumsLineByLineCutoffType.h>
#include <isotopologues.h>
#include <jacobian.h>
#include <lbl.h>
#include <lbl_data.h>
#include <lbl_lineshape_linemixing.h>
#include <lbl_lineshape_voigt_ecs.h>
#include <minimize.h>
#include <partfun.h>
#include <path_point.h>
#include <physics_funcs.h>
#include <quantum.h>
#include <rtepack.h>
#include <sorting.h>
#include <species_tags.h>
#include <time_report.h>
#include <workspace.h>
#include <xml_io.h>
#include <xml_io_old.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <filesystem>
#include <iterator>
#include <numeric>
#include <ranges>
#include <unordered_map>

void abs_bandsSelectFrequencyByLine(AbsorptionBands& abs_bands, const Numeric& fmin, const Numeric& fmax) try {
  ARTS_TIME_REPORT

  std::vector<QuantumIdentifier> to_remove;

  for (auto& [key, band] : abs_bands) {
    band.sort();

    auto& lines = band.lines;

    lines.erase(
        std::remove_if(
            lines.begin(), lines.end(), [fmin, fmax](const lbl::line& l) { return l.f0 < fmin or l.f0 > fmax; }),
        lines.end());

    if (lines.empty()) to_remove.push_back(key);
  }

  for (const auto& key : to_remove) abs_bands.erase(key);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsSelectFrequencyByBand(AbsorptionBands& abs_bands, const Numeric& fmin, const Numeric& fmax) try {
  ARTS_TIME_REPORT

  std::vector<QuantumIdentifier> to_remove;

  for (auto& [key, band] : abs_bands) {
    band.sort();

    const bool criteria = band.lines.empty() or band.lines.front().f0 > fmax or band.lines.back().f0 < fmin;

    if (criteria) to_remove.push_back(key);
  }

  for (const auto& key : to_remove) abs_bands.erase(key);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsKeepID(AbsorptionBands& abs_bands, const QuantumIdentifier& id, const Index& line) try {
  ARTS_TIME_REPORT

  if (auto ptr = abs_bands.find(id); ptr != abs_bands.end()) {
    const auto& [key, band] = *ptr;

    QuantumIdentifier newk = key;
    AbsorptionBand    newb = band;
    abs_bands              = {};
    AbsorptionBand& data   = abs_bands[newk];
    data                   = std::move(newb);

    if (line >= 0) {
      if (static_cast<Size>(line) >= data.lines.size()) arts::user_error("Line index out of range: {}", line);
      data.lines = {data.lines[line]};
    }
  } else {
    abs_bands = {};
  }
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsSplitByLine(AbsorptionBands& abs_bands) try {
  ARTS_TIME_REPORT

  AbsorptionBands out;
  out.reserve(count_lines(abs_bands));

  for (const auto& [key, band] : abs_bands) {
    for (const auto& line : band.lines) {
      QuantumIdentifier line_key = key;
      for (const auto& [type, value] : line.qn) {
        if (const auto [it, inserted] = line_key.state.try_emplace(type, value); not inserted and it->second != value)
          arts::user_error("The quantum number {} of a line of the band {} differs from that of the band", type, key);
      }

      const auto [it, inserted] = out.try_emplace(
          line_key, AbsorptionBand{.lines = {line}, .lineshape = band.lineshape, .cutoff = band.cutoff});
      if (not inserted) arts::user_error("Two lines have the same quantum numbers, {}", line_key);
    }
  }

  abs_bands = std::move(out);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsReadSpeciesSplitCatalog(AbsorptionBands&         abs_bands,
                                      const ArrayOfSpeciesTag& absorbtion_species,
                                      const String&            basename,
                                      const Index&             ignore_missing_) try {
  ARTS_TIME_REPORT

  abs_bands.clear();

  const bool ignore_missing = static_cast<bool>(ignore_missing_);

  const String my_base = complete_basename(basename);

  std::set<SpeciesIsotope> isotopologues;
  for (auto& spec : absorbtion_species) {
    if (spec.type == SpeciesTagType::Plain) {
      if (spec.is_joker()) {
        for (auto&& isot : Species::isotopologues(spec.Spec())) {
          if (isot.is_predefined()) continue;
          if (isot.is_joker()) continue;
          isotopologues.insert(isot);
        }
      } else {
        isotopologues.insert(spec.Isotopologue());
      }
    }
  }

  std::vector<std::string>    read_errors;
  std::vector<std::string>    file_errors;
  std::vector<SpeciesIsotope> visot(isotopologues.begin(), isotopologues.end());
#pragma omp parallel for schedule(dynamic) if (!arts_omp_in_parallel())
  for (std::size_t iisot = 0; iisot < isotopologues.size(); iisot++) {
    try {
      const auto& isot{visot[iisot]};
      String      filename{my_base + isot.FullName() + ".xml"};
      if (find_xml_file_existence(filename)) {
        AbsorptionBands other;
        xml_read_from_file(filename, other);
#pragma omp critical(abs_bandsReadSpeciesSplitCatalogInsert)
        abs_bands.insert(std::make_move_iterator(other.begin()), std::make_move_iterator(other.end()));
      } else if (not ignore_missing) {
#pragma omp critical(abs_bandsReadSpeciesSplitCatalogFileError)
        file_errors.push_back(filename);
      }
    } catch (const std::exception& e) {
#pragma omp critical(abs_bandsReadSpeciesSplitCatalogReadError)
      read_errors.emplace_back(e.what());
    }
  }
  if (file_errors.size() and read_errors.size())
    arts::user_error("Files not found:\n{}\n\nReading errors:\n{}", file_errors, read_errors);

  if (file_errors.size()) arts::user_error("Files not found:\n{}", file_errors);
  if (read_errors.size()) arts::user_error("{}", read_errors);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsReadSplit(AbsorptionBands& abs_bands, const String& dir) try {
  ARTS_TIME_REPORT

  abs_bands = {};

  std::vector<std::filesystem::path> paths;
  stdr::copy_if(std::filesystem::directory_iterator(std::filesystem::path(dir)),
                std::back_inserter(paths),
                [](auto& entry) { return entry.is_regular_file() and entry.path().extension() == ".xml"; });
  stdr::sort(paths);

  std::string error{};

#pragma omp parallel for schedule(dynamic) if (!arts_omp_in_parallel())
  for (Size i = 0; i < paths.size(); i++) {
    try {
      AbsorptionBands bands;
      xml_read_from_file(paths[i].string(), bands);
#pragma omp critical
      abs_bands.insert(std::make_move_iterator(bands.begin()), std::make_move_iterator(bands.end()));
    } catch (std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (not error.empty()) throw std::runtime_error(error);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsSaveSplit(const AbsorptionBands& abs_bands, const String& dir) try {
  ARTS_TIME_REPORT

  auto create_if_not = [](const std::filesystem::path& path) {
    if (not std::filesystem::exists(path)) { std::filesystem::create_directories(path); }
    return path;
  };

  const auto p = create_if_not(dir);

  std::unordered_map<SpeciesIsotope, AbsorptionBands> isotopologues_data;
  for (auto& [key, band] : abs_bands) { isotopologues_data[key.isot][key] = band; }

  for (const auto& [isot, bands] : isotopologues_data) {
    xml_write_to_file((p / arts::format("{}.xml", isot)).string(), bands, FileType::ascii, 0);
  }
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsSetZeeman(AbsorptionBands&      abs_bands,
                        const SpeciesIsotope& species,
                        const Numeric&        fmin,
                        const Numeric&        fmax,
                        const Index&          _on) try {
  ARTS_TIME_REPORT

  const bool on = static_cast<bool>(_on);

  for (auto& [key, band] : abs_bands) {
    if (key.isot != species) continue;

    for (auto& line : band.lines) {
      if (line.f0 >= fmin and line.f0 <= fmax) { line.z.on = on; }
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsSetCutoff(AbsorptionBands& abs_bands, const String& option, const Numeric& value) try {
  ARTS_TIME_REPORT

  const lbl::LineByLineCutoff cutoff{.type = to<LineByLineCutoffType>(option), .value = value};
  for (auto& band : abs_bands | stdv::values) band.cutoff = cutoff;
}
ARTS_METHOD_ERROR_CATCH

namespace {
//! Name the first non-finite entry of a finished line-by-line calculation.
[[noreturn]] void report_nonfinite_lines(const PropmatVector& pm,
                                         const StokvecVector& sv,
                                         const PropmatMatrix& dpm,
                                         const StokvecMatrix& dsv,
                                         const AscendingGrid& f_grid) {
  for (Size i = 0; i < pm.size(); ++i)
    for (Size j = 0; j < 7; ++j) {
      if (not std::isfinite(pm[i].data[j]))
        arts::user_error(
            "Non-finite line-by-line propagation matrix at {} Hz, component {}: {}", f_grid[i], j, pm[i].data[j]);
    }

  for (Size i = 0; i < sv.size(); ++i)
    for (Size j = 0; j < 4; ++j) {
      if (not std::isfinite(sv[i].data[j]))
        arts::user_error(
            "Non-finite line-by-line source vector at {} Hz, component {}: {}", f_grid[i], j, sv[i].data[j]);
    }

  for (Size t = 0; t < static_cast<Size>(dpm.nrows()); ++t)
    for (Size i = 0; i < static_cast<Size>(dpm.ncols()); ++i)
      for (Size j = 0; j < 7; ++j) {
        if (not std::isfinite(dpm[t, i].data[j]))
          arts::user_error(
              "Non-finite line-by-line propagation matrix derivative for "
              "Jacobian target {} at {} Hz, component {}: {}",
              t,
              f_grid[i],
              j,
              dpm[t, i].data[j]);
      }

  for (Size t = 0; t < static_cast<Size>(dsv.nrows()); ++t)
    for (Size i = 0; i < static_cast<Size>(dsv.ncols()); ++i)
      for (Size j = 0; j < 4; ++j) {
        if (not std::isfinite(dsv[t, i].data[j]))
          arts::user_error(
              "Non-finite line-by-line source vector derivative for "
              "Jacobian target {} at {} Hz, component {}: {}",
              t,
              f_grid[i],
              j,
              dsv[t, i].data[j]);
      }

  arts::user_error("Non-finite line-by-line result that no single entry accounts for");
}

/** Detect a non-finite line-by-line result once, for the whole calculation.
 *
 * Any non-finite value produced below - in a relaxation matrix, an
 * eigendecomposition, a partition function or a line shape - reaches these
 * outputs, so one reduction here replaces scanning intermediates element by
 * element in the inner code.  Summing costs a single pass and a single branch;
 * only an actual failure pays for locating the entry behind it.
 */
void check_finite_lines(const PropmatVector& pm,
                        const StokvecVector& sv,
                        const PropmatMatrix& dpm,
                        const StokvecMatrix& dsv,
                        const AscendingGrid& f_grid) {
  Numeric sum = 0.0;
  for (const auto& x : pm) sum += std::accumulate(x.data.begin(), x.data.end(), 0.0);
  for (const auto& x : sv) sum += std::accumulate(x.data.begin(), x.data.end(), 0.0);
  for (Size t = 0; t < static_cast<Size>(dpm.nrows()); ++t)
    for (Size i = 0; i < static_cast<Size>(dpm.ncols()); ++i)
      sum += std::accumulate(dpm[t, i].data.begin(), dpm[t, i].data.end(), 0.0);
  for (Size t = 0; t < static_cast<Size>(dsv.nrows()); ++t)
    for (Size i = 0; i < static_cast<Size>(dsv.ncols()); ++i)
      sum += std::accumulate(dsv[t, i].data.begin(), dsv[t, i].data.end(), 0.0);

  if (not std::isfinite(sum)) report_nonfinite_lines(pm, sv, dpm, dsv, f_grid);
}
}  // namespace

void spectral_propmatAddLines(SpectralPropmat&            spectral_propmat,
                              const AscendingGrid&        f_grid,
                              const JacobianTargets&      jac_targets,
                              const SpeciesEnum&          species,
                              const AbsorptionBands&      abs_bands,
                              const LinemixingEcsData&    abs_ecs_data,
                              const AtmPoint&             atm_point,
                              const PropagationPathPoint& path_point,
                              const Index&                no_negative_absorption) try {
  ARTS_TIME_REPORT

  PropmatVector& pm  = spectral_propmat.K;
  PropmatMatrix& dpm = spectral_propmat.dK;
  StokvecVector& sv  = spectral_propmat.nlte;
  StokvecMatrix& dsv = spectral_propmat.dnlte;

  if (lbl::adds_nlte(abs_bands, species)) spectral_propmat.nlte_on = true;

  const Size n = arts_omp_get_max_threads();
  if (n == 1 or static_cast<Size>(arts_omp_in_parallel()) or n > f_grid.size()) {
    lbl::calculate(pm,
                   sv,
                   dpm,
                   dsv,
                   f_grid,
                   Range(0, f_grid.size()),
                   jac_targets,
                   species,
                   abs_bands,
                   abs_ecs_data,
                   atm_point,
                   path_point.los,
                   no_negative_absorption);
  } else {
    const auto  f_ranges = matpack::omp_offset_count(f_grid.size(), n);
    std::string error;
#pragma omp parallel for
    for (Size i = 0; i < n; i++) {
      try {
        lbl::calculate(pm,
                       sv,
                       dpm,
                       dsv,
                       f_grid,
                       f_ranges[i],
                       jac_targets,
                       species,
                       abs_bands,
                       abs_ecs_data,
                       atm_point,
                       path_point.los,
                       no_negative_absorption);
      } catch (std::exception& e) {
#pragma omp critical
        if (error.empty()) error = e.what();
      }
    }

    if (not error.empty()) throw std::runtime_error(error);
  }

  check_finite_lines(pm, sv, dpm, dsv, f_grid);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsReadHITRAN(AbsorptionBands&     abs_bands,
                         const String&        filename,
                         const Vector2&       frequency_range,
                         const ArrayOfString& file_formatter,
                         const String&        line_strength_option,
                         const String&        zeeman_option) try {
  ARTS_TIME_REPORT

  using namespace Quantum;

  const AbsorptionBand default_band{
      .lines     = {},
      .lineshape = LineByLineLineshape::VP_LTE,
      .cutoff    = {},
  };

  const std::vector<HitranFileFormatType> format_order{std::from_range,
                                                       file_formatter | stdv::transform(to<HitranFileFormatType>)};

  const auto selection = to<HitranLineStrengthOption>(line_strength_option);

  const auto zeeman = to<HitranZeemanOption>(zeeman_option);

  const auto data = lbl::read_hitran_par(open_input_file(filename), format_order, frequency_range);

  AbsorptionBands abs_bands_tmp = {};
  for (auto& line : data) {
    auto [mapped_band, _] = abs_bands_tmp.try_emplace(global_state(global_types, line.qid), default_band);

    mapped_band->second.lines.emplace_back(line.from(selection, local_state(local_types, line.qid), zeeman));
  }

  abs_bands = std::move(abs_bands_tmp);
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsReadJPL(AbsorptionBands&             abs_bands,
                      const String&                filename,
                      const ArrayOfJplSpeciesInfo& jpl_species,
                      const Index&                 parse_letters) try {
  ARTS_TIME_REPORT

  const auto data =
      jpl_species.empty()
          ? lbl::read_jpl_lines(open_input_file(filename), Jpl::builtin_data(), parse_letters != 0)
          : lbl::read_jpl_lines(open_input_file(filename), Jpl::sorted_data(jpl_species), parse_letters != 0);

  abs_bands = {};
  for (auto& line : data) { abs_bands[line.jpl_id.qid].lines.emplace_back(line.from()); }

  for (auto& [_, band] : abs_bands) {
    band.cutoff    = {};
    band.lineshape = LineByLineLineshape::VP_LTE;
  }
}
ARTS_METHOD_ERROR_CATCH

namespace {
template <class Key, class T> const T& get_value(const Key& k, const std::unordered_map<Key, T>& m) {
  auto it = m.find(k);
  if (it == m.end()) arts::user_error("Key not found: {}", k);
  return it->second;
}

template <class Key, class T> T& get_value(const Key& k, std::unordered_map<Key, T>& m) {
  auto it = m.find(k);
  if (it == m.end()) arts::user_error("Key not found: {}", k);
  return it->second;
}
}  // namespace

void abs_bandsCheckEcs(const AbsorptionBands& abs_bands, const LinemixingEcsData& abs_ecs_data) try {
  ARTS_TIME_REPORT

  for (const auto& [band_key, band] : abs_bands) {
    switch (band.lineshape) {
      case LineByLineLineshape::VP_ECS_MAKAROV:
      case LineByLineLineshape::VP_ECS_HARTMANN: break;
      default:                                   continue;
    }

    try {
      lbl::voigt::ecs::validate_band(band_key, band);
      if (not abs_ecs_data.contains(band_key.isot))
        arts::user_error("No ECS data for isotopologue {}; see e.g. *abs_ecs_dataAddMakarov2020*", band_key.isot);
    } catch (std::exception& e) {
      throw std::runtime_error(arts::format("Invalid ECS band {}:\n{}", band_key, e.what()));
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsLineMixingAdaptation(AbsorptionBands&         abs_bands,
                                   const LinemixingEcsData& abs_ecs_data,
                                   const AtmPoint&          atm_point,
                                   const AscendingGrid&     temperatures,
                                   const QuantumIdentifier& band_key,
                                   const Index&             rosenkranz_fit_order,
                                   const Index&             polynomial_fit_degree) try {
  ARTS_TIME_REPORT

  if (temperatures.empty() or temperatures.front() <= 0.0) arts::user_error("Need a positive temperature grid");

  if (rosenkranz_fit_order != 1 and rosenkranz_fit_order != 2)
    arts::user_error("Only 1 or 2 is supported for the ordered fit");
  if (polynomial_fit_degree < 1 or polynomial_fit_degree > static_cast<Index>(temperatures.size()) - 1)
    arts::user_error("Polynomial degree must be between 1 and the number of temperatures - 1");

  auto& band = get_value(band_key, abs_bands);

  if (band.lines.empty()) return;

  lbl::voigt::ecs::validate_band(band_key, band);

  const Size K = band.lines.front().ls.single_models.size();
  const Size M = temperatures.size();
  const Size N = band.lines.size();

  lbl::voigt::ecs::ComputeData com_data({}, atm_point);
  ComplexTensor3               eqv_str(M, K, N), eqv_val(M, K, N);

  lbl::voigt::ecs::equivalent_values(
      eqv_str, eqv_val, com_data, band_key, band, abs_ecs_data.at(band_key.isot), atm_point, temperatures);
  using enum LineShapeModelVariable;
  using enum LineShapeModelType;
  using Constant::c, Constant::pi;

  band.sort(LineByLineVariable::f0);

  Matrix lbl_str(M, N);
  for (Size i = 0; i < M; i++) {
    const Numeric Q = PartitionFunctions::Q(temperatures[i], band_key.isot);
    for (Size k = 0; k < N; k++) {
      auto& line    = band.lines[k];
      lbl_str[i, k] = line.s(temperatures[i], Q) * Math::pow2(c) / (8 * pi);
    }
  }

  for (auto& line : band.lines) {
    for (auto& lsm : line.ls.single_models | stdv::values) { lsm.remove_variables<Y, G, DV>(); }
  }

  const ArrayOfSpeciesEnum specs{std::from_range, band.lines.front().ls.single_models | stdv::keys};

  ComplexTensor3 lbl_val(M, K, N);
  for (Size i = 0; i < M; i++) {
    for (Size j = 0; j < K; j++) {
      for (Size k = 0; k < N; k++) {
        auto& line = band.lines[k];
        lbl_val[i, j, k] =
            Complex{line.f0 + line.ls.single_models.at(specs[j]).D0(line.ls.T0, temperatures[i], atm_point.pressure),
                    line.ls.single_models.at(specs[j]).G0(line.ls.T0, temperatures[i], atm_point.pressure)};
      }
    }
  }

  for (Size i = 0; i < M; i++) {
    for (Size j = 0; j < K; j++) {
      stdr::sort(stdv::zip(eqv_val[i, j], eqv_str[i, j]), {}, [](const auto& x) { return std::get<0>(x).real(); });
    }
  }

  eqv_val -= lbl_val;

  for (Size j = 0; j < K; j++) eqv_str[joker, j, joker] /= lbl_str;

  eqv_val.real() /= Math::pow2(atm_point.pressure);
  eqv_val.imag() /= Math::pow3(atm_point.pressure);

  eqv_str.real() -= 1.0;
  eqv_str.real() /= Math::pow2(atm_point.pressure);
  eqv_str.imag() /= atm_point.pressure;

  using namespace Minimize;
  for (Size j = 0; j < K; j++) {
    for (Size k = 0; k < N; k++) {
      auto& spec = band.lines[k].ls.single_models.at(specs[j]);

      if (rosenkranz_fit_order >= 1) {
        auto yfit = polyfit(temperatures, eqv_str[joker, j, k].imag(), polynomial_fit_degree);
        if (not yfit) arts::user_error("Cannot fit y for line {} of band {}", k, band_key);
        spec.data[Y] = {POLY, *yfit};
      }

      if (rosenkranz_fit_order >= 2) {
        auto gfit = polyfit(temperatures, eqv_str[joker, j, k].real(), polynomial_fit_degree);
        if (not gfit) arts::user_error("Cannot fit g for line {} of band {}", k, band_key);
        spec.data[G] = {POLY, *gfit};

        auto dfit = polyfit(temperatures, eqv_val[joker, j, k].real(), polynomial_fit_degree);
        if (not dfit) arts::user_error("Cannot fit dv for line {} of band {}", k, band_key);
        spec.data[DV] = {POLY, *dfit};
      }
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void abs_bandsReadSpeciesSplitARTSCAT(AbsorptionBands&         abs_bands,
                                      const ArrayOfSpeciesTag& absorbtion_species,
                                      const String&            basename,
                                      const Index&             ignore_missing_,
                                      const Index&             pure_species_) try {
  ARTS_TIME_REPORT

  Array<ArrayOfArtscatMeta> meta;

  const bool ignore_missing = static_cast<bool>(ignore_missing_);
  const bool pure_species   = static_cast<bool>(pure_species_);

  abs_bands.clear();

  const String my_base = complete_basename(basename);

  std::vector<std::string> file_errors;

  if (pure_species) {
    std::set<SpeciesEnum> specieses;
    for (auto& spec : absorbtion_species) {
      if (spec.type == SpeciesTagType::Plain) { specieses.insert(spec.Spec()); }
    }

    std::vector<SpeciesEnum> vspecieses(specieses.begin(), specieses.end());
    for (std::size_t ispec = 0; ispec < specieses.size(); ispec++) {
      const auto& spec{vspecieses[ispec]};
      String      filename{my_base + String{toString(spec)} + ".xml"};
      if (find_xml_file_existence(filename)) {
        xml_read_from_file(filename, meta.emplace_back());
      } else if (not ignore_missing) {
        file_errors.push_back(filename);
      }
    }
  } else {
    std::set<SpeciesIsotope> isotopologues;
    for (auto& spec : absorbtion_species) {
      if (spec.type == SpeciesTagType::Plain) {
        if (spec.is_joker()) {
          for (auto&& isot : Species::isotopologues(spec.Spec())) {
            if (isot.is_predefined()) continue;
            if (isot.is_joker()) continue;
            isotopologues.insert(isot);
          }
        } else {
          isotopologues.insert(spec.Isotopologue());
        }
      }
    }

    std::vector<SpeciesIsotope> visot(isotopologues.begin(), isotopologues.end());
    for (std::size_t iisot = 0; iisot < isotopologues.size(); iisot++) {
      const auto& isot{visot[iisot]};
      String      filename{my_base + isot.FullName() + ".xml"};
      if (find_xml_file_existence(filename)) {
        xml_read_from_file(filename, meta.emplace_back());
      } else if (not ignore_missing) {
        file_errors.push_back(filename);
      }
    }
  }

  if (not file_errors.empty()) arts::user_error("Files not found:\n{:B,}", file_errors);

  for (auto& am : meta) {
    for (auto& m : am) { abs_bands[std::move(m.quantumidentity)].emplace_back(std::move(m.data)); }
  }
}
ARTS_METHOD_ERROR_CATCH

namespace {
//! The line-by-line wind derivatives are frequency derivatives
std::vector<bool> wind_targets(const JacobianTargets& jac_targets) {
  std::vector<bool> wind(jac_targets.target_count(), false);
  for (auto& atm_target : jac_targets.atm) wind[atm_target.target_pos] = Atm::is_wind(atm_target.type);
  return wind;
}

void sumup_zeeman(PropmatVectorView        spectral_propmat,
                  PropmatMatrixView        spectral_propmat_jac,
                  VectorView               dispersion,
                  MatrixView               dispersion_jac,
                  ComplexVectorView        pm,
                  ComplexMatrixView        dpm,
                  const AbsorptionBands&   abs_bands,
                  const ConstVectorView&   freq_grid,
                  const JacobianTargets&   jac_targets,
                  const AtmPoint&          atm_point,
                  const SpeciesEnum&       species,
                  const Index&             no_negative_absorption,
                  const Vector3&           mag,
                  const Vector2&           los,
                  const ZeemanPolarization pol) {
  using namespace lbl::zeeman;

  pm  = 0;
  dpm = 0;
  lbl::voigt::lte::calculate(
      pm, dpm, abs_bands, freq_grid, jac_targets, atm_point, pol, species, no_negative_absorption);
  const Propmat npm     = norm_view(pol, mag, los);
  const Propmat dnpm_du = dnorm_view_du(pol, mag, los);
  const Propmat dnpm_dv = dnorm_view_dv(pol, mag, los);
  const Propmat dnpm_dw = dnorm_view_dw(pol, mag, los);

  for (Size i = 0; i < pm.size(); i++) {
    spectral_propmat[i] += scale(npm, pm[i]);
    dispersion[i]       += npm.A() * dispersion_from_imag_absorption(freq_grid[i], pm[i].imag());

    for (auto& atm_target : jac_targets.atm) {
      const Size j    = atm_target.target_pos;
      const bool wind = Atm::is_wind(atm_target.type);

      std::visit(
          [&, &x = spectral_propmat_jac[j, i], &y = dispersion_jac[j, i]]<typename T>(const T& type) {
            if constexpr (std::same_as<T, AtmKey>) {
              if (type == AtmKey::mag_u) {
                x += scale(npm, dnpm_du, pm[i], dpm[j, i]);
                return;
              }
              if (type == AtmKey::mag_v) {
                x += scale(npm, dnpm_dv, pm[i], dpm[j, i]);
                return;
              }
              if (type == AtmKey::mag_w) {
                x += scale(npm, dnpm_dw, pm[i], dpm[j, i]);
                return;
              }
            }
            x += scale(npm, dpm[j, i]);
            y += npm.A() * (wind ? ddispersion_from_imag_absorption_df(freq_grid[i], pm[i].imag(), dpm[j, i].imag())
                                 : dispersion_from_imag_absorption(freq_grid[i], dpm[j, i].imag()));
          },
          atm_target.type);
    }

    for (auto& line_target : jac_targets.line) {
      const Size j                = line_target.target_pos;
      spectral_propmat_jac[j, i] += scale(npm, dpm[j, i]);
      dispersion_jac[j, i]       -= npm.A() * dpm[j, i].imag();
    }
  }
}
}  // namespace

void spectral_propmatAddVoigtLTE(SpectralPropmat&            spectral_propmat_,
                                 Vector&                     dispersion,
                                 Matrix&                     dispersion_jac,
                                 const AscendingGrid&        freq_grid,
                                 const JacobianTargets&      jac_targets,
                                 const SpeciesEnum&          species,
                                 const AbsorptionBands&      abs_bands,
                                 const AtmPoint&             atm_point,
                                 const PropagationPathPoint& path_point,
                                 const Index&                no_negative_absorption) try {
  ARTS_TIME_REPORT

  PropmatVector& spectral_propmat     = spectral_propmat_.K;
  PropmatMatrix& spectral_propmat_jac = spectral_propmat_.dK;

  using enum ZeemanPolarization;

  //! FIXME: these should be part of workspace once things work?
  dispersion.resize(freq_grid.size());
  dispersion_jac.resize(jac_targets.target_count(), freq_grid.size());
  dispersion     = 0;
  dispersion_jac = 0;

  const Size nf = freq_grid.size();
  const Size nt = spectral_propmat_jac.nrows();
  if (nf == 0) return;

  ComplexVector pm(nf, 0.0);
  ComplexMatrix dpm(nt, nf, 0.0);

  bool has_zeeman = lbl::voigt::lte::calculate(
      pm, dpm, abs_bands, freq_grid, jac_targets, atm_point, no, species, no_negative_absorption);

  const auto wind = wind_targets(jac_targets);
  for (Size i = 0; i < nf; i++) {
    spectral_propmat[i] += Propmat{pm[i].real()};
    dispersion[i]       += dispersion_from_imag_absorption(freq_grid[i], pm[i].imag());
    for (Size j = 0; j < nt; ++j) {
      spectral_propmat_jac[j, i] += Propmat{dpm[j, i].real()};
      dispersion_jac[j, i] += wind[j]
                                  ? ddispersion_from_imag_absorption_df(freq_grid[i], pm[i].imag(), dpm[j, i].imag())
                                  : dispersion_from_imag_absorption(freq_grid[i], dpm[j, i].imag());
    }
  }

  if (has_zeeman) {
    const auto mag = atm_point.mag;
    const auto los = path_point.los;
    for (auto pol : {sm, sp, pi}) {
      sumup_zeeman(spectral_propmat,
                   spectral_propmat_jac,
                   dispersion,
                   dispersion_jac,
                   pm,
                   dpm,
                   abs_bands,
                   freq_grid,
                   jac_targets,
                   atm_point,
                   species,
                   no_negative_absorption,
                   mag,
                   los,
                   pol);
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void single_propmatInit(Propmat&               single_propmat,
                        PropmatVector&         single_propmat_jac,
                        Stokvec&               single_nlte_srcvec,
                        StokvecVector&         single_nlte_srcvec_jac,
                        Numeric&               single_dispersion,
                        Vector&                single_dispersion_jac,
                        const JacobianTargets& jac_targets) try {
  ARTS_TIME_REPORT

  const Size nt = jac_targets.target_count();

  single_propmat = Propmat{};
  single_propmat_jac.resize(nt);
  single_propmat_jac = Propmat{};

  single_nlte_srcvec = Stokvec{};
  single_nlte_srcvec_jac.resize(nt);
  single_nlte_srcvec_jac = Stokvec{};

  single_dispersion = 0;
  single_dispersion_jac.resize(nt);
  single_dispersion_jac = 0;
}
ARTS_METHOD_ERROR_CATCH

void single_propmatAddVoigtLTE(Propmat&                    single_propmat,
                               PropmatVector&              single_propmat_jac,
                               Numeric&                    single_dispersion,
                               Vector&                     single_dispersion_jac,
                               const Numeric&              frequency,
                               const JacobianTargets&      jac_targets,
                               const SpeciesEnum&          species,
                               const AbsorptionBands&      abs_bands,
                               const AtmPoint&             atm_point,
                               const PropagationPathPoint& path_point,
                               const Index&                no_negative_absorption) try {
  ARTS_TIME_REPORT

  using enum ZeemanPolarization;

  const Size nt = jac_targets.target_count();

  if (single_propmat_jac.size() != nt or single_dispersion_jac.size() != nt)
    arts::user_error(
        "Expected {} Jacobian targets, got single_propmat_jac of size {} and single_dispersion_jac of size {}.  "
        "Did you call single_propmatInit?",
        nt,
        single_propmat_jac.size(),
        single_dispersion_jac.size());

  Complex       pm_(0.0);
  ComplexVector dpm_(nt, 0.0);

  ComplexVectorView     pm(pm_);
  ComplexMatrixView     dpm = dpm_.view_as(nt, 1);
  const ConstVectorView freq_grid(frequency);
  PropmatVectorView     spectral_propmat{single_propmat};
  PropmatMatrixView     spectral_propmat_jac{single_propmat_jac.view_as(nt, 1)};
  VectorView            dispersion{single_dispersion};
  MatrixView            dispersion_jac{single_dispersion_jac.view_as(nt, 1)};

  bool has_zeeman = lbl::voigt::lte::calculate(
      pm, dpm, abs_bands, freq_grid, jac_targets, atm_point, no, species, no_negative_absorption);

  const auto wind = wind_targets(jac_targets);
  for (Size i = 0; i < pm.size(); i++) {
    spectral_propmat[i] += Propmat{pm[i].real()};
    dispersion[i]       += dispersion_from_imag_absorption(frequency, pm[i].imag());
    for (Size j = 0; j < nt; ++j) {
      spectral_propmat_jac[j, i] += Propmat{dpm[j, i].real()};
      dispersion_jac[j, i] += wind[j] ? ddispersion_from_imag_absorption_df(frequency, pm[i].imag(), dpm[j, i].imag())
                                      : dispersion_from_imag_absorption(frequency, dpm[j, i].imag());
    }
  }

  if (has_zeeman) {
    const auto mag = atm_point.mag;
    const auto los = path_point.los;
    for (auto pol : {sm, sp, pi}) {
      sumup_zeeman(spectral_propmat,
                   spectral_propmat_jac,
                   dispersion,
                   dispersion_jac,
                   pm,
                   dpm,
                   abs_bands,
                   freq_grid,
                   jac_targets,
                   atm_point,
                   species,
                   no_negative_absorption,
                   mag,
                   los,
                   pol);
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void spectral_propmatMemoryIntensiveAddVoigtLTE(SpectralPropmat&            spectral_propmat_,
                                                Vector&                     spectral_dispersion,
                                                Matrix&                     spectral_dispersion_jac,
                                                const AscendingGrid&        f_grid,
                                                const JacobianTargets&      jac_targets,
                                                const SpeciesEnum&          species,
                                                const AbsorptionBands&      abs_bands,
                                                const AtmPoint&             atm_point,
                                                const PropagationPathPoint& path_point,
                                                const Index&                no_negative_absorption_) try {
  ARTS_TIME_REPORT

  PropmatVector& spectral_propmat     = spectral_propmat_.K;
  PropmatMatrix& spectral_propmat_jac = spectral_propmat_.dK;

  using namespace lbl::voigt::lte;

  const bool no_negative_absorption = static_cast<bool>(no_negative_absorption_);
  const Size m                      = jac_targets.target_count();
  const Size n                      = f_grid.size();

  //! FIXME: these should be part of workspace once things work?
  spectral_dispersion.resize(n);
  spectral_dispersion_jac.resize(m, n);
  spectral_dispersion     = 0;
  spectral_dispersion_jac = 0;

  const auto [df, it, ip] = [m, &jac_targets]() {
    std::vector<bool> v(m, false);
    Size              it = 0;
    Size              ip = 0;

    for (const auto& target : jac_targets.atm) {
      const Size pos = target.target_pos;
      v[pos]         = Atm::is_wind(target.type);
      if (Atm::is_temperature(target.type)) it = pos + 1;
      if (target.type == AtmKeyVal{AtmKey::p}) ip = pos + 1;
    }

    return std::tuple{v, it, ip};
  }();

  const auto types = lbl::get_cutoff_types_and_values(abs_bands);

  Matrix        data{};
  ComplexMatrix res(n, m + 1);
  bool          first = true;
  for (ZeemanPolarization pol : enumtyps::ZeemanPolarizationTypes) {
    for (auto& type : types) {
      const auto flat =
          lbl::flatter_view(abs_bands, pol, [species, type](const QuantumIdentifier& key, const AbsorptionBand& band) {
            return band.lineshape == LineByLineLineshape::VP_LTE and
                   (species == "AIR"_spec or key.isot.spec == species) and band.cutoff == type;
          });

      matrix::prepare(data, atm_point, flat, jac_targets, pol);

      if (data.empty()) continue;

      if (not first) res = 0.0;
      first = false;

      if (type.type != LineByLineCutoffType::None) {
        matrix::sort(data);
        matrix::sumup(res, data, f_grid, type.value, df);
      } else {
        matrix::sumup(res, data, f_grid, df);
      }

      matrix::str_scale(res, atm_point, f_grid, df, it, ip);

      const Propmat npm = lbl::zeeman::norm_view(pol, atm_point.mag, path_point.los);

      if (no_negative_absorption) {
        for (Size i = 0; i < n; i++) {
          if (res[i, 0].real() < 0) res[i] = 0.0;
        }
      }

      for (Size i = 0; i < n; i++) {
        auto v                  = res[i];
        spectral_propmat[i]    += lbl::zeeman::scale(npm, v[0]);
        spectral_dispersion[i] += npm.A() * dispersion_from_imag_absorption(f_grid[i], v[0].imag());
      }

      for (auto& atm_target : jac_targets.atm) {
        std::visit(
            [&, j = atm_target.target_pos]<typename T>(const T& type) {
              if constexpr (std::same_as<T, AtmKey>) {
                if (type == AtmKey::mag_u) {
                  const Propmat dnpm_du = lbl::zeeman::dnorm_view_du(pol, atm_point.mag, path_point.los);
                  for (Size i = 0; i < n; i++) {
                    spectral_propmat_jac[j, i] += lbl::zeeman::scale(npm, dnpm_du, res[i, 0], res[i, j + 1]);
                  }
                  return;
                }
                if (type == AtmKey::mag_v) {
                  const Propmat dnpm_dv = lbl::zeeman::dnorm_view_dv(pol, atm_point.mag, path_point.los);
                  for (Size i = 0; i < n; i++) {
                    spectral_propmat_jac[j, i] += lbl::zeeman::scale(npm, dnpm_dv, res[i, 0], res[i, j + 1]);
                  }
                  return;
                }
                if (type == AtmKey::mag_w) {
                  const Propmat dnpm_dw = lbl::zeeman::dnorm_view_dw(pol, atm_point.mag, path_point.los);
                  for (Size i = 0; i < n; i++) {
                    spectral_propmat_jac[j, i] += lbl::zeeman::scale(npm, dnpm_dw, res[i, 0], res[i, j + 1]);
                  }
                  return;
                }
              }

              for (Size i = 0; i < n; i++) {
                auto v                      = res[i];
                spectral_propmat_jac[j, i] += lbl::zeeman::scale(npm, v[j + 1]);
                spectral_dispersion_jac[j, i] +=
                    npm.A() * (df[j] ? ddispersion_from_imag_absorption_df(f_grid[i], v[0].imag(), v[j + 1].imag())
                                     : dispersion_from_imag_absorption(f_grid[i], v[j + 1].imag()));
              }
            },
            atm_target.type);
      }

      for (const auto& line_target : jac_targets.line) {
        const Size j = line_target.target_pos;
        for (Size i = 0; i < n; i++) {
          auto v                         = res[i];
          spectral_propmat_jac[j, i]    += lbl::zeeman::scale(npm, v[j + 1]);
          spectral_dispersion_jac[j, i] += npm.A() * dispersion_from_imag_absorption(f_grid[i], v[j + 1].imag());
        }
      }
    }
  }
}
ARTS_METHOD_ERROR_CATCH
