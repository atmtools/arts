#include "obsel.h"

#include <debug.h>

#include <algorithm>
#include <array>
#include <format>
#include <limits>
#include <numeric>
#include <ranges>
#include <utility>

namespace sensor {
bool SparseStokvec::operator==(const SparseStokvec& other) const {
  return (irow == other.irow) and (icol == other.icol);
}

bool SparseStokvec::operator!=(const SparseStokvec& other) const { return not(*this == other); }

bool SparseStokvec::operator<(const SparseStokvec& other) const {
  if (irow < other.irow) return true;
  if (irow > other.irow) return false;
  return icol < other.icol;
}

bool SparseStokvec::operator<=(const SparseStokvec& other) const { return (*this < other) or (*this == other); }

bool SparseStokvec::operator>(const SparseStokvec& other) const {
  if (irow > other.irow) return true;
  if (irow < other.irow) return false;
  return icol > other.icol;
}

bool SparseStokvec::operator>=(const SparseStokvec& other) const { return (*this > other) or (*this == other); }

namespace {
//! The first run that does not lie before row i and column j: in an earlier row, or at or before column j in row i
auto first_after(auto& runs, Size i, Size j) {
  return stdr::partition_point(
      runs, [i, j](const SparseStokvecMatrix::Run& r) { return r.ip < i or (r.ip == i and r.f0 <= j); });
}

//! Whether run r has the weight at row i and column j, given that it starts at or before column j
bool holds(const SparseStokvecMatrix::Run& r, Size i, Size j) { return r.ip == i and j < r.f0 + r.n; }
}  // namespace

bool SparseStokvecMatrix::operator==(const SparseStokvecMatrix& other) const {
  return rows == other.rows and cols == other.cols and run_data == other.run_data and value_data == other.value_data;
}

bool SparseStokvecMatrix::operator!=(const SparseStokvecMatrix& other) const { return not(*this == other); }

SparseStokvecMatrix::SparseStokvecMatrix(const StokvecMatrix& m) : rows(m.nrows()), cols(m.ncols()) {
  for (Size i = 0; i < rows; ++i) {
    for (Size j = 0; j < cols; ++j) {
      if (not m[i, j].is_zero()) push_back(i, j, m[i, j]);
    }
  }
}

SparseStokvecMatrix& SparseStokvecMatrix::operator=(const StokvecMatrix& m) { return *this = SparseStokvecMatrix(m); }

void SparseStokvecMatrix::reserve(Size nruns, Size nvalues) {
  run_data.reserve(nruns);
  value_data.reserve(nvalues);
}

void SparseStokvecMatrix::push_back(Size i, Size j, const Stokvec& v) {
  if (not run_data.empty()) {
    Run& last = run_data.back();
    if (i < last.ip or (i == last.ip and j < last.f0 + last.n))
      arts::user_error(
          "Cannot append a weight at row {} and column {} after one at row {} and column {}, the weights must be in the order of row and then column",
          i,
          j,
          last.ip,
          last.f0 + last.n - 1);

    if (i == last.ip and j == last.f0 + last.n) {
      last.n++;
      value_data.push_back(v);
      return;
    }
  }

  run_data.push_back({.ip = i, .f0 = j, .n = 1, .start = value_data.size()});
  value_data.push_back(v);
}

Stokvec& SparseStokvecMatrix::operator[](Size i, Size j) {
  const auto next = first_after(run_data, i, j);
  const auto inr  = static_cast<Size>(next - run_data.begin());
  Run*       prev = inr == 0 ? nullptr : &run_data[inr - 1];

  if (prev and holds(*prev, i, j)) return value_data[prev->start + (j - prev->f0)];

  //! The new weight goes after all of the runs before it
  const Size pos = prev ? prev->start + prev->n : 0;
  value_data.insert(value_data.begin() + pos, Stokvec{0.0, 0.0, 0.0, 0.0});
  for (Size k = inr; k < run_data.size(); k++) run_data[k].start++;

  const bool extends_prev = prev and prev->ip == i and prev->f0 + prev->n == j;
  const bool extends_next = inr < run_data.size() and run_data[inr].ip == i and run_data[inr].f0 == j + 1;

  if (extends_prev and extends_next) {
    prev->n += 1 + run_data[inr].n;
    run_data.erase(run_data.begin() + inr);
  } else if (extends_prev) {
    prev->n++;
  } else if (extends_next) {
    Run& r = run_data[inr];
    r.f0   = j;
    r.n++;
    r.start = pos;
  } else {
    run_data.insert(run_data.begin() + inr, {.ip = i, .f0 = j, .n = 1, .start = pos});
  }

  return value_data[pos];
}

Stokvec SparseStokvecMatrix::operator[](Size i, Size j) const {
  const auto next = first_after(run_data, i, j);
  if (next == run_data.begin()) return {};

  const Run& r = *std::prev(next);
  if (not holds(r, i, j)) return {};
  return value_data[r.start + (j - r.f0)];
}

std::vector<SparseStokvec> SparseStokvecMatrix::entries() const {
  std::vector<SparseStokvec> out;
  out.reserve(value_data.size());
  for (const auto& r : run_data) {
    for (Size k = 0; k < r.n; k++) out.push_back({.irow = r.ip, .icol = r.f0 + k, .data = value_data[r.start + k]});
  }
  return out;
}

SparseStokvecMatrix::operator StokvecMatrix() const {
  StokvecMatrix m(rows, cols, Stokvec{0.0, 0.0, 0.0, 0.0});
  for (const auto& r : run_data) {
    for (Size k = 0; k < r.n; k++) m[r.ip, r.f0 + k] = value_data[r.start + k];
  }
  return m;
}

void normalize(SparseStokvecMatrix& w, Stokvec pol) {
  auto          values = w.values();
  const Stokvec x      = std::accumulate(values.begin(), values.end(), Stokvec{});

  if (pol.is_polarized() and not x.is_polarized())
    arts::user_error(
        R"(The weights receive no polarization, so they cannot be normalized to the polarized {:B,}.

Normalization scales the weights and does not change their polarization.
Set the polarization of a channel when building the sensor instead.
)",
        pol);

  const Numeric polarized_x   = std::hypot(x.Q(), x.U(), x.V());
  const Numeric polarized_pol = std::hypot(pol.Q(), pol.U(), pol.V());

  Numeric scale = 0.0;
  if (x.I() != 0.0 and pol.I() != 0.0) {
    scale = std::abs(pol.I() / x.I());
  } else if (polarized_x != 0.0 and polarized_pol != 0.0) {
    scale = polarized_pol / polarized_x;
  } else {
    arts::user_error("Cannot normalize the summed weights {:B,} to {:B,}", x, pol);
  }

  for (auto& v : values) v *= scale;
}

WeightRuns geometry_weights(const SparseStokvecMatrix& w, Size ip) {
  assert(ip < static_cast<Size>(w.nrows()));

  const auto runs = w.runs();
  const auto b    = stdr::partition_point(runs, [ip](const SparseStokvecMatrix::Run& r) { return r.ip < ip; });
  const auto e    = std::partition_point(b, runs.end(), [ip](const SparseStokvecMatrix::Run& r) { return r.ip == ip; });
  return {.runs = {b, e}, .values = w.values()};
}

Numeric sumup(const SparseStokvecMatrix& w, const Stokvec& i, Size ip) {
  const auto ws  = geometry_weights(w, ip);
  Numeric    sum = 0.0;
  for (const auto& r : ws.runs) {
    for (Size k = 0; k < r.n; k++) sum += dot(i, ws.values[r.start + k]);
  }
  return sum;
}

Numeric sumup(const SparseStokvecMatrix& w, const StokvecConstVectorView& i, Size ip) {
  assert(static_cast<Index>(i.size()) == w.ncols());

  return sumup(geometry_weights(w, ip), i);
}

void sumup(VectorView out, const SparseStokvecMatrix& w, const StokvecConstMatrixView& j, Size ip) {
  sumup(out, geometry_weights(w, ip), j);
}

Numeric sumup(const WeightRuns& w, const StokvecConstVectorView& i) {
  const StokvecConstVectorView values{
      matpack::mdview_t<const Stokvec, 1>{w.values.data(), std::array{static_cast<Index>(w.values.size())}}};

  Numeric sum = 0.0;
  for (const auto& r : w.runs) {
    assert(r.f0 + r.n <= i.size());

    //! The radiance and the weights of a run are contiguous, so the run is one dot of their elements
    sum += dot(rtepack::elements(i[Range(r.f0, r.n)]).view_as(4 * r.n),
               rtepack::elements(values[Range(r.start, r.n)]).view_as(4 * r.n));
  }
  return sum;
}

void sumup(VectorView out, const WeightRuns& w, const StokvecConstMatrixView& j) {
  // j is a matrix of shape frequencies x JACS
  assert(out.size() == static_cast<Size>(j.ncols()));

  for (const auto& r : w.runs) {
    assert(r.f0 + r.n <= static_cast<Size>(j.nrows()));
    for (Size k = 0; k < r.n; k++) {
      const auto     jac = j[r.f0 + k];
      const Stokvec& v   = w.values[r.start + k];
      for (Size ij = 0; ij < out.size(); ij++) out[ij] += dot(jac[ij], v);
    }
  }
}

void atomic_sumup(VectorView out, const WeightRuns& w, const StokvecConstMatrixView& j) {
  assert(out.size() == static_cast<Size>(j.ncols()));

  for (Size ij = 0; ij < out.size(); ij++) {
    Numeric sum = 0.0;
    for (const auto& r : w.runs) {
      for (Size k = 0; k < r.n; k++) sum += dot(j[r.f0 + k, ij], w.values[r.start + k]);
    }

    Numeric& x = out[ij];
#pragma omp atomic
    x += sum;
  }
}

SparseStokvecMatrix embed(
    const SparseStokvecMatrix& w, Size nrows, Size ncols, Size row_offset, std::span<const Size> col_map) {
  return embed(SparseStokvecMatrix{w}, nrows, ncols, row_offset, col_map);
}

SparseStokvecMatrix embed(
    SparseStokvecMatrix&& w, Size nrows, Size ncols, Size row_offset, std::span<const Size> col_map) {
  if (static_cast<Size>(w.nrows()) + row_offset > nrows or static_cast<Size>(w.ncols()) != col_map.size())
    arts::user_error("Cannot place weights of shape {:B,} at row {} of a {} by {} matrix with {} column indices",
                     w.shape(),
                     row_offset,
                     nrows,
                     ncols,
                     col_map.size());

  //! The values keep their order, as the columns keep theirs; a run splits where the new columns are not contiguous
  SparseStokvecMatrix out(nrows, ncols);
  out.value_data = std::move(w.value_data);
  out.run_data.reserve(w.run_data.size());
  for (const auto& r : w.run_data) {
    for (Size k0 = 0, k = 1; k <= r.n; k++) {
      if (k < r.n and col_map[r.f0 + k] == col_map[r.f0 + k - 1] + 1) continue;
      out.run_data.push_back({.ip = r.ip + row_offset, .f0 = col_map[r.f0 + k0], .n = k - k0, .start = r.start + k0});
      k0 = k;
    }
  }
  w = SparseStokvecMatrix{};
  return out;
}

}  // namespace sensor

void xml_io_stream<SensorPosLos>::write(std::ostream&       os,
                                        const SensorPosLos& x,
                                        bofstream*          pbofs,
                                        std::string_view    name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  if (pbofs) {
    put({&x, 1}, pbofs);
  } else {
    arts::println(os, "{:IO}", x);
  }

  tag.write_to_end_stream(os);
}

void xml_io_stream<SensorPosLos>::read(std::istream& is, SensorPosLos& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  if (pbifs) {
    get({&x, 1}, pbifs);
  } else {
    parse({&x, 1}, is);
  }

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}

void xml_io_stream<SensorPosLos>::put(std::span<const SensorPosLos> x, bofstream* pbofs) {
  xml_io_stream<Numeric>::put(std::span{reinterpret_cast<const Numeric*>(x.data()), x.size() * 5}, pbofs);
}

void xml_io_stream<SensorPosLos>::get(std::span<SensorPosLos> x, bifstream* pbifs) {
  xml_io_stream<Numeric>::get(std::span{reinterpret_cast<Numeric*>(x.data()), x.size() * 5}, pbifs);
}

void xml_io_stream<SensorPosLos>::parse(std::span<SensorPosLos> x, std::istream& is) {
  xml_io_stream<Numeric>::parse(std::span{reinterpret_cast<Numeric*>(x.data()), x.size() * 5}, is);
}

void xml_io_stream<sensor::SparseStokvec>::put(std::span<const sensor::SparseStokvec> x, bofstream* pbofs) {
  for (auto& elem : x) {
    xml_io_stream<Size>::put({&elem.irow, 1}, pbofs);
    xml_io_stream<Size>::put({&elem.icol, 1}, pbofs);
    xml_io_stream<Numeric>::put({elem.data.data_handle(), 4}, pbofs);
  }
}

void xml_io_stream<sensor::SparseStokvec>::write(std::ostream&                os,
                                                 const sensor::SparseStokvec& x,
                                                 bofstream*                   pbofs,
                                                 std::string_view             name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  if (pbofs) {
    put({&x, 1}, pbofs);
  } else {
    arts::println(os, "{:IO}", x);
  }

  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::SparseStokvec>::get(std::span<sensor::SparseStokvec> x, bifstream* pbifs) {
  for (auto& elem : x) {
    xml_io_stream<Size>::get({&elem.irow, 1}, pbifs);
    xml_io_stream<Size>::get({&elem.icol, 1}, pbifs);
    xml_io_stream<Numeric>::get({elem.data.data_handle(), 4}, pbifs);
  }
}

void xml_io_stream<sensor::SparseStokvec>::parse(std::span<sensor::SparseStokvec> x, std::istream& is) {
  for (auto& v : x) { is >> v.irow >> v.icol >> v.data; }
}

void xml_io_stream<sensor::SparseStokvec>::read(std::istream& is, sensor::SparseStokvec& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  if (pbifs) {
    get({&x, 1}, pbifs);
  } else {
    parse({&x, 1}, is);
  }

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}

void xml_io_stream<sensor::SparseStokvecMatrix>::write(std::ostream&                      os,
                                                       const sensor::SparseStokvecMatrix& x,
                                                       bofstream*                         pbofs,
                                                       std::string_view                   name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.nrows(), pbofs);
  xml_write_to_stream(os, x.ncols(), pbofs);
  xml_write_to_stream(os, x.entries(), pbofs);

  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::SparseStokvecMatrix>::read(std::istream&                is,
                                                      sensor::SparseStokvecMatrix& x,
                                                      bifstream*                   pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  Index                              nr, nc;
  std::vector<sensor::SparseStokvec> vector;

  xml_read_from_stream(is, nr, pbifs);
  xml_read_from_stream(is, nc, pbifs);
  xml_read_from_stream(is, vector, pbifs);

  x = sensor::SparseStokvecMatrix(nr, nc);
  x.reserve(0, vector.size());
  for (const auto& w : vector) x.push_back(w.irow, w.icol, w.data);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
