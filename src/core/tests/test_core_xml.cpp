#include <matpack.h>
#include <xml.h>

#include <fstream>
#include <numeric>

namespace {
template <typename T> void test_basic(const std::string& fn) try {
  const auto n = static_cast<T>(3.14);
  xml_write_to_file_base(fn + fn + "test.xml", n, FileType::ascii);
  T n_read{};
  xml_read_from_file_base(fn + fn + "test.xml", n_read);
  arts::println("{} --- {} vs {}", xml_io_stream<T>::type_name, n, n_read);

  if (n != n_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", n, FileType::binary);
  T n_read_bin{};
  xml_read_from_file_base(fn + "testbin.xml", n_read_bin);
  arts::println("{} --- {} vs {}", xml_io_stream<T>::type_name, n, n_read_bin);

  if (n != n_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_string(const std::string& fn) try {
  const String s = "Hello, XML!";
  xml_write_to_file_base(fn + "test.xml", s, FileType::ascii);
  String s_read;
  xml_read_from_file_base(fn + "test.xml", s_read);
  arts::println(R"({} --- "{}" vs "{}")", xml_io_stream<String>::type_name, s, s_read);

  if (s != s_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", s, FileType::binary);
  String s_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", s_read_bin);
  arts::println(R"({} --- "{}" vs "{}")", xml_io_stream<String>::type_name, s, s_read_bin);
  if (s != s_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

template <typename T> void test_basic_array(const std::string& fn) try {
  const Array<T> arr{static_cast<T>(1.2), static_cast<T>(2.4), static_cast<T>(3.8)};
  xml_write_to_file_base(fn + "test.xml", arr, FileType::ascii);
  Array<T> arr_read;
  xml_read_from_file_base(fn + "test.xml", arr_read);
  arts::println(
      R"({}<{}> --- {:B,} vs {:B,})", xml_io_stream<Array<T>>::type_name, xml_io_stream<T>::type_name, arr, arr_read);

  if (arr != arr_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", arr, FileType::binary);
  Array<T> arr_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", arr_read_bin);
  arts::println(R"({}<{}> --- {:B,} vs {:B,})",
                xml_io_stream<Array<T>>::type_name,
                xml_io_stream<T>::type_name,
                arr,
                arr_read_bin);

  if (arr != arr_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_array_string(const std::string& fn) try {
  const Array<String> s = {"Hello", "my", "XML!"};
  xml_write_to_file_base(fn + "test.xml", s, FileType::ascii);
  Array<String> s_read;
  xml_read_from_file_base(fn + "test.xml", s_read);
  arts::println(R"(Array<{}> --- "{}" vs "{}")", xml_io_stream<String>::type_name, s, s_read);

  if (s != s_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", s, FileType::binary);
  Array<String> s_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", s_read_bin);
  arts::println(R"(Array<{}> --- "{}" vs "{}")", xml_io_stream<String>::type_name, s, s_read_bin);
  if (s != s_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_vector(const std::string& fn) try {
  const Vector x{1, 2, 3, 4, 5.5};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  Vector x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Vector>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  Vector x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Vector>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_matrix(const std::string& fn) try {
  const Matrix x = Vector{1, 2, 3, 4, 5.5, 3.2}.reshape(3, 2);
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  Matrix x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<Matrix>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  Matrix x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<Matrix>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_tensor3(const std::string& fn) try {
  const Tensor3 x = Vector{1, 2, 3, 4, 5.5, 3.2, 1, 2, 3, 4, 5.5, 3.2}.reshape(3, 2, 2);
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  Tensor3 x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<Tensor3>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  Tensor3 x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<Tensor3>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_complex_vector(const std::string& fn) try {
  const ComplexVector x{1 + 2i, 2 + 5i, 3 + 5i, 4 + 12i, 5.5 - 32i};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  ComplexVector x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<ComplexVector>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  ComplexVector x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<ComplexVector>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_complex_matrix(const std::string& fn) try {
  const ComplexMatrix x = ComplexVector{1 + 2i, 2 + 5i, 3 + 5i, 4 + 12i, 5.5 - 32i, 32 - 90i}.reshape(3, 2);
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  ComplexMatrix x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<ComplexMatrix>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  ComplexMatrix x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<ComplexMatrix>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_complex_tensor3(const std::string& fn) try {
  const ComplexTensor3 x =
      ComplexVector{
          1 + 2i, 2 + 5i, 3 + 5i, 4 + 12i, 5.5 - 32i, 32 - 90i, 1 + 2i, 2 + 5i, 3 + 5i, 4 + 12i, 5.5 - 32i, 32 - 90i}
          .reshape(3, 2, 2);
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  ComplexTensor3 x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<ComplexTensor3>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  ComplexTensor3 x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<ComplexTensor3>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_vector2(const std::string& fn) try {
  const Vector2 x{1, 2};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  Vector2 x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Vector2>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  Vector2 x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Vector2>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_matrix44(const std::string& fn) try {
  using Matrix44 = matpack::cdata_t<Numeric, 4, 4>;
  const Matrix44 x{1, 2, 3, 4, 5, 6, 7, 8, 9, 321, 312, 31, 23, 123, 12};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  Matrix44 x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Matrix44>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  Matrix44 x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Matrix44>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_array_matrix44(const std::string& fn) try {
  using Matrix44 = matpack::cdata_t<Numeric, 4, 4>;
  const Matrix44  v{1, 2, 3, 4, 5, 6, 7, 8, 9, 321, 312, 31, 23, 123, 12};
  Array<Matrix44> x  = {v, v, v};
  x[0][0, 0]        += 1;
  x[2][2, 0]        += 1;
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  Array<Matrix44> x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Array<Matrix44>>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  Array<Matrix44> x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Array<Matrix44>>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_complex_vector2(const std::string& fn) try {
  using ComplexVector2 = matpack::cdata_t<Complex, 2>;
  const ComplexVector2 x{1 - 3i, 2 + 8i};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  ComplexVector2 x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Vector2>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  ComplexVector2 x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<Vector2>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_complex_matrix44(const std::string& fn) try {
  using ComplexMatrix44 = matpack::cdata_t<Complex, 4, 4>;
  const ComplexMatrix44 x{1 - 6i, 2 + 8i, 3 - 99i, 4, 5, 6, 7, 8, 9, 321, 312, 31, 23, 123, 12};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  ComplexMatrix44 x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<ComplexMatrix44>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  ComplexMatrix44 x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<ComplexMatrix44>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_string_vector(const std::string& fn) try {
  const matpack::data_t<String, 1> x{"Hello"s, "World"s, "how"s, "are"s, "you"s, "doing"s};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  matpack::data_t<String, 1> x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<matpack::data_t<String, 1>>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  matpack::data_t<String, 1> x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<matpack::data_t<String, 1>>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}
ARTS_METHOD_ERROR_CATCH

void test_ascending_grid(const std::string& fn) {
  const AscendingGrid grid{0, 1, 2, 3, 4, 5};
  xml_write_to_file_base(fn + "test.xml", grid, FileType::ascii);
  AscendingGrid grid_read;
  xml_read_from_file_base(fn + "test.xml", grid_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<AscendingGrid>::type_name, grid, grid_read);
  if (grid != grid_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", grid, FileType::binary);
  AscendingGrid grid_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", grid_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<AscendingGrid>::type_name, grid, grid_read_bin);
  if (grid != grid_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}

void test_descending_grid(const std::string& fn) {
  const DescendingGrid grid{5, 4, 3, 2, 1};
  xml_write_to_file_base(fn + "test.xml", grid, FileType::ascii);
  DescendingGrid grid_read;
  xml_read_from_file_base(fn + "test.xml", grid_read);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<DescendingGrid>::type_name, grid, grid_read);
  if (grid != grid_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", grid, FileType::binary);
  DescendingGrid grid_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", grid_read_bin);
  arts::println(R"({} --- {:B,} vs {:B,})", xml_io_stream<DescendingGrid>::type_name, grid, grid_read_bin);
  if (grid != grid_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}

template <typename T> auto grid() {
  if constexpr (std::same_as<T, AscendingGrid>) {
    return AscendingGrid{0, 1, 2, 3, 4};
  } else if constexpr (std::same_as<T, DescendingGrid>) {
    return DescendingGrid{4, 3, 2, 1, 0};
  } else if constexpr (std::same_as<T, ArrayOfString>) {
    return ArrayOfString{"A", "B", "C", "D", "E"};
  } else {
    return Vector{0, 1, 2, 3, 4};
  }
}

template <class Grid> void test_gridded_field(const std::string& fn) {
  const matpack::gridded_data_t<Numeric, Grid> x{
      .data_name  = "TestField",
      .data       = {1.0, 2.0, 3.0, 4.0, 5.0},
      .grid_names = {"Grid1"},
      .grids      = {grid<Grid>()},
  };
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  matpack::gridded_data_t<Numeric, Grid> x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println(
      R"({} --- {:B,} vs {:B,})", xml_io_stream<matpack::gridded_data_t<Numeric, Grid>>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  matpack::gridded_data_t<Numeric, Grid> x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println(
      R"({} --- {:B,} vs {:B,})", xml_io_stream<matpack::gridded_data_t<Numeric, Grid>>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}

template <typename... Ts> void test_variant(auto&& data, const std::string& fn) {
  const std::variant<Ts...> x{std::move(data)};
  xml_write_to_file_base(fn + "test.xml", x, FileType::ascii);
  std::variant<Ts...> x_read;
  xml_read_from_file_base(fn + "test.xml", x_read);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<std::variant<Ts...>>::type_name, x, x_read);
  if (x != x_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", x, FileType::binary);
  std::variant<Ts...> x_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", x_read_bin);
  arts::println("{} ---\n{:B,}\nvs\n{:B,}", xml_io_stream<std::variant<Ts...>>::type_name, x, x_read_bin);
  if (x != x_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}

void test_unordered_map(const std::string& fn) {
  const std::unordered_map<String, Numeric> map{{"A", 1.0}, {"B", 2.0}, {"C", 3.0}, {"D", 4.0}};
  xml_write_to_file_base(fn + "test.xml", map, FileType::ascii);
  std::unordered_map<String, Numeric> map_read;
  xml_read_from_file_base(fn + "test.xml", map_read);
  for (auto& [k, v] : map) { arts::println("{} {} {}", k, map.at(k), map_read.at(k)); }
  if (map != map_read) { throw std::runtime_error("Read from XML does not match original."); }

  xml_write_to_file_base(fn + "testbin.xml", map, FileType::binary);
  std::unordered_map<String, Numeric> map_read_bin;
  xml_read_from_file_base(fn + "testbin.xml", map_read_bin);
  for (auto& [k, v] : map) { arts::println("{} {} {}", k, map.at(k), map_read_bin.at(k)); }
  if (map != map_read_bin) { throw std::runtime_error("Read from XML does not match original."); }
}

//! All the values of x, in C order
template <typename T> std::vector<Numeric> values(const T& x) {
  std::vector<Numeric> out;
  if constexpr (matpack::any_cdata<T>) {
    out.assign(x.data.begin(), x.data.end());
  } else {
    for (auto& e : x | by_elem) {
      if constexpr (matpack::any_cdata<decltype(e)>)
        out.insert(out.end(), e.data.begin(), e.data.end());
      else
        out.push_back(e);
    }
  }
  return out;
}

template <typename Out, typename In> Out write_and_read(const In& x, const std::string& fn, FileType ftype) {
  xml_write_to_file_base(fn, x, ftype);
  Out y{};
  xml_read_from_file_base(fn, y);
  return y;
}

template <typename Out> Out read_text(const std::string& fn, const std::string& body) {
  std::ofstream(fn) << "<?xml version=\"1.0\"?>\n<arts version=\"1\" format=\"ascii\">\n" << body << "\n</arts>\n";
  Out y{};
  xml_read_from_file_base(fn, y);
  return y;
}

void expect_values(const auto& x, const std::vector<Numeric>& expected, std::string_view what) {
  if (values(x) != expected) throw std::runtime_error(arts::format("{}: wrong values", what));
}

template <typename Out>
void expect_rejected(const auto& x, const std::string& fn, FileType ftype, std::string_view what) {
  bool rejected = false;
  try {
    std::ignore = write_and_read<Out>(x, fn, ftype);
  } catch (const std::exception&) { rejected = true; }
  if (not rejected) throw std::runtime_error(arts::format("{}: not rejected", what));
}

//! A fixed-size type has the format of the resizable type of the same value type and rank, and matpack data of
//! fixed-size elements that of the resizable type of all their values.  Formats from before are still read.
void test_fixed_size_common_format(const std::string& fn) try {
  using Vector4Vector = matpack::data_t<Vector4, 1>;

  const std::vector<Numeric> four{1, 2, 3, 4};
  const std::vector<Numeric> eight{1, 2, 3, 4, 5, 6, 7, 8};
  std::vector<Numeric>       sixteen(16);
  std::iota(sixteen.begin(), sixteen.end(), 1.0);

  const Vector4 v4{1, 2, 3, 4};
  const Vector  v{1, 2, 3, 4};
  Matrix44      m44;
  stdr::copy(sixteen, m44.data.begin());
  Matrix m(4, 4);
  stdr::copy(sixteen, m.elem_begin());
  Vector4Vector vv(2);
  vv[0] = Vector4{1, 2, 3, 4};
  vv[1] = Vector4{5, 6, 7, 8};
  Matrix m24(2, 4);
  stdr::copy(eight, m24.elem_begin());

  for (const FileType ftype : {FileType::ascii, FileType::binary}) {
    const std::string f = fn + (ftype == FileType::ascii ? "test.xml" : "testbin.xml");

    expect_values(write_and_read<Vector>(v4, f, ftype), four, "Vector4 as Vector");
    expect_values(write_and_read<Vector4>(v, f, ftype), four, "Vector as Vector4");
    expect_values(write_and_read<Matrix>(m44, f, ftype), sixteen, "Matrix44 as Matrix");
    expect_values(write_and_read<Matrix44>(m, f, ftype), sixteen, "Matrix as Matrix44");

    const auto vv_as_matrix = write_and_read<Matrix>(vv, f, ftype);
    if (vv_as_matrix.shape() != std::array<Index, 2>{2, 4}) throw std::runtime_error("Vector4Vector as Matrix: shape");
    expect_values(vv_as_matrix, eight, "Vector4Vector as Matrix");
    expect_values(write_and_read<Vector4Vector>(m24, f, ftype), eight, "Matrix as Vector4Vector");
    expect_values(write_and_read<Vector4Vector>(vv, f, ftype), eight, "Vector4Vector");

    expect_rejected<Vector4>(Vector{1, 2, 3}, f, ftype, "Vector of 3 as Vector4");
    expect_rejected<Matrix44>(Matrix(4, 3, 0.0), f, ftype, "Matrix of 4x3 as Matrix44");
    expect_rejected<Vector4Vector>(Matrix(2, 3, 0.0), f, ftype, "Matrix of 2x3 as Vector4Vector");
  }

  const std::string f = fn + "old.xml";

  // The fixed-size format before the version attribute
  const std::string fixed = R"(<Vector shape="4" rank="1" type="Numeric">
1 2 3 4
</Vector>)";
  expect_values(read_text<Vector4>(f, fixed), four, "Version-less Vector4 as Vector4");
  expect_values(read_text<Vector>(f, fixed), four, "Version-less Vector4 as Vector");

  // The element-wise format of matpack data of fixed-size elements
  expect_values(read_text<Vector4Vector>(f, R"(<Matpack version="2" shape="2" rank="1" type="Vector">
1 2 3 4 5 6 7 8
</Matpack>)"),
                eight,
                "Element-wise Vector4Vector");

  // ARTS2's
  expect_values(read_text<Vector4>(f, R"(<Vector nelem="4">
1 2 3 4
</Vector>)"),
                four,
                "ARTS2 Vector as Vector4");
  expect_values(read_text<Vector4Vector>(f, R"(<Matrix nrows="2" ncols="4">
1 2 3 4
5 6 7 8
</Matrix>)"),
                eight,
                "ARTS2 Matrix as Vector4Vector");
}
ARTS_METHOD_ERROR_CATCH

static_assert(std::is_trivially_copyable_v<Numeric>);
static_assert(std::is_trivially_copyable_v<Vector2>);
static_assert(std::is_trivially_copyable_v<Index>);
static_assert(std::is_trivially_copyable_v<Size>);
static_assert(std::is_trivially_copyable_v<Complex>);
static_assert(not std::is_trivially_copyable_v<String>);
static_assert(not std::is_trivially_copyable_v<std::vector<Numeric>>);
}  // namespace

int main() try {
  test_basic<Index>("index");
  test_basic<Size>("size");
  test_basic<Numeric>("numeric");
  test_string("string");
  test_basic_array<Index>("aindex");
  test_basic_array<Size>("asize");
  test_basic_array<Numeric>("anumeric");
  test_array_string("astring");
  test_vector("vector");
  test_matrix("matrix");
  test_tensor3("tensor3");
  test_complex_vector("cvector");
  test_complex_matrix("cmatrix");
  test_complex_tensor3("ctensor3");
  test_vector2("vector2");
  test_matrix44("matrix44");
  test_array_matrix44("amatrix44");
  test_complex_vector2("cvector2");
  test_complex_matrix44("cmatrix44");
  test_string_vector("svector");
  test_ascending_grid("ascend");
  test_descending_grid("descend");
  test_gridded_field<Vector>("gfvec");
  test_gridded_field<AscendingGrid>("gfasc");
  test_gridded_field<DescendingGrid>("gfdesc");
  test_gridded_field<ArrayOfString>("gfastr");
  test_variant<ArrayOfString, Vector, Matrix>(grid<Vector>(), "varvec");
  test_variant<ArrayOfString, Vector, Matrix>(grid<ArrayOfString>(), "varastr");
  test_variant<ArrayOfString, Vector, Matrix>(Vector{1, 2, 3, 4}.reshape(2, 2), "varmat");
  test_unordered_map("unmap");
  test_fixed_size_common_format("fixedcommon");
} catch (const std::runtime_error& e) {
  arts::println("Error:\n{}", e.what());
  return EXIT_FAILURE;
}
