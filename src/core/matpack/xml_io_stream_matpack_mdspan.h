#pragma once

#include <xml.h>

#include "matpack_mdspan_data_t.h"

void old_xml_io_read(XMLTag&, std::istream&, ComplexVector&, bifstream*);

void old_xml_io_parse(std::istream&, Vector&, bifstream*, XMLTag&);
void old_xml_io_read(XMLTag&, std::istream&, Vector&, bifstream*);
void old_xml_io_read(XMLTag&, std::istream&, Matrix&, bifstream*);
void old_xml_io_read(XMLTag&, std::istream&, Tensor3&, bifstream*);
void old_xml_io_read(XMLTag&, std::istream&, Tensor4&, bifstream*);
void old_xml_io_read(XMLTag&, std::istream&, Tensor5&, bifstream*);
void old_xml_io_read(XMLTag&, std::istream&, Tensor6&, bifstream*);
void old_xml_io_read(XMLTag&, std::istream&, Tensor7&, bifstream*);

template <typename T, Size N> struct xml_io_stream_name<matpack::data_t<T, N>> {
  static constexpr std::string_view name = "Matpack"sv;
};

template <> struct xml_io_stream_name<Vector> {
  static constexpr std::string_view name = "Vector"sv;
};

template <> struct xml_io_stream_name<std::shared_ptr<Matrix>> {
  static constexpr std::string_view name = "SharedMatrix"sv;
};

template <> struct xml_io_stream_name<Matrix> {
  static constexpr std::string_view name = "Matrix"sv;
};

template <> struct xml_io_stream_name<Tensor3> {
  static constexpr std::string_view name = "Tensor3"sv;
};

//! A fixed-size matpack type has the format of the resizable matpack type of its value type and rank, so that,
//! e.g., a Vector4 and a Stokvec are read from and written as a Vector of 4 elements.  Matpack data of fixed-size
//! elements has the format of the resizable matpack type of all their values, so that, e.g., a StokvecVector of n
//! elements is read from and written as a Matrix of shape n by 4.
namespace matpack::xml_io {
//! The format version of a matpack tag.  ARTS2's version 1 is the only one without a shape.  The fixed-size types
//! wrote the shape but no version until they shared the format of the resizable types.
inline Size tag_version(XMLTag& tag) {
  if (tag.has_attribute("version")) {
    Size version = 0;
    tag.get_attribute_value("version", version);
    return version;
  }
  return tag.has_attribute("shape") ? 2 : 1;
}

//! The shape attribute of a matpack tag of rank N
template <Size N> std::array<Index, N> tag_shape(XMLTag& tag) {
  String str_shape{};
  tag.get_attribute_value("shape", str_shape);

  std::istringstream   iss(str_shape);
  std::array<Index, N> shape{};
  for (auto& s : shape) iss >> s;
  if (iss.fail()) throw std::runtime_error(arts::format(R"(Cannot read a shape of rank {} from "{}")", N, str_shape));
  return shape;
}

//! The fixed-size matpack type that T is or derives from
template <typename T, Size... M> cdata_t<T, M...> fixed_base(const cdata_t<T, M...>&);

template <typename T> using fixed_base_t = decltype(fixed_base(std::declval<const T&>()));

template <typename T> struct fixed_traits;

template <typename T, Size... M> struct fixed_traits<cdata_t<T, M...>> {
  using value_type = T;
  static constexpr std::array<Index, sizeof...(M)> shape{M...};
};
}  // namespace matpack::xml_io

//! A fixed-size matpack type, or a type that is stored and written as one, such as the rtepack types
template <typename T>
concept xml_io_fixed_matpack =
    arts_xml_ioable<T> and requires(const T& x) { matpack::xml_io::fixed_base(x); } and
    (sizeof(T) == sizeof(matpack::xml_io::fixed_base_t<T>)) and
    (xml_io_stream<T>::type_name == xml_io_stream<matpack::xml_io::fixed_base_t<T>>::type_name);

template <arts_xml_ioable T, Size N> struct xml_io_stream<matpack::data_t<T, N>> {
  constexpr static std::string_view type_name   = xml_io_stream_name_v<matpack::data_t<T, N>>;
  static constexpr Size             codeversion = 2;

  using inner = xml_io_stream<T>;

  //! Writes x, any C-ordered matpack data of rank N, as this type
  template <typename V>
  static void write_view(std::ostream& os, const V& x, bofstream* pbofs = nullptr, std::string_view name = ""sv) {
    XMLTag tag{type_name,
               "name",
               name,
               "rank",
               N,
               "type",
               inner::type_name,
               "shape",
               arts::format("{}", x.shape()),
               "version",
               codeversion};
    tag.write_to_stream(os);

    if (pbofs) {
      if constexpr (xml_io_binary<T>)
        inner::put(std::span{x.data_handle(), static_cast<Size>(x.size())}, pbofs);
      else
        for (auto& v : x | by_elem) inner::write(os, v, pbofs);
    } else {
      if constexpr (xml_io_parseable<T>)
        arts::println(os, "{:IO}", x);
      else
        for (auto& v : x | by_elem) inner::write(os, v, pbofs);
    }

    tag.write_to_end_stream(os);
  }

  static void write(std::ostream&                os,
                    const matpack::data_t<T, N>& x,
                    bofstream*                   pbofs = nullptr,
                    std::string_view             name  = ""sv) try {
    write_view(os, x, pbofs, name);
  }
  ARTS_METHOD_ERROR_CATCH

  //! Reads the values of x, which has the shape of the file, after a tag of the current format
  static void read_values(std::istream& is, std::span<T> x, bifstream* pbifs) {
    if (pbifs) {
      if constexpr (xml_io_binary<T>)
        inner::get(x, pbifs);
      else
        for (auto& v : x) inner::read(is, v, pbifs);
    } else {
      if constexpr (xml_io_parseable<T>)
        inner::parse(x, is);
      else
        for (auto& v : x) inner::read(is, v, pbifs);
    }
  }

  static void read(std::istream& is, matpack::data_t<T, N>& x, bifstream* pbifs = nullptr) try {
    XMLTag tag;
    tag.read_from_stream(is);

    const Size fileversion = matpack::xml_io::tag_version(tag);

    if (fileversion > codeversion or fileversion == 0) throw std::runtime_error("Unknown version");

    if (fileversion == codeversion) {
      tag.check_name(type_name);
      tag.check_attribute("type", inner::type_name);
      tag.check_attribute("rank", N);

      x.resize(matpack::xml_io::tag_shape<N>(tag));
      read_values(is, std::span{x.data_handle(), static_cast<Size>(x.size())}, pbifs);

      tag.read_from_stream(is);
      tag.check_end_name(type_name);
    } else if (fileversion == 1) {
      if constexpr (requires { old_xml_io_read(tag, is, x, pbifs); }) {
        old_xml_io_read(tag, is, x, pbifs);
      } else {
        throw std::runtime_error("Unsupported old file format.");
      }
    }
  }
  ARTS_METHOD_ERROR_CATCH
};

//! Matpack data of fixed-size elements, written as the matpack data of all their values
template <xml_io_fixed_matpack E, Size N> struct xml_io_stream<matpack::data_t<E, N>> {
  using fixed  = matpack::xml_io::fixed_base_t<E>;
  using traits = matpack::xml_io::fixed_traits<fixed>;
  using T      = traits::value_type;

  static constexpr Size M = traits::shape.size();
  static constexpr Size R = N + M;

  using values = xml_io_stream<matpack::data_t<T, R>>;
  using inner  = xml_io_stream<E>;

  constexpr static std::string_view type_name   = values::type_name;
  static constexpr Size             codeversion = values::codeversion;

  //! The tag name of the element-wise format these types had before
  constexpr static std::string_view old_type_name = xml_io_stream_name_v<matpack::data_t<E, N>>;

  static void write(std::ostream&                os,
                    const matpack::data_t<E, N>& x,
                    bofstream*                   pbofs = nullptr,
                    std::string_view             name  = ""sv) try {
    std::array<Index, R> shape{};
    stdr::copy(x.shape(), shape.begin());
    stdr::copy(traits::shape, shape.begin() + N);

    const matpack::view_t<const T, R> v{
        matpack::mdview_t<const T, R>{reinterpret_cast<const T*>(x.data_handle()), shape}};
    values::write_view(os, v, pbofs, name);
  }
  ARTS_METHOD_ERROR_CATCH

  static void read(std::istream& is, matpack::data_t<E, N>& x, bifstream* pbifs = nullptr) try {
    XMLTag tag;
    tag.read_from_stream(is);

    const Size fileversion = matpack::xml_io::tag_version(tag);

    if (fileversion > codeversion or fileversion == 0) throw std::runtime_error("Unknown version");

    if (fileversion == 1) {
      // ARTS2 wrote only the resizable types
      if constexpr (requires(matpack::data_t<T, R>& y) { old_xml_io_read(tag, is, y, pbifs); }) {
        matpack::data_t<T, R> y;
        old_xml_io_read(tag, is, y, pbifs);
        x.resize(element_shape(y.shape()));
        stdr::copy(y | by_elem, value_span(x).begin());
        return;
      } else {
        throw std::runtime_error("Unsupported old file format.");
      }
    }

    String type{};
    tag.get_attribute_value("type", type);
    const String name = tag.name;

    if (type == inner::type_name) {
      // The element-wise format of before, which has the same values
      tag.check_name(old_type_name);
      tag.check_attribute("rank", N);
      x.resize(matpack::xml_io::tag_shape<N>(tag));
    } else {
      tag.check_name(type_name);
      tag.check_attribute("type", xml_io_stream<T>::type_name);
      tag.check_attribute("rank", R);
      x.resize(element_shape(matpack::xml_io::tag_shape<R>(tag)));
    }

    values::read_values(is, value_span(x), pbifs);

    tag.read_from_stream(is);
    tag.check_end_name(name);
  }
  ARTS_METHOD_ERROR_CATCH

 private:
  //! The shape of the elements of all the values of the given shape
  static std::array<Index, N> element_shape(const std::array<Index, R>& shape) {
    if (not stdr::equal(shape | std::views::drop(N), traits::shape))
      throw std::runtime_error(arts::format(
          "The values have the shape {:B,}, but the last {} dimensions must be {:B,}", shape, M, traits::shape));

    std::array<Index, N> out{};
    stdr::copy_n(shape.begin(), N, out.begin());
    return out;
  }

  static std::span<T> value_span(matpack::data_t<E, N>& x) {
    return {reinterpret_cast<T*>(x.data_handle()), static_cast<Size>(x.size()) * fixed::ndata};
  }
};

template <typename T, Size... N> struct xml_io_stream_name<matpack::cdata_t<T, N...>> {
  static constexpr std::string_view name = xml_io_stream_name_v<matpack::data_t<T, sizeof...(N)>>;
};

template <arts_xml_ioable T, Size... N> struct xml_io_stream<matpack::cdata_t<T, N...>> {
  constexpr static std::string_view type_name = xml_io_stream_name_v<matpack::cdata_t<T, N...>>;

  using inner  = xml_io_stream<T>;
  using values = xml_io_stream<matpack::data_t<T, sizeof...(N)>>;

  static void parse(std::span<matpack::cdata_t<T, N...>> v, std::istream& is) requires(xml_io_parseable<T>) {
    inner::parse(std::span{reinterpret_cast<T*>(v.data()), (v.size() * ... * N)}, is);
  }

  static void get(std::span<matpack::cdata_t<T, N...>> v, bifstream* pbifs) requires(xml_io_binary<T>) {
    inner::get(std::span{reinterpret_cast<T*>(v.data()), (v.size() * ... * N)}, pbifs);
  }

  static void put(std::span<const matpack::cdata_t<T, N...>> v, bofstream* pbofs) requires(xml_io_binary<T>) {
    inner::put(std::span{reinterpret_cast<const T*>(v.data()), (v.size() * ... * N)}, pbofs);
  }

  static void write(std::ostream&                    os,
                    const matpack::cdata_t<T, N...>& x,
                    bofstream*                       pbofs = nullptr,
                    std::string_view                 name  = ""sv) try {
    const matpack::view_t<const T, sizeof...(N)> v{matpack::mdview_t<const T, sizeof...(N)>{x.data.data(), x.shape()}};
    values::write_view(os, v, pbofs, name);
  }
  ARTS_METHOD_ERROR_CATCH

  static void read(std::istream& is, matpack::cdata_t<T, N...>& x, bifstream* pbifs = nullptr) try {
    XMLTag tag;
    tag.read_from_stream(is);

    const Size fileversion = matpack::xml_io::tag_version(tag);

    if (fileversion > values::codeversion or fileversion == 0) throw std::runtime_error("Unknown version");

    if (fileversion == 1) {
      // ARTS2 wrote only the resizable types
      if constexpr (requires(matpack::data_t<T, sizeof...(N)>& y) { old_xml_io_read(tag, is, y, pbifs); }) {
        matpack::data_t<T, sizeof...(N)> y;
        old_xml_io_read(tag, is, y, pbifs);
        check_shape(y.shape());
        stdr::copy(y | by_elem, x.data.begin());
        return;
      } else {
        throw std::runtime_error("Unsupported old file format.");
      }
    }

    tag.check_name(type_name);
    tag.check_attribute("type", inner::type_name);
    tag.check_attribute("rank", sizeof...(N));
    check_shape(matpack::xml_io::tag_shape<sizeof...(N)>(tag));

    values::read_values(is, x.data, pbifs);

    tag.read_from_stream(is);
    tag.check_end_name(type_name);
  }
  ARTS_METHOD_ERROR_CATCH

 private:
  static void check_shape(const std::array<Index, sizeof...(N)>& shape) {
    if (shape != matpack::cdata_t<T, N...>::shape())
      throw std::runtime_error(arts::format("The values have the shape {:B,}, but this type has the shape {:B,}",
                                            shape,
                                            matpack::cdata_t<T, N...>::shape()));
  }
};
