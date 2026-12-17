#include <workspace.h>
#include <workspace_group_friends.h>

#include <cstdio>
#include <cstdlib>
#include <ranges>
#include <set>
#include <string>

#include "pydocs.h"
#include "workspace_dimensions.h"
#include "workspace_groups.h"

namespace {
//! The headers of the group friends; auto_wsg.h only includes those of the groups
void include_friends(std::ostream& os) {
  std::set<std::string> files;
  for (const auto& [group, wsg] : workspace_group_friends()) files.insert(wsg.file);
  for (const auto& file : files) arts::println(os, "#include <{}>", file);
}

void implement_convert_const_py_object() try {
  const auto& wsgs = internal_workspace_groups();

  std::ofstream os("py_auto_wsg_convert.cpp");
  arts::println(os, R"--(#include <py_auto_wsg.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/nanobind.h>

#include "py_auto_options.h"
#include "workspace_method_class.h"

namespace Python {{
bool convert_ref(Wsv& wsv, const py::object * const x) {{
  py::gil_scoped_acquire gil{{}};
  if (not gil.is_valid()) throw std::runtime_error("Python interpreter is shutting down");
  if (not x or x -> is_none()) throw std::runtime_error("Cannot convert None to workspace variable.");
)--");

  for (auto& [group, wsg] : wsgs) {
    if (wsg.value_type) {
      if (group == "Numeric"sv) {
        arts::println(os,
                      R"(  if (py::isinstance<ValueHolder<Numeric>>(*x)) {{
    wsv = Numeric{{py::float_(*x)}};
    return true;
  }})");
      } else if (group == "String"sv) {
        arts::println(os,
                      R"( if (py::isinstance<ValueHolder<String>>(*x)) {{
    wsv = String{{py::str(*x).c_str()}};
    return true;
  }})");
      } else if (group == "Index") {
        arts::println(os,
                      R"(  if (py::isinstance<ValueHolder<Index>>(*x)) {{
    wsv = Index{{py::int_(*x)}};
    return true;
  }})");
      } else {
        arts::print(os, "static_assert(false, \"Missing custom code for {0}\");", group);
      }
    } else {
      arts::println(os,
                    R"(  if (py::isinstance<{0}>(*x)) {{
    wsv = py::cast<std::shared_ptr<{0}>>(*x, false);
    return true;
  }})",
                    group);
    }
  }

  arts::println(os,
                R"--(  return false;}}

bool convert_cast(Wsv& wsv, const py::object * const x) {{
  py::gil_scoped_acquire gil{{}};
  if (not gil.is_valid()) throw std::runtime_error("Python interpreter is shutting down");
  if (not x or x -> is_none()) throw std::runtime_error("Cannot convert None to workspace variable.");
)--");

  for (auto& [group, wsg] : wsgs) {
    if (wsg.value_type) {
      arts::print(os,
                  R"(
  ValueHolder<{0}> _val{0}{{}};
  if (py::try_cast(*x, _val{0}, true)) {{
    wsv = std::move(_val{0}.val);
    return true;
  }})",
                  group);
    } else {
      arts::print(os,
                  R"(
  {0} _val{0}{{}};
  if (py::try_cast(*x, _val{0}, true)) {{
    wsv = _val{0};
    return true;
  }})",
                  group);
    }
  }

  arts::print(os, "\n  return false;\n}}\n");
  os << R"(
Wsv from_allowed(const py::object* x, std::span<const std::size_t> allowed, bool output) {
  py::gil_scoped_acquire gil;
  if (not gil.is_valid()) throw std::runtime_error("Python interpreter is shutting down");
  // Construct the accepted-type list only when conversion fails.
  const auto rejected = [&](std::string reason) {
    reason += " Accepted workspace types: ";
    if (allowed.empty()) reason += "any workspace group";
    for (std::size_t i = 0; i < allowed.size(); ++i) {
      if (i) reason += ", ";
      switch (allowed[i]) {
)";
  for (const auto& [group, wsg] : wsgs) {
    arts::println(
        os, "        case WorkspaceGroupInfo<{0}>::index: reason += WorkspaceGroupInfo<{0}>::name; break;", group);
  }
  os << R"(
      }
    }
    return std::runtime_error(reason);
  };
  if (not x or x->is_none()) throw rejected("A generic argument requires a value with a concrete type.");
  const auto accepts = [&](std::size_t type) {
    return allowed.size() == 0 or std::find(allowed.begin(), allowed.end(), type) != allowed.end();
  };
  if (py::isinstance<Wsv>(*x)) {
    auto value = py::cast<Wsv>(*x);
    if (not accepts(value.value_index())) throw rejected("Unsupported generic argument type: " + std::string(value.type_name()) + ".");
    return value;
  }
)";
  // Preserve identity, including the shared scalar held by ValueHolder.
  for (const auto& [group, wsg] : wsgs) {
    if (wsg.value_type)
      arts::println(
          os,
          "  if (accepts(WorkspaceGroupInfo<{0}>::index) and py::isinstance<ValueHolder<{0}>>(*x)) return Wsv(std::shared_ptr<{0}>(py::cast<ValueHolder<{0}>&>(*x, false).val));",
          group);
    else
      arts::println(
          os,
          "  if (accepts(WorkspaceGroupInfo<{0}>::index) and py::isinstance<{0}>(*x)) return Wsv(py::cast<std::shared_ptr<{0}>>(*x, false));",
          group);
  }
  os << R"(
  if (output) throw rejected("A generic output requires an explicitly typed mutable ARTS object.");
  if (allowed.size() == 0) return from(x);
  // Try only declared alternatives, in declaration order. Conversion is compiled
  // once per workspace group, not once per combination of method arguments.
  for (const auto type : allowed) {
    switch (type) {
)";
  for (const auto& [group, wsg] : wsgs) {
    os << "    case WorkspaceGroupInfo<" << group << ">::index: {\n";
    if (wsg.value_type) {
      arts::println(
          os,
          "      ValueHolder<{0}> value; if (py::try_cast(*x, value, true)) return Wsv(std::move(value.val));",
          group);
    } else {
      arts::println(os, "      {0} value; if (py::try_cast(*x, value, true)) return Wsv(std::move(value));", group);
    }
    os << "      break;\n    }\n";
  }
  os << R"(
    }
  }
  throw rejected("Cannot convert generic argument to any declared type.");
}
} // namespace Python
)";
} catch (const std::exception& e) {
  arts::println(stderr, "Error in implement_convert_const_py_object: {}", e.what());
  throw;
}

void implement_from_const_py_object() try {
  std::ofstream os("py_auto_wsg_from_const_py_object.cpp");
  arts::println(os, R"--(#include <py_auto_wsg.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/nanobind.h>

#include "py_auto_options.h"

namespace Python {{
Wsv from(const py::object * const x) {{
  Wsv wsv{{}};

  if (convert_ref(wsv, x)) return wsv;
  if (convert_cast(wsv, x)) return wsv;

  throw std::runtime_error("Cannot convert pure python object to workspace variable.");
}}
}}  // namespace Python
)--");
} catch (const std::exception& e) {
  arts::println(stderr, "Error in implement_from_const_py_object: {}", e.what());
  throw;
}

void implement_from_py_object() try {
  const auto& wsgs = internal_workspace_groups();

  std::ofstream os("py_auto_wsg_from_py_object.cpp");
  arts::println(os, R"--(#include <py_auto_wsg.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/nanobind.h>

#include "py_auto_options.h"

namespace Python {{

Wsv from(py::object * const x) {{
  py::gil_scoped_acquire gil{{}};
  if (not gil.is_valid()) throw std::runtime_error("Python interpreter is shutting down");
  if (not x or x -> is_none()) throw std::runtime_error("Cannot have None as workspace variable.");
)--");

  for (auto& [group, wsg] : wsgs) {
    if (wsg.value_type) {
      arts::println(os,
                    R"(  if (py::isinstance<ValueHolder<{0}>>(*x))
    return py::cast<ValueHolder<{0}>>(py::object(x->attr("value")), false).val;)",
                    group);
    } else {
      arts::println(os,
                    R"(  if (py::isinstance<{0}>(*x))
    return py::cast<std::shared_ptr<{0}>>(*x, false);)",
                    group);
    }
  }

  arts::println(os, R"--(
  
  throw std::runtime_error("Cannot convert pure python object to workspace variable.");
}}
}}  // namespace Python
)--");
} catch (const std::exception& e) {
  arts::println(stderr, "Error in implement_from_py_object: {}", e.what());
  throw;
}

void implement_string_type() try {
  std::ofstream os("py_auto_wsg_string_type.cpp");
  arts::println(os, R"--(#include <py_auto_wsg.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/nanobind.h>

#include "py_auto_options.h"

namespace Python {{
std::string type(const py::object * const x) {{
  py::gil_scoped_acquire gil{{}};
  if (not gil.is_valid()) throw std::runtime_error("Python interpreter is shutting down");
  if (not x or x -> is_none()) return "NoneType";
  return py::type_name(x->type()).c_str();
}}
}}  // namespace Python
)--");
} catch (const std::exception& e) {
  arts::println(stderr, "Error in implement_string_type: {}", e.what());
  throw;
}

void implement_to_py_wsv() try {
  const auto& wsgs = internal_workspace_groups();

  std::ofstream os("py_auto_wsg_to_py_wsv.cpp");

  arts::println(os, R"--(#include <py_auto_wsg.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/nanobind.h>

#include "py_auto_options.h"

namespace Python {{
py::object to_py(const Wsv& wsv) {{
  switch (wsv.value_index()) {{)--");

  for (auto& [group, wsg] : wsgs) {
    if (wsg.value_type) {
      arts::println(
          os,
          "    case WorkspaceGroupInfo<{0}>::index:\n      return py::cast<ValueHolder<{0}>>(wsv.share<{0}>());",
          group);
    } else {
      arts::println(
          os,
          "    case WorkspaceGroupInfo<{0}>::index:\n      return py::cast<std::shared_ptr<{0}>>(wsv.share<{0}>());",
          group);
    }
  }

  arts::println(os, R"--(  }}
  return py::none();
}}
}}  // namespace Python
)--");
} catch (const std::exception& e) {
  arts::println(stderr, "Error in implement_to_py_wsv: {}", e.what());
  throw;
}

void groups(const std::string& fname) try {
  const auto& wsgs = internal_workspace_groups();

  implement_from_const_py_object();
  implement_from_py_object();
  implement_string_type();
  implement_convert_const_py_object();
  implement_to_py_wsv();

  std::ofstream hos(fname + ".h");

  arts::println(hos, R"--(#pragma once

#include <auto_wsg.h>
#include <span>
#include <cstddef>
#include <python_interface_value_type.h>

#include <nanobind/nanobind.h>

#include <hpy_vector.h>
)--");

  include_friends(hos);
  arts::println(hos);

  for (auto& [group, wsg] : std::array{wsgs, workspace_group_friends()} | stdv::join) {
    arts::println(hos, "NB_MAKE_OPAQUE(Array<{}>);\n", group);
    if (wsg.map_type) arts::println(hos, "NB_MAKE_OPAQUE({});\n", group);
  }

  arts::println(hos, R"--(
namespace Python {{
namespace py = nanobind;

bool convert_ref(Wsv& wsv, const py::object * const x);
bool convert_cast(Wsv& wsv, const py::object * const x);
Wsv from(py::object* const x);
Wsv from(const py::object* const x);
Wsv from_allowed(const py::object*, std::span<const std::size_t>, bool output);

std::string type(const py::object * const x);

template <WorkspaceGroup T>
std::string type(const T* const) {{
  return std::string{{WorkspaceGroupInfo<T>::name}};
}}

template <WorkspaceGroup T>
std::string type(const ValueHolder<T>* const) {{
  return std::string{{WorkspaceGroupInfo<T>::name}};
}}

template <WorkspaceGroup T>
Wsv from_py(std::shared_ptr<T> wsv) {{
  return wsv;
}}

template <WorkspaceGroup T>
Wsv from_py(ValueHolder<T> wsv) {{
  std::shared_ptr<T> copy = wsv.val;
  return copy;
}}

py::object to_py(const Wsv& wsv);

template <typename T>
concept SharedFromPyable = requires(const std::shared_ptr<T>& x) {{
  {{ from_py(x) }} -> std::same_as<Wsv>;
}} or requires(const std::shared_ptr<T>& x) {{
  {{ from_py(*x) }} -> std::same_as<Wsv>;
}};

template <SharedFromPyable ... T>
Wsv from(const std::variant<std::shared_ptr<T>...> * const x)  {{
  if (not x) throw std::runtime_error("Cannot convert None to workspace variable.");

  return std::visit([]<typename U>(const std::shared_ptr<U>& y) -> Wsv {{
    if constexpr (WorkspaceGroup<U>) return from_py(y);
    else return from_py(*y);
  }}, *x);
}}

template <SharedFromPyable ... T>
std::string type(const std::variant<std::shared_ptr<T>...> * const x)  {{
  if (not x) throw std::runtime_error("Cannot convert None to workspace variable.");

  return std::visit([]<typename U>(const std::shared_ptr<U>& y) -> std::string {{
    return type(y.get());
  }}, *x);
}}
}}  // namespace Python
)--");
} catch (const std::exception& e) {
  arts::println(stderr, "Error in groups: {}", e.what());
  throw;
}

void groupdocs(const std::string& fname) try {
  const auto& wsgs = internal_workspace_groups();

  std::ofstream osh(fname + ".h");
  std::ofstream osc(fname + ".cpp");

  arts::print(osh, R"(#pragma once

#include <auto_wsg.h>
)");

  include_friends(osh);

  arts::print(osh, R"(
template <typename T>
struct PythonWorkspaceGroupInfo {{static std::string_view desc() = delete;}};
)");

  arts::println(osc, R"(#include "py_auto_wsgdocs.h"
)");

  for (auto& [group, wsg] : std::array{wsgs, workspace_group_friends()} | stdv::join) {
    const auto info = unwrap_stars(arts::format("{}\n{}{}{}",
                                                wsg.desc,
                                                group_dimension_docs(group),
                                                group_invariant_docs(group),
                                                Python::group_generics_inout(group),
                                                Python::group_workspace_types(group)));

    arts::println(osh,

                  R"(template <>
struct PythonWorkspaceGroupInfo<{0}> {{
  static std::string_view desc();
}};
)",
                  group);

    arts::println(osc,
                  R"(std::string_view PythonWorkspaceGroupInfo<{0}>::desc() {{
  return
  R"-PYARTSDOCSAUTO-({1})-PYARTSDOCSAUTO-"sv;
}}
)",
                  group,
                  info);
  }
} catch (const std::exception& e) {
  arts::println(stderr, "Error in groupdocs: {}", e.what());
  throw;
}

void agenda_operators() try {
  const auto& wsv = internal_workspace_variables();

  std::ofstream cpp("py_auto_agenda_operators.cpp");

  arts::println(cpp, R"(#include <python_interface.h>

#include <hpy_arts.h>
#include <hpy_python_callable.h>

namespace Python {{

void py_auto_agenda_operators(py::module_& m) {{
)");

  std::set<std::string> seen;
  for (auto& [name, ag] : internal_workspace_agendas()) {
    std::vector<std::string> input;
    std::vector<std::string> vars;
    std::string              params;
    std::string              retval;

    input.reserve(ag.input.size());
    vars.reserve(ag.input.size());
    params.reserve(ag.input.size());
    for (auto&& v : ag.input) {
      input.push_back(arts::format("const {}& {}", wsv.at(v).type, v));
      vars.push_back(arts::format(R"("{}"_a)", v));
      params += arts::format(
          R"({0} : :class:`~pyarts3.arts.{1}`
     {2} See also :attr:`~pyarts3.workspace.Workspace.{0}`.
)",
          v,
          wsv.at(v).type,
          unwrap_stars(short_doc(v)));
    }

    retval.reserve(ag.output.size());
    for (auto&& v : ag.output) {
      retval += arts::format(
          R"({0} : :class:`~pyarts3.arts.{1}`
     {2} See also :attr:`~pyarts3.workspace.Workspace.{0}`.
)",
          v,
          wsv.at(v).type,
          unwrap_stars(short_doc(v)));
    }

    const std::string op = ag.named_operator.empty() ? (name + "Operator") : ag.named_operator;
    if (auto [_, new_] = seen.insert(op); not new_) continue;

    arts::print(cpp,
                R"(
  py::class_<{7}> {0}_operator(m, "{7}");
    {0}_operator.def("__init__",
            []({7}* op, const python_function<{7}::func_t>& f) {{
              new (op) {7}{{python_function_of<{7}::func_t>(f)}};
            }})
        .def(
            "__call__",
            []({7}& f, {1:,}) {{
              return f.f({2:,});
            }},
            {3:,},
            R"-x-(Execute the method directly in python

Parameters
----------
{4}

Returns
-------
{5}
)-x-"
            );
    generic_interface({0}_operator);
    py::implicitly_convertible<python_function<{7}::func_t>,
                               {7}>();
    {0}_operator.doc() = R"-x-(This is the operator for free customization of the agenda.  See :attr:`~pyarts3.arts.{7}` for more information.

The python meta-code to make use of this operator class instead of the standard agenda in a workspace reads like this:

.. code-block:: python

    import pyarts3 as pyarts

    ws = pyarts.Workspace()

    def my_{0}_operator({2:,}):
        ...
        # custom code that creates or modifies {6:,}
        ...
        return {6:,}
    
    ws.{0}SetOperator(f=my_{0}_operator)

You are free to put whatever custom code you want in the operator.
The types returned must be convertible to the types of the workspace variables being returned.
The input to the operator from the workspace will be the types of the workspace variables
that are passed to the agenda.
Failure to follow these rules will result in a runtime error.

.. note::

      There might be constraints on the input and output passed to the operator.
      Check the documentation of the agenda for more details.

.. warning::

      Accessing global variables in the operator is not thread safe.
      It is very likely ARTS will access your operator in parallel.
      You need to make sure that the operator is thread safe.
)-x-";
)",
                name,
                input,
                ag.input,
                vars,
                params,
                retval,
                ag.output,
                op);
  }

  arts::println(cpp, "}}}}\n");
} catch (const std::exception& e) { arts::println(stderr, "Error in agenda_operators: {}", e.what()); }

void wsv_implicit() try {
  std::ofstream cpp("py_auto_wsg_wsv_implicit.cpp");
  std::ofstream hpp("py_auto_wsg_wsv_implicit.h");

  arts::println(hpp, R"(#pragma once

#include <python_interface.h>

namespace Python {{
void wsv_implicit(py::class_<Wsv>& wsv);
}}  // namespace Python
)");

  arts::println(cpp, R"(#include <python_interface.h>
#include <nanobind/stl/shared_ptr.h>

namespace Python {{
void wsv_implicit(py::class_<Wsv>& wsv) {{)");

  for (auto& group : internal_workspace_groups()) {
    arts::println(
        cpp,
        R"(wsv.def( "__init__", [] (Wsv* v, {0}<{1}>& a) {{ new (v) Wsv{{ std::move(a) }}; }}, "a"_a.noconvert());)",
        group.second.value_type ? "ValueHolder"sv : "std::shared_ptr"sv,
        group.first);
    arts::println(cpp,
                  R"(py::implicitly_convertible<{0}<{1}>, Wsv>();)",
                  group.second.value_type ? "ValueHolder"sv : "std::shared_ptr"sv,
                  group.first);
  }

  cpp << "}\n}  // namespace Python\n";
} catch (const std::exception& e) { arts::println(stderr, "Error in wsv_implicit: {}", e.what()); }
}  // namespace

int main() try {
  groups("py_auto_wsg");
  groupdocs("py_auto_wsgdocs");
  agenda_operators();
  wsv_implicit();
} catch (const std::exception& e) {
  arts::println(stderr, "Error: {}", e.what());
  return EXIT_FAILURE;
}
