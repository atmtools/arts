#include "workspace_methods.h"

#include <mystring.h>
#include <unique_unordered_map.h>

#include <exception>
#include <format>
#include <limits>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <string>

#include "workspace_agendas.h"
#include "workspace_meta_methods.h"
#include "workspace_variables.h"

namespace {
struct AtmKeyValStruct {
  const char*  str = "AtmKey,QuantumLevelIdentifier,ScatteringSpeciesProperty,SpeciesEnum,SpeciesIsotope";
  ArrayOfIndex ord{0, 3, 4, 1, 2};
};
}  // namespace

namespace stdr = std::ranges;

#if defined(__clang__)
#pragma clang optimize off
#endif

std::string WorkspaceMethodInternalRecord::generic_type(const std::string& type, bool output) {
  // A method that accepts every workspace group takes the type-erased workspace
  // value itself.  A variant over all groups would instead have to be built in
  // every translation unit that calls such a method, and instantiating it costs
  // more compile time there than the rest of the workspace put together.  The
  // methods that take one only dispatch on the group at runtime anyway, which is
  // what Wsv already does through its group index.
  if (type == "Any") return "Wsv";
  if (type.find(',') == type.npos) return type;
  std::string result = "Generic<";
  for (auto name : split(type, ",")) {
    trim(name);
    if (result.back() != '<') result += ", ";
    result += (output ? "" : "const ") + name;
  }
  return result + ">";
}

std::string WorkspaceMethodInternalRecord::header(const std::string& name) const try {
  const auto& wsv = internal_workspace_variables();
  const auto& wsa = internal_workspace_agendas();

  const std::string spaces(name.size() + return_type.size() + 2, ' ');

  std::string doc{};

  if (name.size() > 7 and wsa.contains(name.substr(0, name.size() - 7)) and name.substr(name.size() - 7) == "Execute") {
    return doc;
  }

  doc += arts::format("{} {}(", return_type, name);

  bool first = true;
  if (pass_workspace) {
    doc   += "const Workspace& ws";
    first  = false;
  }

  for (auto& str : out) {
    auto wsv_ptr = wsv.find(str);
    if (wsv_ptr != wsv.end()) {
      doc += arts::format("{}{}& {}", comma(first, spaces), wsv_ptr->second.type, str);
      continue;
    }

    auto wsa_ptr = wsa.find(str);
    if (wsa_ptr != wsa.end()) {
      doc += arts::format("{}Agenda& {}", comma(first, spaces), str);
      continue;
    }

    throw std::runtime_error("WorkspaceMethodInternalRecord::header " + name);
  }

  for (std::size_t i = 0; i < gout.size(); ++i) {
    const auto type  = generic_type(gout_type[i], true);
    doc             += arts::format("{}{}{} {}", comma(first, spaces), type, type == gout_type[i] ? "&" : "", gout[i]);
  }

  for (auto& str : in) {
    if (std::any_of(out.begin(), out.end(), [&str](auto& var) { return str == var; })) continue;

    auto wsv_ptr = wsv.find(str);
    if (wsv_ptr != wsv.end()) {
      doc += arts::format("{}const {}& {}", comma(first, spaces), wsv_ptr->second.type, str);
      continue;
    }

    throw std::runtime_error("WorkspaceMethodInternalRecord::header " + name);
  }

  for (std::size_t i = 0; i < gin.size(); ++i) {
    if (stdr::find(gout, gin[i]) != gout.end()) continue;
    const auto type = generic_type(gin_type[i]);
    doc += arts::format("{}{}{} {}", comma(first, spaces), "const " + type, type == gin_type[i] ? "&" : "", gin[i]);
  }

  doc += ")";

  return doc;
} catch (std::exception& e) {
  throw std::runtime_error(arts::format(R"(Error in meta-function header("{}"):

{}
)",
                                        name,
                                        std::string_view(e.what())));
}

std::string WorkspaceMethodInternalRecord::call(const std::string& name) const try {
  const std::string spaces(return_type.size() + 2, ' ');

  std::string doc = arts::format("  {}(\n      ", name);

  bool first = true;
  if (pass_workspace) {
    doc   += "ws";
    first  = false;
  }

  for (auto& str : out) { doc += arts::format("{}{}", comma(first, spaces), str); }

  for (const auto& i : gout) { doc += arts::format("{}{}", comma(first, spaces), i); }

  for (auto& str : in) {
    if (std::any_of(out.begin(), out.end(), [&str](auto& var) { return str == var; })) continue;

    doc += arts::format("{}{}", comma(first, spaces), str);
  }

  for (const auto& i : gin) {
    if (stdr::find(gout, i) != gout.end()) continue;
    doc += arts::format("{}{}", comma(first, spaces), i);
  }

  doc += ");";

  return doc;
} catch (std::exception& e) {
  throw std::runtime_error(
      arts::format("Cannot create call of method \"{}\":\n\n{}", name, std::string_view(e.what())));
}

namespace {
void add_agenda_methods(UniqueMap<std::string, WorkspaceMethodInternalRecord>& wsm_data) {
  for (auto& [agname, ag] : internal_workspace_agendas()) {
    if (wsm_data.contains(agname + "Execute") or wsm_data.contains(agname + "Set") or
        wsm_data.contains(agname + "ExecuteOperator") or wsm_data.contains(agname + "SetOperator"))
      throw std::runtime_error(arts::format(R"(

The following methods are predefined.  Do not manually define these:

{0}Execute
{0}ExecuteOperator
{0}Set
{0}SetOperator

Remove the manual definition of these methods from workspace_methods.cpp.
)",
                                            agname));

    const std::string op = ag.named_operator.empty() ? (agname + "Operator") : ag.named_operator;

    std::vector<std::string> input = ag.input;
    input.push_back(agname);
    std::vector<std::string> input_op = ag.input;
    input_op.push_back(agname + "_operator");

    wsm_data[agname + "Execute"] = {
        .desc             = "Executes *" + agname + "*, see it for more details\n",
        .author           = {"``Automatically Generated``"},
        .return_type      = "Workspace",
        .return_desc      = "The internal workspace, cleaned from all input/output.",
        .out              = ag.output,
        .in               = input,
        .pass_workspace   = true,
        .size_constraints = ag.output_constraints,
    };

    wsm_data[agname + "ExecuteOperator"] = {
        .desc = arts::format(
            "Executes an operator emulating *{0}*, see it, and also *{1}*, for more details\n", agname, op),
        .author           = {"``Automatically Generated``"},
        .out              = ag.output,
        .in               = ag.input,
        .gin              = {agname + "_operator"},
        .gin_type         = {op},
        .gin_value        = {std::nullopt},
        .gin_desc         = {"Operator for *" + agname + "*"},
        .size_constraints = ag.output_constraints,
    };

    wsm_data[agname + "SetOperator"] = {
        .desc = arts::format(
            "Set *{0}* to exclusively use provided external operator.  See *{1}* for more details.\n", agname, op),
        .author    = {"``Automatically Generated``"},
        .out       = {agname},
        .gin       = {"f"},
        .gin_type  = {op},
        .gin_value = {std::nullopt},
        .gin_desc  = {"Operator for *" + agname + "*"},
    };

    if (ag.enum_options.empty()) continue;

    wsm_data[agname + "Set"] = {
        .desc      = "Set *" + agname + "* to a specific predefined option\n",
        .author    = {"``Automatically Generated``"},
        .out       = {agname},
        .gin       = {"option"},
        .gin_type  = {"String"},
        .gin_value = {ag.enum_default.empty() ? std::nullopt : std::optional<String>(ag.enum_default)},
        .gin_desc  = {"Choice of generated agenda"},
    };
  }
}

void fix(std::unordered_map<std::string, WorkspaceMethodInternalRecord>& wsm_data) {
  for (auto& [method, wsmr] : wsm_data) {
    if (not wsmr.desc.empty() and wsmr.desc.back() != '\n') wsmr.desc += '\n';
    if (not wsmr.python_generic_sorting.empty()) {
      if (wsmr.python_generic_sorting.size() != wsmr.gin.size())
        throw std::runtime_error(
            arts::format("{}: python_generic_sorting must be empty or have one entry per gin.", method));
      for (std::size_t i = 0; i < wsmr.gin.size(); ++i) {
        const auto& order = wsmr.python_generic_sorting[i];
        if (order.empty()) continue;
        const auto& type = wsmr.gin_type.at(i);
        const auto  n    = split(type, ",").size();
        if (type == "Any" or n < 2 or order.size() != n or stdr::find(wsmr.gout, wsmr.gin[i]) != wsmr.gout.end())
          throw std::runtime_error(arts::format(
              "{} gin '{}': python_generic_sorting requires a permutation of all alternatives of an input-only Generic (not Any).",
              method,
              wsmr.gin[i]));
        std::vector<bool> seen(n, false);
        for (const Index position : order) {
          if (position < 0 or static_cast<std::size_t>(position) >= n or seen[position])
            throw std::runtime_error(arts::format(
                "{} gin '{}': python_generic_sorting must contain each zero-based position 0..{} exactly once.",
                method,
                wsmr.gin[i],
                n - 1));
          seen[position] = true;
        }
      }
    }
    for (const auto& [kind, types] : {std::pair{"gin_type", &wsmr.gin_type}, std::pair{"gout_type", &wsmr.gout_type}}) {
      for (std::size_t i = 0; i < types->size(); ++i) {
        const auto& type = (*types)[i];
        std::string previous;
        for (auto alternative : split(type, ",")) {
          trim(alternative);
          if (not valid_wsg(alternative)) {
            throw std::runtime_error(arts::format(
                "{} {}[{}]: '{}' is not a workspace group. Check the spelling and register new "
                "workspace groups in src/workspace_groups.cpp. Arrays need their own ArrayOf... "
                "workspace-group registration (see add_arrays_of); an element group is not enough. "
                "Enums need add_select_options registration; declaring them in arts-options is not enough. "
                "Types in workspace_group_friends.cpp are not "
                "automatically workspace groups: register the type as a workspace group if it must "
                "be stored in Wsv or used in Generic. Regenerate auto_wsg.h after registration.",
                method,
                kind,
                i,
                alternative));
          }

          if (not previous.empty() and previous >= alternative) {
            throw std::runtime_error(
                arts::format("{} {}[{}]: '{}' appears after '{}'. List Generic alternatives once each in "
                             "strict alphabetical order (WorkspaceGroupInfo index order). Fix the declaration "
                             "or its shared key-list helper; metadata is not sorted automatically.",
                             method,
                             kind,
                             i,
                             alternative,
                             previous));
          }
          previous = alternative;
        }
      }
    }
  }
}

std::unordered_map<std::string, WorkspaceMethodInternalRecord> internal_workspace_methods_create() try {
  UniqueMap<std::string, WorkspaceMethodInternalRecord> wsm_data;

  /* The VDISORT counterpart of a DISORT method: the same record with the vdisort_ variables in place of the disort_
     ones.  Add one after each DISORT method that VDISORT also has. */
  const auto vdisort_method = [&wsm_data](const std::string& disort_name) {
    WorkspaceMethodInternalRecord r  = wsm_data.at(disort_name);
    r.desc                          += arts::format("\nThe VDISORT counterpart of *{}*.\n", disort_name);
    for (auto& x : r.out)
      if (x.starts_with("disort_")) x = "v" + x;
    for (auto& x : r.in)
      if (x.starts_with("disort_")) x = "v" + x;
    return r;
  };

  wsm_data["Ignore"] = {
      .desc      = R"--(Ignore a workspace variable.

This method is handy for use in agendas in order to suppress warnings
about unused input workspace variables. What it does is: Nothing!
In other words, it just ignores the variable it is called on.

This method can ignore any workspace variable you want.
)--",
      .author    = {"Stefan Buehler"},
      .gin       = {"input"},
      .gin_type  = {"Any"},
      .gin_value = {std::nullopt},
      .gin_desc  = {R"--(Variable to be ignored.)--"},
  };

  wsm_data["ReadXML"] = {
      .desc      = R"--(Reads a workspace variable from an XML file.

This method can read variables of any group.

If the given filename does not exist, this method will
also look for files with an added .xml, .xml.gz and .gz extension.

.. note::
    ARTS groups, including those that are not workspace groups,
    generally have two methods called ``fromxml`` and ``readxml``
    that you can access directly from python.  It is often more
    convenient and better to use these methods directly instead
    of using this workspace method.  It exists mainly for
    completeness and for use in agendas.
)--",
      .author    = {"Oliver Lemke"},
      .gout      = {"output"},
      .gout_type = {"Any"},
      .gout_desc = {R"--(Variable to be read.)--"},
      .gin       = {"filename"},
      .gin_type  = {"String"},
      .gin_value = {std::nullopt},
      .gin_desc  = {R"--(Name of the XML file.)--"},
  };

  wsm_data["ReadXMLIndexed"] = {
      .desc      = R"--(As *ReadXML*, but reads indexed file names.

The variable is read from a file with name::

   <filename>.<file_index>.xml.

where <file_index> is the value of ``file_index``.

This means that ``filename`` shall here not include the .xml
extension.

.. note::
    ARTS groups, including those that are not workspace groups,
    generally have two methods called ``fromxml`` and ``readxml``
    that you can access directly from python.  It is often more
    convenient and better to use these methods directly instead
    of using this workspace method.  It exists mainly for
    completeness and for use in agendas.
)--",
      .author    = {"Oliver Lemke"},
      .gout      = {"output"},
      .gout_type = {"Any"},
      .gout_desc = {R"--(Workspace variable to be read.)--"},
      .gin       = {"file_index", "filename", "digits"},
      .gin_type  = {"Index", "String", "Index"},
      .gin_value = {std::nullopt, std::nullopt, Index{0}},
      .gin_desc =
          {R"--(Index of the file to read.)--",
           R"--(File name. See above.)--",
           R"--(Equalize the widths of all numbers by padding with zeros as necessary. 0 means no padding (default).)--"},
  };

  wsm_data["Sleep"] = {
      .desc      = R"--(Sleeps for a number of seconds.  For testing only.

This method is for testing and timing ARTS itself, not for use in
simulations.  For example. it can be used inside agendas to add delays
for the purpose of profiling a method calling the agenda.

Do not use manually, it will only slow down your simulations.
)--",
      .author    = {"Richard Larsson"},
      .gin       = {"seconds"},
      .gin_type  = {"Numeric"},
      .gin_value = {std::nullopt},
      .gin_desc  = {R"--(The time to sleep [s].)--"},
  };

  wsm_data["Touch"] = {
      .desc      = R"--(As *Ignore* but for agenda output.

This method is handy for use in agendas in order to suppress
warnings about not-produced output workspace variables.

What it does, in case the variable is initialized already, is:
Nothing!
In case the variable is not yet initialized, it is default initialized.
)--",
      .author    = {"Oliver Lemke"},
      .gout      = {"input"},
      .gout_type = {"Any"},
      .gout_desc = {R"--(Variable to do nothing with.)--"},
  };

  wsm_data["WignerInit"] = {
      .desc      = R"--(Initialize the Wigner tables

The default values take about 1 Gb memory.

The static data is kept in an external library and is therefore
only available inside ARTS.  Nevertheless, this must be set by
the application because any default value might be too small or
too large for the needs of any one application.

We rely on the Wigner library by :cite:t:`johansson2016`.  This method
allows mimicking the initialization of that library.

.. tip::

    If you are starved for memory, you can call *WignerUnload* after
    you are done with all Wigner calculations.  This will free the memory.
)--",
      .author    = {"Richard Larsson"},
      .gin       = {"fast_wigner_stored_symbols", "largest_wigner_symbol_parameter", "symbol_type"},
      .gin_type  = {"Index", "Index", "Index"},
      .gin_value = {Index{20000000}, Index{250}, Index{6}},
      .gin_desc  = {R"--(Number of stored symbols possible before replacements)--",
                    R"--(Largest symbol used for initializing factorials (e.g., largest J or L))--",
                    "Type of symbol (3 or 6)"},
  };

  wsm_data["WignerUnload"] = {
      .desc =
          R"--(Unloads the Wigner tables from static data (see *WignerInit*)
)--",
      .author = {"Richard Larsson"},
  };

  wsm_data["WriteBuiltinPartitionFunctionsXML"] = {
      .desc      = R"--(Writes all the builtin partition functions to file.

All available partition functions are written to files in the select format
in the select directory

The temperature will be linearly spaced between [Tlow, Tupp] with N values

See *FileType* for valid ``output_file_format``.
)--",
      .author    = {"Richard Larsson"},
      .gin       = {"output_file_format", "dir", "Tlow", "Tupp", "N"},
      .gin_type  = {"String", "String", "Numeric", "Numeric", "Index"},
      .gin_value = {String{"ascii"}, std::nullopt, std::nullopt, std::nullopt, std::nullopt},
      .gin_desc  = {"The format of the output",
                    R"--(The directory to write the data towards)--",
                    R"--(The lowest temperature)--",
                    R"--(The highest temperature)--",
                    R"--(The number of temperature points)--"},
  };

  wsm_data["WriteXML"] = {
      .desc      = R"--(Writes a workspace variable to an XML file.

This method can write variables of any group.

If no_clobber is set to 1, an increasing number will be
appended to the filename if the file already exists.

See *FileType* for valid ``output_file_format``.

.. note::
    ARTS groups, including those that are not workspace groups,
    generally have a method called ``savexml``
    that you can access directly from python.  It is often more
    convenient and better to use this method directly instead
    of using this workspace method.  It exists mainly for
    completeness and for use in agendas.
)--",
      .author    = {"Oliver Lemke"},
      .gin       = {"output_file_format", "input", "filename", "no_clobber"},
      .gin_type  = {"String", "Any", "String", "Index"},
      .gin_value = {String("ascii"), std::nullopt, std::nullopt, Index{0}},
      .gin_desc  = {"The format of the output",
                    R"--(Variable to be saved.)--",
                    R"--(Name of the XML file.)--",
                    R"--(0: Overwrite existing files, 1: Use unique filenames)--"},
  };

  wsm_data["WriteXMLIndexed"] = {
      .desc      = R"--(As *WriteXML*, but creates indexed file names.

The variable is written to a file with name::

  <filename>.<file_index>.xml.

where <file_index> is the value of ``file_index``.

This means that ``filename`` shall here not include the .xml
extension.

See *FileType* for valid ``output_file_format``.

.. note::
    ARTS groups, including those that are not workspace groups,
    generally have a method called ``savexml``
    that you can access directly from python.  It is often more
    convenient and better to use this method directly instead
    of using this workspace method.  It exists mainly for
    completeness and for use in agendas.
)--",
      .author    = {"Patrick Eriksson, Oliver Lemke"},
      .gin       = {"output_file_format", "file_index", "input", "filename", "digits"},
      .gin_type  = {"String", "Index", "Any", "String", "Index"},
      .gin_value = {String("ascii"), std::nullopt, std::nullopt, std::nullopt, Index{0}},
      .gin_desc =
          {"The format of the output",
           R"--(Index number for files.)--",
           R"--(Workspace variable to be saved.)--",
           R"--(File name. See above.)--",
           R"--(Equalize the widths of all numbers by padding with zeros as necessary. 0 means no padding (default).)--"},
  };

  wsm_data["abs_xfit_dataReadSpeciesSplitCatalog"] = {
      .desc      = R"--(Reads HITRAN Crosssection coefficients

Reads coefficient files for HITRAN Xsec species defined
in *abs_species*.

.. tip::
    A common and perhaps more convenient alternative to this method
    is *ReadCatalogData*.

    If you have downloaded
    the ARTS catalog data - ``arts-cat-data`` - and set the environment
    variable ``ARTS_DATA_PATH`` to point to the location of this data,
    you can use that method to automagically read the data more easily
    than calling this method directly.
)--",
      .author    = {"Oliver Lemke"},
      .out       = {"abs_xfit_data"},
      .in        = {"abs_species"},
      .gin       = {"basename", "ignore_missing"},
      .gin_type  = {"String", "Index"},
      .gin_value = {std::nullopt, Index{0}},
      .gin_desc  = {R"--(Basepath to the files)--", R"--(Ignore missing files (0: no, 1: yes))--"},
  };

  wsm_data["abs_cia_dataReadFromCIA"] = {
      .desc =
          R"--(Read data from a CIA data file for all CIA molecules defined
in *abs_species*.

The units in the HITRAN file are:

- Frequency: :math:`\textrm{cm}^{-1}`
- Binary absorption cross-section: :math:`\textrm{cm}^{5} \, \textrm{molec}^{-2}`

Upon reading we convert this to the ARTS internal SI units 
of Hz and :math:`\textrm{m}^{5} \, \textrm{molec}^{-2}`.
)--",
      .author    = {"Oliver Lemke"},
      .out       = {"abs_cia_data"},
      .in        = {"abs_species"},
      .gin       = {"catalogpath"},
      .gin_type  = {"String"},
      .gin_value = {std::nullopt},
      .gin_desc  = {R"--(Path to the CIA catalog directory.)--"},
  };

  wsm_data["abs_cia_dataReadFromXML"] = {
      .desc =
          R"--(Read data from a CIA XML file and check that all CIA tags defined
in *abs_species* are present in the file.

The units of the data are described in *abs_cia_dataReadFromCIA*.
)--",
      .author    = {"Oliver Lemke"},
      .out       = {"abs_cia_data"},
      .in        = {"abs_species"},
      .gin       = {"filename"},
      .gin_type  = {"String"},
      .gin_value = {String("")},
      .gin_desc  = {R"--(Name of the XML file.)--"},
  };

  wsm_data["abs_cia_dataReadSpeciesSplitCatalog"] = {
      .desc      = R"--(Reads a species split CIA dataset.

The file names are expected to be of the form:

   <basename><Spec1>-CIA-<Spec2>.xml

where <Spec1> and <Spec2> are the *SpeciesEnum* names of the two species
involved in the CIA.

.. tip::
    A common and perhaps more convenient alternative to this method
    is *ReadCatalogData*.

    If you have downloaded
    the ARTS catalog data - ``arts-cat-data`` - and set the environment
    variable ``ARTS_DATA_PATH`` to point to the location of this data,
    you can use that method to automagically read the data more easily
    than calling this method directly.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_cia_data"},
      .in        = {"abs_species"},
      .gin       = {"basename", "ignore_missing"},
      .gin_type  = {"String", "Index"},
      .gin_value = {std::nullopt, Index{0}},
      .gin_desc  = {R"--(The path to the split catalog files)--",
                    R"--(Flag to continue in case nothing is found [0 throws, 1 continues])--"},
  };

  wsm_data["abs_predef_dataReadSpeciesSplitCatalog"] = {
      .desc =
          R"--(Reads *abs_predef_data* catalog but only for *abs_species*

The file names are expected to be of the form:

   <basename><Spec>-<Model>.xml

where <Spec> is the *SpeciesEnum* names of the species
and <Model> is the model name.  See *abs_speciesSet* for more
information on how to define a species with a predefined model.

If ``name_missing`` is true, missing models are set to named model, which is the most
common form of a predefined model.

.. tip::
    A common and perhaps more convenient alternative to this method
    is *ReadCatalogData*.

    If you have downloaded
    the ARTS catalog data - ``arts-cat-data`` - and set the environment
    variable ``ARTS_DATA_PATH`` to point to the location of this data,
    you can use that method to automagically read the data more easily
    than calling this method directly.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_predef_data"},
      .in        = {"abs_species"},
      .gin       = {"basename", "name_missing", "ignore_missing"},
      .gin_type  = {"String", "Index", "Index"},
      .gin_value = {std::nullopt, Index{1}, Index{0}},
      .gin_desc  = {R"--(The path to the split catalog files)--",
                    R"--(Flag to name models that are missing)--",
                    R"--(Flag to otherwise (if not name_missing is true) ignore missing models)--"},
  };

  wsm_data["abs_speciesDefineAll"] = {
      .desc   = R"--(Sets *abs_species* to contain all species in ARTS
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_species"},
  };

  wsm_data["abs_speciesSet"] = {
      .desc      = R"--(Set *abs_species* to the named species.

The species that are defined by this method are used in various
file reading routines to populate both atmosphere- and absorption-related
data variables.  They select what data is required,

A tag begins with a valid *SpeciesEnum*.  The rest of the tag
is optional.

There 3 single tags and 2 combinatory tags.
These are named:

#. Joker.  Example ``"H2O"``.  Selects all Normal Isotopologue of the provided *SpeciesEnum*.
#. Normal Isotopologue.  Example ``"H2O-161"``.  Selects a specific Normal Isotopologue.
#. Predefined Model.  Example ``"H2O-PWR2022"``.  Selects a specific Predefined Model.
   For more information on Predefined Models, see *spectral_propmatAddPredefined*.
#. CIA.  Example ``"H2O-CIA-H2O"``.  Selects collusion-induced absorption between the two species.
   Any two *SpeciesEnum* in combination is valid.  The reverse combination is also valid and unique.
#. XFIT.  Example ``"H2O-XFIT"``.  Selects using cross-section fits for the species.

.. tip::
    We provide data to help make use of these tags in ``arts-cat-data``. Far
    from all use-cases are covered, but enough to help you get started.  See
    :func:`~pyarts3.data.download_arts_cat_data` for help to download and set it up.
)--",
      .author    = {"Stefan Buehler", "Richard Larsson"},
      .out       = {"abs_species"},
      .gin       = {"species"},
      .gin_type  = {"ArrayOfString"},
      .gin_value = {std::nullopt},
      .gin_desc =
          {R"--(Specify one String for each tag group that you want to create. Inside the String, separate the tags by commas (plus optional blanks).)--"},
  };

  wsm_data["atm_fieldIGRF"] = {
      .desc      = R"--(Use IGRF to compute the magnetic field at each point.

The IGRF model is a model of the Earth's magnetic field. It is based on
spherical harmonics and is only valid for a limited time period.
It is described by :cite:t:`Alken2021` and :cite:t:`Beggan2026`.
The coefficients are compiled from ``mag-field/igrf.txt`` in arts-cat-data.
The first and the last valid decimal year, where 2001.0 is the start of 2001,
are ``pyarts3.arts.igrf_valid_range``.  Other times are an error.

.. note::
    The IGRF model is added as a functional object to the atmospheric field.
    If you need to retrieve the magnetic field, you must convert it to another type,
    use *atm_fieldSchmidthFieldFromIGRF*, which have been designed
    to support retrievals of the magnetic field via Legendre coefficients, or
    use *atm_fieldAbsoluteMagneticField*, which allow returning the magnitude
    of the magnetic field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field"},
      .gin       = {"time"},
      .gin_type  = {"Time"},
      .gin_value = {Time{}},
      .gin_desc  = {"Time of data to use"},
  };

  wsm_data["atm_fieldSchmidthFieldFromIGRF"] = {
      .desc =
          R"--(For forward calculations, this gives the same magnetic field as *atm_fieldIGRF*.

What it does different is that it supports retrievals
of the magnetic field Legendre coefficients.

This is very much a WIP and not well tested.

The IGRF model, :cite:t:`Alken2021` and :cite:t:`Beggan2026`, and its valid times
are the same as for *atm_fieldIGRF*.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field"},
      .gin       = {"time"},
      .gin_type  = {"Time"},
      .gin_value = {Time{}},
      .gin_desc  = {"Time of IGRF data to use"},
  };

  wsm_data["atm_fieldAbsoluteMagneticField"] = {
      .desc   = R"--(Set the magnetic field to use the magnitude field functional.

The input field must be a *GeodeticField3* for all three parameters
to call this method.

The main purpose of this method is to retrieve the magnitude rather than the vector field.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_field"},
      .in     = {"atm_field"},
  };

  wsm_data["atm_fieldAbsoluteWindField"] = {
      .desc   = R"--(Set the wind field to use the magnitude field functional.

The input field must be a *GeodeticField3* for all three parameters
to call this method.

The main purpose of this method is to retrieve the magnitude rather than the vector field.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_field"},
      .in     = {"atm_field"},
  };

  wsm_data["freq_gridFitNonLTE"] = {
      .desc      = R"(Frequency grid useful for *atm_profileFitNonLTE*.

This method creates a frequency grid around the line-center of each
absorption line in the *abs_bands* variable.

.. note::
  For all sorted absorption line centers :math:`f_i`, the following should be 
  true:

  .. math::

    f_{i -1} + \delta f < f_i < f_{i + 1} - \delta f

  That is, the frequency ranges are not allowed to overlap.
)",
      .author    = {"Richard Larsson"},
      .out       = {"freq_grid"},
      .in        = {"abs_bands"},
      .gin       = {"df", "nf"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {std::nullopt, Index{401}},
      .gin_desc =
          {R"--(Frequency grid around the line-center.  The range will cover :math:`f_i \pm \left(1-\delta f\right)\forall i` of each absorption line :math:`i`, where this variable is :math:`\delta f`.)--",
           R"--(Number of frequency points per line.  The step between frequency grid points will be :math:`2\frac{\delta f}{N - 1}`, where this is :math:`N`.)--"},
  };

  wsm_data["freq_gridFromSingleFrequency"] = {
      .desc =
          R"(Composition method, creates a frequency grid from a single frequency.
)",
      .author = {"Richard Larsson"},
      .out    = {"freq_grid"},
      .in     = {"freq"},
  };

  wsm_data["atm_fieldFromProfile"] = {
      .desc =
          R"--(Sets the atmospheric field to be the 1D atmospheric profile.

The top of the atmosphere is the last value of the altitude grid.

All atmospheric points in the profile must contain the same set of parameters.

The pressure is interpolated in logarithm, as by default when it is read
by *atm_fieldAppendBaseData*, so it must be positive.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_profile", "alt_grid"},
      .gin       = {"altitude_extrapolation"},
      .gin_type  = {"InterpolationExtrapolation"},
      .gin_value = {InterpolationExtrapolation::Linear},
      .gin_desc  = {"Extrapolation method along the altitude grid"},
  };

  wsm_data["atm_profileExtract"] = {
      .desc =
          R"--(Extract an atmospheric profile from the atmospheric field.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_profile"},
      .in     = {"atm_field", "alt_grid", "lat", "lon"},
  };

  wsm_data["atm_profileFromGrid"] = {
      .desc =
          R"--(Extract an atmospheric profile and its grids.

The key is used to find a *GeodeticField3* in the atmospheric field.  Its grids
must form a profile.  The profile is extracted and returned.  The grids are
returned as well.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_profile", "alt_grid", "lat", "lon"},
      .in        = {"atm_field"},
      .gin       = {"key"},
      .gin_type  = {"AtmKey"},
      .gin_value = {AtmKey::t},
      .gin_desc  = {"Key to find the *GeodeticField3* in the atmospheric field"},
  };

  wsm_data["atm_profileFitNonLTE"] = {
      .desc =
          R"--(Fits non-LTE distributions to the level data.

The spectral flux is computed from the pseudo-2D assumption.

This method fits non-LTE distributions to the level data in the
atmospheric field.  It only works for absorption band data that
is separated by single-lines-per-band, and will produce nonsense
for overlapping line data.  If the lines overlap, the method will
keep introducing more-and-more energy into the system, meaning
that the method will not converge or turn to some extreme stable
state.

The statistical equilibrium equation is given by finding valid set of energy level distribution
:math:`n` such that for all valid energy level combination of upper levels :math:`i` and
lower levels :math:`j` the rate of change is zero for some :math:`n` that satisfies the equation

.. math::

    \frac{d n_i}{dt} =
        \sum_{j > i} \left[ n_j A_{ji} - \left( n_i B_{ij} - n_j B_{ji} \right) J_{ij} \right]
      - \sum_{j < i} \left[ n_i A_{ij} - \left( n_j B_{ji} - n_i B_{ij} \right) J_{ij} \right]
      + \sum_{j} \left[ n_j C_{ji} - n_i C_{ij} \right],

where :math:`A_{ij}` is the spontaneous emission rate, :math:`B_{ij}` is the
stimulated emission rate, :math:`B_{ij}` is the photon absorption rate,
:math:`J_{ij}` is the line-integrated flux, and :math:`C_{ij}`
is the collisional rate.

Generally, you need :math:`n` to compute :math:`J_{ij}`, making the problem non-linear.
Thus an iterative process is used to find the solution.  The iteration is considered
converged when the relative change in the energy level distribution is below the
convergence criterion.  Alternatively, the iteration is halted if the iteration count limit
is breached.

The method used here is based on :cite:t:`Yamada2018`
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_profile"},
      .in =
          {"atm_profile", "abs_bands", "spectral_propmat_agenda", "surf_field", "freq_grid", "alt_grid", "lat", "lon"},
      .gin =
          {"collision_data", "levels", "pol", "azi", "dzen", "convergence_limit", "iteration_limit", "consider_limb"},
      .gin_type       = {"QuantumIdentifierGriddedField1Map",
                         "ArrayOfQuantumLevelIdentifier",
                         "Stokvec",
                         "Numeric",
                         "Numeric",
                         "Numeric",
                         "Index",
                         "Index"},
      .gin_value      = {std::nullopt,
                         std::nullopt,
                         Stokvec{1.0, 0.0, 0.0, 0.0},
                         Numeric{0.0},
                         Numeric{5.0},
                         Numeric{1e-6},
                         Index{100},
                         Index{1}},
      .gin_desc       = {"Collision data for the transitions - for :math:`C_{ij}` and :math:`C_{ji}`",
                         "The order of the energy levels",
                         "The polarization selection vector (use the default unless you know what you are doing)",
                         "The azimuth of the radiation",
                         "The zenith angle limit for the internal call to *zen_gridProfilePseudo2D*",
                         "Convergence criterion for the energy level distribution",
                         "Maximum number of iterations",
                         "Whether to add extra limb points in *zen_gridProfilePseudo2D*"},
      .pass_workspace = true,
  };

  wsm_data["atm_fieldInit"] = {
      .desc =
          R"--(Initialize the atmospheric field with some altitude and isotopologue ratios

See *IsoRatioOption* for valid ``default_isotopologue``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .gin       = {"toa", "default_isotopologue"},
      .gin_type  = {"Numeric", "String"},
      .gin_value = {std::nullopt, String{"Builtin"}},
      .gin_desc  = {R"--(Top of atmosphere altitude [m].)--", "Default option for the isotopologue ratios"},
  };

  wsm_data["atm_pointInit"] = {
      .desc =
          R"--(Initialize an atmospheric point with some isotopologue ratios

See *IsoRatioOption* for valid ``default_isotopologue``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_point"},
      .gin       = {"default_isotopologue"},
      .gin_type  = {"String"},
      .gin_value = {String{"Builtin"}},
      .gin_desc  = {"Default option for the isotopologue ratios"},
  };

  wsm_data["atm_pointExtract"] = {
      .desc =
          R"--(Extract an atmospheric point from the atmospheric field.

This is the single-point version of *atm_profileExtract*, which extracts
a full *atm_profile* along *alt_grid*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_point"},
      .in     = {"atm_field", "alt", "lat", "lon"},
  };

  wsm_data["atm_fieldSetData"] = {
      .desc =
          R"--(Set the data of a single atmospheric key onto the grids of the workspace.

The data of ``key`` ends up on *alt_grid* x *lat_grid* x *lon_grid*, sampled
from ``data`` on the grids that ``data`` carries.

The methods that append to *atm_field* read their data from files or from
built-in models.  This one instead takes it from the workspace, which is what
makes it possible to build an *atm_field* out of data that was computed or
assembled during a run, and to put every key of a field on the same grids.

``extrapolation`` applies to all six ends of the three grids.  It is also what
allows ``data`` to be sampled outside the grids it carries, so a grid that is
narrower than the workspace grids needs an extrapolation method that reaches.
A grid holding a single point is always extrapolated as ``Nearest``, there
being nothing to extrapolate from in that dimension.
)--",
      .author                 = {"Richard Larsson"},
      .out                    = {"atm_field"},
      .in                     = {"atm_field", "alt_grid", "lat_grid", "lon_grid"},
      .gin                    = {"key", "data", "extrapolation"},
      .gin_type               = {AtmKeyValStruct{}.str, "SortedGriddedField3", "InterpolationExtrapolation"},
      .python_generic_sorting = {AtmKeyValStruct{}.ord, {}, {}},
      .gin_value              = {std::nullopt, std::nullopt, InterpolationExtrapolation::Linear},
      .gin_desc               = {"Key of the data to set",
                                 "Data on its own altitude, latitude and longitude grids",
                                 "Extrapolation method for all three grids"},
  };

  wsm_data["ray_path_zeeman_magnetic_fieldFromPath"] = {
      .desc      = R"--(Sets a path of Zeeman effect magnetic field properties.

This will return a list of magnetic field properties along the path.
The magnetic properties in Zeeman coordinates are the absolute strength [H],
the angle between the magnetic field and the line of sight [theta], and the
the rotation of the magnetic field in the plane perpendicular to the line of
sight [eta].

This is mostly a convenience method to allow diagnostic plotting of the
magnetic field along the path.
)--",
      .author    = {"Richard Larsson"},
      .gout      = {"ray_path_zeeman_magnetic_field"},
      .gout_type = {"ArrayOfVector3"},
      .gout_desc = {R"--(Along-the-path [H, theta, eta])--"},
      .in        = {"ray_path", "atm_path"},
  };

  wsm_data["abs_ecs_dataAddMakarov2020"] = {
      .desc   = R"--(Sets the O2-66 microwave band data for ECS.

This is based on the work of :cite:t:`Makarov2020`.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_ecs_data"},
      .in     = {"abs_ecs_data"},
  };

  wsm_data["abs_ecs_dataAddTran2011"] = {
      .desc =
          R"--(Sets ECS broadening parameters for CO2 collision partner for CO2 isotopologues CO2-626, CO2-628, and CO2-636.

This is based on the work of :cite:t:`Tran2011`.

The Hartmann ECS kernel currently has rotational energies only for CO2-626.
The stored CO2-628 and CO2-636 parameters do not by themselves enable those
isotopologues in that kernel.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_ecs_data"},
      .in     = {"abs_ecs_data"},
  };

  wsm_data["abs_ecs_dataAddRodrigues1997"] = {
      .desc =
          R"--(Sets ECS broadening parameters for N2 and O2 collision partners for CO2 isotopologues CO2-626, CO2-628, and CO2-636.

This is based on the work of :cite:t:`Rodrigues1997`.

The Hartmann ECS kernel currently has rotational energies only for CO2-626.
The stored CO2-628 and CO2-636 parameters do not by themselves enable those
isotopologues in that kernel.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_ecs_data"},
      .in     = {"abs_ecs_data"},
  };

  wsm_data["abs_ecs_dataInit"] = {
      .desc   = R"--(Resets/initializes the ECS data.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_ecs_data"},
  };

  wsm_data["abs_ecs_dataAddMeanAir"] = {
      .desc =
          R"--(Creates approximate bath-gas ECS parameters by averaging collision-partner temperature-model coefficients.

Use this method with catalogues that provide air (Bath) diagonal widths but
do not provide separate widths for each collision partner.  The resulting Bath
entry supplies the ECS parameters for those existing air widths; it does not
infer individual collision-partner widths.

The coefficient average is an approximate bath model.  Since the ECS basis
rates and adiabatic factors depend nonlinearly on these coefficients, it is
generally different from combining separately constructed partner relaxation
matrices.  Explicit partners can be used when their diagonal widths and ECS
data are available.

Weights must be finite and nonnegative and sum to one within 1e-4; accepted
weights are normalised to unit sum.  Zero-weight species are skipped even when
their ECS data are absent.  Every positive-weight species must have ECS data
for each isotopologue in *abs_ecs_data*.  Bath cannot be an input species.
Each parameter must have the same temperature-model type and coefficient count
for all contributing species, with finite coefficients.  Invalid inputs leave
the existing ECS data unchanged.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_ecs_data"},
      .in        = {"abs_ecs_data"},
      .gin       = {"vmrs", "species"},
      .gin_type  = {"Vector", "ArrayOfSpeciesEnum"},
      .gin_value = {std::nullopt, std::nullopt},
      .gin_desc  = {"Finite nonnegative bath-composition weights summing to one", "Explicit collision partner species"},
  };

  wsm_data["freq_gridWindShift"] = {
      .desc =
          R"--(Applies wind shift to the *freq_grid* for the local frequency grid.

The gas of *atm_point* moves with the wind and the rotation of the planet,
:math:`\vec{v} = \left[u + u_{rot}, v, w\right]` with :math:`u_{rot}` its
``rot_u``, see *atm_fieldRigidPlanetRotation*.  Each frequency is scaled by

.. math::
    \eta = 1 - \frac{\vec{v} \cdot \hat{n}}{c},

where :math:`\hat{n}` is the line-of-sight of *ray_point*, the direction of
propagation, in the local east, north and up.

Also sets *freq_wind_shift_jac* to
:math:`\frac{1}{\eta} \frac{\partial \eta}{\partial \left[u, v, w\right]} = -\frac{\hat{n}}{\eta c}`,
which is valid for any wind, also zero.

If the wind and rotation are 0, the *freq_grid* remains unchanged.  If they
are NaN, it remains unchanged and *freq_wind_shift_jac* is 0.
)--",
      .author = {"Richard Larsson"},
      .out    = {"freq_grid", "freq_wind_shift_jac"},
      .in     = {"freq_grid", "atm_point", "ray_point"},
  };

  wsm_data["freqWindShift"] = {
      .desc =
          R"--(Same as *freq_gridWindShift* but for single frequency values.
)--",
      .author = {"Richard Larsson"},
      .out    = {"freq", "freq_wind_shift_jac"},
      .in     = {"freq", "atm_point", "ray_point"},
  };

  wsm_data["atm_pathFromProfile"] = {
      .desc =
          R"--(Set ``atm_path = atm_profile``.

This is purely compositional and it is better to use pure python code if need this functionality
in your own control-flow.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_path"},
      .in     = {"atm_profile"},
  };

  wsm_data["atm_pathFromPath"] = {
      .desc   = R"--(Gets the atmospheric points along the path.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_path"},
      .in     = {"ray_path", "atm_field"},
  };

  wsm_data["atm_pathFromPathWithJac"] = {
      .desc   = R"--(Gets the atmospheric points along the path, and their derivatives with respect to *atm_field*.

As *atm_pathFromPath*, and *atm_path_jac* holds the derivatives of the values
of the atmospheric Jacobian targets at the points with respect to the state, the stored
values of *atm_field* that are retrieved.  For an *AtmModelField*, the model is called once,
for both its values and their derivatives with respect to the stored values of its inputs.

Use it with *spectral_rad_jacAddPathPropagationFromAtmPathJac* where the targets
include the inputs of an *AtmModelField*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_path", "atm_path_jac"},
      .in     = {"ray_path", "atm_field", "jac_targets"},
  };

  wsm_data["spectral_propmat_pathFromPath"] = {
      .desc =
          R"--(Gets the propagation matrix and non-LTE source term along the path.

The calculations are in parallel if the program is not in parallel already.

Also outputs the *freq_grid_path* as a side effect (of wind).
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_propmat_path"},
      .in             = {"spectral_propmat_agenda",
                         "freq_grid_path",
                         "freq_wind_shift_jac_path",
                         "jac_targets",
                         "ray_path",
                         "atm_path"},
      .pass_workspace = true,
  };

  wsm_data["freq_grid_pathFromPath"] = {
      .desc   = R"--(Gets the frequency grids along the path.

The derivative transformation for wind parameters is also returned.

See *spectral_propmatWindFix* for use of the wind shift data.
)--",
      .author = {"Richard Larsson"},
      .out    = {"freq_grid_path", "freq_wind_shift_jac_path"},
      .in     = {"freq_grid", "ray_path", "atm_path"},
  };

  wsm_data["spectral_propmat_path_species_splitFromPath"] = {
      .desc =
          R"--(As *spectral_propmat_pathFromPath* but the output is split between the species in the
*select_species_list*.

The outer dimension of the output arrays are the size of the species selection list.  The inner dimensions
are as per *spectral_propmat_pathFromPath*.
)--",
      .author         = {"Richard Larsson"},
      .gout           = {"spectral_propmat_path_species_split"},
      .gout_type      = {"ArrayOfArrayOfSpectralPropmat"},
      .gout_desc      = {R"--(The propagation along the path for each selected species)--"},
      .in             = {"spectral_propmat_agenda",
                         "freq_grid_path",
                         "freq_wind_shift_jac_path",
                         "jac_targets",
                         "ray_path",
                         "atm_path",
                         "select_species_list"},
      .pass_workspace = true,
  };

  wsm_data["spectral_propmat_scat_pathFromPath"] = {
      .desc =
          R"--(Gets the propagation matrix for scattering along the path.

The calculations are in parallel if the program is not in parallel already.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_propmat_scat_path"},
      .in             = {"spectral_propmat_scat_agenda", "freq_grid_path", "atm_path"},
      .pass_workspace = true,
  };

  wsm_data["spectral_propmat_pathAddScattering"] = {
      .desc =
          R"--(Adds the scattering part of the propagation matrix to the rest along the path.

The calculations are in parallel if the program is not in parallel already.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat_path"},
      .in     = {"spectral_propmat_path", "spectral_propmat_scat_path"},
  };

  wsm_data["spectral_rad_srcvec_pathCorrectScattering"] = {
      .desc =
          R"--(Remove thermal emission incorrectly associated with nonabsorbing scattering extinction.

Call this after *spectral_rad_srcvec_pathFromPropmat* when scattering has been
added to *spectral_propmat_path*.  True particulate absorption in
*spectral_absvec_scat_path* retains its thermal source.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_srcvec_path"},
      .in     = {"spectral_rad_srcvec_path",
                 "spectral_propmat_path",
                 "spectral_propmat_scat_path",
                 "spectral_absvec_scat_path",
                 "freq_grid_path",
                 "atm_path"},
  };

  wsm_data["spectral_rad_srcvec_pathAddScattering"] = {
      .desc =
          R"--(Adds the scattering part of the source vector to the rest along the path.

The calculations are in parallel if the program is not in parallel already.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_srcvec_path"},
      .in     = {"spectral_rad_srcvec_path", "spectral_rad_scat_path", "spectral_propmat_path"},
  };

  wsm_data["spectral_rad_srcvec_pathFromPropmat"] = {
      .desc   = R"--(Gets the source term along the path.

Per *Stokvec* element (single frequency, single temperature, single derivative target),
the source term is computed as:

.. math::
  \vec{J} = B(T, f) + \mathbf{K}^{-1} \vec{S}

and the Jacobian is computed as:

.. math::
  \frac{\partial \vec{J}}{\partial x} =
    \frac{\partial B(T, f)}{\partial x} -
    \mathbf{K}^{-1} \left(
    \frac{\partial \mathbf{K}}{\partial x} \mathbf{K}^{-1} -
    \frac{\partial \vec{S}}{\partial x}  \right)

where:

.. list-table::
  :widths: auto
  :align: left
  :header-rows: 1

  * - Variable
    - Extracted from ARTS parameter
    - Meaning
  * - :math:`\vec{J}`
    - *spectral_rad_srcvec_path* J
    - The spectral radiance source term along the path.
  * - :math:`B(T, f)`
    - ``None`` - this is computed locally
    - The Planck function at the temperature and frequency.
  * - :math:`\mathbf{K}`
    - *spectral_propmat_path*
    - The propagation matrix along the path.
  * - :math:`\vec{S}`
    - *spectral_propmat_path* ``nlte``
    - The non-LTE source vector along the path.
  * - :math:`\frac{\partial \vec{J}}{\partial x}`
    - *spectral_rad_srcvec_path* dJ
    - The Jacobian of the spectral radiance source term with respect to the
      *jac_targets*.
  * - :math:`\frac{\partial B(T, f)}{\partial x}`
    - ``None`` - this is computed locally
    - The Jacobian of the Planck function with respect to the *jac_targets*.  Only tempertature is supported.
  * - :math:`\frac{\partial \mathbf{K}}{\partial x}`
    - *spectral_propmat_path* ``dK``
    - The Jacobian of the propagation matrix with respect to the *jac_targets*.
  * - :math:`\frac{\partial \vec{S}}{\partial x}`
    - *spectral_propmat_path* ``dnlte``
    - The Jacobian of the non-LTE source vector with respect to the *jac_targets*.
  * - :math:`x`
    - *jac_targets*
    - The targets for the Jacobian computation.
  * - :math:`T`
    - *atm_path*
    - The temperature at the atmospheric point along the path.
  * - :math:`f`
    - *freq_grid_path*
    - The frequency grid at the atmospheric point along the path.

The output dimensions are:

- *spectral_rad_srcvec_path*: *freq_grid* x *ray_path*, *freq_grid* x *ray_path* x *jac_targets* (target count)
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_srcvec_path"},
      .in     = {"spectral_propmat_path", "freq_grid_path", "atm_path", "jac_targets"},
  };

  wsm_data["spectral_rad_srcvec_pathZero"] = {
      .desc =
          R"--(Zero-size the source vector along the path without LTE emission.

Sets *spectral_rad_srcvec_path* to the shape implied by *spectral_propmat_path*
with J = 0 and dJ = 0.  Use this instead of *spectral_rad_srcvec_pathFromPropmat*
in scattering-only chains where thermal emission must not enter the source vector.
)--",
      .author = {"Manfred Brath"},
      .out    = {"spectral_rad_srcvec_path"},
      .in     = {"spectral_propmat_path", "freq_grid_path"},
  };

  wsm_data["abs_predef_dataAddWaterMTCKD400"] = {
      .desc   = R"--(Sets the data for MT CKD 4.0 Water model

Note that the vectors must have the same length, and that wavenumbers must be growing
at a constant rate.  The minimum length is 4.

Note also that as this is predefined model data, the units of the values of the vectors
must be as described by each vector.

This is based on the works cited here: https://hitran.org/mtckd/

.. note::
    The method itself is implemented from scratch.  Using any version of
    data after version 4.0 is supported by this method - all that changes
    are the values of the vectors. 
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_predef_data"},
      .in     = {"abs_predef_data"},
      .gin    = {"ref_temp", "ref_press", "ref_h2o_vmr", "self_absco_ref", "for_absco_ref", "wavenumbers", "self_texp"},
      .gin_type  = {"Numeric", "Numeric", "Numeric", "Vector", "Vector", "Vector", "Vector"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt},
      .gin_desc  = {R"--(Reference temperature)--",
                    R"--(Reference pressure)--",
                    R"--(Reference volume mixing ratio of water)--",
                    R"--(Self absorption [1/(cm-1 molecules/cm^2])--",
                    R"--(Foreign absorption [1/(cm-1 molecules/cm^2)])--",
                    R"--(Wavenumbers [cm-1])--",
                    R"--(Self temperature exponent [-])--"},
  };

  wsm_data["abs_predef_dataAddWaterMTCKD430"] = {
      .desc      = R"--(Sets the data for MT CKD 4.3 Water model

Note that the vectors must have the same length, and that wavenumbers must be growing
at a constant rate.  The minimum length is 4.

Note also that as this is predefined model data, the units of the values of the vectors
must be as described by each vector.

This is based on the works cited here: https://hitran.org/mtckd/

.. note::
    The method itself is implemented from scratch.  Using any version of
    data after version 4.3 is supported by this method - all that changes
    are the values of the vectors. 
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_predef_data"},
      .in        = {"abs_predef_data"},
      .gin       = {"ref_temp",
                    "ref_press",
                    "self_absco_ref",
                    "for_absco_ref",
                    "for_closure_absco_ref",
                    "wavenumbers",
                    "self_texp"},
      .gin_type  = {"Numeric", "Numeric", "Vector", "Vector", "Vector", "Vector", "Vector"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt},
      .gin_desc  = {R"--(Reference temperature)--",
                    R"--(Reference pressure)--",
                    R"--(Self absorption [1/(cm-1 molecules/cm^2])--",
                    R"--(Foreign absorption [1/(cm-1 molecules/cm^2)])--",
                    R"--(Foreign closure absorption [1/(cm-1 molecules/cm^2)])--",
                    R"--(Wavenumbers [cm-1])--",
                    R"--(Self temperature exponent [-])--"},
  };

  wsm_data["abs_predef_dataInit"] = {
      .desc   = R"--(Initialize the predefined model data
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_predef_data"},
  };

  wsm_data["spectral_propmatAddCIA"] = {
      .desc =
          R"--(Add absorption coefficients for HITRAN collision induced absorption (CIA).

This interpolates the cross sections from *abs_cia_data*.  If too few
temperature grid-points are available, its polynomial order of interpolation
decreases to the maximum allowed.  Otherwise, both frequency and temperature
are interpolated using third order polynomials.

Given that the interpolation is :math:`\vec{x}_{ij} = f\left(T, \vec{f}\right)`,
where the *atm_point* temperature is :math:`T` and :math:`f` is the
*freq_grid*, :math:`i` is an index into the *abs_cia_data* and :math:`j`
is an index into the underlying :class:`~pyarts3.arts.CIARecord` data structure,
the absorption coefficient from CIA is given by

.. math::

    vec{\alpha}_\mathbf{CIA} = \sum_i n_{i,0} n_{i,1} \sum_j vec{x}_{ij}

where :math:`n_{i,0}` and :math:`n_{i,1}` are number densities
of the two species involved in the CIA.

The input ``T_extrapolfac`` sets a limit on the interpolation along
the temperature grid of the data.  If the temperature grid is
:math:`[T_0, T_1, \cdots, T_{n-1}, T_n]`, then this method throws
an error if

.. math::

    T < T_0 - \Delta T_e \left(T_1 - T_0\right)

or

.. math::

    T > T_n + \Delta T_e \left(T_n - T_{n-1}\right)

where :math:`\Delta T_e` is the extrapolation factor given by
``T_extrapolfac``.  If this happens to you and you believe you can
use the computations anyways, set ``T_extrapolfac`` to a very large
or infinite value.

The frequency grid interpolation is limited to within the range
of the available data. Any point in *freq_grid* outside this
range will simply be ignored.  The frequency interpolation can
thus not fail.

.. note::
    ``ignore_errors`` can be set to 1 to suppress runtime errors, but any
    error will result in NaN values in the output.  This is useful if you
    want to debug your results, but not if you want to use them.
)--",
      .author    = {"Stefan Buehler, Oliver Lemke"},
      .out       = {"spectral_propmat"},
      .in        = {"spectral_propmat", "select_species", "jac_targets", "freq_grid", "atm_point", "abs_cia_data"},
      .gin       = {"T_extrapolfac", "ignore_errors"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {Numeric{0.5}, Index{0}},
      .gin_desc =
          {R"--(Temperature extrapolation factor (relative to grid spacing). :math:`\Delta T_e` in text above.)--",
           R"--(Set to 1 to suppress runtime errors (and return NAN values instead).)--"},
  };

  wsm_data["spectral_propmatAddFaraday"] = {
      .desc   = R"--(Calculates absorption matrix describing Faraday rotation.

Faraday rotation is a change of polarization state of an
electromagnetic wave propagating through charged matter by
interaction with a magnetic field. Hence, this method requires that
the magnetic field is non-zero and that the electron density is
held by *atm_point* (*SpeciesEnum* : ``free_electrons``).

Faraday rotation affects Stokes parameters 2 and 3 (but not
intensity!).

Like all *spectral_propmat*-modifying methods, the method is additive,
i.e., does not overwrite the propagation matrix *spectral_propmat*,
but adds further contributions.
)--",
      .author = {"Patrick Eriksson"},
      .out    = {"spectral_propmat"},
      .in     = {"spectral_propmat", "freq_grid", "select_species", "jac_targets", "atm_point", "ray_point"},
  };

  wsm_data["spectral_propmatAddPredefined"] = {
      .desc =
          R"--(Adds all of the predefined models in *abs_species* to the spectral_propmat

Only supports temperature and wind speed derivatives

.. |br| raw:: html

   <br />

Available models

.. list-table::
  :width: 0.5
  :widths: auto
  :align: left
  :header-rows: 1

  * - Model name
    - Description and limitations
    - Reference(s)

  * - ``H2O-ForeignContCKDMT320``
    - Foreign continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-SelfContCKDMT320``.
    - :cite:p:`MTCKD`

  * - ``H2O-ForeignContCKDMT350``
    - MT CKD 3.5 foreign continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-SelfContCKDMT350``.
    - :cite:p:`MTCKD`

  * - ``H2O-ForeignContCKDMT400``
    - MT CKD 4 foreign continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-SelfContCKDMT400``. |br|
      Requires an external data source.
    - :cite:t:`Mlawer2012` and :cite:p:`MTCKD`

  * - ``H2O-ForeignContCKDMT430``
    - MT CKD 4.3 foreign continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-SelfContCKDMT430``. |br|
      Requires an external data source.
    - :cite:t:`Mlawer2012` and :cite:p:`MTCKD`

  * - ``H2O-ForeignContStandardType``
    - Water microwave continua for foreign species.
    - :cite:t:`pwr:98`

  * - ``H2O-MPM89``
    - Microwave water absorption model.
    - :cite:t:`liebe:89`

  * - ``H2O-PWR2021``
    - Microwave water absorption model |br|
      developed by P.W. Rosenkranz.
    - :cite:t:`RosenkranzSoftware`.

  * - ``H2O-PWR2022``
    - Microwave water absorption model |br|
      developed by P.W. Rosenkranz.
    - :cite:t:`RosenkranzSoftware`.

  * - ``H2O-PWR98``
    - Microwave water absorption model.
    - :cite:t:`pwr:98`

  * - ``H2O-SelfContCKDMT320``
    - Self continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-ForeignContCKDMT320``.
    - :cite:p:`MTCKD`

  * - ``H2O-SelfContCKDMT350``
    - MT CKD 3.5 self continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-ForeignContCKDMT350``.
    - :cite:p:`MTCKD`

  * - ``H2O-SelfContCKDMT400``
    - MT CKD 4 self continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-ForeignContCKDMT400``. |br|
      Requires an external data source.
    - :cite:t:`Mlawer2012` and :cite:p:`MTCKD`

  * - ``H2O-SelfContCKDMT430``
    - MT CKD 4.3 self continua. |br|
      Use water cutoff of 25 cm-1 and ``H2O-ForeignContCKDMT430``. |br|
      Requires an external data source.
    - :cite:t:`Mlawer2012` and :cite:p:`MTCKD`

  * - ``H2O-SelfContStandardType``
    - Water microwave continua for self.
    - :cite:t:`pwr:98`

  * - ``CO2-CKDMT252``
    - MT CKD absorption for CO2 version 2.52.
    - :cite:p:`MTCKD`

  * - ``O2-CIAfunCKDMT100``
    - CIA for oxygen from MT CKD.
    - :cite:p:`Thibault1997` and :cite:p:`MTCKD`

  * - ``O2-MPM2020``
    - 60 GHz and 118 GHz lines only. |br|
      Do not include the v 0 0 oxygen band manually.
    - :cite:t:`Makarov2020`

  * - ``O2-MPM89``
    - Oxygen microwave absorption model.
    - :cite:t:`liebeetal:93`

  * - ``O2-PWR2021``
    - Oxygen microwave absorption model |br|
      developed by P.W. Rosenkranz.
    - :cite:t:`pwr:98`

  * - ``O2-PWR2022``
    - Oxygen microwave absorption model |br|
      developed by P.W. Rosenkranz.
    - :cite:t:`pwr:98`

  * - ``O2-PWR98``
    - Oxygen microwave absorption model.
    - :cite:t:`pwr:93` and :cite:t:`liebeetal:92` and |br|
      M.J. Schwartz, Ph.D. thesis, M.I.T. (1997) and |br|
      :cite:t:`Rothman1998`.

  * - ``O2-SelfContStandardType``
    - Microwave continua term.
    - :cite:t:`pwr:93` and :cite:t:`liebeetal:93`

  * - ``O2-TRE05``
    - Oxygen microwave absorption model.
    - :cite:t:`liebeetal:93` and :cite:t:`tretyakov05:_60-ghz_jms`

  * - ``O2-v0v0CKDMT100``
    - CKD_MT 1.00 implementation of oxygen |br|
      collision-induced fundamental model.
    - :cite:p:`MTCKD` and :cite:p:`Mate1999` and :cite:t:`Mlawer1998`

  * - ``O2-v1v0CKDMT100``
    - MT CKD.
    - :cite:p:`MTCKD` and :cite:t:`Mlawer1998`

  * - ``O2-visCKDMT252``
    - MT CKD.
    - :cite:p:`MTCKD` and :cite:t:`Greenblatt1990`

  * - ``N2-CIAfunCKDMT252``
    - MT CKD.
    - :cite:p:`MTCKD` and :cite:t:`Lafferty1996`

  * - ``N2-CIArotCKDMT252``
    - MT CKD.
    - :cite:p:`MTCKD` and :cite:t:`borysow:86`

  * - ``N2-SelfContMPM93``
    - Microwave nitrogen absorption continua |br|
      from MPM93 model.
    - :cite:t:`liebeetal:93`

  * - ``N2-SelfContPWR2021``
    - Microwave nitrogen absorption continua |br|
      developed by P.W. Rosenkranz. |br|
      This includes O2-N2 and O2-O2 CIA (only applicable to Earth).
    - :cite:t:`pwr:98`

  * - ``N2-SelfContStandardType``
    - Microwave nitrogen absorption continua.
    - :cite:t:`pwr:93`

  * - ``liquidcloud-ELL07``
    - Water droplet absorption.
    - :cite:t:`Ellison2007`
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat"},
      .in     = {"spectral_propmat", "abs_predef_data", "select_species", "jac_targets", "freq_grid", "atm_point"},
  };

  wsm_data["spectral_propmatAddXsecFit"] = {
      .desc =
          R"--(Calculate absorption cross sections per tag group for HITRAN xsec species.

This broadens the cross section data from *abs_xfit_data* and
interpolates it onto the current *freq_grid*.
)--",
      .author    = {"Oliver Lemke"},
      .out       = {"spectral_propmat"},
      .in        = {"spectral_propmat", "select_species", "jac_targets", "freq_grid", "atm_point", "abs_xfit_data"},
      .gin       = {"force_p", "force_t"},
      .gin_type  = {"Numeric", "Numeric"},
      .gin_value = {Numeric{-1}, Numeric{-1}},
      .gin_desc  = {R"--(Positive value forces constant pressure [Pa].)--",
                    R"--(Positive value forces constant temperature [K].)--"},
  };

  wsm_data["spectral_propmat_scatSpectralInit"] = {
      .desc =
          R"--(Initialize *spectral_propmat_scat* and co to zeroes.

This method must be used inside *spectral_propmat_scat_spectral_agenda* and then be called first.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat_scat", "spectral_absvec_scat", "spectral_phamat_spectral"},
      .in     = {"freq_grid", "legendre_degree"},
  };

  wsm_data["legendre_degreeFromDisortSettings"] = {
      .desc =
          R"--(Sets *legendre_degree* to *disort_settings* ``legendre_polynomial_dimension``

Method is purely for convenience and composition.
)--",
      .author = {"Richard Larsson"},
      .out    = {"legendre_degree"},
      .in     = {"disort_settings"},
  };
  wsm_data["legendre_degreeFromVDisortSettings"] = vdisort_method("legendre_degreeFromDisortSettings");

  wsm_data["legendre_degreeFromDisortSettingsDeltaMPlus"] = {
      .desc   = R"--(Sets *legendre_degree* for DISORT delta-M-plus input.

This requests two phase moments beyond the reduced DISORT Legendre dimension,
which are required to derive the Gaussian forward-peak width.
)--",
      .author = {"Richard Larsson"},
      .out    = {"legendre_degree"},
      .in     = {"disort_settings"},
  };

  wsm_data["spectral_propmat_scatAddSpectralScatteringSpeciesTRO"] = {
      .desc =
          R"--(Adds *atm_scat_species* results for totally random oriented spectral calculations to
*spectral_propmat_scat* and co.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat_scat", "spectral_absvec_scat", "spectral_phamat_spectral"},
      .in     = {"spectral_propmat_scat",
                 "spectral_absvec_scat",
                 "spectral_phamat_spectral",
                 "freq_grid",
                 "ray_point",
                 "atm_point",
                 "atm_spectral_field",
                 "atm_scat_species"},
  };

  wsm_data["spectral_propmat_scat_pathFromSpectralAgenda"] = {
      .desc =
          R"--(Compute *spectral_propmat_scat_path* and co for a path.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat_scat_path", "spectral_absvec_scat_path", "spectral_phamat_spectral_path"},
      .in     = {"freq_grid_path", "ray_path", "atm_path", "legendre_degree", "spectral_propmat_scat_spectral_agenda"},
      .pass_workspace = true,
  };

  wsm_data["spectral_propmat_scatInit"] = {
      .desc =
          R"--(Initialize *spectral_propmat_scat* to zeroes.

This method must be used inside *spectral_propmat_scat_agenda* and then be called first.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat_scat"},
      .in     = {"freq_grid"},
  };

  wsm_data["spectral_propmat_scatAirSimple"] = {
      .desc =
          R"--(Add simple air to *spectral_propmat_scat*.
)--",
      .author = {"Jon Petersen", "Richard Larsson"},
      .out    = {"spectral_propmat_scat"},
      .in     = {"spectral_propmat_scat", "freq_grid", "atm_point"},
  };

  wsm_data["spectral_propmatInit"] = {
      .desc =
          R"--(Initialize *spectral_propmat* to zeroes on *freq_grid* for *jac_targets*, without a non-LTE source.

This method must be used inside *spectral_propmat_agenda* and then be called first.
)--",
      .author = {"Oliver Lemke", "Richard Larsson"},
      .out    = {"spectral_propmat"},
      .in     = {"jac_targets", "freq_grid"},
  };

  wsm_data["surf_fieldPlanet"] = {
      .desc =
          R"--(Initialize the surface field with the ellipsoid of a planet.

See *PlanetOrMoonType* for valid ``option``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"surf_field"},
      .gin       = {"option", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.0}},
      .gin_desc  = {R"--(Choice of planet or moon)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldEarth"] = {
      .desc      = R"--(Earth reference ellipsoids.

The reference ellipsoid is set to model the Earth.

See *EarthEllipsoid* for valid ``model``
)--",
      .author    = {"Patrick Eriksson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldEuropa"] = {
      .desc      = R"--(Europa reference ellipsoids.

The reference ellipsoid is set to model the Europa.

See *EuropaEllipsoid* for valid ``model``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldGanymede"] = {
      .desc      = R"--(Ganymede reference ellipsoids.

See *GanymedeEllipsoid* for valid ``model``.
)--",
      .author    = {"Takayoshi Yamada"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldInit"] = {
      .desc      = R"--(Manual setting of the reference ellipsoid.

The two values of the reference ellipsoid are set manually. The two
arguments correspond directly to first and second element of
reference ellipsoid.
)--",
      .author    = {"Patrick Eriksson"},
      .out       = {"surf_field"},
      .gin       = {"a", "b", "surf_elevation"},
      .gin_type  = {"Numeric", "Numeric", "Numeric"},
      .gin_value = {std::nullopt, std::nullopt, Numeric{0.0}},
      .gin_desc  = {R"--(Average or equatorial radius.)--",
                    R"--(Average or polar radius.)--",
                    "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldIo"] = {
      .desc      = R"--(Io reference ellipsoids.

The reference ellipsoid is set to model the Io.

See *IoEllipsoid* for valid ``model``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldJupiter"] = {
      .desc      = R"--(Jupiter reference ellipsoids.

The reference ellipsoid is set to model the Jupiter.

See *JupiterEllipsoid* for valid ``model``.
)--",
      .author    = {"Patrick Eriksson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldMars"] = {
      .desc      = R"--(Mars reference ellipsoids.

The reference ellipsoid is set to model the Mars.

See *MarsEllipsoid* for valid ``model``.
)--",
      .author    = {"Patrick Eriksson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldMoon"] = {
      .desc      = R"--(Moon reference ellipsoids.

The reference ellipsoid is set to model the Moon.

See *MoonEllipsoid* for valid ``model``.
)--",
      .author    = {"Patrick Eriksson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["surf_fieldVenus"] = {
      .desc      = R"--(Venus reference ellipsoids.

The reference ellipsoid is set to model the Venus.

See *VenusEllipsoid* for valid ``model``.
)--",
      .author    = {"Patrick Eriksson"},
      .out       = {"surf_field"},
      .gin       = {"model", "surf_elevation"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {String("Sphere"), Numeric{0.0}},
      .gin_desc  = {R"--(Model ellipsoid to use. Options listed above.)--", "Surface elevation over the full field"},
  };

  wsm_data["water_equivalent_pressure_operatorMK05"] = {
      .desc =
          R"--(Calculate equivalent water pressure according to Murphy and Koop, 2005

Default is setting the saturation pressure to the one with respect
to water at temperatures >= 0C, and to the one with respect to ice
for <0C. The GIN ``only_liquid`` allows you to apply the liquid value
at all temperatures.

The saturation pressure with respect to liquid and ice water is
calculated according to Eq. 10 and 7, respectively, of:
Murphy, D. M., & Koop, T. (2005). Review of the vapour pressures of
ice and supercooled water for atmospheric applications. Quarterly
Journal of the Royal Meteorological Society, 131(608), 1539-1565.
)--",
      .author    = {"Patrick Eriksson", "Richard Larsson"},
      .out       = {"water_equivalent_pressure_operator"},
      .gin       = {"only_liquid"},
      .gin_type  = {"Index"},
      .gin_value = {Index{0}},
      .gin_desc  = {"Set to 1 to use liquid saturation pressure at all temperatures"},
  };

  wsm_data["atm_fieldHydrostaticPressure"] = {
      .desc      = R"-x-(Add the hydrostatic pressure to the atmospheric field
    
The field must already be able to compute temperature as a function of
altitude, latitude, and longitude.

If a positive ``fixed_specific_gas_constant`` is not provided,
the field must also consist of correct volume mixing ratios so
that the mass of an average molecule can be computed.

The first altitude in *alt_grid*
is used as the altitude of the ``p0`` grid.  The extrapolation
outside of this range simply uses the formalism of  the select ``hydrostatic_option``.

.. note::
  The gradient changes only at the grid points of the *alt_grid*.
  Please make it dense enough to avoid missing features.  A recommendation
  is to extract the *alt_grid* directly from the temperature field.

  Also be aware that missing VMRs for important species, e.g.,
  :math:`\textrm{N}_2` or :math:`\textrm{O}_2`, will lead to incorrect results.
  The mean molecular mass need these VMRs, so if the VMRs are missing,
  the pressure will not be correct either.
)-x-",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "gravity_operator", "alt_grid"},
      .gin       = {"p0", "fixed_specific_gas_constant", "fixed_atmospheric_temperature", "hydrostatic_option"},
      .gin_type  = {"GeodeticField2,Numeric", "Numeric", "Numeric", "String"},
      .gin_value = {std::nullopt, Numeric{-1}, Numeric{-1}, String{"HydrostaticEquation"}},
      .gin_desc  = {"Lowest altitude pressure field.  :math:`P_0` above.",
                    "Specific gas constant if larger than 0",
                    "Constant atmospheric temperature if larger than 0",
                    "Computational option for levels.  See *HydrostaticPressureOption* for valid options."},
  };

  wsm_data["gravity_operatorCentralMass"] = {
      .desc =
          R"-x-(Sets a gravity operator from the gravitational constant and the mass of the planet

Gets the ellispoid from *surf_field*
)-x-",
      .author    = {"Richard Larsson"},
      .out       = {"gravity_operator"},
      .in        = {"surf_field"},
      .gin       = {"mass"},
      .gin_type  = {"Numeric"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Gravitation constant so that the gravity at radius :math:`r` is :math:`GM / r^2`"},
  };

  wsm_data["spectral_flux_profileFromPathField"] = {
      .desc           = R"--(Computes the spectral flux from a field of paths.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_flux_profile"},
      .in             = {"ray_path_field",
                         "atm_field",
                         "spectral_propmat_agenda",
                         "spectral_rad_space_agenda",
                         "spectral_rad_surface_agenda",
                         "surf_field",
                         "subsurf_field",
                         "freq_grid",
                         "alt_grid",
                         "rte_option"},
      .pass_workspace = true,
  };

  wsm_data["spectral_flux_profileFromSpectralRadianceField"] = {
      .desc =
          R"--(Computes the spectral flux.  The input field must be a profile.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_flux_profile"},
      .in        = {"spectral_rad_field"},
      .gin       = {"pol"},
      .gin_type  = {"Stokvec"},
      .gin_value = {Stokvec{1.0, 0.0, 0.0, 0.0}},
      .gin_desc  = {"Polarization vector for the spectral flux profile"},
  };

  wsm_data["flux_profileIntegrate"] = {
      .desc      = R"--(Computes the spectral flux
)--",
      .author    = {"Richard Larsson"},
      .gout      = {"flux_profile"},
      .gout_type = {"Vector"},
      .gout_desc = {"The spectral flux profile"},
      .in        = {"spectral_flux_profile", "freq_grid"},
  };

  wsm_data["nlte_line_flux_profileIntegrate"] = {
      .desc =
          R"--(Integrate the spectral flux profile to get the line non-LTE flux
)--",
      .author = {"Richard Larsson"},
      .out    = {"nlte_line_flux_profile"},
      .in     = {"spectral_flux_profile", "abs_bands", "atm_profile", "freq_grid"},
  };

  wsm_data["single_radClearskyEmissionPropagation"] = {
      .desc =
          R"--(Computes the spectral radiance for a single frequency using clear-sky emission propagation.

The path is built based on current optical properties and the radiative transfer
equation is solved along the path.  This means that the path is not precomputed
but built on-the-fly, allowing per-frequency refraction.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"single_rad", "single_rad_jac", "ray_path"},
      .in        = {"atm_field",
                    "freq",
                    "jac_targets",
                    "single_rad_space_agenda",
                    "single_rad_surface_agenda",
                    "single_propmat_agenda",
                    "ray_point_back_propagation_agenda",
                    "subsurf_field",
                    "surf_field",
                    "obs_pos",
                    "obs_los",
                    "max_stepsize"},
      .gin       = {"polarization", "max_tau", "cutoff_tau", "hse_derivative", "N"},
      .gin_type  = {"Propmat", "Numeric", "Numeric", "Index", "Index"},
      .gin_value = {Propmat{0, 0, 0, 0, 0, 0, 0}, Numeric{0.01}, Numeric{14.0}, Index{0}, Index{1}},
      .gin_desc =
          {"Delta of the dispersion in polarizized form.  "
           "The dot-product of this and the propagation matrix is treated as the imaginary part of an absorption coefficient, "
           "so -c / (4 pi f) times it is added to the internal *single_dispersion* variable.",
           "The maximum optical thickness per step, min of local *Propmat* A divided by ``max_tau`` "
           "and *max_stepsize* is passed to *ray_point_back_propagation_agendaExecute*.  "
           "Note that this is an approximation that will fail for highly non-linear absorption profiles.  "
           "As implemented, it takes too long steps if going from low to high absorption, and "
           "too short steps when going from high to low absorption.  See it as an approximation.",
           "Cutoff optical thickness for terminating the integration, "
           "computed as total *Propmat* A times distance.  "
           "If exceeded, the atmosphere is considered opaque and the temperature at that coordinate "
           "is used for the background radiation.  "
           "If not exceeded, the actual background is considered.  "
           "Note that errors will be large if exp(-``cutoff_tau``) is not small.",
           "Flag to compute the hypsometric distance derivatives",
           "Number of points to reserve in the ray path"},
      .pass_workspace = true,
  };

  {
    const auto& other = wsm_data.at("single_radClearskyEmissionPropagation");
    wsm_data["spectral_radClearskyEmissionFrequencyDependentPropagation"] = {
        .desc =
            R"--(Wraps *single_radClearskyEmissionPropagation* for a vector of frequencies.

It adds no derivatives through an *AtmModelField*.
)--",
        .author         = {"Richard Larsson"},
        .out            = {"spectral_rad", "spectral_rad_jac"},
        .gout           = {"spectral_ray_path"},
        .gout_type      = {"ArrayOfArrayOfPropagationPathPoint"},
        .gout_desc      = {"The ray paths for each frequency"},
        .in             = {"atm_field",
                           "freq_grid",
                           "jac_targets",
                           "single_rad_space_agenda",
                           "single_rad_surface_agenda",
                           "single_propmat_agenda",
                           "ray_point_back_propagation_agenda",
                           "subsurf_field",
                           "surf_field",
                           "obs_pos",
                           "obs_los",
                           "max_stepsize"},
        .gin            = other.gin,
        .gin_type       = other.gin_type,
        .gin_value      = other.gin_value,
        .gin_desc       = other.gin_desc,
        .pass_workspace = true,
    };
  }

  wsm_data["single_radFromVector"] = {
      .desc =
          R"--(Composition method to extract a single spectral radiance from a vector.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"single_rad", "single_rad_jac"},
      .in        = {"spectral_rad", "spectral_rad_jac"},
      .gin       = {"index"},
      .gin_type  = {"Index"},
      .gin_value = {Index{0}},
      .gin_desc  = {"Index into the first dimension of the spectral radiance"},
  };

  wsm_data["spectral_rad_bkgAgendasAtEndOfPath"] = {
      .desc           = R"--(Computes the background radiation.

This method checks the back of the ray path and calls
*spectral_rad_space_agenda* and *spectral_rad_surface_agenda* as needed.

If the back of the path is still in the atmosphere, an
error is raised.  As is it if the background position is unknown.

.. tip::
    To access subsurface emission, the *spectral_rad_surface_agenda* must be able to handle
    subsurface emission.  It will likely need the surface emission agenda as well,
    but that would be circular.  Therefore, please consider using *spectral_rad_closed_surface_agenda*
    to compute the surface emission without invoking recursion.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_rad_bkg", "spectral_rad_bkg_jac"},
      .in             = {"freq_grid",
                         "jac_targets",
                         "ray_point",
                         "surf_field",
                         "subsurf_field",
                         "spectral_rad_space_agenda",
                         "spectral_rad_surface_agenda"},
      .pass_workspace = true,
  };

  wsm_data["spectral_radDefaultTransmission"] = {
      .desc =
          R"--(Sets default *spectral_rad* and *spectral_rad_jac* for transmission.

The Jacobian variable is all 0s, the background is [1 0 0 0] everywhere
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in     = {"freq_grid", "jac_targets"},
  };

  wsm_data["spectral_radSetToBackground"] = {
      .desc =
          R"--(Set the spectral radiance to the background values.

.. note::
    This method is compositional and useful inside other agendas or meta-methods.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in     = {"spectral_rad_bkg", "spectral_rad_bkg_jac"},
  };

  wsm_data["spectral_radSinglePathEmissionFrequencyLoop"] = {
      .desc =
          R"--(Computes the spectral radiance by looping over frequencies for a single path.

It adds no derivatives through an *AtmModelField*.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_rad", "spectral_rad_jac"},
      .in        = {"spectral_rad",
                    "spectral_rad_jac",
                    "jac_targets",
                    "ray_path",
                    "freq_grid_path",
                    "atm_path",
                    "spectral_propmat_path",
                    "surf_field",
                    "atm_field"},
      .gin       = {"hse_derivative"},
      .gin_type  = {"Index"},
      .gin_value = {Index{0}},
      .gin_desc  = {"Flag to compute the hypsometric distance derivatives"},
  };

  wsm_data["spectral_radUniformCosmicBackground"] = {
      .desc =
          R"--(Background spectral radiance is from a uniform cosmic background temperature.

.. math::
    \vec{I} = \left[ \begin{array}{c} \frac{2h\vec{\nu}^3}{c^2} \frac{1}{e^{\frac{h\vec{\nu}}{kT_c}} - 1} \\ 0 \\ 0 \\ 0 \end{array}\right],

where :math:`T_c` is the cosmic microwave background temperature.  :math:`\nu` is the frequency grid.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad"},
      .in     = {"freq_grid"},
  };

  wsm_data["spectral_radSurfaceBlackbody"] = {
      .desc =
          R"--(Set surface spectral radiance from Planck function of the surface temperature.

.. math::
    \vec{I} = \left[ \begin{array}{c} \frac{2h\vec{\nu}^3}{c^2} \frac{1}{e^{\frac{h\vec{\nu}}{kT_s}} - 1} \\ 0 \\ 0 \\ 0 \end{array}\right],

where :math:`T_s` is the surface temperature extracted at the input *ray_point*.  :math:`\nu` is the frequency grid.

If the surface temperature is the data of a *SurfaceModelField*, its derivatives are those that the
model gives with respect to the stored values of its inputs, see *jac_targetsFinalize*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in     = {"freq_grid", "surf_field", "jac_targets", "ray_point"},
  };

  wsm_data["spectral_radSurfaceDepolarization"] = {
      .desc   = R"--(Depolarizes the radiance leaving the surface.

The linear polarization, Q and U, of *spectral_rad* is scaled by
:math:`1 - D`, with :math:`D` the "depolarization factor" of
*surf_spectral_field* at *ray_point* at each frequency.  :math:`D = 0` keeps
the radiance and :math:`D = 1` leaves it unpolarized.  In the basis of the
facet, where a Fresnel surface gives no U, this scales Q.

The derivatives in *spectral_rad_jac* are scaled alike, and the derivative by a
spectral surface target of the factor is added.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in     = {"spectral_rad", "spectral_rad_jac", "freq_grid", "surf_spectral_field", "jac_targets", "ray_point"},
  };

  wsm_data["spectral_radSurfaceReflectance"] = {
      .desc =
          R"--(Set surface spectral radiance to use sub-surface emission and Fresnel reflectance.

The input path point must be close to the surface.

The *spectral_rad_closed_surface_agenda* should produce the surface emission,
though pure surface emission is fine.

The surface field must contain the surface refractive index.
The refractive index lives under the *SurfacePropertyTag* key "scalar refractive index".

The derivatives by the data of a *SurfaceModelField* are carried to the inputs of the model,
with the derivatives that the model gives with respect to their stored values, see
*jac_targetsFinalize*.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_rad", "spectral_rad_jac"},
      .in             = {"freq_grid",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_spectral_field",
                         "surf_spectral_field",
                         "subsurf_spectral_field",
                         "jac_targets",
                         "ray_point",
                         "spectral_rad_observer_agenda",
                         "spectral_rad_closed_surface_agenda",
                         "spectral_surf_refl_agenda"},
      .pass_workspace = true,
  };

  wsm_data["spectral_radSurfaceScatteringInit"] = {
      .desc =
          R"--(Zero and size *spectral_rad* and *spectral_rad_jac* for surface scattering methods.

The ``spectral_radSurfaceScattering`` methods add their contribution to *spectral_rad*
and *spectral_rad_jac*.  This method must therefore be called before the first of them,
and only once per agenda execution.  It is what makes it possible to chain several
surface scattering methods, for example a diffuse and a specular one, into a single
*spectral_rad_surface_agenda*.

Sizes: *spectral_rad* is (*freq_grid*), *spectral_rad_jac* is (*jac_targets*, *freq_grid*).
)--",
      .author = {"Manfred Brath"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in     = {"freq_grid", "jac_targets"},
  };

  wsm_data["spectral_radSurfaceScatteringDiffuse"] = {
      .desc =
          R"--(Add surface scattering and sub-surface emission to *spectral_rad*.

The input path point must be close to the surface.

Run *spectral_radSurfaceScatteringInit* before this method.  The contribution is added
to *spectral_rad* and *spectral_rad_jac*, so this method may be chained with the other
``spectral_radSurfaceScattering`` methods inside one agenda.

This method adds the sub-surface emission multiplied by the diffuse emissivity to
*spectral_rad*.  When chaining *spectral_radSurfaceScatteringDiffuseDirect* in the same
agenda, set its ``include_emission`` to 0 -- otherwise the diffuse emission is added by
both methods and counted twice.

The incoming quadrature directions are checked against the horizon defined by
the actual surface normal at the point: directions below that horizon
contribute nothing to the scattered term, and directions above it that a flat
horizon would hide are included.  The gating is the same as the beam visibility
test of *spectral_radSurfaceScatteringDiffuseDirect*.  Extend *zen_grid* beyond 90
degrees to capture directions made visible by the surface tilt.

The weights ``zen_grid_weights`` and ``az_grid_weights`` are multiplied pairwise per
direction and applied verbatim -- the method adds no angular geometry factors itself.
The BRDFs are dimensionless scattering kernels (a physical Lambertian BRDF would be
r/pi in [1/sr]), so for physical flux conservation the weights must carry the
projected solid angle factor cos(za_in) dOmega; with pure sin(za) dza daa weights a
uniform incoming radiance field reflects with effective reflectance 2*pi*r.

The *spectral_rad_closed_surface_agenda* should produce the surface emission,
though pure surface emission is fine.

The surface field must contain at least one surface mask for a surface type.
The surface masks lives under the *SurfacePropertyTag* keys, which must be the same as in
*surface_models*.

If ``exclude_suns`` is 1, an incoming direction that falls inside the solar disc of a
sun in *suns* is dropped from the integration (no trace, no contribution).  Use it
when a ``…Direct`` method is chained in the same agenda: those methods add each sun
once as a delta beam, and without the exclusion the sun would be counted twice.
The default 0 keeps the sun inside the quadrature radiation, which is what a chain
without a ``…Direct`` method needs.
)--",
      .author         = {"Manfred Brath"},
      .out            = {"spectral_rad", "spectral_rad_jac"},
      .in             = {"freq_grid",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "surface_models",
                         "jac_targets",
                         "ray_point",
                         "suns",
                         "zen_grid",
                         "az_grid",
                         "zen_grid_weights",
                         "az_grid_weights",
                         "spectral_rad_incoming_agenda",
                         "spectral_rad_closed_surface_agenda"},
      .gin            = {"exclude_suns"},
      .gin_type       = {"Index"},
      .gin_value      = {Index{0}},
      .gin_desc       = {"If 1, incoming directions that hit a sun in *suns* are excluded "
                         "from the integration, because the sun beams are added separately "
                         "by the ``…Direct`` methods.  Set to 1 "
                         "when a Direct method is chained in the same "
                         "*spectral_rad_surface_agenda*, 0 otherwise."},
      .pass_workspace = true,
  };

  wsm_data["spectral_radSurfaceScatteringSpecular"] = {
      .desc =
          R"--(Add specular surface scattering and sub-surface emission to *spectral_rad*.

The input path point must be close to the surface.

Run *spectral_radSurfaceScatteringInit* before this method.  The contribution is added
to *spectral_rad* and *spectral_rad_jac*, so this method may be chained with the other
``spectral_radSurfaceScattering`` methods inside one agenda.

This method adds the sub-surface emission multiplied by the specular emissivity to
*spectral_rad*.  When chaining *spectral_radSurfaceScatteringSpecularDirect* in the same
agenda, set its ``include_emission`` to 0 -- otherwise the specular emission is added by
both methods and counted twice.

The direction of the incoming radiation is the mirror reflection of the
outgoing (ray) direction about the local surface normal, so only a single
incoming direction is traced. The specular BRDF and emissivity are evaluated
at these exact directions; no angular quadrature is required.

The *spectral_rad_closed_surface_agenda* should produce the surface emission,
though pure surface emission is fine.

The surface field must contain at least one surface mask for a surface type.
The surface masks live under the *SurfacePropertyTag* keys, which must be the
same as in *surface_models*.

If ``exclude_suns`` is 1, an incoming direction that falls inside the solar disc of a
sun in *suns* is dropped from the integration (no trace, no contribution).  Use it
when a ``…Direct`` method is chained in the same agenda: those methods add each sun
once as a delta beam, and without the exclusion the sun would be counted twice.
The default 0 keeps the sun inside the mirror-direction radiation, which is what a
chain without a ``…Direct`` method needs.
)--",
      .author         = {"Manfred Brath"},
      .out            = {"spectral_rad", "spectral_rad_jac"},
      .in             = {"freq_grid",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "surface_models",
                         "jac_targets",
                         "ray_point",
                         "suns",
                         "spectral_rad_incoming_agenda",
                         "spectral_rad_closed_surface_agenda"},
      .gin            = {"exclude_suns"},
      .gin_type       = {"Index"},
      .gin_value      = {Index{0}},
      .gin_desc       = {"If 1, incoming directions that hit a sun in *suns* are excluded "
                         "from the integration, because the sun beams are added separately "
                         "by the ``…Direct`` methods.  Set to 1 "
                         "when a Direct method is chained in the same "
                         "*spectral_rad_surface_agenda*, 0 otherwise."},
      .pass_workspace = true,
  };

  wsm_data["spectral_radSurfaceScatteringDiffuseDirect"] = {
      .desc =
          R"--(Add sub-surface emission plus direct (collimated) incoming beam
radiation scattered by a diffuse surface to *spectral_rad*.

The input path point must be close to the surface.

Run *spectral_radSurfaceScatteringInit* before this method.  The contribution is added
to *spectral_rad* and *spectral_rad_jac*, so this method may be chained with the other
``spectral_radSurfaceScattering`` methods inside one agenda.

The sub-surface emission term is multiplied by the diffuse emissivity and added to
*spectral_rad* unless ``include_emission`` is 0.  Every ``spectral_radSurfaceScattering``
method adds its channel's emission term, so chaining *spectral_radSurfaceScatteringDiffuse*
with this method without setting ``include_emission`` to 0 adds the diffuse emission
twice.  The predefined *spectral_rad_surface_agenda* option ``SurfaceScatteringModel``
sets it to 0 on the Direct methods for exactly this reason.

The incoming radiation is one delta-function beam per sun in *suns*.  The beam
direction is estimated internally at the surface point: first geometrically
towards the sun, then refined to a refraction-aware line-of-sight using
*ray_path_observer_agenda* (the same iterative sun-path search as
*sun_pathFromObserverAgenda*, with ``just_hit = 1``).  The control parameters
``angle_cut`` and ``refinement`` are passed to that search.  Only these single
directions are traced and the diffuse BRDF and emissivity are evaluated at
these exact directions; no angular quadrature is required.  This makes the
method much cheaper than *spectral_radSurfaceScatteringDiffuse* for
direct-radiation sources.

With no suns in *suns* there is no scattered term at all, only the surface
emission.  With multiple suns the scattered contributions of all visible suns
are summed.

The beam radiance is interpreted as a delta-weighted radiance: the scattered
term of each sun is exactly BRDF * cos(theta_inc) * incoming radiance, where
theta_inc is the angle between the beam and the actual surface normal.  This
is equivalent to a single unit-weight quadrature point carrying the
projected-area factor in *spectral_radSurfaceScatteringDiffuse*.

If a sun is below the local surface horizon, i.e. on the opposite side of the
surface normal at the point, it contributes nothing (no error); if all suns are
below the horizon only the surface emission is returned.

The *spectral_rad_incoming_agenda* produces the beam radiance along the
estimated line-of-sight of each sun.  The *spectral_rad_closed_surface_agenda*
should produce the surface emission, though pure surface emission is fine.

The surface field must contain at least one surface mask for a surface type.
The surface masks live under the *SurfacePropertyTag* keys, which must be the
same as in *surface_models*.
)--",
      .author         = {"Manfred Brath"},
      .out            = {"spectral_rad", "spectral_rad_jac"},
      .in             = {"freq_grid",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "surface_models",
                         "jac_targets",
                         "ray_point",
                         "suns",
                         "ray_path_observer_agenda",
                         "spectral_rad_incoming_agenda",
                         "spectral_rad_closed_surface_agenda"},
      .gin            = {"angle_cut", "refinement", "include_emission"},
      .gin_type       = {"Numeric", "Index", "Index"},
      .gin_value      = {Numeric{0.0}, Index{1}, Index{1}},
      .gin_desc       = {"The angle delta-cutoff in the iterative sun-path solver [0.0, ...]",
                         "The refinement of the sun-path search algorithm (twice the power of this is the resolution)",
                         "If 1 (default), the sub-surface emission multiplied by the diffuse emissivity is added "
                         "to *spectral_rad*.  Set to 0 when *spectral_radSurfaceScatteringDiffuse* is chained in "
                         "the same *spectral_rad_surface_agenda* -- that method already adds the diffuse emission, "
                         "and adding it here as well double counts it."},
      .pass_workspace = true,
  };

  wsm_data["spectral_radSurfaceScatteringSpecularDirect"] = {
      .desc           = R"--(Add sub-surface emission plus direct (collimated) incoming beam
radiation specularly reflected by the surface to *spectral_rad*.

The input path point must be close to the surface.

Run *spectral_radSurfaceScatteringInit* before this method.  The contribution is added
to *spectral_rad* and *spectral_rad_jac*, so this method may be chained with the other
``spectral_radSurfaceScattering`` methods inside one agenda.

The sub-surface emission term is multiplied by the specular emissivity and added to
*spectral_rad* unless ``include_emission`` is 0.  Every ``spectral_radSurfaceScattering``
method adds its channel's emission term, so chaining *spectral_radSurfaceScatteringSpecular*
with this method without setting ``include_emission`` to 0 adds the specular emission
twice.  The predefined *spectral_rad_surface_agenda* option ``SurfaceScatteringModel``
sets it to 0 on the Direct methods for exactly this reason.

The incoming radiation is one delta-function beam per sun in *suns*.  The
outgoing direction is the ray line-of-sight, and the specular direction is its
mirror reflection about the local surface normal.  A sun contributes only if
that specular direction falls inside the solar disc, i.e. if the angle ``beta``
between the specular direction and the sun centre is not larger than the
angular radius ``alpha`` of the sun as seen from the point
(alpha = asin(sun.radius / distance)).  The test is applied geometrically
first, and again on the refraction-aware beam line-of-sight obtained from
*ray_path_observer_agenda* (the same iterative sun-path search as
*sun_pathFromObserverAgenda*, with ``just_hit = 1``; control parameters
``angle_cut`` and ``refinement``).

Because the disc test uses the actual surface normal, it also gates the local
horizon: a sun below the horizon of a flat or tilted surface contributes
nothing (no error).  If no sun is in the specular direction only the surface
emission is returned.

Only these single directions are traced and the specular BRDF and emissivity
are evaluated at these exact directions; no angular quadrature is required.
The beam radiance is interpreted as a delta-weighted radiance: the scattered
term of each sun is exactly BRDF * incoming radiance.

The *spectral_rad_incoming_agenda* produces the beam radiance along the
estimated line-of-sight of each sun.  The *spectral_rad_closed_surface_agenda*
should produce the surface emission, though pure surface emission is fine.

The surface field must contain at least one surface mask for a surface type.
The surface masks live under the *SurfacePropertyTag* keys, which must be the
same as in *surface_models*.
)--",
      .author         = {"Manfred Brath"},
      .out            = {"spectral_rad", "spectral_rad_jac"},
      .in             = {"freq_grid",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "surface_models",
                         "jac_targets",
                         "ray_point",
                         "suns",
                         "ray_path_observer_agenda",
                         "spectral_rad_incoming_agenda",
                         "spectral_rad_closed_surface_agenda"},
      .gin            = {"angle_cut", "refinement", "include_emission"},
      .gin_type       = {"Numeric", "Index", "Index"},
      .gin_value      = {Numeric{0.0}, Index{1}, Index{1}},
      .gin_desc       = {"The angle delta-cutoff in the iterative sun-path solver [0.0, ...]",
                         "The refinement of the sun-path search algorithm (twice the power of this is the resolution)",
                         "If 1 (default), the sub-surface emission multiplied by the specular emissivity is added "
                         "to *spectral_rad*.  Set to 0 when *spectral_radSurfaceScatteringSpecular* is chained in "
                         "the same *spectral_rad_surface_agenda* -- that method already adds the specular emission, "
                         "and adding it here as well double counts it."},
      .pass_workspace = true,
  };

  wsm_data["spectral_rad_jacEmpty"] = {
      .desc   = R"--(Set the radiation derivative to empty.

Size : (*jac_targets*, *freq_grid*)
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_jac"},
      .in     = {"freq_grid", "jac_targets"},
  };

  wsm_data["spectral_rad_jacFromBackground"] = {
      .desc =
          R"--(Sets *spectral_rad_jac* from the background values.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_jac"},
      .in     = {"spectral_rad_bkg_jac", "spectral_tramat_path"},
  };

  wsm_data["spectral_rad_jacAddPathPropagation"] = {
      .desc =
          R"--(Adds the propagation variables to *spectral_rad_jac*.

It adds no derivatives through an *AtmModelField*, see
*spectral_rad_jacAddPathPropagationFromAtmPathJac*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_jac"},
      .in     = {"spectral_rad_jac", "spectral_rad_jac_path", "jac_targets", "atm_field", "ray_path"},
  };

  wsm_data["spectral_rad_jacAddPathPropagationFromAtmPathJac"] = {
      .desc   = R"--(Adds the propagation variables to *spectral_rad_jac* by *atm_path_jac*.

As *spectral_rad_jacAddPathPropagation*, but the derivatives of the atmosphere at the points
with respect to *atm_field* are those of *atm_path_jac*, as kept when the path was
extracted, so they are not computed again.  The derivatives of a key that an *AtmModelField*
gives are added to the targets of its inputs, through the derivatives of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_jac"},
      .in     = {"spectral_rad_jac", "spectral_rad_jac_path", "atm_path_jac"},
  };

  wsm_data["spectral_radApplyUnit"] = {
      .desc   = R"(Applies a unit to *spectral_rad*, returning a new field

The unit is *spectral_rad_transform_operator*.  See *SpectralRadianceUnitType* for valid use cases and limitations.

.. warning::
  This is a destructive method.  Any use of it means that it is undefined behavior
  to use *spectral_rad* or *spectral_rad_jac* in future methods.
)",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in =
          {
              "spectral_rad",
              "spectral_rad_jac",
              "freq_grid",
              "ray_point",
              "spectral_rad_transform_operator",
          },
  };

  wsm_data["spectral_radApplyForwardUnit"] = {
      .desc =
          R"(Helper to call *spectral_radApplyUnit* when you do not have *spectral_rad_jac*.
)",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad"},
      .in =
          {
              "spectral_rad",
              "freq_grid",
              "ray_point",
              "spectral_rad_transform_operator",
          },
  };

  wsm_data["spectral_surf_reflFlatRealFresnel"] = {
      .desc =
          R"--(Set the surface reflectance to the flat real Fresnel reflectance

.. math::
    \begin{array}{lcr}
        \theta_2 &=& \arcsin\left(\frac{\Re{n_1}}{\Re{n_2}}\sin{\theta_1}\right)\\[5pt]
        R_v &=& \frac{n_2\cos\left(\theta_1\right) -
                      n_1\cos\left(\theta_2\right)}
                     {n_2\cos\left(\theta_1\right) +
                      n_1\cos\left(\theta_2\right)}\\[5pt]
        R_h &=& \frac{n_1\cos\left(\theta_1\right) -
                      n_2\cos\left(\theta_2\right)}
                     {n_1\cos\left(\theta_1\right) +
                      n_2\cos\left(\theta_2\right)},
    \end{array}

where :math:`\theta_1` is the angle of incidence, :math:`\theta_2` is the angle of refraction, and
:math:`n_1` and :math:`n_2` are the refractive indices of the two media.

We get :math:`n_1` and :math:`\theta_1` from the *ray_point* and extracts
:math:`n_2` from the *surf_field* parameter ``"scalar refractive index"``.

The reflectance matrix is

.. math::
    \mathbf{R} = \frac{1}{2}\left[
    \begin{array}{cccc}
            R_v\overline{R_v} + R_h\overline{R_h} & R_v\overline{R_v} - R_h\overline{R_h} & 0 & 0 \\
            R_v\overline{R_v} - R_h\overline{R_h} & R_v\overline{R_v} + R_h\overline{R_h} & 0 & 0 \\
            0 & 0 & \Re\left(R_h\overline{R_v} + R_v\overline{R_h}\right) & \Im\left(R_h\overline{R_v} - R_v\overline{R_h}\right) \\
            0 & 0 & \Im\left(R_v\overline{R_h} - R_h\overline{R_v}\right) & \Re\left(R_h\overline{R_v} + R_v\overline{R_h}\right) \\
    \end{array}\right]
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_surf_refl", "spectral_surf_refl_jac"},
      .in     = {"freq_grid", "surf_field", "ray_point", "jac_targets"},
  };

  wsm_data["spectral_surf_reflFlatScalar"] = {
      .desc =
          R"--(Set the surface reflectance to a flat scalar reflectance

We get :math:`r` from the *surf_field* parameter ``"flat scalar reflectance"``.

The reflectance is the same for vertical and horizontal polarization.
A power reflectance carries no phase between the two, so the matrix is
that of an isotropic mirror, :math:`R_v = -R_h = \sqrt{r}` in the
convention of *spectral_surf_reflFlatRealFresnel*, which reverses
circular polarization:

.. math::
    \mathbf{R} = \left[
    \begin{array}{cccc}
            r&0&0&0\\
            0&r&0&0\\
            0&0&-r&0\\
            0&0&0&-r\\
    \end{array}\right]
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_surf_refl", "spectral_surf_refl_jac"},
      .in     = {"freq_grid", "surf_field", "ray_point", "jac_targets"},
  };

  wsm_data["tessem_nnReadAscii"] = {
      .desc      = R"--(Read an original TESSEM2 neural-network parameter file.)--",
      .author    = {"The ARTS developers"},
      .gout      = {"tessem_nn"},
      .gout_type = {"TessemNN"},
      .gout_desc = {"The loaded TESSEM neural network."},
      .gin       = {"filename"},
      .gin_type  = {"String"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Path to a TESSEM2 ASCII neural-network file."},
  };

  wsm_data["telsem_atlasReadAscii"] = {
      .desc      = R"--(Read one original TELSEM2 monthly atlas file.)--",
      .author    = {"The ARTS developers"},
      .out       = {"telsem_atlas"},
      .gin       = {"filename", "month"},
      .gin_type  = {"String", "Index"},
      .gin_value = {std::nullopt, Index{0}},
      .gin_desc  = {"Path to a TELSEM2 ASCII atlas file.", "Month represented by the atlas (0 if unspecified)."},
  };

  wsm_data["spectral_surf_reflTessem"] = {
      .desc   = R"--(Compute polarized specular ocean reflectance with TESSEM2.

The method reads surface temperature from the canonical ``t`` entry and the
properties ``"wind speed"`` [m/s] and ``"salinity"`` [kg/kg] from
*surf_field*.  Spatially varying fields and surface Jacobian targets for all
three inputs are supported.  Kirchhoff-consistent emission is supplied by the
closed-surface agenda used by *spectral_radSurfaceReflectance*.

The model gives the power reflectances :math:`r_v` and :math:`r_h` but not
the phase between the amplitudes, so the U and V diagonal elements are
:math:`-\sqrt{r_v r_h}`, as for a loss-free Fresnel surface below the
Brewster angle.
)--",
      .author = {"The ARTS developers"},
      .out    = {"spectral_surf_refl", "spectral_surf_refl_jac"},
      .in     = {"freq_grid", "surf_field", "ray_point", "jac_targets", "tessem_neth", "tessem_netv"},
  };

  wsm_data["spectral_surf_reflTelsem"] = {
      .desc      = R"--(Compute polarized specular land reflectance with TELSEM2.

The atlas selects the surface emissivity from the ray point's latitude and
longitude and interpolates it in frequency and incidence angle.  Set
``max_distance`` to a positive angular distance in degrees to permit nearest
land-cell lookup; the default requires the requested cell to exist.

The model gives the power reflectances :math:`r_v` and :math:`r_h` but not
the phase between the amplitudes, so the U and V diagonal elements are
:math:`-\sqrt{r_v r_h}`, as for a loss-free Fresnel surface below the
Brewster angle.
)--",
      .author    = {"The ARTS developers"},
      .out       = {"spectral_surf_refl", "spectral_surf_refl_jac"},
      .in        = {"freq_grid", "surf_field", "ray_point", "jac_targets", "telsem_atlas"},
      .gin       = {"max_distance"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{-1}},
      .gin_desc  = {"Maximum nearest-atlas-cell distance [degrees], or a negative value to disable nearest lookup."},
  };

  wsm_data["spectral_propmatWindFix"] = {
      .desc   = R"--(Fix for the wind field derivative.

The *spectral_propmat_agenda* will set the wind derivatives to 
those of the frequency derivative if this method is not used.  This
will cause the wind field to be treated as a frequency derivative,
meaning no *oemCalc* or other functionality that requires the Jacobian
matrix to be calculated will work.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_propmat"},
      .in     = {"spectral_propmat", "freq_grid", "jac_targets", "freq_wind_shift_jac"},
  };

  wsm_data["spectral_propmatAddLines"] = {
      .desc      = R"--(Add line-by-line absorption to the propagation matrix.

See :doc:`concept.absorption.lbl` for details.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_propmat"},
      .in        = {"spectral_propmat",
                    "freq_grid",
                    "jac_targets",
                    "select_species",
                    "abs_bands",
                    "abs_ecs_data",
                    "atm_point",
                    "ray_point"},
      .gin       = {"no_negative_absorption"},
      .gin_type  = {"Index"},
      .gin_value = {Index{1}},
      .gin_desc  = {"Turn off to allow individual absorbers to have negative absorption"},
  };

  wsm_data["spectral_propmatAddVoigtLTE"] = {
      .desc      = R"--(Add line-by-line absorption to the propagation matrix.

See :doc:`concept.absorption.lbl` for details.

This is only for LTE lines in Voigt.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_propmat"},
      .gout      = {"spectral_dispersion", "spectral_dispersion_jac"},
      .gout_type = {"Vector", "Matrix"},
      .gout_desc =
          {"Refractivity, n - 1, from the main component, i.e., -c imag(A) / (4 pi f) of the complex *Propmat* [-]",
           "Refractivity Jacobian matrix, n - 1, from the main component, i.e., -c imag(A) / (4 pi f) of the complex *Propmat*"},
      .in  = {"spectral_propmat", "freq_grid", "jac_targets", "select_species", "abs_bands", "atm_point", "ray_point"},
      .gin = {"no_negative_absorption"},
      .gin_type  = {"Index"},
      .gin_value = {Index{1}},
      .gin_desc  = {"Turn off to allow individual absorbers to have negative absorption"},
  };

  wsm_data["spectral_propmatMemoryIntensiveAddVoigtLTE"] = {
      .desc      = R"--(Add line-by-line absorption to the propagation matrix.

See :doc:`concept.absorption.lbl` for details.

This is only for LTE lines in Voigt.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_propmat"},
      .gout      = {"spectral_dispersion", "spectral_dispersion_jac"},
      .gout_type = {"Vector", "Matrix"},
      .gout_desc =
          {"Refractivity, n - 1, from the main component, i.e., -c imag(A) / (4 pi f) of the complex *Propmat* [-]",
           "Refractivity Jacobian matrix, n - 1, from the main component, i.e., -c imag(A) / (4 pi f) of the complex *Propmat*"},
      .in  = {"spectral_propmat", "freq_grid", "jac_targets", "select_species", "abs_bands", "atm_point", "ray_point"},
      .gin = {"no_negative_absorption"},
      .gin_type  = {"Index"},
      .gin_value = {Index{1}},
      .gin_desc  = {"Turn off to allow individual absorbers to have negative absorption"},
  };

  wsm_data["single_propmatInit"] = {.desc   = R"--(Initialize single-point propagation matrix fields.
)--",
                                    .author = {"Richard Larsson"},
                                    .out    = {"single_propmat",
                                               "single_propmat_jac",
                                               "single_nlte_srcvec",
                                               "single_nlte_srcvec_jac",
                                               "single_dispersion",
                                               "single_dispersion_jac"},
                                    .in     = {"jac_targets"}};

  wsm_data["single_dispersionAddGasMicrowavesEarth"] = {
      .desc =
          R"--(Add microwave gas refractivity for an Earth-like atmosphere.

This is the non-dispersive Bevis et al. (1994) model used by ARTS 2.  It
depends on pressure, temperature, and the H2O volume-mixing ratio in
*atm_point*.  H2O is optional and a missing H2O entry gives the dry-air value.

The added value is :math:`n-1`, matching the convention consumed by
*ray_point_back_propagation_agenda* with its ``RefractiveStepwise`` option.
The expression is

.. math::

  n - 1 = \frac{k_1 (P-e) + (k_2 + k_3/T)e}{T},

where :math:`e` is the water-vapour partial pressure.  The default coefficients
are adjusted for pressure in Pa.

This method contributes refractivity only.  It does not add absorption to
*single_propmat* or derivatives to *single_dispersion_jac*.
  )--",
      .author    = {"Patrick Eriksson", "Richard Larsson"},
      .out       = {"single_dispersion"},
      .in        = {"single_dispersion", "atm_point"},
      .gin       = {"k1", "k2", "k3"},
      .gin_type  = {"Numeric", "Numeric", "Numeric"},
      .gin_value = {Numeric{77.6e-8}, Numeric{70.4e-8}, Numeric{3.739e-3}},
      .gin_desc  = {"Dry-air coefficient [K/Pa]",
                    "Water-vapour coefficient [K/Pa]",
                    "Water-vapour coefficient [K^2/Pa]"},
  };

  wsm_data["single_dispersionAddGasMicrowavesGeneral"] = {
      .desc =
          R"--(Add microwave gas refractivity for a planetary atmosphere.

This is the non-dispersive Newell and Baird (1965) mixture model used by
ARTS 2.  It supports N2, O2, CO2, H2, He, and H2O.  Every species is optional:
only supported species present in *atm_point* contribute.  Their VMRs are
normalized by the sum of the supported VMRs that are present.  If none are
present, the method adds zero refractivity.

Reference refractivities are scaled from 273.15 K and 760 Torr to the pressure
and temperature in *atm_point*.  The added value is :math:`n-1`, matching the
convention consumed by *ray_point_back_propagation_agenda* with its
``RefractiveStepwise`` option.

This method contributes refractivity only.  It does not add absorption to
*single_propmat* or derivatives to *single_dispersion_jac*.
  )--",
      .author = {"Jana Mendrok", "Richard Larsson"},
      .out    = {"single_dispersion"},
      .in     = {"single_dispersion", "atm_point"},
  };

  wsm_data["single_propmat_agendaSetGasMicrowavesEarth"] = {
      .desc =
          R"--(Configure *single_propmat_agenda* for Earth microwave gas refraction.

The agenda initializes all single-frequency propagation quantities and adds
the Earth microwave gas refractivity.  Pair it with
``ray_point_back_propagation_agendaSet(option="RefractiveStepwise")`` and a
frequency-dependent propagation method such as
*spectral_radClearskyEmissionFrequencyDependentPropagation*.

The resulting agenda contains no absorption model.  Build a custom
*single_propmat_agenda* when absorption and refraction are both needed.
  )--",
      .author    = {"Patrick Eriksson", "Richard Larsson"},
      .out       = {"single_propmat_agenda"},
      .gin       = {"k1", "k2", "k3"},
      .gin_type  = {"Numeric", "Numeric", "Numeric"},
      .gin_value = {Numeric{77.6e-8}, Numeric{70.4e-8}, Numeric{3.739e-3}},
      .gin_desc  = {"Dry-air coefficient [K/Pa]",
                    "Water-vapour coefficient [K/Pa]",
                    "Water-vapour coefficient [K^2/Pa]"},
  };

  wsm_data["single_propmat_agendaSetGasMicrowavesGeneral"] = {
      .desc =
          R"--(Configure *single_propmat_agenda* for planetary microwave gas refraction.

The agenda initializes all single-frequency propagation quantities and adds
the general microwave gas-mixture refractivity.  Pair it with
``ray_point_back_propagation_agendaSet(option="RefractiveStepwise")`` and a
frequency-dependent propagation method such as
*spectral_radClearskyEmissionFrequencyDependentPropagation*.

The resulting agenda contains no absorption model.  Build a custom
*single_propmat_agenda* when absorption and refraction are both needed.
  )--",
      .author = {"Jana Mendrok", "Richard Larsson"},
      .out    = {"single_propmat_agenda"},
  };

  wsm_data["single_dispersionAddWaterVisibleNIRHarvey98"] = {
      .desc =
          R"--(Add the Harvey et al. (1998) water/steam refractivity to *single_dispersion*.

The model covers the real refractive index in the visible and near infrared.
The added value is :math:`n-1`, matching the convention consumed by
*ray_point_back_propagation_agenda* when it uses its ``RefractiveStepwise``
option.

By default, the water mass density is derived from the H2O VMR, pressure,
temperature, and isotopologue masses in *atm_point*.  Set
``water_mass_density`` to a non-negative value to use an explicit density
instead.  An explicit value is useful for liquid-water calculations.

This method only contributes refractivity.  It does not add absorption to
*single_propmat* or derivatives to *single_dispersion_jac*.
)--",
      .author    = {"Manfred Brath", "Richard Larsson"},
      .out       = {"single_dispersion"},
      .in        = {"single_dispersion", "freq", "atm_point"},
      .gin       = {"water_mass_density", "check_validity"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {Numeric{-1.0}, Index{1}},
      .gin_desc  = {"Water mass density [kg/m3]. A negative value derives it from the H2O VMR in atm_point.",
                    "Enforce the published temperature, density, and wavelength validity ranges."},
  };

  wsm_data["single_propmat_agendaSetWaterVisibleNIRHarvey98"] = {
      .desc =
          R"--(Configure *single_propmat_agenda* for Harvey98 water/steam refraction.

The agenda initializes all single-frequency propagation quantities and then
adds Harvey98 water refractivity.  Pair it with
``ray_point_back_propagation_agendaSet(option="RefractiveStepwise")`` and a
frequency-dependent propagation method such as
*spectral_radClearskyEmissionFrequencyDependentPropagation*.

The resulting agenda contains no absorption model.  Build a custom
*single_propmat_agenda* if absorption and Harvey98 refraction are both needed.
)--",
      .author    = {"Manfred Brath", "Richard Larsson"},
      .out       = {"single_propmat_agenda"},
      .gin       = {"water_mass_density", "check_validity"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {Numeric{-1.0}, Index{1}},
      .gin_desc  = {"Water mass density [kg/m3]. A negative value derives it from the H2O VMR in atm_point.",
                    "Enforce the published temperature, density, and wavelength validity ranges."},
  };

  wsm_data["single_propmatAddVoigtLTE"] = {
      .desc      = R"--(Add line-by-line absorption to the propagation matrix.

See :doc:`concept.absorption.lbl` for details.

This is only for LTE lines in Voigt.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"single_propmat", "single_propmat_jac", "single_dispersion", "single_dispersion_jac"},
      .in        = {"single_propmat",
                    "single_propmat_jac",
                    "single_dispersion",
                    "single_dispersion_jac",
                    "freq",
                    "jac_targets",
                    "select_species",
                    "abs_bands",
                    "atm_point",
                    "ray_point"},
      .gin       = {"no_negative_absorption"},
      .gin_type  = {"Index"},
      .gin_value = {Index{1}},
      .gin_desc  = {"Turn off to allow individual absorbers to have negative absorption"},
  };

  wsm_data["spectral_propmatAddLookup"] = {
      .desc      = R"--(Add line-by-line absorption to the propagation matrix.

See :doc:`concept.absorption.lookup` for details.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_propmat"},
      .in        = {"spectral_propmat", "freq_grid", "jac_targets", "select_species", "abs_lookup_data", "atm_point"},
      .gin       = {"no_negative_absorption",
                    "p_interp_order",
                    "t_interp_order",
                    "water_interp_order",
                    "f_interp_order",
                    "extpolfac"},
      .gin_type  = {"Index", "Index", "Index", "Index", "Index", "Numeric"},
      .gin_value = {Index{1}, Index{7}, Index{7}, Index{7}, Index{7}, Numeric{0.5}},
      .gin_desc  = {"Turn off to allow individual absorbers to have negative absorption",
                    "Interpolation order for pressure",
                    "Interpolation order for temperature",
                    "Interpolation order for water vapor",
                    "Interpolation order for frequency",
                    "Extrapolation factor"},
  };

  wsm_data["jac_targetsToggleRelativeHumidityAtmTarget"] = {
      .desc                   = R"--(Toggles relative humidity or absolute retrievals.

If the target is in relative humidity mode, it becomes absolute.
If the target is not in relative humidity mode, it becomes relative humidity.

Overwrites all other functional toggles.
)--",
      .author                 = {"Richard Larsson"},
      .out                    = {"jac_targets"},
      .in                     = {"jac_targets", "atm_field", "water_equivalent_pressure_operator"},
      .gin                    = {"key", "nonnegative"},
      .gin_type               = {AtmKeyValStruct{}.str, "Index"},
      .python_generic_sorting = {AtmKeyValStruct{}.ord, {}},
      .gin_value              = {std::nullopt, Index{1}},
      .gin_desc               = {"Key to toggle", "Whether or not to zero-out negative values"},
  };

  wsm_data["jac_targetsToggleRelativeAtmTarget"] = {
      .desc                   = R"--(Toggles relative or absolute retrievals.

If the target is in relative mode, it becomes absolute.
If the target is not in relative mode, it becomes relative.

Overwrites all other functional toggles.
)--",
      .author                 = {"Richard Larsson"},
      .out                    = {"jac_targets"},
      .in                     = {"jac_targets", "atm_field"},
      .gin                    = {"key"},
      .gin_type               = {AtmKeyValStruct{}.str},
      .python_generic_sorting = {AtmKeyValStruct{}.ord},
      .gin_value              = {std::nullopt},
      .gin_desc               = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleLogarithmicAtmTarget"] = {
      .desc                   = R"--(Toggles logarithmic or absolute retrievals.

If the target is in logarithmic mode, it becomes absolute.
If the target is not in logarithmic mode, it becomes logarithmic.

Overwrites all other functional toggles.
)--",
      .author                 = {"Richard Larsson"},
      .out                    = {"jac_targets"},
      .in                     = {"jac_targets", "atm_field"},
      .gin                    = {"key"},
      .gin_type               = {AtmKeyValStruct{}.str},
      .python_generic_sorting = {AtmKeyValStruct{}.ord},
      .gin_value              = {std::nullopt},
      .gin_desc               = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleLogRelAtmTarget"] = {
      .desc                   = R"--(Toggles logarithmic/relative or absolute retrievals.

This means to take the logarithm of the relative value.

If the target is in logarithmic/relative mode, it becomes absolute.
If the target is not in logarithmic/relative mode, it becomes logarithmic/relative.

Overwrites all other functional toggles.
)--",
      .author                 = {"Richard Larsson"},
      .out                    = {"jac_targets"},
      .in                     = {"jac_targets", "atm_field"},
      .gin                    = {"key"},
      .gin_type               = {AtmKeyValStruct{}.str},
      .python_generic_sorting = {AtmKeyValStruct{}.ord},
      .gin_value              = {std::nullopt},
      .gin_desc               = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleRelativeSurfaceTarget"] = {
      .desc      = R"--(Toggles relative or absolute retrievals.

If the target is in relative mode, it becomes absolute.
If the target is not in relative mode, it becomes relative.

Overwrites all other functional toggles.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "surf_field"},
      .gin       = {"key"},
      .gin_type  = {"SurfaceKey,SurfacePropertyTag"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleLogarithmicSurfaceTarget"] = {
      .desc      = R"--(Toggles logarithmic or absolute retrievals.

If the target is in logarithmic mode, it becomes absolute.
If the target is not in logarithmic mode, it becomes logarithmic.

Overwrites all other functional toggles.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "surf_field"},
      .gin       = {"key"},
      .gin_type  = {"SurfaceKey,SurfacePropertyTag"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleLogRelSurfaceTarget"] = {
      .desc      = R"--(Toggles logarithmic/relative or absolute retrievals.

This means to take the logarithm of the relative value.

If the target is in logarithmic/relative mode, it becomes absolute.
If the target is not in logarithmic/relative mode, it becomes logarithmic/relative.

Overwrites all other functional toggles.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "surf_field"},
      .gin       = {"key"},
      .gin_type  = {"SurfaceKey,SurfacePropertyTag"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleRelativeSubsurfaceTarget"] = {
      .desc      = R"--(Toggles relative or absolute retrievals.

If the target is in relative mode, it becomes absolute.
If the target is not in relative mode, it becomes relative.

Overwrites all other functional toggles.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "subsurf_field"},
      .gin       = {"key"},
      .gin_type  = {"SubsurfaceKey"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleLogarithmicSubsurfaceTarget"] = {
      .desc      = R"--(Toggles logarithmic or absolute retrievals.

If the target is in logarithmic mode, it becomes absolute.
If the target is not in logarithmic mode, it becomes logarithmic.

Overwrites all other functional toggles.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "subsurf_field"},
      .gin       = {"key"},
      .gin_type  = {"SubsurfaceKey"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Key to toggle"},
  };

  wsm_data["jac_targetsToggleLogRelSubsurfaceTarget"] = {
      .desc      = R"--(Toggles logarithmic/relative or absolute retrievals.

This means to take the logarithm of the relative value.

If the target is in logarithmic/relative mode, it becomes absolute.
If the target is not in logarithmic/relative mode, it becomes logarithmic/relative.

Overwrites all other functional toggles.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "subsurf_field"},
      .gin       = {"key"},
      .gin_type  = {"SubsurfaceKey"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Key to toggle"},
  };

  {
    //! The record of a method that sets a target of one field as manual
    const auto set_manual =
        [](const std::string& field, const std::string& key_type, ArrayOfArrayOfIndex python_generic_sorting) {
          return WorkspaceMethodInternalRecord{
              .desc                   = arts::format(R"--(Sets a target of *{0}* as manual.

*measurement_jacPerturbationFromSensor* overwrites the derivative of a manual
target.  It perturbs the data of the target in *{0}* by ``d``, one
element at a time, and divides the change of *measurement_vec* by ``d``.
The analytical derivative of the target is still computed before it is
overwritten, so no work is saved.

The perturbation is of the field itself, so the derivative is with regards to
the field.  *measurement_jacTransformations* turns it into the derivative with
regards to the model state, as it does for analytical derivatives.
)--",
                                                     field),
              .author                 = {"Richard Larsson"},
              .out                    = {"jac_targets"},
              .in                     = {"jac_targets"},
              .gin                    = {"key", "d"},
              .gin_type               = {key_type, "Numeric"},
              .python_generic_sorting = std::move(python_generic_sorting),
              .gin_value              = {std::nullopt, std::nullopt},
              .gin_desc               = {"Key of the target", "The perturbation of the field"},
          };
        };

    auto atm  = set_manual("atm_field", AtmKeyValStruct{}.str, {AtmKeyValStruct{}.ord, {}});
    atm.desc += "\nTargets that overlap the target share its model state and are perturbed with it.\n";
    wsm_data["jac_targetsSetManualAtmTarget"]     = std::move(atm);
    wsm_data["jac_targetsSetManualSurfaceTarget"] = set_manual("surf_field", "SurfaceKey,SurfacePropertyTag", {});
    wsm_data["jac_targetsSetManualSubsurfaceTarget"] =
        set_manual("subsurf_field", "SubsurfaceKey,SubsurfacePropertyTag", {});
    wsm_data["jac_targetsSetManualAtmSpectralTarget"] = set_manual("atm_spectral_field", "AtmSpectralPropertyTag", {});
    wsm_data["jac_targetsSetManualSurfaceSpectralTarget"] =
        set_manual("surf_spectral_field", "SurfaceSpectralPropertyTag", {});
    wsm_data["jac_targetsSetManualSubsurfaceSpectralTarget"] =
        set_manual("subsurf_spectral_field", "SubsurfaceSpectralPropertyTag", {});
  }

  wsm_data["jac_targetsInit"] = {
      .desc   = R"--(Initialize or reset the *jac_targets*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"jac_targets"},
  };

  wsm_data["jac_targetsOff"] = {
      .desc   = R"--(Turns off *jac_targets*
)--",
      .author = {"Richard Larsson"},
      .out    = {"jac_targets"},
  };

  wsm_data["jac_targetsFinalize"] = {
      .desc   = R"--(Finalize *jac_targets*.

The finalization computes the size of the required *model_state_vec*.
It is thus necessary if any *oemCalc* or other functionality that requires the
building of an actual Jacobian matrix.

If an input of a model of a field is a target, an internal target
(``internal_only``) is added for the key of the model, so that the derivatives by
it are computed.  The models are the *AtmModelField* of *atm_field*, the
*SurfaceModelField* of *surf_field* and the *SubsurfaceModelField* of
*subsurf_field*.  The internal target is not retrieved: it has no elements in
*model_state_vec*, as the derivatives of the model carry them to its inputs.  Its
perturbation is 0.1, as for the targets that are added by the methods.  Methods
that compute derivatives by perturbing the atmosphere, such as propagation
matrices from a lookup table, use that perturbation.  You might have to set the
perturbation manually if you use such methods: change the perturbation ``d`` of
the internal target in the finalized *jac_targets*.

The data of a model cannot be retrieved, so any other target for the key of a
model is an error.  Retrieve the inputs of the model instead.  Finalize the
targets only once: an internal target that a second finalization finds without a
retrieved input is an error.
)--",
      .author = {"Richard Larsson"},
      .out    = {"jac_targets"},
      .in     = {"jac_targets",
                 "atm_field",
                 "atm_spectral_field",
                 "surf_field",
                 "surf_spectral_field",
                 "subsurf_field",
                 "subsurf_spectral_field",
                 "abs_bands",
                 "measurement_sensors"},
  };

  const auto jac2oem = [&wsm_data](const std::string& name) {
    auto v  = wsm_data.at(name);
    v.desc += arts::format(R"(
This method wraps *{}* together with adding the covariance matrices,
to ``oem.covmat_diagonal_blocks`` for assembly by *oemFinalizeDiagonal*.

The input covariance matrices must fit the size of the later computed model state
represented by *jac_targets*. The inverse block is optional.
)",
                           name);
    v.out.insert(v.out.begin() + 1, "oem");
    v.in.insert(v.in.begin() + 1, "oem");
    v.size_constraints = false;
    v.gin.insert(v.gin.end(), "matrix");
    v.gin.insert(v.gin.end(), "inverse");
    v.gin_type.insert(v.gin_type.end(), "BlockMatrix");
    v.gin_type.insert(v.gin_type.end(), "BlockMatrix");
    v.gin_value.insert(v.gin_value.end(), std::nullopt);
    v.gin_value.insert(v.gin_value.end(), BlockMatrix{});
    v.gin_desc.insert(v.gin_desc.end(), "The covariance diagonal block matrix");
    v.gin_desc.insert(v.gin_desc.end(), "The inverse covariance diagonal block matrix");

    if (not v.python_generic_sorting.empty()) {
      v.python_generic_sorting.emplace_back();
      v.python_generic_sorting.emplace_back();
    }

    return v;
  };

  wsm_data["jac_targetsAddErrorPolyFit"] = {
      .desc =
          R"--(Set a measurement error to polynomial fit.

This is a generic error that is simply added to *measurement_vec* as if

.. math::

    y = y_0 + \epsilon(p_0,\; p_1,\; \cdots,\; p_n),

where :math:`y` represents *measurement_vec* and :math:`y_0` is the measurement vector without any errors)

Order 0 means constant: :math:`y = y_0 + a`

Order 1 means linear:   :math:`y = y_0 + a + b t`

and so on.  The derivatives that are added to the *model_state_vec* are
those with regards to a, b, etc..

The GIN ``sensor_elem`` is the index of the sensor in *measurement_sensors*.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "measurement_sensors"},
      .gin       = {"t", "sensor_elem", "polyorder"},
      .gin_type  = {"Vector", "Index", "Index"},
      .gin_value = {std::nullopt, std::nullopt, Index{0}},
      .gin_desc  = {"The grid of :math:`y`.  As :math:`t` above.",
                    "The index of the sensor in *measurement_sensors*",
                    "The order of the polynomial fit.  Maximum :math:`n` above."},
  };
  wsm_data["oemAddErrorPolyFit"] = jac2oem("jac_targetsAddErrorPolyFit");

  wsm_data["jac_targetsAddSensorFrequencyPolyOffset"] = {
      .desc =
          R"--(Set sensor frequency derivative to use polynomial fitting offset

Order 0 means constant: :math:`f := f_0 + a`

Order 1 means linear:   :math:`f := f_0 + a + b t`

and so on, where :math:`t` is :math:`f_0` mapped to :math:`[-1, 1]` over the
grid.  So all coefficients are frequency shifts, :math:`a` at the centre of
the grid and :math:`a \pm b` at its edges.  The derivatives that are added
to the *model_state_vec* are those with regards to a, b, etc..
*measurement_jacPerturbationFromSensor* computes them.

The GIN ``sensor_elem`` is the index of the sensor in *measurement_sensors*.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets", "measurement_sensors"},
      .gin       = {"d", "sensor_elem", "polyorder"},
      .gin_type  = {"Numeric", "Index", "Index"},
      .gin_value = {Numeric{0.1}, std::nullopt, Index{0}},
      .gin_desc  = {"The perturbation used in methods that cannot compute derivatives analytically",
                    "The index of the sensor in *measurement_sensors*",
                    "The order of the polynomial fit"},
  };
  wsm_data["oemAddSensorFrequencyPolyOffset"] = jac2oem("jac_targetsAddSensorFrequencyPolyOffset");

  wsm_data["jac_targetsAddTemperature"] = {
      .desc      = R"--(Set temperature derivative.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"d"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{0.1}},
      .gin_desc  = {"The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddTemperature"] = jac2oem("jac_targetsAddTemperature");

  wsm_data["jac_targetsAddPressure"] = {
      .desc      = R"--(Set pressure derivative.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"d"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{0.1}},
      .gin_desc  = {"The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddPressure"] = jac2oem("jac_targetsAddPressure");

  wsm_data["jac_targetsAddMagneticField"] = {
      .desc      = R"--(Set magnetic field derivative.

See *FieldComponent* for valid ``component``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"component", "d"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The component to use [u, v, w]",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddMagneticField"] = jac2oem("jac_targetsAddMagneticField");

  wsm_data["jac_targetsAddOverlappingMagneticField"] = {
      .desc   = R"--(Set magnetic field derivative for overlapping fields.

An overlapping field means that the derivative is computed but that the
x-component of the jacobian is at the same position as another Jacobian
target.

The reason for this method is that it allows representing the (signed) absolute
magnetic field derivative as a combination of the three magnetic field components.

To call this method, you first have added 1 component of the magnetic field
derivative, and then you call this method to add the second and third component.

The magnetic field must be a magnitude field, see *atm_fieldAbsoluteMagneticField*.  Overlapping
targets cannot be transformed, e.g., to relative or logarithmic targets.
)--",
      .author = {"Richard Larsson"},
      .out    = {"jac_targets"},
      .in     = {"jac_targets"},
  };
  wsm_data["oemAddOverlappingMagneticField"] = jac2oem("jac_targetsAddOverlappingMagneticField");

  wsm_data["jac_targetsAddWindField"] = {
      .desc      = R"--(Set wind field derivative.

Note that the derivatives from methods that takes the frequency will return
their derivatives as if these were frequency derivatives.

See *FieldComponent* for valid ``component``
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"component", "d"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The component to use [u, v, w]",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddWindField"] = jac2oem("jac_targetsAddWindField");

  wsm_data["jac_targetsAddOverlappingWindField"] = {
      .desc   = R"--(Set wind field derivative for overlapping fields.

An overlapping field means that the derivative is computed but that the
x-component of the jacobian is at the same position as another Jacobian
target.

The reason for this method is that it allows representing the (signed) absolute
wind speed derivative as a combination of the three wind field components.

To call this method, you first have added 1 component of the wind field
derivative, and then you call this method to add the second and third component.

The wind field must be a magnitude field, see *atm_fieldAbsoluteWindField*.  Overlapping
targets cannot be transformed, e.g., to relative or logarithmic targets.
)--",
      .author = {"Richard Larsson"},
      .out    = {"jac_targets"},
      .in     = {"jac_targets"},
  };
  wsm_data["oemAddOverlappingWindField"] = jac2oem("jac_targetsAddOverlappingWindField");

  wsm_data["jac_targetsAddSpeciesVMR"] = {
      .desc      = R"--(Set volume mixing ratio derivative.

See *SpeciesEnum* for valid ``species``
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"species", "d"},
      .gin_type  = {"SpeciesEnum", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The species of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddSpeciesVMR"] = jac2oem("jac_targetsAddSpeciesVMR");

  wsm_data["jac_targetsAddAtmosphere"] = {
      .desc                   = R"--(Sets an atmospheric target.
)--",
      .author                 = {"Richard Larsson"},
      .out                    = {"jac_targets"},
      .in                     = {"jac_targets"},
      .gin                    = {"target", "d"},
      .gin_type               = {AtmKeyValStruct{}.str, "Numeric"},
      .python_generic_sorting = {AtmKeyValStruct{}.ord, {}},
      .gin_value              = {std::nullopt, Numeric{0.1}},
      .gin_desc               = {"The target of interest",
                                 "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddAtmosphere"] = jac2oem("jac_targetsAddAtmosphere");

  wsm_data["jac_targetsAddSurface"] = {
      .desc      = R"--(Sets a surface target
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"target", "d"},
      .gin_type  = {"SurfaceKey,SurfacePropertyTag", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The target of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddSurface"] = jac2oem("jac_targetsAddSurface");

  wsm_data["jac_targetsAddSubsurface"] = {
      .desc      = R"--(Sets a subsurface target
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"target", "d"},
      .gin_type  = {"SubsurfaceKey,SubsurfacePropertyTag", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The target of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddSubsurface"] = jac2oem("jac_targetsAddSubsurface");

  wsm_data["jac_targetsAddAtmosphereSpectral"] = {
      .desc      = R"--(Sets a spectral atmospheric target.

The target is one property of *atm_spectral_field*, and its model state is the flat data
of that property, frequency slowest.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"target", "d"},
      .gin_type  = {"AtmSpectralPropertyTag", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The target of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddAtmosphereSpectral"] = jac2oem("jac_targetsAddAtmosphereSpectral");

  wsm_data["jac_targetsAddSurfaceSpectral"] = {
      .desc      = R"--(Sets a spectral surface target.

The target is one property of *surf_spectral_field*, and its model state is the flat data
of that property, frequency slowest.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"target", "d"},
      .gin_type  = {"SurfaceSpectralPropertyTag", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The target of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddSurfaceSpectral"] = jac2oem("jac_targetsAddSurfaceSpectral");

  wsm_data["jac_targetsAddSubsurfaceSpectral"] = {
      .desc      = R"--(Sets a spectral subsurface target.

The target is one property of *subsurf_spectral_field*, and its model state is the flat data
of that property, frequency slowest.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"target", "d"},
      .gin_type  = {"SubsurfaceSpectralPropertyTag", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The target of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddSubsurfaceSpectral"] = jac2oem("jac_targetsAddSubsurfaceSpectral");

  wsm_data["jac_targetsAddSpeciesIsotopologueRatio"] = {
      .desc      = R"--(Set isotopologue ratio derivative

See *SpeciesIsotope* for valid ``species``
)--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"species", "d"},
      .gin_type  = {"SpeciesIsotope", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.1}},
      .gin_desc  = {"The species isotopologue of interest",
                    "The perturbation used in methods that cannot compute derivatives analytically"},
  };
  wsm_data["oemAddSpeciesIsotopologueRatio"] = jac2oem("jac_targetsAddSpeciesIsotopologueRatio");

  wsm_data["jac_targetsAddLineParameter"] = {
      .desc      = R"--(Add a spectroscopic line parameter to *jac_targets*.

The target selects one line in an *AbsorptionBands* band and one of its
fundamental parameters, such as line center, lower-state energy, or Einstein
coefficient.  The line index is zero-based.
  )--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"band", "line", "parameter", "d"},
      .gin_type  = {"QuantumIdentifier", "Index", "LineByLineVariable", "Numeric"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, Numeric{0.0}},
      .gin_desc  = {"Band containing the line",
                    "Zero-based line index",
                    "Line parameter",
                    "Perturbation used by numerical derivative consumers"},
  };

  wsm_data["jac_targetsAddLineShapeParameter"] = {
      .desc      = R"--(Add a line-shape model coefficient to *jac_targets*.

The target selects a broadening species, line-shape parameter, and temperature
model coefficient for one line in an *AbsorptionBands* band.  The line index is
zero-based.
  )--",
      .author    = {"Richard Larsson"},
      .out       = {"jac_targets"},
      .in        = {"jac_targets"},
      .gin       = {"band", "line", "species", "parameter", "coefficient", "d"},
      .gin_type  = {"QuantumIdentifier",
                    "Index",
                    "SpeciesEnum",
                    "LineShapeModelVariable",
                    "LineShapeModelCoefficient",
                    "Numeric"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt, Numeric{0.0}},
      .gin_desc  = {"Band containing the line",
                    "Zero-based line index",
                    "Broadening species",
                    "Line-shape parameter",
                    "Temperature-model coefficient",
                    "Perturbation used by numerical derivative consumers"},
  };

  wsm_data["abs_bandsReadHITRAN"] = {
      .desc =
          R"--(Reads HITRAN data from a file.

The HITRAN file is assumed sorted in frequency, with each line record
filling up one line of text.

If the full 160-char line record is consumed without reaching the end of the line,
qns' and qns'' are assumed appended with default HITRANonline format.

You may pass an inclusive frequency range to limit what is read.  This will limit
the data read to the range [fmin, fmax].  All data before fmin is limited to parsing
just up until the frequency, and the database is returned if the fmax frequency is
exceeded.

The optional parameter ``einstein_coefficient`` is used to indicate if it is to
be computed from the line strength, or simply read from the Hitran data.

.. warning::
   Several HITRAN lines has Einstein coefficients that will not reproduce the results
   of pure line strength simulations.  If the option is set to read the Einstein
   coefficicent ("A") instead of computing it ("S") the program will throw an error
   if missing data is encountered.
   
.. note::
   For the computed Einstein coefficients, if the upper
   degeneracy is missing, it will be set to either - (2J+1) or -1 if J is not a local
   quantum number.  Note that this will also make the Einstein coefficient negative.
   This should not affect the simulation, but it is a warning that the data is not
   complete.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {},
      .gin       = {"file", "frequency_range", "file_formatter", "line_strength_option", "zeeman_option"},
      .gin_type  = {"String", "Vector2", "ArrayOfString", "String", "String"},
      .gin_value = {std::nullopt,
                    Vector2{-std::numeric_limits<Numeric>::infinity(), std::numeric_limits<Numeric>::infinity()},
                    ArrayOfString{"par"},
                    String{"S"},
                    String{"Compute"}},
      .gin_desc =
          {"Filename",
           "Frequency range selection",
           "The order of file format types.  See *HitranFileFormatType* for valid options",
           "Whether the Hitran line strength or the Hitran Einstein coefficient is used, the latter has historically been less reliable",
           "How the Zeeman g-factors are set.  See *HitranZeemanOption* for valid options.  This does not turn on the Zeeman effect"},
  };

  wsm_data["abs_bandsReadJPL"] = {
      .desc =
          R"--(Reads JPL data from a file.

The JPL file is assumed to have each line record
filling up one line of text.

The species tag of each line record selects the isotopologue, the
reference temperature of the intensity, and the partition function
at that temperature.  If ``jpl_species`` is empty, the builtin JPL
species information is used, which is defined at compilation.
Otherwise, only ``jpl_species`` is used.  The latter allows reading
files with other species tags than JPL's, or with intensities at
another reference temperature, such as line lists in the JPL format
whose intensities are at 296 K.

The line strengths reproduce the intensities of the file at the
reference temperature.  At other temperatures, they follow the
partition function of the isotopologue in ARTS.

Upper state degeneracies above 999 that are written with a letter
for the hundreds, A = 10, so that A32 is 1032, are only read if
``parse_letters`` is set.  An upper state degeneracy with an asterisk
is read as unknown.  This changes the sign of both the Einstein
coefficient and the upper state degeneracy, so the line strength is
unchanged.

Note also that quantum numbers are not yet supported in the JPL data,
and thus all lines and bands will be unable to use features that
relies on quantum numbers, such as line mixing, Zeeman parameters, etc.

As JPL provides no pressure broadening data, a default 25 kHz/Pa
Voigt air broadening profile is used for all lines, with a temperature
exponent of 0.75.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {},
      .gin       = {"file", "jpl_species", "parse_letters"},
      .gin_type  = {"String", "ArrayOfJplSpeciesInfo", "Index"},
      .gin_value = {std::nullopt, ArrayOfJplSpeciesInfo{}, Index{0}},
      .gin_desc  = {"Filename",
                    "The JPL species information to use instead of the builtin one, if not empty",
                    "Set to 1 to read upper state degeneracies with a letter for the hundreds, e.g., A32->1032"},
  };

  wsm_data["abs_bandsCheckEcs"] = {
      .desc =
          R"--(Checks that every ECS band in *abs_bands* can be used.

Validated is everything about a band that depends only on the catalogue: the
pairing of the line shape with the isotopologue its kernel supports, that all
lines share the same broadening species and reference temperature, that the
per-line catalogue entries are usable, and that the rotational quantum numbers
satisfy the domain of the kernel.  The presence of *abs_ecs_data* for each
band's isotopologue is checked as well.

None of this depends on the atmospheric state, so the line-by-line calculation
does not repeat it for every atmospheric point.  Call this method once after
the bands and their line shapes are set.  Bands that do not use an ECS line
shape are ignored.

The collision data of an individual broadening species is checked where it is
used, since a species that is absent from the atmosphere needs none.
)--",
      .author = {"Richard Larsson"},
      .in     = {"abs_bands", "abs_ecs_data"},
  };

  wsm_data["abs_bandsLineMixingAdaptation"] = {
      .desc =
          R"--(Adapts select band to use ordered Line mixing coefficients.

This is an experimental feature and might not work.

The computations of line mixing are done on the grid of temperatures provided.

The fit uses each broadening species separately.  Second-order coefficients
therefore omit products between different partners' relaxation matrices and
need not reproduce the full ECS calculation for a mixture.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {"abs_bands", "abs_ecs_data", "atm_point"},
      .gin       = {"temperatures", "band_key", "rosenkranz_fit_order", "polynomial_fit_degree"},
      .gin_type  = {"AscendingGrid", "QuantumIdentifier", "Index", "Index"},
      .gin_value = {std::nullopt, std::nullopt, Index{1}, Index{3}},
      .gin_desc  = {"The temperatures to use for the internal fitting",
                    "The band to adapt",
                    "The degree of Rosenkranz coefficients (1 for just fitting y, 2 for fitting also g and dv)",
                    "The highest order of the polynomial fit (2 means square, 3 means cubic, etc)"},
  };

  wsm_data["abs_bandsSelectFrequencyByLine"] = {
      .desc =
          R"--(Remove all lines that strictly falls outside a frequency range

Also remove bands whose lines are all removed.
)--",
      .author    = {"Richard Larsson", "Oliver Lemke"},
      .out       = {"abs_bands"},
      .in        = {"abs_bands"},
      .gin       = {"fmin", "fmax"},
      .gin_type  = {"Numeric", "Numeric"},
      .gin_value = {-std::numeric_limits<Numeric>::infinity(), std::numeric_limits<Numeric>::infinity()},
      .gin_desc  = {"Minimum frequency to keep", "Maximum frequency to keep"},
  };

  wsm_data["abs_bandsSelectFrequencyByBand"] = {
      .desc =
          R"--(Remove all bands whose lines all strictly falls outside a frequency range
)--",
      .author    = {"Richard Larsson", "Oliver Lemke"},
      .out       = {"abs_bands"},
      .in        = {"abs_bands"},
      .gin       = {"fmin", "fmax"},
      .gin_type  = {"Numeric", "Numeric"},
      .gin_value = {-std::numeric_limits<Numeric>::infinity(), std::numeric_limits<Numeric>::infinity()},
      .gin_desc  = {"Minimum frequency to keep", "Maximum frequency to keep"},
  };

  wsm_data["abs_bandsKeepID"] = {
      .desc      = R"--(Keeps first band of ID

If ``line`` is positive, also keep only the line of this index
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {"abs_bands"},
      .gin       = {"id", "line"},
      .gin_type  = {"QuantumIdentifier", "Index"},
      .gin_value = {std::nullopt, Index{-1}},
      .gin_desc  = {"Band to keep", "Line to keep (if positive)"},
  };

  wsm_data["abs_lookup_dataInit"] = {
      .desc =
          R"--(Initialize an empty lookup table.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_lookup_data"},
  };

  wsm_data["abs_lookup_dataPrecompute"] = {
      .desc =
          R"--(Precompute the lookup table for a single species, adding it to the map.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_lookup_data"},
      .in        = {"abs_lookup_data", "atm_profile", "freq_grid", "abs_bands", "abs_ecs_data", "select_species"},
      .gin       = {"temperature_perturbation", "water_perturbation"},
      .gin_type  = {"AscendingGrid", "AscendingGrid"},
      .gin_value = {AscendingGrid{}, AscendingGrid{}},
      .gin_desc  = {"Temperature perturbation to use for the lookup table",
                    "Water vapor perturbation to use for the lookup table (makes the species nonlinear)"},
  };

  wsm_data["abs_lookup_dataPrecomputeAll"] = {
      .desc =
          R"--(Compute the lookup table for all species in *abs_bands*.

Wraps *abs_lookup_dataPrecompute* for each species, passing ``water_perturbation`` along
for those species that are ``water_affected_species``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_lookup_data"},
      .in        = {"abs_lookup_data", "atm_profile", "freq_grid", "abs_bands", "abs_ecs_data"},
      .gin       = {"temperature_perturbation", "water_perturbation", "water_affected_species"},
      .gin_type  = {"AscendingGrid", "AscendingGrid", "ArrayOfSpeciesEnum"},
      .gin_value = {AscendingGrid{}, AscendingGrid{}, ArrayOfSpeciesEnum{}},
      .gin_desc  = {"Temperature perturbation to use for the lookup table",
                    "Water vapor perturbation to use for the lookup table",
                    "A list of absorption species that are affected by water vapor perturbations nonlinearly"},
  };

  wsm_data["abs_lookup_dataFromProfiles"] = {
      .desc =
          R"--(Compute the lookup table for all species in *abs_bands*.

Wraps *abs_lookup_dataPrecomputeAll* after creating a simple
*atm_path* from the input data.

Unlike *abs_lookup_dataPrecomputeAll*, this method will initialize
*abs_lookup_data*
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_lookup_data"},
      .in        = {"freq_grid", "abs_bands", "abs_ecs_data"},
      .gin       = {"pressure_profile",
                    "temperature_profile",
                    "vmr_profiles",
                    "temperature_perturbation",
                    "water_perturbation",
                    "water_affected_species",
                    "default_isotopologue_ratios"},
      .gin_type  = {"DescendingGrid",
                    "Vector",
                    "SpeciesEnumVectors",
                    "AscendingGrid",
                    "AscendingGrid",
                    "ArrayOfSpeciesEnum",
                    "String"},
      .gin_value = {std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    AscendingGrid{},
                    AscendingGrid{},
                    ArrayOfSpeciesEnum{},
                    String{"Builtin"}},
      .gin_desc  = {"Pressure profile [Pa]",
                    "Temperature profile [K]",
                    "Volume mixing ratio profiles {SpeciesEnum: [VMR]}",
                    "Temperature perturbation to use for the lookup table",
                    "Water vapor perturbation to use for the lookup table",
                    "A list of absorption species that are affected by water vapor perturbations nonlinearly",
                    "Default isotopologue ratio option to initialize the *AtmPoint* with"},
  };

  wsm_data["abs_lookup_dataSimpleWide"] = {
      .desc =
          R"--(Set up a simple wide lookup table for all species in *abs_bands*.

This method simply computes the profiles for Earth-like atmospheres (by defaults)
and pass them into *abs_lookup_dataFromProfiles*.

The pressure range is set up logarithmically and all other ranges are set linearly.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_lookup_data"},
      .in     = {"freq_grid", "abs_bands", "abs_ecs_data"},
      .gin    = {"water_affected_species",
                 "pressure_range",
                 "temperature_range",
                 "water_vmr_range",
                 "isoratio_option",
                 "vmr_value",
                 "atmospheric_steps",
                 "temperature_perturbation_steps",
                 "water_vmr_perturbation_steps"},
      .gin_type =
          {"ArrayOfSpeciesEnum", "Vector2", "Vector2", "Vector2", "String", "Numeric", "Index", "Index", "Index"},
      .gin_value = {ArrayOfSpeciesEnum{},
                    Vector2{1e-2, 1100e2},
                    Vector2{150, 350},
                    Vector2{1e-4, 0.15},
                    String{"Builtin"},
                    Numeric{1e-9},
                    Index{80},
                    Index{15},
                    Index{15}},
      .gin_desc  = {"A list of absorption species that are affected by water vapor perturbations nonlinearly",
                    "Pressure range to consider - in increasing order [Pa]",
                    "Temperature range to consider - in increasing order [K]",
                    "Water VMR range to consider - in increasing order [vmr]",
                    "Default isotopologue ratio option to initialize the *AtmPoint* with",
                    "The VMR to use for the self-value broadening",
                    "Number of steps in the atmospheric profile",
                    "Number of steps in the temperature perturbation",
                    "Number of steps in the water vapor perturbation"},
  };

  wsm_data["abs_bandsReadSpeciesSplitCatalog"] = {
      .desc      = R"--(Reads all species in *abs_species* from a basename

basename follows the standard ARTS rules.
For example if *abs_species* contains only ``H2O-161``, then a
basename of ``"lbl"`` will read the file ``"lbl.H2O-161.xml"``, and a
basename of ``"lbl/"`` will read the file ``"lbl/H2O-161.xml"``.

ignore_missing is a boolean that indicates if the method should
ignore missing files or not.  If set to true, the method will
ignore missing files and continue.  If set to false, the method
will throw an error if any file is missing.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {"abs_species"},
      .gin       = {"basename", "ignore_missing"},
      .gin_type  = {"String", "Index"},
      .gin_value = {std::nullopt, Index{0}},
      .gin_desc  = {"Absolute or relative path to the directory", "Ignore missing files instead of throwing an error"},
  };

  wsm_data["abs_bandsReadSpeciesSplitARTSCAT"] = {
      .desc =
          R"--(Same as *abs_bandsReadSpeciesSplitCatalog* but for reading the old ARTSCAT format.

One key difference is that ARTSCAT were often stored in a single file per *SpeciesEnum*
rather than per *SpeciesIsotope*, so the optional argument ``pure_species`` is available
and evaluates to true by default to use *SpeciesEnum*.  Switch this off to use the
*SpeciesIsotope* instead.

Note that ARTSCAT does not support many of the features of the modern line catalog format.
This reading routine is intended for use-as-is of the produced *abs_bands*.  Or after
minor changes, like removing absorption lines outside of some frequency span.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {"abs_species"},
      .gin       = {"basename", "ignore_missing", "pure_species"},
      .gin_type  = {"String", "Index", "Index"},
      .gin_value = {std::nullopt, Index{0}, Index{1}},
      .gin_desc  = {"Absolute or relative path to the directory",
                    "Flag to ignore missing files instead of throwing an error.",
                    "Flag that when true uses *SpeciesEnum* instead of *SpeciesIsotope* for file names."},
  };

  wsm_data["abs_bandsReadSplit"] = {
      .desc =
          R"--(Reads all xml-files in a given directory and puts them into *abs_bands*.

.. note::
    The ``dir`` path has to be absolute or relative to the working path, the environment
    variables are not considered
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .gin       = {"dir"},
      .gin_type  = {"String"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Absolute or relative path to the directory"},
  };

  wsm_data["abs_bandsSaveSplit"] = {
      .desc      = R"--(Saves all bands in *abs_bands* to a directory

This will create the directory if it does not exist.  It will also create
subdirectories that are the short-form of the isotopologue names.  The bands
will be stored as H2O-161.xml, H2O-162.xml, O2-66.xml, and so on

The ``dir`` path has to be absolute or relative to the working path, the environment
variables are not considered
)--",
      .author    = {"Richard Larsson"},
      .in        = {"abs_bands"},
      .gin       = {"dir"},
      .gin_type  = {"String"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"Absolute or relative path to the directory"},
  };

  wsm_data["ray_pathAddGeometricGridCrossings"] = {
      .desc =
          R"--(Fill the path with with points that crosses the grid of the atmspheric field.

The atmospheric field parameter must be gridded.  Only grids with size() > 1 are considered.

Points are added where the ray path crosses any of the three grids in pure geometrical manner.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"ray_path", "atm_field", "surf_field"},
      .gin       = {"atm_key"},
      .gin_type  = {"AtmKey"},
      .gin_value = {AtmKey::t},
      .gin_desc  = {"The atmospheric field key for which the grid is expected if adding grid crossings is desired"},
  };

  wsm_data["ray_pathAddGeometricAltitudeGridCrossings"] = {
      .desc =
          R"--(Fill the path with with points that crosses the *alt_grid*

Also checks that every point of *ray_path* inside *alt_grid* is a crossing of it upon exit.
Points outside *alt_grid*, such as an observer above it, are kept as they are.  See
*ray_pathRemoveOutsideAltitudeGrid* to remove them.

The intent is to use this only with methods that work on altitude profiles.
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path", "alt_grid", "surf_field"},
  };

  wsm_data["ray_pathFillGeometricHalfStep"] = {
      .desc =
          R"--(Fill the path with geometric step points.

If two path points are more than *max_stepsize* apart, additional points are added
at half the distance between these two points.

This process is repeated until there are no more neighboring points for which the premise is true.
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path", "surf_field", "max_stepsize"},
  };

  wsm_data["ray_pathFillGeometricByAbsorption"] = {
      .desc =
          R"--(Fill the path with geometric points where a step is optically too thick.

The optical thickness of a step is its length times the larger of the absorption
coefficients of *abs_estimate_operator* at its two points.  Where it is larger
than ``max_tau``, the step is halved, as by *ray_pathFillGeometricHalfStep*, until
the steps are at most ``max_tau`` thick, but not shorter than ``min_stepsize``.
At least 3 points are added to a step that is filled.

The optical thicknesses are summed from the first point of the path.  Steps after
the sum reaches ``cutoff_tau`` are not filled, as the path is opaque there.

The absorption at the added points is not used, so each step is filled once.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"ray_path", "surf_field", "abs_estimate_operator"},
      .gin       = {"max_tau", "cutoff_tau", "min_stepsize"},
      .gin_type  = {"Numeric", "Numeric", "Numeric"},
      .gin_value = {Numeric{0.1}, Numeric{3.0}, Numeric{100.0}},
      .gin_desc  = {"The largest optical thickness of a step",
                    "The optical thickness from the first point after which steps are not filled",
                    "The shortest step [m]"},
  };

  wsm_data["ray_pathFillGeometricStepwise"] = {
      .desc =
          R"--(Fill the path with geometric step points.

If two path points are more than *max_stepsize* apart, additional points are added
by propagating one of the points towards the other with a step length of *max_stepsize*.

This process is repeated until there are no more neighboring points for which the premise is true.
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path", "surf_field", "max_stepsize"},
  };

  wsm_data["ray_pathFixUpdownAzimuth"] = {
      .desc =
          R"--(Fix azimuth angle errors that can occur for 180 and 0 degrees zenith.

These only matter for polarized radiative transfer.
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path"},
  };

  wsm_data["ray_pathAddLimbPoint"] = {
      .desc =
          R"--(Add the limb point to the ray path if the limb point exists and is not already in the ray path.
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path", "surf_field"},
  };

  wsm_data["ray_pathRemoveOutsideAltitudeGrid"] = {
      .desc =
          R"--(Remove the points of the ray path that are outside *alt_grid*.

The last point of the path is its background.  It is kept if no point is inside *alt_grid*,
so that a ray that misses the atmosphere keeps its one point.
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path", "alt_grid"},
  };

  wsm_data["ray_pathRemoveNonAtm"] = {
      .desc =
          R"--(Remove non-atmospheric points to the ray path
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"ray_path"},
  };

  wsm_data["ray_pathInit"] = {
      .desc =
          R"--(Initialize the ray path with a single point.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"atm_field", "surf_field"},
      .gin       = {"pos", "los", "as_sensor"},
      .gin_type  = {"Vector3", "Vector2", "Index"},
      .gin_value = {std::nullopt, std::nullopt, Index{1}},
      .gin_desc  = {"The start position",
                    "The start line-of-sight",
                    "Whether or not the position is the sensor position or the observer position"},
  };

  wsm_data["ray_pathRemoveNearby"] = {
      .desc =
          R"--(Remove points that are too close to each other.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"ray_path", "surf_field"},
      .gin       = {"min_distance", "first"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {std::nullopt, Index{0}},
      .gin_desc  = {"The minimum distance between points", "Whether to remove the first or second point"},
  };

  wsm_data["ray_pathRemoveNonGeometricGridCrossings"] = {
      .desc =
          R"--(Remove all non-geometric grid crossings from the ray path.

The atmospheric field parameter must be gridded. All points overlapping with any of the three
grids are kept.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"ray_path", "atm_field"},
      .gin       = {"atm_key"},
      .gin_type  = {"AtmKey"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"The atmospheric key"},
  };

  wsm_data["ray_pathSetGeometricExtremes"] = {
      .desc =
          R"--(Add the geometric extremes to the ray path.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"ray_path", "atm_field", "surf_field"},
      .gin       = {"surf_search_accuracy", "surf_safe_search"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {Numeric{0.1}, Index{1}},
      .gin_desc  = {"The accuracy within which the surface intersection is counted as a hit",
                    "Whether or not to search for the surface intersection in a safer but slower manner"},
  };

  wsm_data["ray_path_observer_agendaSetGeometric"] = {
      .desc =
          R"--(Set *ray_path_observer_agenda* from programmable geometric settings.

The default settings essentially call the default settings for *ray_pathGeometric*.

Options:

- ``max_step_option``: Choose the maximum distance between two points. Set *max_stepsize* for the distance.
- ``surf_search_accuracy`` and ``surf_safe_search``: The accuracy to search for
  surface intersections and whether or not to do it at all. 
- ``remove_nearby`` and ``remove_nearby_first``: The minimum distance between points, ignored if 0 or less.
  The second option tells which point to remove if they are too close.
- ``atm_key`` and ``add_crossings`` and ``remove_non_crossings``: The atmospheric field key for which the
  grid is expected if adding grid crossings is desired.  The other two options tell whether to add all grid
  points or remove non-crossings.  The removal happens after the filling of the path.
- ``fix_updown_azi``: Fix the azimuth angle when looking at 0 or 180 degrees.
- ``add_limb``: Add the limb point.
- ``remove_non_atm``: Remove points in space or in the subsurface.
- ``max_tau``, ``cutoff_tau`` and ``min_stepsize``: Fill optically thick steps by *ray_pathFillGeometricByAbsorption*,
  after the removal of non-crossings.  Ignored if ``max_tau`` is 0 or less.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path_observer_agenda"},
      .gin       = {"max_step_option",
                    "surf_search_accuracy",
                    "remove_nearby",
                    "atm_key",
                    "surf_safe_search",
                    "remove_nearby_first",
                    "add_crossings",
                    "remove_non_crossings",
                    "fix_updown_azi",
                    "add_limb",
                    "remove_non_atm",
                    "max_tau",
                    "cutoff_tau",
                    "min_stepsize"},
      .gin_type  = {"String",
                    "Numeric",
                    "Numeric",
                    "AtmKey",
                    "Index",
                    "Index",
                    "Index",
                    "Index",
                    "Index",
                    "Index",
                    "Index",
                    "Numeric",
                    "Numeric",
                    "Numeric"},
      .gin_value = {String{"step"},
                    Numeric{0.1},
                    Numeric{0.0},
                    AtmKey::t,
                    Index{1},
                    Index{1},
                    Index{0},
                    Index{0},
                    Index{1},
                    Index{0},
                    Index{1},
                    Numeric{0.0},
                    Numeric{3.0},
                    Numeric{100.0}},
      .gin_desc  = {"Option for max stepping.  See *ray_path_observer_agendaSetGeometricMaxStep*",
                    "The accuracy to search for surface intersections",
                    "The minimum distance between points, ignored if 0 or less",
                    "The atmospheric field key for which the grid is expected if adding grid crossings is desired",
                    "Whether or not to search for the surface intersection in a safer but slower manner",
                    "Which point (first or second) to remove if they are too close",
                    "Add all grid crossings",
                    "Remove non-crossings",
                    "Fix the azimuth angle when looking at 0 or 180 degrees",
                    "Add the limb point",
                    "Remove non-atmospheric points",
                    "The largest optical thickness of a step, ignored if 0 or less",
                    "The optical thickness from the first point after which steps are not filled",
                    "The shortest step of the filling by absorption [m]"},
  };

  wsm_data["ray_pathGeometricUplooking"] = {
      .desc =
          R"--(Wraps *ray_pathGeometric* for straight uplooking paths from the surface altitude at the position
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"atm_field", "surf_field", "lat", "lon", "max_stepsize"},
  };

  wsm_data["ray_pathGeometricDownlooking"] = {
      .desc =
          R"--(Wraps *ray_pathGeometric* for straight downlooking paths from the top-of-the-atmosphere altitude
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_path"},
      .in     = {"atm_field", "surf_field", "lat", "lon", "max_stepsize"},
  };

  wsm_data["ray_pathGeometric"] = {
      .desc      = R"--(Get a geometric radiation path

The path is defined by the origo and the line of sight.

The ``pos`` is either at the end or at the beginning of the path depending 
on the ``as_observer`` flag.  A value that evaluates to true means that it is
at the end of the path.  If ``as_observer`` is true, the ``los`` is therefore
looking backwards along the path.  Basically, ``as_observer`` true means that
``pos`` and ``los`` behaves as sensor pos and los.

The *max_stepsize* is the maximum step length in meters.  The path is first
created between the two extremes of either space and/or surface.  Afterwards,
there are additional points added every *max_stepsize* meters between these
points until no more fits (the last step is shorter or exactly *max_stepsize*).

Upon closing the method, the following options are available to modify
the output:

If ``add_limb`` is true, the limb point is added to the path at the end.  It
is computed using bisections to ensure that the zenith angle of the tangent
point is as close to 90 degrees as it can numerically be.

If ``remove_non_atm`` is true, all points that are not in the atmosphere are
removed.  It is recommended to remove these points as multiple methods will
either perform poorly or not at all with these points present.

If ``fix_updown_azi`` is true, the azimuthal angle of the path is
fixed to the initial azimuthal angle of the path.  Because calculations
of the azimuth angle makes use of IEEE atan2, some paths may produce
bad angles if this is turned off.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"atm_field", "surf_field", "max_stepsize"},
      .gin       = {"pos",
                    "los",
                    "surf_search_accuracy",
                    "as_observer",
                    "add_limb",
                    "remove_non_atm",
                    "fix_updown_azi",
                    "surf_safe_search"},
      .gin_type  = {"Vector3", "Vector2", "Numeric", "Index", "Index", "Index", "Index", "Index"},
      .gin_value = {std::nullopt, std::nullopt, Numeric{0.1}, Index{1}, Index{0}, Index{1}, Index{1}, Index{1}},
      .gin_desc  = {"The origo of the radiation path",
                    "The line of sight of the radiation path",
                    "The accuracy within which the surface intersection is counted as a hit",
                    "Whether or not the path is as seen by the sensor or by the radiation (see text)",
                    "Whether or not to add the limb point",
                    "Whether or not to keep only atmospheric points",
                    "Whether or not to attempt fix a potential issue with the path azimuthal angle",
                    "Whether or not to search for the surface intersection in a safer but slower manner"},
  };

  wsm_data["ray_pathFromPointAndDepth"] = {
      .desc      = R"--(Create a depth profile ray path from a point.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path"},
      .in        = {"ray_point"},
      .gin       = {"depth_profile"},
      .gin_type  = {"DescendingGrid"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"List of depths"},
  };

  wsm_data["spectral_rad_operatorClearsky1D"] = {
      .desc           = R"--(Set up a 1D spectral radiance operator

The operator is set up to compute the spectral radiance at any point as seen from
a 1D atmospheric profile.

This method will share line-by-line,cross-section, collision-induced absorption, and
predefined model data with the workspace (if they exist already when this method is
called).
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_rad_operator"},
      .in             = {"atm_field", "surf_field", "alt_grid", "lat", "lon"},
      .gin            = {"cia_extrapolation", "cia_robust"},
      .gin_type       = {"Numeric", "Index"},
      .gin_value      = {Numeric{0.0}, Index{0}},
      .gin_desc       = {"The extrapolation distance for cia", "The robustness of the cia extrapolation"},
      .pass_workspace = true,
  };

  wsm_data["spectral_rad_fieldProfilePseudo2D"] = {
      .desc =
          R"--(Computes the spectral radiance field assuming a profile and a pseudo-2D path.

A profile is defined as having space blackbody emission from the top and surface temperature
blackbody emissision from the surface.

Limb paths are only considered when the zenith angle misses the next lower level using the
same mechanism as in *zen_gridProfilePseudo2D*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad_field"},
      .in = {"spectral_propmat_agenda", "atm_profile", "surf_field", "freq_grid", "zen_grid", "alt_grid", "lat", "lon"},
      .gin            = {"azi"},
      .gin_type       = {"Numeric"},
      .gin_value      = {Numeric{0}},
      .gin_desc       = {"The azimuth"},
      .pass_workspace = true,
  };

  wsm_data["zen_gridProfilePseudo2D"] = {
      .desc =
          R"--(A custom zenith grid for *spectral_rad_fieldProfilePseudo2D*
)--",
      .author    = {"Richard Larsson"},
      .out       = {"zen_grid"},
      .in        = {"surf_field", "alt_grid", "lat", "lon"},
      .gin       = {"dzen", "azi", "consider_limb"},
      .gin_type  = {"Numeric", "Numeric", "Index"},
      .gin_value = {Numeric{1}, Numeric{0}, Index{1}},
      .gin_desc  = {"The zenith grid max step size", "The azimuth", "Whether or not special care is given to the limb"},
  };

  wsm_data["spectral_rad_fieldFromOperatorPlanarGeometric"] = {
      .desc =
          R"--(Computes the spectral radiance field assuming planar geometric paths

A planar geometric path is just defined by a 1D atmospheric profile.  If the
*spectral_rad_operator* contains more than one latitude and/or longitude
point, their altitude profiles are treated independently.

Limitations:

- The zenith grid is not allowed to contain the value 90 degrees.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_rad_field"},
      .in        = {"spectral_rad_operator", "freq_grid", "zen_grid"},
      .gin       = {"azi_grid"},
      .gin_type  = {"AziGrid"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"The azimuth grid"},
  };

  wsm_data["spectral_rad_fieldFromOperatorPath"] = {
      .desc =
          R"--(Computes the spectral radiance field using *ray_path_observer_agenda*.

Each point is in computed individually, so there will be
zenith x azimuth x altitude x latitude x longitude x frequency number of calculations.
The positional arguments are taken from *spectral_rad_operator*.

If the code is not already in parallel operation mode when this method is called,
the first 5 dimensions are computed in parallel.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_rad_field"},
      .in             = {"spectral_rad_operator", "ray_path_observer_agenda", "freq_grid", "zen_grid"},
      .gin            = {"azi_grid"},
      .gin_type       = {"AziGrid"},
      .gin_value      = {std::nullopt},
      .gin_desc       = {"The azimuth grid"},
      .pass_workspace = true,
  };

  wsm_data["atm_fieldRigidPlanetRotation"] = {
      .desc      = R"(Sets the rotation of the planet, ``rot_u`` of *atm_field*, to that of a rigid body.

The rotation is the eastward speed

.. math::
    u_{rot} = \frac{2 \pi}{R} \left(\frac{a}{\sqrt{1 - e^2 \sin^2\theta}} + z\right) \cos\theta,

where
:math:`R` is the rotation period of the planet,
:math:`\theta` is the latitude,
:math:`a` is the equatorial radius of the planet,
:math:`e` is the eccentricity of the planet, and
:math:`z` is the altitude.
This is the distance from the axis of the planet times its angular speed,
at every latitude and altitude, also when the rest of *atm_field* is a
profile.  It replaces any ``rot_u`` of *atm_field* by a
:class:`~pyarts3.arts.AtmRigidPlanetRotation`, with the ellipsoid of
*surf_field*, which can be saved with *atm_field*.

The rotation is added to the wind for the Doppler shift, see
*freq_gridWindShift*, so the wind is that relative to the rotating planet.
The wind is what *jac_targetsAddWindField* retrieves.  The rotation cannot
be retrieved.

A negative period is a retrograde rotation.
)",
      .author    = {"Patrick Eriksson", "Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "surf_field"},
      .gin       = {"planet_rotation_period"},
      .gin_type  = {"Numeric"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"The rotation period of the planet in seconds"},
  };

  wsm_data["atm_fieldAppendBaseData"] = {
      .desc     = R"--(Append base data to the atmospheric field

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the form

- "<...>t.xml"
- "<...>p.xml"
- "<...>wind_u.xml"
- "<...>wind_v.xml"
- "<...>wind_w.xml"
- "<...>mag_u.xml"
- "<...>mag_v.xml"
- "<...>mag_w.xml"
- "<...>rot_u.xml"

If any of these files are found, they are appended to the atmospheric field.

See *InterpolationExtrapolation* for valid ``extrapolation``.

See *MissingFieldComponentError* for valid ``deal_with_field_component``.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.

The ``allow_missing_pressure`` and ``allow_missing_temperature`` are used to determine
if the method should throw if the pressure or temperature is missing.
)--",
      .author   = {"Richard Larsson"},
      .out      = {"atm_field"},
      .in       = {"atm_field"},
      .gin      = {"basename",
                   "extrapolation",
                   "deal_with_field_component",
                   "replace_existing",
                   "allow_missing_pressure",
                   "allow_missing_temperature",
                   "pressure_log_interp"},
      .gin_type = {"String", "String", "String", "Index", "Index", "Index", "Index"},
      .gin_value =
          {
              std::nullopt,
              String{"Linear"},
              String{"Throw"},
              Index{1},
              Index{0},
              Index{0},
              Index{1},
          },
      .gin_desc = {"The base name of the files",
                   "The extrapolation to use.",
                   "How to deal with the field component.",
                   "Whether or not to replace existing data",
                   "Whether or not to allow missing pressure data",
                   "Whether or not to allow missing temperature data",
                   "Whether or not to use log interpolation for pressure data"},
  };

  wsm_data["atm_fieldAppendLineSpeciesData"] = {
      .desc =
          R"--(Append species data to the atmospheric field based on line data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the short-name form: "species.xml" (e.g., "H2O.xml").
See *SpeciesEnum* for valid short names.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_bands"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendLineIsotopologueData"] = {
      .desc =
          R"--(Append isotopologue ratio data to the atmospheric field based on line data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the form: "species-n.xml" (e.g., "H2O-161.xml").
See *abs_speciesSet* for valid isotopologue names.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_bands"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendLineLevelData"] = {
      .desc =
          R"--(Append NLTE data to the atmospheric field based on line data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the form: "species-n QN1 N1 N1 QN2 N2 N2.xml" (e.g., "O2-66 J 1 1 N 0 0.xml").
See *abs_speciesSet* for valid isotopologue names and
*QuantumLevelIdentifier* for constructing quantum numbers identifiers.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_bands"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendTagsSpeciesData"] = {
      .desc =
          R"--(Append species data to the atmospheric field based on *abs_species*.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the short-name form: "species.xml" (e.g., "H2O.xml").
See *SpeciesEnum* for valid short names.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_species"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendCIASpeciesData"] = {
      .desc =
          R"--(Append species data to the atmospheric field based on collision-induced absorption data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the short-name form: "species1.xml" "species2.xml" (e.g., "H2O.xml" "CO2.xml").
See *SpeciesEnum* for valid short names.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_cia_data"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendXsecSpeciesData"] = {
      .desc =
          R"--(Append species data to the atmospheric field based on absorption cross-section fit data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the short-name form: "species.xml" (e.g., "H2O.xml").
See *SpeciesEnum* for valid short names.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_xfit_data"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendLookupTableSpeciesData"] = {
      .desc =
          R"--(Append species data to the atmospheric field based on absorption lookup table data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the short-name form: "species.xml" (e.g., "H2O.xml").
See *SpeciesEnum* for valid short names.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_lookup_data"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendPredefSpeciesData"] = {
      .desc =
          R"--(Append species data to the atmospheric field based on absorption predefined model data.

This will look at the valid ``basename`` for files matching base
data.  The base data file names are of the short-name form: "species-MODEL.xml" (e.g., "H2O-ForeignContCKDMT400.xml").
See *SpeciesEnum* for valid short names.  Will also append H2O VMR if available as some predefined models requires it.

See *InterpolationExtrapolation* for valid ``extrapolation``.

The ``missing_is_zero`` sets missing data to zero.

The ``replace_existing`` is used to determine if the data should be replaced if it already
exists in the atmospheric field.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_predef_data"},
      .gin       = {"basename", "extrapolation", "missing_is_zero", "replace_existing"},
      .gin_type  = {"String", "String", "Index", "Index"},
      .gin_value = {std::nullopt, String{"Linear"}, Index{0}, Index{0}},
      .gin_desc  = {"The base name of the files",
                    "The extrapolation to use.",
                    "Whether or not to zero-out missing data",
                    "Whether or not to replace existing data"},
  };

  wsm_data["atm_fieldAppendAuto"] = {
      .desc =
          R"--(Append data to the atmospheric field based on available absorption data.

It is recommended to use *atm_fieldRead* rather than this method directly.

This method scans available data and calls (in order) the methods below if that
data is available on the workspace.  It is not possible to reproduce this
method call by manually calling each method below because that would require
defining the relevant data fields.

Wraps:

- *atm_fieldAppendLineSpeciesData* if the workspace contains *abs_bands*
- *atm_fieldAppendLineIsotopologueData* if ``load_isot`` is true and if the workspace contains *abs_bands*
- *atm_fieldAppendLineLevelData* if ``load_nlte`` is true and if the workspace contains *abs_bands*
- *atm_fieldAppendTagsSpeciesData* if the workspace contains *abs_species*
- *atm_fieldAppendLookupTableSpeciesData* if the workspace contains *abs_lookup_data*
- *atm_fieldAppendCIASpeciesData* if the workspace contains *abs_cia_data*
- *atm_fieldAppendXsecSpeciesData* if the workspace contains *abs_xfit_data*
- *atm_fieldAppendPredefSpeciesData* if the workspace contains *abs_predef_data*

See these individually for more details.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"atm_field"},
      .in             = {"atm_field"},
      .gin            = {"basename", "extrapolation", "missing_is_zero", "replace_existing", "load_isot", "load_nlte"},
      .gin_type       = {"String", "String", "Index", "Index", "Index", "Index"},
      .gin_value      = {std::nullopt, String{"Linear"}, Index{0}, Index{0}, Index{0}, Index{0}},
      .gin_desc       = {"The base name of the files",
                         "The extrapolation to use.",
                         "Whether or not to zero-out missing data",
                         "Whether or not to replace existing data",
                         "Whether or not to load isotopologue data",
                         "Whether or not to load NLTE data"},
      .pass_workspace = true,
  };

  wsm_data["ReadCatalogData"] = {
      .desc =
          R"--(The standard method to read absorption catalog data for ARTS.

Reads split catalog data from a folder structure similar to ``arts-cat-data``

Wraps:

- *abs_bandsReadSpeciesSplitCatalog* with "lines/" added to ``basename``
- *abs_cia_dataReadSpeciesSplitCatalog* with "cia/" added to ``basename``
- *abs_xfit_dataReadSpeciesSplitCatalog* with "xsec/" added to ``basename``
- *abs_predef_dataReadSpeciesSplitCatalog* with "predef/" added to ``basename`` and ``name_missing`` = 1
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_predef_data", "abs_xfit_data", "abs_cia_data", "abs_bands"},
      .in        = {"abs_species"},
      .gin       = {"basename", "ignore_missing"},
      .gin_type  = {"String", "Index"},
      .gin_value = {String{}, Index{0}},
      .gin_desc  = {"Absolute or relative path to the data", "Ignore missing files instead of throwing an error"},
  };

  wsm_data["abs_bandsSetZeeman"] = {
      .desc      = R"--(Set the Zeeman splitting for lines within the frequency range

See *SpeciesIsotope* for valid ``species``
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {"abs_bands"},
      .gin       = {"species", "fmin", "fmax", "on"},
      .gin_type  = {"SpeciesIsotope", "Numeric", "Numeric", "Index"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, Index{1}},
      .gin_desc  = {"Isotopologue of the species",
                    "Minimum line frequency to set Zeeman splitting for",
                    "Maximum line frequency to set Zeeman splitting for",
                    "On or off"},
  };

  wsm_data["abs_bandsSetCutoff"] = {
      .desc      = R"--(Set the line-by-line cutoff of all bands

See *LineByLineCutoffType* for valid ``option``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"abs_bands"},
      .in        = {"abs_bands"},
      .gin       = {"option", "value"},
      .gin_type  = {"String", "Numeric"},
      .gin_value = {std::nullopt, std::numeric_limits<Numeric>::infinity()},
      .gin_desc  = {"The type of cutoff", "The cutoff value [Hz], e.g., the distance from the line center for ByLine"},
  };

  wsm_data["ray_pointPastGeometric"] = {
      .desc =
          R"--(Gets the previous geometric point along *ray_path*
)--",
      .author    = {"Richard Larsson"},
      .out       = {"ray_point"},
      .in        = {"ray_path", "atm_field", "surf_field", "max_stepsize"},
      .gin       = {"surf_search_accuracy", "surf_safe_search"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {Numeric{0.1}, Index{1}},
      .gin_desc  = {"The accuracy within which the surface intersection is counted as a hit",
                    "Whether or not to search for the surface intersection in a safer but slower manner"},
  };

  {
    auto& this_ = wsm_data["ray_pointPastRefractive"];
    this_       = wsm_data.at("ray_pointPastGeometric");
    this_.desc =
        R"--(Gets the previous refractive point along *ray_path*

This basically wraps *ray_pointPastGeometric* but sets the zenith angle
to the refracted zenith angle, i.e.,

.. math::
    
    \theta_{refracted} = \arcsin\left(\frac{n_{current}}{n_{next}}\sin(\theta_{current})\right)

keeping the upward or downward direction of the ray.  If the argument of the arcsine
is not less than 1, the ray is totally reflected and :math:`\theta_{refracted} = 180 - \theta_{current}`.

The refractive index, :math:`n_{next}`, is 1 + *single_dispersion*.
)--";
    this_.in.emplace_back("single_dispersion");
  }

  wsm_data["ray_pointBackground"] = {
      .desc =
          R"--(Sets *ray_point* to the expected background point of *ray_path*
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_point"},
      .in     = {"ray_path"},
  };

  wsm_data["ray_pointForeground"] = {
      .desc =
          R"--(Sets *ray_point* to the expected foreground point of *ray_path*
)--",
      .author = {"Richard Larsson"},
      .out    = {"ray_point"},
      .in     = {"ray_path"},
  };

  wsm_data["ray_pointLowestFromPath"] = {
      .desc =
          R"(Sets *ray_point* to the lowest altitude point of *ray_path*.
)",
      .author = {"Richard Larsson"},
      .out    = {"ray_point"},
      .in     = {"ray_path"},
  };

  wsm_data["ray_pointHighestFromPath"] = {
      .desc =
          R"(Sets *ray_point* to the highest altitude point of *ray_path*.
)",
      .author = {"Richard Larsson"},
      .out    = {"ray_point"},
      .in     = {"ray_path"},
  };

  wsm_data["measurement_vecFromOperatorPath"] = {
      .desc =
          R"--(Sets measurement vector by looping over all sensor elements

The core calculations happens inside the *spectral_rad_operator*.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"measurement_vec"},
      .in             = {"measurement_sensors", "spectral_rad_operator", "ray_path_observer_agenda"},
      .pass_workspace = true,
  };

  wsm_data["measurement_vecFromSensor"] = {
      .desc =
          R"--(Sets measurement vector by looping over all sensor elements

The core calculations happens inside the *spectral_rad_observer_agenda*.

.. tip::

   The kernels trade memory for speed.  See *MeasurementVectorSumupKernel*
   for estimates of the memory and the work of each kernel from the sizes
   of *measurement_sensors* and *jac_targets*, and for how they grow with
   the number of cores.

The derivatives with regards to the sensor targets of *jac_targets* are
left as zero, see *measurement_jacPerturbationFromSensor*.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_vec", "measurement_jac"},
      .in        = {"measurement_sensors",
                    "jac_targets",
                    "atm_field",
                    "surf_field",
                    "subsurf_field",
                    "atm_spectral_field",
                    "surf_spectral_field",
                    "subsurf_spectral_field",
                    "spectral_rad_transform_operator",
                    "spectral_rad_observer_agenda"},
      .gin       = {"kernel"},
      .gin_type  = {"String"},
      .gin_value = {String{"Indexed"}},
      .gin_desc  = {"The kernel to use for the spectral radiance calculations.  See type information for options."},
      .pass_workspace = true,
  };

  wsm_data["measurement_jacPerturbationFromSensor"] = {
      .desc =
          R"--(Overwrites the derivatives of the manual targets of *jac_targets* in *measurement_jac*.

A manual target has its derivative computed by perturbation instead of
analytically.  Targets of the fields are manual when set so, e.g., by
*jac_targetsSetManualAtmTarget*.  Sensor targets are always manual.  The
analytical derivatives of the manual targets are overwritten, so no work is
saved by setting a target as manual.

Each element of a manual target of a field is perturbed by the ``d`` of the
target, in a copy of the field, and *measurement_vec* is simulated again by
*measurement_vecFromSensor* without Jacobian targets.  Its change, divided by
``d``, is the derivative.  It is with regards to the field, as the analytical
derivatives are, so call this method before *measurement_jacTransformations*.
Targets that overlap a manual target share its model state and are perturbed
with it.

Each sensor target changes the frequency grid or the geometries of one sensor
in *measurement_sensors* by a polynomial offset.  For each coefficient of the
polynomial, that sensor is perturbed by ``d`` times the term of the coefficient
and simulated again.  Only the derivatives of the measurements of that sensor
are overwritten.

*measurement_vec* must be the result of *measurement_vecFromSensor* for the
same inputs, so call this method directly after it.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"measurement_jac"},
      .in             = {"measurement_jac",
                         "measurement_vec",
                         "measurement_sensors",
                         "jac_targets",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_spectral_field",
                         "surf_spectral_field",
                         "subsurf_spectral_field",
                         "spectral_rad_transform_operator",
                         "spectral_rad_observer_agenda"},
      .gin            = {"kernel"},
      .gin_type       = {"String"},
      .gin_value      = {String{"Indexed"}},
      .gin_desc       = {"The kernel of *measurement_vecFromSensor* for the perturbed simulations."},
      .pass_workspace = true,
  };

  wsm_data["measurement_ray_pathsFromSensor"] = {
      .desc =
          R"--(The propagation path of every geometry of *measurement_sensors*, by *ray_path_observer_agenda*.

These are the paths that *measurement_vecFromSensor* computes through
*spectral_rad_observer_agenda* for its default options, computed here once so
that *measurement_vecFromRayPaths* can use them for many simulations.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"measurement_ray_paths"},
      .in             = {"measurement_sensors", "ray_path_observer_agenda"},
      .pass_workspace = true,
  };

  wsm_data["measurement_ray_pathsGeometric"] = {
      .desc =
          R"--(The geometric path of every geometry of *measurement_sensors*, as *ray_pathGeometric* gives it.

Each path is the one *ray_pathGeometric* gives for the position and line of
sight of its geometry, as an observer, with the same options.  The surface is
prepared once for all paths: the lowest and highest elevation are found once,
and an elevation on a *GeodeticField2* gets a pyramid of boxes around the
cells of its grid, so the first crossing of each path with the surface is
found by visiting only the cells along it, to within
``surf_search_accuracy``.  The prepared surface is dropped at the end.

Where a path leaves the grid of the elevation between the highest and the
lowest elevation, so the elevation there is extrapolated, and for elevation
that is not a *GeodeticField2*, the crossing is searched as
*ray_pathGeometric* searches it, with ``surf_safe_search``.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_ray_paths"},
      .in        = {"measurement_sensors", "atm_field", "surf_field", "max_stepsize"},
      .gin       = {"surf_search_accuracy", "add_limb", "remove_non_atm", "fix_updown_azi", "surf_safe_search"},
      .gin_type  = {"Numeric", "Index", "Index", "Index", "Index"},
      .gin_value = {Numeric{0.1}, Index{0}, Index{1}, Index{1}, Index{1}},
      .gin_desc =
          {"The accuracy within which the surface intersection is counted as a hit",
           "Whether or not to add the limb point",
           "Whether or not to keep only atmospheric points",
           "Whether or not to attempt fix a potential issue with the path azimuthal angle",
           "Whether or not to search for the surface intersection in a safer but slower manner where the prepared surface does not hold"},
  };

  wsm_data["measurement_vecFromRayPaths"] = {
      .desc =
          R"--(As *measurement_vecFromSensor*, but along the paths of *measurement_ray_paths*.

The radiance of each geometry of each sensor is computed by
*spectral_rad_path_agenda* along its path of *measurement_ray_paths*, instead
of by *spectral_rad_observer_agenda*, so no path is computed for the
geometries.  Rays that start within the calculation, such as the sky that a
surface reflects, are still computed by *spectral_rad_observer_agenda*.

*measurement_ray_paths* must have one path per geometry of each sensor, and
each path must start on the line of sight of its geometry, looking back
along it: at its position, or where the line of sight enters the
atmosphere.  The paths are otherwise not checked, so it is up to the user to
compute them again when anything that moves them changes.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_vec", "measurement_jac"},
      .in        = {"measurement_sensors",
                    "measurement_ray_paths",
                    "jac_targets",
                    "atm_field",
                    "surf_field",
                    "subsurf_field",
                    "atm_spectral_field",
                    "surf_spectral_field",
                    "subsurf_spectral_field",
                    "spectral_rad_transform_operator",
                    "spectral_rad_path_agenda"},
      .gin       = {"kernel"},
      .gin_type  = {"String"},
      .gin_value = {String{"Indexed"}},
      .gin_desc  = {"The kernel to use for the spectral radiance calculations.  See type information for options."},
      .pass_workspace = true,
  };

  wsm_data["measurement_jacPerturbationFromRayPaths"] = {
      .desc =
          R"--(As *measurement_jacPerturbationFromSensor*, but simulated by *measurement_vecFromRayPaths*.

The perturbed simulations use the same *measurement_ray_paths*, so the
manual targets must not move the paths.  A sensor target that changes the
geometries of a sensor moves its paths, and is refused by the check of the
paths in *measurement_vecFromRayPaths*.

*measurement_vec* must be the result of *measurement_vecFromRayPaths* for the
same inputs, so call this method directly after it.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"measurement_jac"},
      .in             = {"measurement_jac",
                         "measurement_vec",
                         "measurement_sensors",
                         "measurement_ray_paths",
                         "jac_targets",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_spectral_field",
                         "surf_spectral_field",
                         "subsurf_spectral_field",
                         "spectral_rad_transform_operator",
                         "spectral_rad_path_agenda"},
      .gin            = {"kernel"},
      .gin_type       = {"String"},
      .gin_value      = {String{"Indexed"}},
      .gin_desc       = {"The kernel of *measurement_vecFromRayPaths* for the perturbed simulations."},
      .pass_workspace = true,
  };

  wsm_data["measurement_jacAtmosphereTransformation"] = {
      .desc             = "Applies transformations to the atmospheric state Jacobian\n",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_jac"},
      .in               = {"measurement_jac", "model_state_vec", "atm_field", "jac_targets"},
      .size_constraints = false,
  };

  wsm_data["measurement_jacSurfaceTransformation"] = {
      .desc             = "Applies transformations to the surface state Jacobian\n",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_jac"},
      .in               = {"measurement_jac", "model_state_vec", "surf_field", "jac_targets"},
      .size_constraints = false,
  };

  wsm_data["measurement_jacSubsurfaceTransformation"] = {
      .desc             = "Applies transformations to the subsurface state Jacobian\n",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_jac"},
      .in               = {"measurement_jac", "model_state_vec", "subsurf_field", "jac_targets"},
      .size_constraints = false,
  };

  wsm_data["measurement_jacBandTransformation"] = {
      .desc             = "Applies transformations to the line-by-line state Jacobian\n",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_jac"},
      .in               = {"measurement_jac", "model_state_vec", "abs_bands", "jac_targets"},
      .size_constraints = false,
  };

  wsm_data["measurement_jacSensorTransformation"] = {
      .desc             = "Applies transformations to the measurement sensor state Jacobian\n",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_jac"},
      .in               = {"measurement_jac", "model_state_vec", "measurement_sensors", "jac_targets"},
      .size_constraints = false,
  };

  wsm_data["measurement_sensorsFromModelState"] = {
      .desc =
          R"--(Update *measurement_sensors* from *model_state_vec*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"measurement_sensors"},
      .in     = {"measurement_sensors", "model_state_vec", "model_state_targets"},
  };

  wsm_data["measurement_sensorsInit"] = {
      .desc =
          R"--(Initialize *measurement_sensors* to empty.
)--",
      .author = {"Richard Larsson"},
      .out    = {"measurement_sensors"},
  };

  wsm_data["measurement_sensorsAddSimple"] = {
      .desc =
          R"--(Adds a sensor with a dirac channel opening around the frequency grid.

All elements share position, line-of-sight, and frequency grid.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_sensors"},
      .in        = {"measurement_sensors", "freq_grid"},
      .gin       = {"pos", "los", "pol", "name"},
      .gin_type  = {"Vector3", "Vector2", "Stokvec", "String"},
      .gin_value = {std::nullopt, std::nullopt, rtepack::to_stokvec(PolarizationChoice::I), String{}},
      .gin_desc =
          {"A position [alt, lat, lon]",
           "A line of sight [zenith, azimuth]",
           "The polarization whose dot-product with the spectral radiance becomes the measurement",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*"},
  };

  wsm_data["measurement_sensorsAddGaussianZenith"] = {
      .desc =
          R"--(Add a sensor to *measurement_sensors* that has a Gaussian zenith response.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_sensors"},
      .in        = {"measurement_sensors", "freq_grid"},
      .gin       = {"pos", "los", "pol", "dzen_grid", "std_zen", "name"},
      .gin_type  = {"Vector3", "Vector2", "Stokvec", "AscendingGrid", "Numeric", "String"},
      .gin_value = {std::nullopt,
                    std::nullopt,
                    rtepack::to_stokvec(PolarizationChoice::I),
                    std::nullopt,
                    std::nullopt,
                    String{}},
      .gin_desc =
          {"A position [alt, lat, lon]",
           "A line of sight [zenith, azimuth]",
           "The polarization whose dot-product with the spectral radiance becomes the measurement",
           "The delta zenith grid for the Gaussian response",
           "The standard deviation for the Gaussian response",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*"},
  };

  wsm_data["measurement_sensorsAddSimpleGaussian"] = {
      .desc =
          R"--(Adds a sensor with a Gaussian channel opening around the frequency grid.

All elements share position, line-of-sight, and frequency grid.

Note that this means you only get "half" a Gaussian channel for the outermost channels.

The I component's distribution is normalized to 1 or 0 by itself, while
the Q, U, and V components' hypotenuse are normalized to 1 or 0 together.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_sensors"},
      .in        = {"measurement_sensors", "freq_grid"},
      .gin       = {"std", "pos", "los", "pol", "name"},
      .gin_type  = {"Numeric", "Vector3", "Vector2", "Stokvec", "String"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, rtepack::to_stokvec(PolarizationChoice::I), String{}},
      .gin_desc =
          {"The standard deviations of the channels",
           "A position [alt, lat, lon]",
           "A line of sight [zenith, azimuth]",
           "The polarization whose dot-product with the spectral radiance becomes the measurement",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*"},
  };

  {
    auto& this_       = wsm_data["measurement_sensorsAddVectorGaussian"];
    this_             = wsm_data.at("measurement_sensorsAddSimpleGaussian");
    this_.gin_type[0] = "Vector";
  }

  wsm_data["measurement_sensorsAddRawSensor"] = {
      .desc =
          R"--(Adds sensor elements from a raw perturbation of the sensor

The perturbation is a gridded field of up to 6-dimensions.  The input
frequency grid determines how many elements are added to the sensor.
The cartesian perturbation is added to the sensor's position, line of sight,
and frequency grid.

The order of the dimensions are:

1. Frequency     (``"dfreq"``)
2. Zenith angle  (``"dzen"``)
3. Azimuth angle (``"dazi"``)
4. Altitude      (``"dalt"``)
5. Latitude      (``"dlat"``)
6. Longitude     (``"dlon"``)

The quoted strings must be used as the grid names of the gridded field.

.. note::
    It is OK to have fewer than 6 dimensions, the missing dimensions
    will be assumed to have a size of 1.  Since the data is exhaustive,
    the missing dimensions will not affect the output.  What does matter
    is that the order of the dimensions do not change from the one above.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_sensors"},
      .in        = {"measurement_sensors", "freq_grid"},
      .gin       = {"pos", "los", "raw_sensor_perturbation", "normalize", "name"},
      .gin_type  = {"Vector3",
                    "Vector2",
                    "SortedGriddedField1,SortedGriddedField2,SortedGriddedField3,"
                    "SortedGriddedField4,SortedGriddedField5,SortedGriddedField6,"
                    "StokvecSortedGriddedField1,StokvecSortedGriddedField2,StokvecSortedGriddedField3,"
                    "StokvecSortedGriddedField4,StokvecSortedGriddedField5,StokvecSortedGriddedField6",
                    "Index",
                    "String"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, Index{0}, String{}},
      .gin_desc =
          {"A position [alt, lat, lon]",
           "A line of sight [zenith, azimuth]",
           "The sensor perturbation grid",
           "Whether or not to normalize the perturbation to 1.0 for each element",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*"},
  };

  wsm_data["measurement_sensorsAddSensorBuilder"] = {
      .desc =
          R"--(Adds the sensor that a *SensorBuilder* builds at its placements.

Each position with its bore line of sight is one placement of the instrument,
rolled about its boresight by its roll if ``roll`` is given.  The roll turns
the whole instrument, its polarization responses and its antenna pattern, from
v towards h in the polarization basis of the boresight.  The antenna samples
its lines of sight around each bore line of sight on the ellipsoid of
*surf_field*.  The elements are ordered by placement, then by pixel of the
antenna and then by channel, as the meta of the sensor.

A placement that moves during its integration is sampled at ``samples``
evenly spaced sub-placements from its position, line of sight and roll to its
end position, end line of sight and end roll, both included.  The position
moves along the straight line between the start and the end, and the attitude
of the instrument, its boresight and its roll about it, turns at a constant
rate about one axis from the start to the end, the shortest such rotation,
both in Cartesian coordinates, so a motion across a pole is as any other.  An
empty ``end_pos``, ``end_los`` or ``end_roll`` keeps the start's for the end.  The
element of a placement is the mean of those of its sub-placements.  This is
meant for short motions, such as during an integration time of a few seconds.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_sensors"},
      .in        = {"measurement_sensors", "surf_field"},
      .gin       = {"pos", "los", "sensor_builder", "name", "roll", "samples", "end_pos", "end_los", "end_roll"},
      .gin_type  = {"ArrayOfVector3",
                    "ArrayOfVector2",
                    "SensorBuilder",
                    "String",
                    "Vector",
                    "Index",
                    "ArrayOfVector3",
                    "ArrayOfVector2",
                    "Vector"},
      .gin_value = {std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    String{},
                    Vector{},
                    Index{1},
                    ArrayOfVector3{},
                    ArrayOfVector2{},
                    Vector{}},
      .gin_desc =
          {"The positions [alt, lat, lon], where each placement starts",
           "The bore lines of sight [zenith, azimuth], one per position, where each placement starts",
           "The channels and the antenna of the sensor",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*",
           "The roll of each placement about its boresight [deg], or empty for none",
           "The number of sub-placements of each placement, its start and end included, or 1 for a placement that does not move",
           "The positions [alt, lat, lon] where each placement ends, one per position, or empty to keep the positions",
           "The bore lines of sight [zenith, azimuth] where each placement ends, one per position, or empty to keep the lines of sight",
           "The roll of each placement about its boresight [deg] where it ends, one per position, or empty to keep the rolls"},
  };

  wsm_data["measurement_sensorsAddCamera"] = {
      .desc =
          R"--(Adds a simple thin-lens camera model to the measurement sensor.

The camera is described by a CCD array of ``n_h`` x ``n_w`` pixels with physical
dimensions ``ccd_h`` x ``ccd_w`` (in meters), a lens with the given ``focal_length``
and ``aperture_diameter``, and a ``focus_distance`` that determines the in-focus
plane distance from the lens.

Each pixel maps to a unique line-of-sight direction computed via the thin-lens
equation.  The image distance (lens-to-CCD) is derived from the thin-lens
formula:

.. math::

    d_i = \frac{f \cdot d_o}{d_o - f}

where ``f`` is the focal length and ``d_o`` is the focus distance.

The angular offset of pixel ``(ih, iw)`` from the CCD center is:

.. math::

    \Delta\theta_{zen} = -\arctan\!\left(\frac{\Delta y}{d_i}\right),\quad
    \Delta\theta_{azi} = -\arctan\!\left(\frac{\Delta x}{d_i}\right)

(negated because the CCD image is inverted by the lens).

A Dirac weight is assigned per pixel per frequency channel, yielding
``n_h x n_w x nfreq`` observation elements.  All observation elements share
the same frequency grid and the same PosLos grid (one entry per pixel).
)--",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_sensors"},
      .in        = {"measurement_sensors", "freq_grid"},
      .gin       = {"pos",
                    "los",
                    "pol",
                    "n_h",
                    "n_w",
                    "ccd_h",
                    "ccd_w",
                    "focal_length",
                    "aperture_diameter",
                    "focus_distance",
                    "name"},
      .gin_type  = {"Vector3",
                    "Vector2",
                    "Stokvec",
                    "Index",
                    "Index",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "String"},
      .gin_value = {std::nullopt,
                    std::nullopt,
                    rtepack::to_stokvec(PolarizationChoice::I),
                    std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    std::nullopt,
                    String{}},
      .gin_desc =
          {"Observer position [alt, lat, lon]",
           "Central pixel line of sight [zenith, azimuth]",
           "Polarization Stokes weight per pixel",
           "Number of pixels along the CCD height (rows)",
           "Number of pixels along the CCD width (columns)",
           "Physical height of the CCD in meters",
           "Physical width of the CCD in meters",
           "Focal length of the lens in meters",
           "Diameter of the lens aperture in meters",
           "Distance to the in-focus plane in meters (must be > focal_length)",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*"},
  };

  wsm_data["sun_pathFromObserverAgenda"] = {
      .desc =
          R"--(Find a path that hits the sun if possible

The algorithm finds the pair of angles with the least error in regards to angular zenith and 
azimuth offset from the sun.  It uses this pair of angles to compute said path.  The algorithm
is iterative.  It first finds the geometric pair of angles pointing at the sun.  It then
computes the path, using the space-facing path point's pointing offset relative to the sun
to change the angles in the four directions (up, left, right, down) until it finds a better
solution.  If no better solution is found, the algorithm it refines the angular search to half
for every level of refinement above 1, it then stops.

Note that special care is taken to eliminate surface intersections so that part of the sun may
still be hit if it is above the horizon.  If the sun is entirerly below the horizon, the path
will point close to the horizon.

The two control parameters are the ``angle_cut`` and ``just_hit``.  The ``angle_cut`` is the limit
in degrees to which the algorithm should search for a better solution.  The ``just_hit`` is a flag
that just returns the first time a path hits the sun.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"sun_path"},
      .in             = {"surf_field", "ray_path_observer_agenda", "sun"},
      .gin            = {"pos", "angle_cut", "refinement", "just_hit"},
      .gin_type       = {"Vector3", "Numeric", "Index", "Index"},
      .gin_value      = {std::nullopt, Numeric{0.0}, Index{1}, Index{0}},
      .gin_desc       = {"An observer position [alt, lat, lon]",
                         "The angle delta-cutoff in the iterative solver [0.0, ...]",
                         "The refinement of the search algorithm (twice the power of this is the resolution)",
                         "Whether or not it is enough to just hit the sun or if better accuracy is needed"},
      .pass_workspace = true,
  };

  wsm_data["ray_path_suns_pathFromPathObserver"] = {
      .desc =
          R"--(Wraps *sun_pathFromObserverAgenda* for all paths to all suns.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"ray_path_suns_path"},
      .in             = {"surf_field", "ray_path_observer_agenda", "ray_path", "suns"},
      .gin            = {"angle_cut", "refinement", "just_hit"},
      .gin_type       = {"Numeric", "Index", "Index"},
      .gin_value      = {Numeric{0.0}, Index{1}, Index{0}},
      .gin_desc       = {"The angle delta-cutoff in the iterative solver [0.0, ...]",
                         "The refinement of the search algorithm (twice the power of this is the resolution)",
                         "Whether or not it is enough to just hit the sun or if better accuracy is needed"},
      .pass_workspace = true,
  };

  wsm_data["spectral_radSunsOrCosmicBackground"] = {
      .desc =
          R"--(Get the spectral radiance of a sun or of the cosmic background if no sun is hit.

.. note::
    Only the first sun is used if multiple suns are defined, so it is advantageous to
    have sorted *suns* by distance before running this code.  If you only have one sun,
    this is of course not an issue but you could consider using *spectral_radSunOrCosmicBackground* instead.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad"},
      .in     = {"freq_grid", "ray_point", "suns", "surf_field"},
  };

  wsm_data["spectral_radSunOrCosmicBackground"] = {
      .desc =
          R"--(Get the spectral radiance of a sun or of the cosmic background if the sun is not hit.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad"},
      .in     = {"freq_grid", "sun_path", "sun", "surf_field"},
  };

  wsm_data["sunBlackbody"] = {
      .desc =
          R"--(Set *sun* to blackbody.

.. note::
    For a Sol-like sun there are huge differences in the UV-range
    between the actual sun spectrum and the blackbody spectrum
    with the effective temperature of the sun. The blackbody sun
    strongly overestimates the UV radiation.
)--",
      .author    = {"Jon Petersen", "Richard Larsson"},
      .out       = {"sun"},
      .in        = {"freq_grid", "lat", "lon"},
      .gin       = {"radius", "distance", "temperature"},
      .gin_type  = {"Numeric", "Numeric", "Numeric"},
      .gin_value = {6.963242e8, 1.495978707e11, 5772.0},
      .gin_desc  = {"The radius of the sun in meter. "
                    "Default is the radius of our sun. ",
                    "The average distance between the sun and the planet in meter. "
                    "Default value is set to 1 a.u. ",
                    "The effective temperature of the suns photosphere in Kelvin. "
                    "Default is the temperature of our sun - 5772 Kelvin "},
  };

  wsm_data["sunFromGrid"] = {
      .desc =
          R"(Extracts a sun spectrum from a field of such data.
          
The method allows to obtain the sun spectrum by
interpolation from a field of such data. 
The sun spectrum is expected to be stored as
the irradiance at the suns photosphere.

Unit:

- GriddedField2: [W m-2 Hz-1]

- Vector *freq_grid* [Hz]
- Vector ``stokes_dim`` [1]

Dimensions: [*freq_grid*, stokes_dim]

This method performs an interpolation onto the *freq_grid*.
The point of *freq_grid* that are outside the data frequency grid
are initialized according to planck's law of the temperature variable.
Hence, a temperature of 0 means 0s the edges of the *freq_grid*.
)",
      .author    = {"Jon Petersen", "Richard Larsson"},
      .out       = {"sun"},
      .in        = {"freq_grid", "lat", "lon"},
      .gin       = {"sun_spectrum_raw", "radius", "distance", "temperature", "description"},
      .gin_type  = {"GriddedField2", "Numeric", "Numeric", "Numeric", "String"},
      .gin_value = {std::nullopt, 6.963242e8, 1.495978707e11, 5772.0, String{"A sun"}},
      .gin_desc =
          {"A raw spectrum",
           "The radius of the sun in meter. Default is the radius of our sun. ",
           "The average distance between the sun and the planet in meter. Default value is set to 1 a.u. ",
           "The effective temperature of the suns photosphere in Kelvin. Default is the temperature of our sun - 5772 Kelvin ",
           "A description of the sun."},
  };

  wsm_data["spectral_rad_scat_pathSunsFirstOrderRayleigh"] = {
      .desc      = R"--(Add *suns* to *spectral_rad_srcvec_path*.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_rad_scat_path"},
      .in        = {"spectral_propmat_scat_path",
                    "ray_path",
                    "ray_path_suns_path",
                    "suns",
                    "jac_targets",
                    "freq_grid",
                    "atm_field",
                    "surf_field",
                    "spectral_propmat_agenda",
                    "rte_option"},
      .gin       = {"depolarization_factor", "hse_derivative"},
      .gin_type  = {"Numeric", "Index"},
      .gin_value = {Numeric{0.0}, Index{0}},
      .gin_desc  = {R"--(The depolarization factor to use.)--", "Flag to compute the hypsometric distance derivatives"},
      .pass_workspace = true,
  };

  wsm_data["spectral_rad_scat_pathSunsFirstOrder"] = {
      .desc =
          R"--(Compute first-order solar scattering from *atm_scat_species* along *ray_path*.

Unlike *spectral_rad_scat_pathSunsFirstOrderRayleigh*, both the scattering
coefficient and the polarized phase matrix come from *atm_scat_species*.  This
supports gas, particulate, and mixed scattering species.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_rad_scat_path"},
      .in             = {"ray_path",
                         "ray_path_suns_path",
                         "suns",
                         "jac_targets",
                         "freq_grid",
                         "atm_field",
                         "atm_spectral_field",
                         "surf_field",
                         "atm_scat_species",
                         "spectral_propmat_agenda",
                         "rte_option"},
      .gin            = {"hse_derivative"},
      .gin_type       = {"Index"},
      .gin_value      = {Index{0}},
      .gin_desc       = {"Flag to compute the hypsometric distance derivatives"},
      .pass_workspace = true,
  };

  wsm_data["atm_fieldFromModelState"] = {
      .desc   = R"--(Sets *atm_field* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_field"},
      .in     = {"atm_field", "model_state_vec", "model_state_targets"},
  };

  wsm_data["surf_fieldFromModelState"] = {
      .desc   = R"--(Sets *surf_field* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"surf_field"},
      .in     = {"surf_field", "model_state_vec", "model_state_targets"},
  };

  wsm_data["subsurf_fieldFromModelState"] = {
      .desc   = R"--(Sets *subsurf_field* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"subsurf_field"},
      .in     = {"subsurf_field", "model_state_vec", "model_state_targets"},
  };

  wsm_data["atm_spectral_fieldFromModelState"] = {
      .desc   = R"--(Sets *atm_spectral_field* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"atm_spectral_field"},
      .in     = {"atm_spectral_field", "model_state_vec", "model_state_targets"},
  };

  wsm_data["model_state_vecFromAtmosphereSpectral"] = {
      .desc   = R"--(Sets *model_state_vec*'s part of *atm_spectral_field*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "atm_spectral_field", "jac_targets"},
  };

  wsm_data["surf_spectral_fieldFromModelState"] = {
      .desc   = R"--(Sets *surf_spectral_field* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"surf_spectral_field"},
      .in     = {"surf_spectral_field", "model_state_vec", "model_state_targets"},
  };

  wsm_data["model_state_vecFromSurfaceSpectral"] = {
      .desc   = R"--(Sets *model_state_vec*'s part of *surf_spectral_field*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "surf_spectral_field", "jac_targets"},
  };

  wsm_data["subsurf_spectral_fieldFromModelState"] = {
      .desc   = R"--(Sets *subsurf_spectral_field* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"subsurf_spectral_field"},
      .in     = {"subsurf_spectral_field", "model_state_vec", "model_state_targets"},
  };

  wsm_data["model_state_vecFromSubsurfaceSpectral"] = {
      .desc   = R"--(Sets *model_state_vec*'s part of *subsurf_spectral_field*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "subsurf_spectral_field", "jac_targets"},
  };

  wsm_data["abs_bandsFromModelState"] = {
      .desc   = R"--(Sets *abs_bands* to the state of the model.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_bands"},
      .in     = {"abs_bands", "model_state_vec", "model_state_targets"},
  };

  wsm_data["model_state_vecInit"] = {
      .desc =
          R"--(Sets *model_state_vec* to the size *jac_targets* demand.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"jac_targets"},
  };

  wsm_data["model_state_vecPerturbations"] = {
      .desc =
          R"--(Sets *model_state_vec* to the size *jac_targets* demand.

Then fills it with the perturbations from the *jac_targets*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"jac_targets"},
  };

  wsm_data["model_state_vecFromSensor"] = {
      .desc   = R"--(Sets *model_state_vec*'s sensor part.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "measurement_sensors", "jac_targets"},
  };

  wsm_data["model_state_vecFromAtmosphere"] = {
      .desc   = R"--(Sets *model_state_vec*'s atmospheric part.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "atm_field", "jac_targets"},
  };

  wsm_data["model_state_vecFromSurface"] = {
      .desc   = R"--(Sets *model_state_vec*'s surface part.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "surf_field", "jac_targets"},
  };

  wsm_data["model_state_vecFromSubsurface"] = {
      .desc   = R"--(Sets *model_state_vec*'s subsurface part.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "subsurf_field", "jac_targets"},
  };

  wsm_data["model_state_vecFromBands"] = {
      .desc   = R"--(Sets *model_state_vec*'s absorption line part.
)--",
      .author = {"Richard Larsson"},
      .out    = {"model_state_vec"},
      .in     = {"model_state_vec", "abs_bands", "jac_targets"},
  };

  wsm_data["spectral_tramat_pathFromPath"] = {
      .desc      = R"--(Gets the transmission matrix in layers along the path.

The assumption is that each path variable forms a layer from the 
ray path.  So there is a reduction in size by one.  A demand therefore
is that there are at least 2 points in the path.

The derivatives first dimensions are also 2, the first for the derivative wrt
the level before and one for the level after.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_tramat_path"},
      .in        = {"spectral_propmat_path", "ray_path", "atm_path", "surf_field", "jac_targets", "rte_option"},
      .gin       = {"hse_derivative"},
      .gin_type  = {"Index"},
      .gin_value = {Index{0}},
      .gin_desc  = {"Flag to compute the hypsometric distance derivatives"},
  };

  wsm_data["spectral_radStepByStepEmission"] = {
      .desc   = R"--(Gets the spectral radiance from the path.

This uses a step-by-step solver to propagate background radiation along the path.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac_path"},
      .in     = {"spectral_tramat_path", "spectral_rad_srcvec_path", "spectral_rad_bkg"},
  };

  wsm_data["spectral_radStepByStepEmissionFromPropmat"] = {
      .desc      = R"--(Gets the spectral radiance from the propagation matrices along the path.

The result is that of *spectral_tramat_pathFromPath*,
*spectral_rad_srcvec_pathFromPropmat*, *spectral_radStepByStepEmission* and
*spectral_rad_jacFromBackground* in turn.  This method computes the
transmission and the source along the path for a few frequencies at a time
instead, and keeps them for no more than those frequencies.  What it works on
then fits in the cache of the processor, and it does not need the memory of
*spectral_tramat_path* and *spectral_rad_srcvec_path* for all frequencies.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_rad", "spectral_rad_jac", "spectral_rad_jac_path"},
      .in        = {"spectral_propmat_path",
                    "freq_grid_path",
                    "ray_path",
                    "atm_path",
                    "surf_field",
                    "jac_targets",
                    "rte_option",
                    "spectral_rad_bkg",
                    "spectral_rad_bkg_jac"},
      .gin       = {"hse_derivative"},
      .gin_type  = {"Index"},
      .gin_value = {Index{0}},
      .gin_desc  = {"Flag to compute the hypsometric distance derivatives"},
  };

  wsm_data["spectral_radCumulativeTransmission"] = {
      .desc   = R"--(Gets the spectral radiance from the path transmission.

Also get the Jacobian of the spectral radiance with regards to the
path parameters.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac_path"},
      .in     = {"spectral_tramat_path", "spectral_rad_bkg"},
  };

  wsm_data["oemInitFromData"] = {
      .desc   = R"(Initialize *oem* from a complete numerical input problem.

Consumes *model_state_vec* as the prior, *measurement_vec* as the observations,
*model_state_covmat* and *measurement_vec_error_covmat*, leaving them empty.
Both covariances must cover their respective vectors; dimensions are checked
before any input is consumed. Replaces the entire OEM object and leaves it
unchecked. Use oem.check() for numerical validation.

No physical fields or target mappings are changed. Fitted measurements and
Jacobians are modeling results and are not imported. The initial current state
is empty, so the calculation starts from the prior. Use *oemInit* and the oemAdd
methods instead to construct a problem through target-based builders.
)",
      .author = {"Richard Larsson"},
      .out    = {"oem", "model_state_vec", "measurement_vec", "model_state_covmat", "measurement_vec_error_covmat"},
      .in     = {"model_state_vec", "measurement_vec", "model_state_covmat", "measurement_vec_error_covmat"},
      .size_constraints = false,
  };
  wsm_data["oemCheck"] = {
      .desc             = R"(Validate *oem* against the finalized *jac_targets*.

Checks numerical inputs, covariance dimensions and validity, optional stored
modeling results, bases and normalization vectors, and agreement with the
state size of the target mapping. Sets oem.checked to true on success.

On failure, leaves oem unchecked and throws a report of all detected problems.
Does not consume inputs or run the forward model. Checks again even if oem is
already checked, so it can also validate in-place edits. Call after setup or
structural edits, before *oemCalc* or *oemCalcReduced*. Repeated calculations can
reuse checked data without calling this method again.
)",
      .author           = {"Richard Larsson"},
      .out              = {"oem"},
      .in               = {"oem", "jac_targets"},
      .size_constraints = false,
  };
  wsm_data["oemSetMeasurement"] = {
      .desc             = R"(Replace the observations in *oem* by consuming *measurement_vec*.

Leaves the source vector empty. A changed size makes oem unchecked; an unchanged
size preserves its checked status. Covariances, prior, bases and modeling results
are retained. When changing dimensions, update the associated data before
calling oem.check() again.
)",
      .author           = {"Richard Larsson"},
      .out              = {"oem", "measurement_vec"},
      .in               = {"oem", "measurement_vec"},
      .size_constraints = false,
  };
  wsm_data["oemSetApriori"] = {
      .desc             = R"(Replace the prior in *oem* by consuming *model_state_vec*.

Use *model_state_vecFromData* first to obtain a prior from the physical model,
or supply the numerical vector directly. Leaves the source vector empty.
A changed size makes oem unchecked; an unchanged size preserves its checked
status. Observations, covariances, bases, current state and modeling results
are retained. When changing dimensions, update the associated data before
calling oem.check() again.
)",
      .author           = {"Richard Larsson"},
      .out              = {"oem", "model_state_vec"},
      .in               = {"oem", "model_state_vec"},
      .size_constraints = false,
  };
  wsm_data["oemRestoreApriori"] = {
      .desc   = R"(Restore retrieved physical quantities from oem.model_state_vec_apriori.

Applies the finalized Jacobian target mappings, including state-coordinate
transformations. The OEM data is const: the previous fitted state, Jacobian,
results, diagnostics and covariance preparation remain unchanged. No forward
calculation is performed. Use this before preparing the next measurement's
retrieval from the same physical prior.
)",
      .author = {"Richard Larsson"},
      .out    = {"abs_bands",
                 "surf_field",
                 "surf_spectral_field",
                 "subsurf_field",
                 "subsurf_spectral_field",
                 "atm_field",
                 "atm_spectral_field",
                 "measurement_sensors"},
      .in     = {"oem",
                 "abs_bands",
                 "surf_field",
                 "surf_spectral_field",
                 "subsurf_field",
                 "subsurf_spectral_field",
                 "atm_field",
                 "atm_spectral_field",
                 "measurement_sensors",
                 "jac_targets"},
  };
  wsm_data["oemClearAuxiliary"] = {
      .desc = "Release recomputable products and caches in oem; retain inputs, current state, bases and diagnostics.\n",
      .author = {"Richard Larsson"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["oemCalc"] = {
      .desc             = R"(Retrieve a model state by optimal estimation (oemCalc).

The settings argument contains all calculation controls described below.
It defaults to OptimalEstimationSettings (Gauss-Newton, 10 iterations).
Both full and reduced calculations validate settings before preparing data.
Damping controls are in settings.lm; its maximum_trials limits linear solves
per LM outer iteration, including stationarity checks.

Unchecked OEM data is validated before covariance preparation or output changes.
Successful validation is reused on subsequent calls. Call *oemCheck* to force
revalidation after in-place edits.

See :ref:`sec-user-oem` for a practical guide to selecting methods, damping,
covariances, and interpreting the retrieval diagnostics. The equations and
notation are defined in :ref:`Sec OEM`.

The cost function to minimise, including a normalisation with length
of ``oem.measurement_vec``, is:

.. math::
    \chi^2 = \chi^2_y + \chi^2_x

where:

.. math::
    \chi^2_y = \frac{1}{m} \left(\vec{y}-\vec{y}_f\right)^\top \mathbf{S}_\epsilon^{-1} \left(\vec{y}-\vec{y}_f\right)

.. math::
    \chi^2_x = \frac{1}{m} \left(\vec{x}-\vec{x}_a\right)^\top \mathbf{S}_a^{-1} \left(\vec{x}-\vec{x}_a\right)

where:

.. list-table::
  :widths: auto
  :align: left
  :header-rows: 1

  * - Variable
    - ARTS parameter
    - Meaning
  * - :math:`\vec{x}`
    - ``oem.model_state_vec``
    - The model state vector.  All model states that are :emphasis:`allowed` to vary.
  * - :math:`\vec{x}_a`
    - ``oem.model_state_vec_apriori``
    - The a priori model state vector.
  * - :math:`\vec{y}`
    - ``oem.measurement_vec``
    - The measurement vector. This is the measurement that the oemCalc is trying to fit.
  * - :math:`\vec{y}_f`
    - ``oem.measurement_vec_fit``
    - The fitted measurement vector.  The simulated measurement vector for the model state vector.
  * - :math:`\mathbf{J}`
    - ``oem.measurement_jac``
    - The derivative of the simulated measurement with respect to the retrieved state.
  * - :math:`\mathbf{S}_\epsilon`
    - ``oem.measurement_vec_error_covmat``
    - The error covariance matrix of the measurement vector.
  * - :math:`\mathbf{S}_a`
    - ``oem.model_state_covmat``
    - The a priori covariance matrix of the model state vector.

All methods minimize the same objective, including the prior term.
Linear methods take one Gauss-Newton step and assume a linear forward model.
Gauss-Newton iterates local linearizations. Levenberg-Marquardt (LM) adds
adaptive damping to control the step size; zero damping gives a Gauss-Newton
step. Methods without an ``_m`` suffix solve in state space. The ``_m``
methods solve in measurement space, either directly (``li_m``, ``gn_m``)
or with CG (``li_cg_m``, ``gn_cg_m``). The ``_cg`` methods use conjugate
gradient; LM and LM-CG use state space.

The two input covariance matrices contain variances on their diagonals,
in the coordinates and ordering of their corresponding vectors. They must
be finite, symmetric, and positive definite. They are not precision
(inverse covariance) matrices. Changing covariance weights changes the
retrieval's statistical assumptions, whereas numerical normalization only
rescales the linear solve. oemCalc prepares the covariances before iteration and
reuses unchanged preparation on subsequent calls. This changes neither the
objective nor the selected method. See :ref:`sec-user-oem` for covariance
storage and preparation behavior.

Description of the special input arguments:

    - ``method``:

        - ``"li"``: A linear problem is assumed and a single iteration is performed.
        - ``"li_cg"``: A linear problem is assumed and solved using the CG solver.
        - ``"li_m"``: Linear, direct solve in measurement space.
        - ``"gn_m"``: Gauss-Newton, direct solve in measurement space.
        - ``"li_cg_m"``: Linear, using CG in measurement space; consider when there are fewer measurements than states.
        - ``"gn"``: Non-linear, with Gauss-Newton iteration scheme.
        - ``"gn_cg"``: Non-linear, with Gauss-Newton and conjugate gradient solver.
        - ``"gn_cg_m"``: Gauss-Newton, using CG in measurement space.
        - ``"lm"``: Non-linear, with Levenberg-Marquardt (LM) iteration scheme.
        - ``"lm_cg"``: Non-linear, with Levenberg-Marquardt (LM) iteration scheme and conjugate gradient solver.

      ``"ml"`` and ``"ml_cg"`` are aliases for ``"lm"`` and ``"lm_cg"``.
      They retain the prior term.

    - ``max_start_cost``:

      Skip inversion when the total cost at the starting state exceeds this
      value. The default is infinity. A value <= 0 disables the limit and
      can leave the starting cost as NaN for non-LM methods when progress
      output is off.
    
    - ``oem.model_state_covmat_normalization``:

      Optional numerical scales for state increments. Empty disables
      normalization (the default); otherwise provide one finite positive
      value per state element. Prior standard deviations, the square roots
      of the diagonal of ``oem.model_state_covmat``, are a useful starting point.
      This leaves the mathematical objective and vector coordinates unchanged.
      Unsupported for measurement-space methods li_m, gn_m, li_cg_m and gn_cg_m.

    - ``oem.measurement_vec_normalization``:

      Empty disables measurement-space scaling (the default). Otherwise supply
      one finite positive standard-deviation scale per measurement, used as :math:`D_{ii}`
      in :math:`\mathbf{D}^{-1}(\mathbf{J}\mathbf{S}_a\mathbf{J}^{\top}
      +\mathbf{S}_\epsilon)\mathbf{D}^{-1}`. Only li_m, gn_m, li_cg_m and gn_cg_m support this
      setting. Use oemMeasurementCovmatNormalization to compute noise
      standard deviations; calling that method alone does not enable scaling.

    - ``max_iter``:

      Positive maximum number of outer iterations; default 10. All ``li``
      variants always take one step. LM can evaluate several trial states
      within an outer iteration.

    - ``stop_dx``:

      Positive finite convergence threshold; default 0.01. State-space
      methods test the absolute state-step/half-gradient inner product divided
      by the number of states (Rodgers 5.31); measurement-space methods
      use the state-space half-Hessian-weighted squared state-step norm divided
      by that number (Rodgers 5.30). These are the measures in
      :ref:`sec-oem-convergence`. LM can also establish numerical stationarity
      using an undamped step when cost reductions approach floating-point
      resolution; this is independent of the damping gate on the ordinary
      state-step criterion. This does not set the inner CG tolerance, which is
      controlled by cg_tolerance (default 1e-10).

    - ``settings.lm``:

      Python users can pass :class:`~pyarts3.arts.LevenbergMarquardtSettings` directly
      to configure damping by name, for example::

          damping = pyarts3.arts.LevenbergMarquardtSettings(initial_damping=20.0)
          ws.oemCheck()
          ws.oemCalc(settings=pyarts3.arts.OptimalEstimationSettings(method="lm", lm=damping))

      The default is ``LevenbergMarquardtSettings()``. Its named fields are
      ``initial_damping=10``, ``decrease_factor=2``, ``increase_factor=2``,
      ``maximum_damping=100``, ``damping_threshold=1``, and
      ``convergence_damping_limit=0``, with ``maximum_trials=100`` linear solves
      per outer iteration. Use ``describe()`` for their meanings
      and :ref:`sec-user-oem` for tuning guidance. Python construction and
      field edits validate the settings; oemCalc validates them before LM runs.
      The object supports workspace and XML storage directly. A six-value Python
      sequence initializes the damping controls, leaving maximum_trials at its default. Direct and CG variants use the same controls
      and prior-precision damping defined in :ref:`sec-oem-damping`.

    - ``clear_matrices``:

      Set to 1 to skip computing ``oem.measurement_gain_mat`` and return it and
      ``oem.measurement_jac`` empty. The default is 0. The Jacobian is still
      needed internally during retrieval.

    - ``display_progress``:

      Set to 1 for iteration output, or 0 (default) for silent operation.
      Diagnostics and LM history are recorded independently of this flag.

``oem_diagnostics`` is an *OptimalEstimationDiagnostics* with ``status``,
``initial_cost``, ``final_cost``, ``measurement_cost``, ``iterations``,
``lm_ga_history``, and ``errors``. Costs are per measurement and NaN when
unavailable. ``iterations`` is an Index, initially zero.

The ``OptimalEstimationStatus`` enum distinguishes ``NotRun``, ``Converged``,
``IterationLimit``, ``LinearSolverLimit``, ``DampingLimit``, ``Error``, and ``StartCostLimit``.
``Converged`` includes LM numerical stationarity. Linear methods may return
``IterationLimit`` after their single step even at the exact solution.

``oem.diagnostics.lm_ga_history`` records starting and updated LM damping,
with unused trailing entries set to NaN; it is empty for non-LM methods.
``oem.diagnostics.errors`` contains caught errors and warnings. Inner CG
exhaustion rejects the step and records a warning. GN/LI stop with
``LinearSolverLimit``; LM retries with increased damping and reports that
status if its final attempt also exhausts CG. ``cg_max_iter=0`` uses a budget
of max(1000, 2 * system dimension) per solve; a positive value sets an explicit
budget. The dimension is that of the selected state- or measurement-space
system (reduced dimensions for oemCalcReduced).

)",
      .author           = {"Patrick Eriksson"},
      .out              = {"oem",
                           "atm_field",
                           "abs_bands",
                           "measurement_sensors",
                           "surf_field",
                           "subsurf_field",
                           "atm_spectral_field",
                           "surf_spectral_field",
                           "subsurf_spectral_field"},
      .in               = {"oem",
                           "atm_field",
                           "abs_bands",
                           "measurement_sensors",
                           "surf_field",
                           "subsurf_field",
                           "atm_spectral_field",
                           "surf_spectral_field",
                           "subsurf_spectral_field",
                           "jac_targets",
                           "inversion_iterate_agenda"},
      .gin              = {"settings"},
      .gin_type         = {"OptimalEstimationSettings"},
      .gin_value        = {OptimalEstimationSettings{}},
      .gin_desc         = {"Algorithm, limits, tolerances, LM damping and output controls"},
      .pass_workspace   = true,
      .size_constraints = false,
  };

  {
    auto reduced               = wsm_data.at("oemCalc");
    reduced.desc               = R"(Run oemCalc in reduced state and measurement coordinates.

Unchecked OEM data is validated before covariance preparation or output changes.
Successful validation is reused on subsequent calls. Call *oemCheck* to force
revalidation after in-place edits.

Supply both model_state_basis_mat :math:`\mathbf{B}` (full states by reduced
states) and measurement_basis_mat :math:`\mathbf{C}` (reduced measurements by
full measurements). Columns of :math:`\mathbf{B}` and rows of :math:`\mathbf{C}`
must respectively be linearly independent. Use an identity matrix to leave
either space unchanged. The physical agenda and its real targets operate on
the full state :math:`\vec{x}=\vec{x}_a+\mathbf{B}\vec{z}`. Only the solver uses
:math:`\mathbf{J}_r=\mathbf{C}\mathbf{J}\mathbf{B}`, prior covariance
:math:`(\mathbf{B}^{\top}\mathbf{S}_a^{-1}\mathbf{B})^{-1}`, and measurement
covariance :math:`\mathbf{C}\mathbf{S}_\epsilon\mathbf{C}^{\top}`.
The starting state must lie in this affine subspace, or be empty to start at
the prior. Full-size input fit/Jacobian caches must describe that start.

All oemCalc methods are available. LM damping is
:math:`\mathbf{B}^{\top}\operatorname{diag}(\mathbf{S}_a^{-1})\mathbf{B}`.
stop_dx uses the reduced state dimension. Normalization vectors, when supplied,
must have reduced dimensions; the same method restrictions as oemCalc apply.
Full forward simulations and Jacobians are still computed. Returned state,
fit and Jacobian remain full-size; the gain is :math:`\mathbf{B}\mathbf{G}_r\mathbf{C}`.
Initial/final diagnostic costs and max_start_cost use the full residual and
original measurement count, including discarded measurements. Iteration
progress and convergence use the reduced objective. Errors during iteration
or final-state restoration appear in ``oem_diagnostics`` with status ``Error``.

``pyarts3.retrieval.information_from_workspace(...).reduction(...)`` supplies
both matrices from leading singular modes. Its loss estimates and posterior
covariance are local linear quantities. Reduction can discard information;
discarded state modes retain prior uncertainty, not zero uncertainty.
See :ref:`sec-reduced-oem` for the mathematics and limits of lossless reduction.
)";
    wsm_data["oemCalcReduced"] = std::move(reduced);
  }

  wsm_data["oemMeasurementBasisCalc"] = {
      .desc   = R"(Construct a measurement-only projection by grouping proportional Jacobian rows.

Compares every state derivative in each row of ``oem.measurement_jac``. Rows are
divided by their signed largest-magnitude entry and grouped when all resulting
entries match exactly. Opposite signs and different amplitudes can belong to
the same group. No approximate similarity threshold is used. All-zero rows
form one group. With no matching rows, the result is a sparse identity.

For diagonal ``oem.measurement_vec_error_covmat``, with variances
:math:`\sigma_i^2` and row amplitudes :math:`a_i`, each group produces one
noise-normalized measurement:

.. math::

    C_{g i}=\frac{a_i/\sigma_i^2}
                    {\sqrt{\sum_{k\in g}a_k^2/\sigma_k^2}},\quad i\in g.

Other entries are zero. The *Sparse* result stores one entry per channel.
The state basis and covariances are unchanged. For measurement-only retrieval,
use an identity ``oem.model_state_basis_mat`` with *oemCalcReduced*.

For correlated noise, define :math:`T_{ig}=a_i` for channels in group g and
zero otherwise. The result is :math:`\mathbf C=\mathbf T^\top\mathbf S_\epsilon^{-1}`,
computed by a covariance solve, not by constructing an inverse. This result
can be dense and its projected noise covariance need not be identity.
Keeping correlations is necessary even when Jacobian rows match exactly.

These combinations preserve the state-dependent likelihood of the supplied
linear Gaussian model. For nonlinear models, this is a local statement at
the supplied Jacobian. Floating-point row normalization can fail to recognize
mathematically proportional rows. General linear dependencies between distinct
row directions are left to *oemBasisCalc* and *oemBasisReduce*.
This method does not set their singular spectrum or loss outputs; its groups
are not singular modes and must not be passed to *oemBasisReduce*.
No agenda runs and no Jacobian is recomputed.
)",
      .author = {"Richard Larsson"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["oemBasisCalc"] = {
      .desc      = R"(Compute matched state and measurement bases and their information spectrum.

Uses ``oem.measurement_jac``, ``oem.model_state_covmat``, and
``oem.measurement_vec_error_covmat`` at their current linearization point. With
:math:`\mathbf{S}_a=\mathbf{L}_a\mathbf{L}_a^{\top}` and
:math:`\mathbf{S}_\epsilon=\mathbf{L}_\epsilon\mathbf{L}_\epsilon^{\top}`, compute

.. math::

    \mathbf{L}_\epsilon^{-1}\mathbf{J}\mathbf{L}_a
       =\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^{\top},\qquad
    \mathbf{B}_{\rm full}=\mathbf{L}_a\mathbf{V},\qquad
    \mathbf{C}_{\rm full}=\mathbf{U}^{\top}\mathbf{L}_\epsilon^{-1}.

With full_matrices=1 (the default), both bases are square and invertible,
including all null-space directions.
This step discards no information: the full prior is
:math:`\mathbf{B}_{\rm full}\mathbf{B}_{\rm full}^{\top}`, and the full
measurement noise is
:math:`\mathbf{C}_{\rm full}^{-1}\mathbf{C}_{\rm full}^{-\top}`.
``oem.basis_singular_values`` stores the descending singular values of the
whitened Jacobian. The bases and spectrum must be kept together; mode signs
and rotations within repeated singular values are not unique.

Use *oemBasisReduce* afterwards to truncate these basis inputs of
*oemCalcReduced* in place. Save copies before selection if you need to restore
removed modes without repeating the decomposition. Skip selection for a
change of coordinates without any reduction.

Set full_matrices=0 for economical bases: both retain min(m,n) singular modes,
so their shapes are n by min(m,n) and min(m,n) by m. This avoids square dense
bases in the larger dimension. It omits only the additional null-space vectors
of the supplied linearization. For m < n, the state basis no longer reconstructs
the full prior covariance; omitted state directions retain prior uncertainty.
Nonlinear models can acquire sensitivity to omitted directions away from this
linearization. oemBasisReduce can further truncate these bases.

This preparation does not run an agenda or change its inputs. Covariance
components use diagonal scaling or Cholesky, without forming covariance
inverses. The full SVD and bases require dense storage, including a
state-square and a measurement-square basis. There is no configured memory
cutoff. Recompute all three outputs when the chosen linearization or
covariance assumptions change. See :ref:`sec-reduced-oem`.
)",
      .author    = {"Richard Larsson"},
      .out       = {"oem"},
      .in        = {"oem"},
      .gin       = {"full_matrices"},
      .gin_type  = {"Index"},
      .gin_value = {Index{1}},
      .gin_desc  = {"Keep both complete null spaces (1), or use economical min(m,n)-mode bases (0)"},
  };

  wsm_data["oemBasisReduce"] = {
      .desc      = R"(Select leading modes from the full bases prepared by *oemBasisCalc*.

Truncates ``oem.model_state_basis_mat`` to its first rank columns and
``oem.measurement_basis_mat`` to its first :math:`q=\min(r,m)` rows in place.
Both reduced covariances are identity. No SVD or covariance factorization
is repeated. The full ``oem.basis_singular_values`` spectrum stays unchanged
so the reported losses include all modes discarded since construction.

By default rank=-1 removes modes with zero computed information. Set
max_lost_dofs and/or max_lost_information_bits to allow weak modes to be
discarded as well. These bound the totals over all discarded modes:

.. math::

    \Delta d_s=\sum_{i>r}\frac{s_i^2}{1+s_i^2},\qquad
    \Delta H=\frac12\sum_{i>r}\log_2(1+s_i^2).

The smallest rank meeting all supplied limits is selected. An unset limit
is -1; with no limits, the information-bit limit is zero. At least one
state mode is retained, even when all modes are uninformative. Roundoff
can give a mathematically null mode a small nonzero value; a positive loss
budget permits discarding it. Alternatively, set a positive rank to retain
exactly that many state modes, without loss limits.

``oem.basis_lost_dofs`` and ``oem.basis_lost_information_bits`` report the actual
discarded totals, including when rank is explicit. They describe the supplied
linearization and do not bound nonlinear retrieval errors. Retaining all
informative modes preserves the linear Gaussian posterior. Omitted state
directions retain prior uncertainty. See :ref:`sec-reduced-oem`.

The inputs must come from the same *oemBasisCalc* call, optionally
already truncated by this method. Dimension and spectrum checks cannot
detect mixing decompositions. Selection can only remove modes: restore
saved copies or rerun *oemBasisCalc* to increase rank or meet a
stricter loss limit requiring removed modes.

)",
      .author    = {"Richard Larsson"},
      .out       = {"oem"},
      .in        = {"oem"},
      .gin       = {"rank", "max_lost_dofs", "max_lost_information_bits"},
      .gin_type  = {"Index", "Numeric", "Numeric"},
      .gin_value = {Index{-1}, Numeric{-1}, Numeric{-1}},
      .gin_desc  = {"Retained state modes, or -1 to remove uninformative modes automatically",
                    "Maximum total discarded DOFS, or -1 to leave this limit unset",
                    "Maximum total discarded information in bits, or -1 to leave this limit unset"},
  };

  wsm_data["oemMeasurementCovmatNormalization"] = {
      .desc   = R"(Returns measurement noise standard deviations :math:`D_{ii}=\sqrt{S_{\epsilon,ii}}`.

Stores these scales in oem.measurement_vec_normalization for measurement-space methods. The scaled
system matrix is :math:`\mathbf{D}^{-1}(\mathbf{J}\mathbf{S}_a\mathbf{J}^{\top}
+\mathbf{S}_\epsilon)\mathbf{D}^{-1}`. This does not change the statistical
objective and is not full whitening for correlated measurement errors.
)",
      .author = {"Richard Larsson"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["oemObservationErrorCalc"] = {
      .desc =
          R"(Calculates the covariance matrix describing the error due to uncertainties in the observation system.

The uncertainties of the observation system are
described by ``oem.measurement_vec_error_covmat``,
which must be set by the user to include the
relevant contributions from the measurement and the forward model.

Prerequisite for the calculation of
``measurement_vec_error_covmat_observation_system`` is a successful *oemCalc*
computation where also the gain matrix has been computed.

The result is :math:`\mathbf{S}_{\rm obs}=\mathbf{G}\mathbf{S}_\epsilon\mathbf{G}^{\top}`.
This is the observation contribution, not the full posterior covariance;
see :ref:`sec-oem-uncertainty` for the assumptions and decomposition.
)",
      .author = {"Simon Pfreundschuh"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["oemSmoothingErrorCalc"] = {
      .desc =
          R"(Calculates the covariance matrix describing the error due to smoothing.
          
The calculation of ``model_state_covmat_smoothing_error``
also requires the averaging kernel matrix ``oem.measurement_averaging_kernel``
to be computed after a successful oemCalc calculation.

The result is
:math:`\mathbf{S}_{\rm smooth}=(\mathbf{I}-\mathbf{A})\mathbf{S}_a(\mathbf{I}-\mathbf{A})^{\top}`;
see :ref:`sec-oem-uncertainty` for its relation to posterior covariance.
)",
      .author = {"Simon Pfreundschuh"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["oemAveragingKernelCalc"] = {
      .desc =
          R"(Calculate the averaging kernel matrix.

This is done by describing the sensitivity of the
*oemCalc* retrieval with respect to the true state of the system. A prerequisite
for the calculation of the averaging kernel matrix is a successful *oemCalc*
calculation in which the ``oem.measurement_jac`` and the gain matrix ``oem.measurement_gain_mat`` have been calculated.

The result is :math:`\mathbf{A}=\mathbf{G}\mathbf{J}`, using the gain and
Jacobian in the retrieved coordinates; see :ref:`sec-oem-uncertainty`.
)",
      .author = {"Simon Pfreundschuh"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["measurement_vec_fitFromMeasurement"] = {
      .desc =
          R"(Sets the fitted measurement vector to the current measurement vector.
)",
      .author = {"Richard Larsson"},
      .out    = {"measurement_vec_fit"},
      .in     = {"measurement_vec"},
  };

  wsm_data["oemStateCovmatInit"] = {
      .desc =
          R"(Initialises an empty model state covariance matrix.
)",
      .author = {"Richard Larsson"},
      .out    = {"oem"},
      .in     = {"oem"},
  };

  wsm_data["oemStateCovmatCorrelateConstant"] = {
      .desc     = R"--(Correlate matching grid points of two atmospheric retrieval targets with a constant coefficient.

Requires finalized targets, identical physical grids and diagonal marginal
covariances, with one state coordinate per grid point.  The cross covariance
is correlation times the product of the existing standard deviations.
The coefficient is the same at every grid point; the covariance can vary
with the marginal variances. Different grid points are not cross-correlated.
Marginal variances are unchanged.  The coefficient refers to retrieval
coordinates: for logarithmic water it correlates temperature with log-water.

The coefficient must be finite and strictly between -1 and 1.  An existing
cross block for this pair is replaced; zero removes it.  The complete candidate
covariance is validated before assignment.  Failure leaves the input unchanged;
success discards cached inverses.  Other existing correlations are preserved.
)--",
      .author   = {"Richard Larsson"},
      .out      = {"oem"},
      .in       = {"oem", "jac_targets", "atm_field"},
      .gin      = {"target1", "target2", "correlation"},
      .gin_type = {AtmKeyValStruct{}.str, AtmKeyValStruct{}.str, "Numeric"},
      .python_generic_sorting = {AtmKeyValStruct{}.ord, AtmKeyValStruct{}.ord, {}},
      .gin_value              = {std::nullopt, std::nullopt, std::nullopt},
      .gin_desc               = {"First atmospheric target",
                                 "Second atmospheric target",
                                 "Constant correlation coefficient in retrieval coordinates"},
      .size_constraints       = false,
  };

  wsm_data["measurement_vec_errorFromModelState"] = {
      .desc =
          R"(Set the error and its Jacobian from the state of the model.
)",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_vec_error", "measurement_jac_error"},
      .in               = {"measurement_sensors", "model_state_targets", "jac_targets", "model_state_vec"},
      .size_constraints = false,
  };

  wsm_data["measurement_vecAddError"] = {
      .desc =
          R"(Add the measurement error to the measurement.  Conditionally, also to the Jacobian.
)",
      .author           = {"Richard Larsson"},
      .out              = {"measurement_vec", "measurement_jac"},
      .in               = {"measurement_vec", "measurement_jac", "measurement_vec_error", "measurement_jac_error"},
      .size_constraints = false,
  };

  wsm_data["oemMeasurementCovmatInit"] = {
      .desc   = "Clear the measurement covariance in oem, preserving all other data.\n",
      .author = {"Richard Larsson"},
      .out    = {"oem"},
      .in     = {"oem"},
  };
  wsm_data["oemMeasurementCovmatAdd"] = {
      .desc      = R"(Append a diagonal block to the measurement covariance in oem.

The block can be dense or sparse and may contain correlated measurements.
An optional inverse block is retained. If measurements have been initialized,
the accumulated covariance size must not exceed their count. Complete coverage
and covariance validity are checked before calculation. Use oemMeasurementCovmatInit
to replace an earlier block layout.
)",
      .author    = {"Richard Larsson"},
      .out       = {"oem"},
      .in        = {"oem"},
      .gin       = {"matrix", "inverse"},
      .gin_type  = {"BlockMatrix", "BlockMatrix"},
      .gin_value = {std::nullopt, BlockMatrix{}},
      .gin_desc  = {"Covariance block for the next contiguous measurements", "Optional inverse of this block"},
  };

  wsm_data["measurement_vec_error_covmatConstant"] = {
      .desc =
          R"(Sets a constant measurement vector error covariance matrix.

The size comes from the nonempty workspace *measurement_vec*. Use this
primitive helper before *oemInitFromData*, which consumes both variables.
For data already owned by *oem*, use *oemMeasurementCovmatConstant* instead.
)",
      .author    = {"Richard Larsson"},
      .out       = {"measurement_vec_error_covmat"},
      .in        = {"measurement_vec"},
      .gin       = {"value"},
      .gin_type  = {"Numeric"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"The value of the covariance matrix diagonal"},
  };

  wsm_data["oemMeasurementCovmatConstant"] = {
      .desc =
          R"(Sets a constant measurement vector error covariance matrix.

The size is taken from oem.measurement_vec, which must be nonempty.
Supply observations with *oemSetMeasurement* before calling this method.
)",
      .author    = {"Richard Larsson"},
      .out       = {"oem"},
      .in        = {"oem"},
      .gin       = {"value"},
      .gin_type  = {"Numeric"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"The value of the covariance matrix diagonal"},
  };

  wsm_data["atm_scat_speciesInit"] = {
      .desc   = R"(Initialize scattering species.
)",
      .author = {"Richard Larsson"},
      .out    = {"atm_scat_species"},
  };

  wsm_data["disort_settingsDownwellingObserver"] = {
      .desc =
          R"(Set the downwelling boundary condition using the observer agenda.
)",
      .author         = {"Richard Larsson"},
      .out            = {"disort_settings"},
      .in             = {"disort_settings",
                         "freq_grid",
                         "ray_path",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_spectral_field",
                         "surf_spectral_field",
                         "subsurf_spectral_field",
                         "spectral_rad_observer_agenda"},
      .gin            = {"pol"},
      .gin_type       = {"Stokvec"},
      .gin_value      = {Stokvec{1.0, 0.0, 0.0, 0.0}},
      .gin_desc       = {"The polarization state to select.  The dot-product of this and *spectral_rad* is used."},
      .pass_workspace = true,
  };
  {
    // VDISORT takes the full Stokes vector of the downwelling radiance, so it has no polarization selection
    auto vdisort = vdisort_method("disort_settingsDownwellingObserver");
    vdisort.gin.clear();
    vdisort.gin_type.clear();
    vdisort.gin_value.clear();
    vdisort.gin_desc.clear();
    wsm_data["vdisort_settingsDownwellingObserver"] = std::move(vdisort);
  }

  wsm_data["disort_settingsOpticalThicknessFromPath"] = {
      .desc      = R"(Get optical thickness from path.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings", "ray_path", "spectral_propmat_path"},
      .gin       = {"min_optical_depth"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{1e-11}},
      .gin_desc =
          {"The minimum increase in optical thickness per level.  The DISORT algorithm employed is numerically unstable if the change between levels is too small."},
  };
  wsm_data["vdisort_settingsOpticalThicknessFromPath"] = vdisort_method("disort_settingsOpticalThicknessFromPath");

  {
    auto& this_ = wsm_data["disort_settingsSubsurfaceScalarAbsorption"];
    this_       = wsm_data.at("disort_settingsOpticalThicknessFromPath");
    this_.desc  = "Get optical thickness from subsurface path.\n";
    this_.in[2] = "subsurf_profile";
  }

  {
    const auto& other                       = wsm_data.at("disort_settingsOpticalThicknessFromPath");
    wsm_data["disort_settings_agendaSetup"] = {
        .desc =
            R"--(Setup for Disort standard calculations.

This method allows setting up *disort_settings_agenda* by named options.
A description of the options is given below.
)--",
        .author    = {"Richard Larsson"},
        .out       = {"disort_settings_agenda"},
        .gin       = {"layer_emission_setting",
                      "scattering_setting",
                      "space_setting",
                      "sun_setting",
                      "surf_setting",
                      "surf_lambertian_value",
                      other.gin[0]},
        .gin_type  = {"String", "String", "String", "String", "String", "Vector", other.gin_type[0]},
        .gin_value = {String{"LinearInTau"},
                      String{"None"},
                      String{"CosmicMicrowaveBackgroundRadiation"},
                      String{"None"},
                      String{"Thermal"},
                      Vector{},
                      other.gin_value[0]},
        .gin_desc =
            {"Layer emission settings",
             "Scattering settings",
             "Space settings",
             "Sun settings",
             "Surface settings",
             "Surface lambertian value (must be the size of the frequency grid; used only when surface is set to a Lambertian variant)",
             other.gin_desc[0]},
    };
  }
  wsm_data["vdisort_settings_agendaSetup"] = vdisort_method("disort_settings_agendaSetup");

  wsm_data["vdisort_settingsSubsurfaceInit"] = {
      .desc   = R"--(Initialize *vdisort_settings* for the subsurface along *ray_path*.

VDISORT reflects only at its surface, so the subsurface is solved upside down.
*ray_path* starts at the interface to the space above and descends.  VDISORT's
top is its deepest point, and VDISORT's surface is the interface, which then
reflects back into the subsurface, while the sky enters through it as the
radiance beneath VDISORT's surface.  The altitude grid of the settings is the
depth below the interface, deepest first.

The radiances within the subsurface are those divided by the square of its
real refractive index.  A flat interface transmits these with one minus its
reflectance, and the sources within are the Planck radiances themselves.
)--",
      .author = {"Richard Larsson"},
      .out    = {"vdisort_settings"},
      .in =
          {"freq_grid", "ray_path", "quadrature_dimension", "legendre_polynomial_dimension", "fourier_mode_dimension"},
  };

  wsm_data["vdisort_settingsSubsurfaceOpticalThickness"] = {
      .desc      = R"--(Sets the optical thickness of the upside-down subsurface from its absorption.

The absorption coefficient is :math:`4\pi f \mathrm{Im}(n)/c`, with the complex
refractive index :math:`n = \sqrt{n'^2 (1 + i \tan\delta)}` of the
"refractive index" :math:`n'` and "loss tangent" :math:`\tan\delta` of
*subsurf_spectral_field* at the points of *ray_path*.  Each layer has the mean
of its two points times its thickness.

See *vdisort_settingsSubsurfaceInit* for the upside-down column.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"vdisort_settings"},
      .in        = {"vdisort_settings", "ray_path", "surf_field", "subsurf_spectral_field"},
      .gin       = {"min_optical_depth"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{1e-11}},
      .gin_desc =
          {"The minimum increase in optical thickness per level.  The DISORT algorithm employed is numerically unstable if the change between levels is too small."},
  };

  wsm_data["vdisort_settingsSubsurfaceScatteringSpecies"] = {
      .desc   = R"--(Adds the scattering of *subsurf_scat_species* to the upside-down subsurface.

The species are evaluated at the points of *subsurf_profile* and the spectral
points of *subsurf_spectral_field* along *ray_path*, as totally randomly
oriented particles.  Each layer adds the mean extinction of its two points
times its thickness to its optical thickness, and its single scattering albedo
is the extinction the species do not absorb over the whole optical thickness.
Its Legendre coefficients are the mean of the two points, normalized so that
F11 is 1 at degree 0.

Set the optical thickness of the absorption first, and the emission after.
See *vdisort_settingsSubsurfaceInit* for the upside-down column.
)--",
      .author = {"Richard Larsson"},
      .out    = {"vdisort_settings"},
      .in     = {"vdisort_settings",
                 "ray_path",
                 "subsurf_profile",
                 "surf_field",
                 "subsurf_spectral_field",
                 "subsurf_scat_species"},
  };

  wsm_data["vdisort_settingsSubsurfaceLayerThermalEmissionLinearInTau"] = {
      .desc   = R"--(Use a source function of the upside-down subsurface that changes linearly in optical thickness.

The source at each point is the Planck radiance at the temperature of
*subsurf_profile*.  Set the optical thickness first.

See *vdisort_settingsSubsurfaceInit* for the upside-down column.
)--",
      .author = {"Richard Larsson"},
      .out    = {"vdisort_settings"},
      .in     = {"vdisort_settings", "subsurf_profile", "freq_grid"},
  };

  wsm_data["vdisort_settingsSubsurfaceDeepEmissionByTemperature"] = {
      .desc =
          R"--(The radiation from below the deepest level of the subsurface is the Planck radiance at its temperature.

The deepest level is the top of the upside-down column, see
*vdisort_settingsSubsurfaceInit*.
)--",
      .author = {"Richard Larsson"},
      .out    = {"vdisort_settings"},
      .in     = {"vdisort_settings", "freq_grid", "subsurf_profile"},
  };

  wsm_data["vdisort_settingsSubsurfaceInterfaceFresnel"] = {
      .desc   = R"--(The interface reflects radiation back into the subsurface by Fresnel's equations.

The interface is the surface of the upside-down column, see
*vdisort_settingsSubsurfaceInit*.  Seen from within, the space above has the
index :math:`1/\mathrm{Re}(n)`, with :math:`n` the complex refractive index of
*subsurf_spectral_field* at the first point of *ray_path*, see
*vdisort_settingsSubsurfaceOpticalThickness*.  The absorption of the subsurface
is in its optical thickness, so the interface is that of the real index.

Set the sun first.
)--",
      .author = {"Richard Larsson"},
      .out    = {"vdisort_settings"},
      .in     = {"vdisort_settings", "ray_path", "surf_field", "subsurf_spectral_field"},
  };

  wsm_data["vdisort_settingsSubsurfaceIsotropicSky"] = {
      .desc      = R"--(Isotropic blackbody radiation of the sky enters the subsurface through the interface.

The sky is the radiance beneath the surface of the upside-down column, see
*vdisort_settingsSubsurfaceInit*, which VDISORT transmits with one minus the
reflectance of the interface.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"vdisort_settings"},
      .in        = {"vdisort_settings", "freq_grid"},
      .gin       = {"sky_temperature"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{Constant::cosmic_microwave_background_temperature}},
      .gin_desc  = {"The temperature of the sky [K]"},
  };

  wsm_data["subsurf_vdisort_settings_agendaSetup"] = {
      .desc      = R"--(Setup for VDISORT subsurface calculations.

This method allows setting up *subsurf_vdisort_settings_agenda* by named
options.  The optical thickness of the absorption is always that of
*vdisort_settingsSubsurfaceOpticalThickness*; every other step can be left out
with its "None" option.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"subsurf_vdisort_settings_agenda"},
      .gin       = {"scattering_setting",
                    "layer_emission_setting",
                    "deep_setting",
                    "interface_setting",
                    "sky_setting",
                    "sky_temperature",
                    "min_optical_depth"},
      .gin_type  = {"String", "String", "String", "String", "String", "Numeric", "Numeric"},
      .gin_value = {String{"None"},
                    String{"LinearInTau"},
                    String{"Thermal"},
                    String{"Fresnel"},
                    String{"Isotropic"},
                    Numeric{Constant::cosmic_microwave_background_temperature},
                    Numeric{1e-11}},
      .gin_desc =
          {"Scattering settings, see *settings_agenda_setup_scattering_type*",
           "Layer emission settings, see *settings_agenda_setup_layer_emission_type*",
           "Settings of the radiation from below the deepest level, see *subsurf_settings_agenda_setup_deep_type*",
           "Interface settings, see *subsurf_settings_agenda_setup_interface_type*",
           "Sky settings, see *subsurf_settings_agenda_setup_sky_type*",
           "The temperature of the isotropic sky [K]",
           "The minimum increase in optical thickness per level"},
  };

  wsm_data["spectral_radSubsurfaceVDisort"] = {
      .desc           = R"--(The radiance that leaves the subsurface along *ray_point*, by VDISORT.

The facet at *ray_point* has the normal of *surf_field*, so it is tilted by
the slopes of the elevation.  The outgoing ray has the zenith angle
:math:`\theta` from the facet normal, and within the subsurface the refracted
angle :math:`\theta'` with :math:`\sin\theta = \mathrm{Re}(n)\sin\theta'`, with
:math:`n` the complex refractive index at the interface (see
*vdisort_settingsSubsurfaceOpticalThickness*).

The radiance is the sum of two parts, each in the facet's basis (p, s) with
s across the plane of incidence:

1. The radiance within the subsurface that propagates towards the interface
   along the refracted direction, at :math:`\theta'` from the facet normal,
   transmitted with one minus the Fresnel reflectance of each polarization.
   It is VDISORT's along a path into the subsurface from *ray_point* through
   the depths of ``depth_profile``, set up by *subsurf_vdisort_settings_agenda*
   (see *vdisort_settingsSubsurfaceInit*).  The column is layered
   horizontally, so this is its radiance at the zenith angle of the refracted
   direction in the local east-north-up frame, in the polarization basis of
   that direction, rotated into the facet's basis.  On flat ground the two
   frames are the same.
2. The radiance of *spectral_rad_observer_agenda* along the specular direction
   of the facet, reflected by the Fresnel reflectance.  This is the sky, with
   the sun when it is in that direction.

The sum is rotated into the basis of the outgoing ray.

The derivatives are those of the reflected radiance by the targets of
*spectral_rad_observer_agenda*.  It does not support analytical derivatives
by surface, subsurface and spectral subsurface targets.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"spectral_rad", "spectral_rad_jac"},
      .in             = {"freq_grid",
                         "atm_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_spectral_field",
                         "surf_spectral_field",
                         "subsurf_spectral_field",
                         "jac_targets",
                         "ray_point",
                         "quadrature_dimension",
                         "fourier_mode_dimension",
                         "legendre_polynomial_dimension",
                         "spectral_rad_observer_agenda",
                         "subsurf_vdisort_settings_agenda"},
      .gin            = {"depth_profile"},
      .gin_type       = {"DescendingGrid"},
      .gin_value      = {std::nullopt},
      .gin_desc       = {"The depths of the path into the subsurface, relative to *ray_point* [m]"},
      .pass_workspace = true,
  };

  wsm_data["subsurf_spectral_rad_fieldVDisort"] = {
      .desc =
          R"--(The spectral radiance within the subsurface just below its interface, by VDISORT, on a horizontal grid.

At each node of *lat_grid* and *lon_grid*, a column of the subsurface below
the elevation of *surf_field* there, through the depths of ``depth_profile``,
is set up by *subsurf_vdisort_settings_agenda*, as for
*spectral_radSubsurfaceVDisort*.  VDISORT gives the radiance within that
propagates towards the interface along each direction of *zen_grid* and
``azi_grid``, as the line of sight of a *ray_point*, so the zenith angles
must be below 90 degrees.  Its altitude grid is the depth 0 of the interface.
*spectral_radSubsurfaceFromField* interpolates it for each ray that meets the
surface.

*subsurf_spectral_rad_field_jac* holds its derivatives by every element of
the model state.  Those by the elements of the subsurface and spectral
subsurface targets of *jac_targets* are by perturbing each element by the
``d`` of its target and solving again the columns that use it; those by all
other elements are zero.  None of these targets may be manual, as the
perturbations of *measurement_jacPerturbationFromSensor* would not reach the
kept radiance.  The derivatives are with respect to the fields; the
transformations of the targets apply to them as to any other.

The subsurface fields are those of the inputs.  The field must be computed
again when they change, e.g., in *inversion_iterate_agenda* after
*UpdateModelStates*.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"subsurf_spectral_rad_field", "subsurf_spectral_rad_field_jac"},
      .in             = {"freq_grid",
                         "jac_targets",
                         "surf_field",
                         "subsurf_field",
                         "subsurf_spectral_field",
                         "lat_grid",
                         "lon_grid",
                         "zen_grid",
                         "quadrature_dimension",
                         "fourier_mode_dimension",
                         "legendre_polynomial_dimension",
                         "subsurf_vdisort_settings_agenda"},
      .gin            = {"azi_grid", "depth_profile"},
      .gin_type       = {"AziGrid", "DescendingGrid"},
      .gin_value      = {AziGrid{{0.0}}, std::nullopt},
      .gin_desc       = {"The azimuths of the directions of the radiance within [deg]",
                         "The depths of each column, relative to the surface [m]"},
      .pass_workspace = true,
  };

  wsm_data["spectral_radSubsurfaceFromField"] = {
      .desc   = R"--(The radiance that leaves the subsurface along *ray_point*, from *subsurf_spectral_rad_field*.

As *spectral_radSubsurfaceVDisort*, but the radiance within the subsurface
that refracts into the ray is interpolated from *subsurf_spectral_rad_field*,
linearly in latitude, longitude, zenith and azimuth (cyclically), instead of
solved for the ray.  The direction within is that of the ray refracted at the
facet, in the local east-north-up frame of the column.  It throws outside the
grids of the field, which must have the frequencies of *freq_grid* and the
single depth 0, except in longitude where its grid goes around the planet, its
gap across +-180 degrees no wider than its widest step: such a grid is cyclic.

The derivatives are those of the reflected radiance by the targets of
*spectral_rad_observer_agenda*, those of the radiance within from
*subsurf_spectral_rad_field_jac*, which must hold at least as many as
*jac_targets* has elements, and those of the refraction and the Fresnel
coefficients by the ``"refractive index"`` and ``"loss tangent"`` at the
interface, by perturbing them by the ``d`` of their targets.
)--",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad", "spectral_rad_jac"},
      .in     = {"freq_grid",
                 "atm_field",
                 "surf_field",
                 "subsurf_field",
                 "atm_spectral_field",
                 "surf_spectral_field",
                 "subsurf_spectral_field",
                 "jac_targets",
                 "ray_point",
                 "spectral_rad_observer_agenda",
                 "subsurf_spectral_rad_field",
                 "subsurf_spectral_rad_field_jac"},
      .pass_workspace = true,
  };

  {
    const auto& other                                 = wsm_data.at("disort_settingsSubsurfaceScalarAbsorption");
    wsm_data["disort_settings_agendaSubsurfaceSetup"] = {
        .desc =
            R"--(Setup for Disort subsurface calculations.

This method allows setting up *disort_settings_agenda* by named options.
A description of the options is given below.
)--",
        .author    = {"Richard Larsson"},
        .out       = {"disort_settings_agenda"},
        .gin       = {"sun_setting", other.gin[0]},
        .gin_type  = {"String", other.gin_type[0]},
        .gin_value = {String{"None"}, other.gin_value[0]},
        .gin_desc  = {"Sun settings", other.gin_desc[0]},
    };
  }

  wsm_data["disort_settingsLegendreCoefficientsFromPath"] = {
      .desc   = R"(Sets the legendre coefficients from the path-variable.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "spectral_phamat_spectral_path"},
  };
  wsm_data["vdisort_settingsLegendreCoefficientsFromPath"] =
      vdisort_method("disort_settingsLegendreCoefficientsFromPath");

  wsm_data["disort_settingsSingleScatteringAlbedoFromPath"] = {
      .desc   = R"(Sets the single scattering albedo from the path-variable.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "spectral_propmat_path", "spectral_propmat_scat_path", "spectral_absvec_scat_path"},
  };
  wsm_data["vdisort_settingsSingleScatteringAlbedoFromPath"] =
      vdisort_method("disort_settingsSingleScatteringAlbedoFromPath");

  wsm_data["disort_settingsNoSun"] = {
      .desc   = R"(Turns off solar radiation in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoSun"] = vdisort_method("disort_settingsNoSun");

  wsm_data["disort_settingsSetSun"] = {
      .desc =
          R"--(Uses Set the FOV to the sun input for Disort calculations.
)--",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "freq_grid", "surf_field", "sun", "ray_point"},
  };
  wsm_data["vdisort_settingsSetSun"] = vdisort_method("disort_settingsSetSun");

  wsm_data["disort_settingsNoLayerThermalEmission"] = {
      .desc   = R"(Turns off source radiation in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoLayerThermalEmission"] = vdisort_method("disort_settingsNoLayerThermalEmission");

  wsm_data["disort_settingsLayerThermalEmissionLinearInTau"] = {
      .desc =
          R"(Use a source function that changes linearly in optical thickness.

Note that you must have set the optical thickness before calling this.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "atm_path", "freq_grid"},
  };
  wsm_data["vdisort_settingsLayerThermalEmissionLinearInTau"] =
      vdisort_method("disort_settingsLayerThermalEmissionLinearInTau");

  wsm_data["disort_settingsSubsurfaceLayerThermalEmissionLinearInTau"] = {
      .desc =
          R"(Use a source function that changes linearly in optical thickness.

Note that you must have set the optical thickness before calling this.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "subsurf_profile", "freq_grid"},
  };

  wsm_data["disort_settingsLayerNonThermalEmissionLinearInTau"] = {
      .desc =
          R"(Same as *disort_settingsLayerThermalEmissionLinearInTau* but considers non-LTE

This is WIP and should not be used.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "atm_path", "spectral_propmat_path", "freq_grid"},
  };
  wsm_data["vdisort_settingsLayerNonThermalEmissionLinearInTau"] =
      vdisort_method("disort_settingsLayerNonThermalEmissionLinearInTau");

  wsm_data["disort_settingsNoSpaceEmission"] = {
      .desc =
          R"(Turns off boundary condition from space for Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoSpaceEmission"] = vdisort_method("disort_settingsNoSpaceEmission");

  wsm_data["disort_settingsCosmicMicrowaveBackgroundRadiation"] = {
      .desc =
          R"(Space radiation into Disort is isotropic cosmic background radiation.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "freq_grid"},
  };
  wsm_data["vdisort_settingsCosmicMicrowaveBackgroundRadiation"] =
      vdisort_method("disort_settingsCosmicMicrowaveBackgroundRadiation");

  wsm_data["disort_settingsSubsurfaceEmissionByTemperature"] = {
      .desc =
          R"(Subsurface boundary emission into Disort is based on temperature.

Sets both upper and lower bounds.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "freq_grid", "subsurf_profile"},
  };

  wsm_data["disort_settingsNoSurfaceEmission"] = {
      .desc   = R"(Turns off surface boundary condition for Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoSurfaceEmission"] = vdisort_method("disort_settingsNoSurfaceEmission");

  wsm_data["disort_settingsSurfaceEmissionByTemperature"] = {
      .desc =
          R"(Sets the upward boundary to the Planck radiance of the surface temperature.

The upward boundary is the radiance beneath the surface.  The solver transmits
it through the surface with one minus the surface reflection, which for the
Planck radiance is Kirchhoff's emission: :math:`(1-A)B` for a Lambertian
surface of albedo :math:`A`, and the polarized Fresnel emission for a flat
surface in VDISORT.  The surface reflection may be set before or after this.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "freq_grid", "ray_point", "surf_field"},
  };
  wsm_data["vdisort_settingsSurfaceEmissionByTemperature"] =
      vdisort_method("disort_settingsSurfaceEmissionByTemperature");

  wsm_data["disort_settingsNoLegendre"] = {
      .desc   = R"(Turns off Legendre coefficients in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoLegendre"] = vdisort_method("disort_settingsNoLegendre");

  wsm_data["disort_settingsNoFractionalScattering"] = {
      .desc   = R"(Turns off fractional scattering in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };

  wsm_data["disort_settingsDeltaMPlus"] = {
      .desc   = R"(Computes spectral delta-M-plus scaling from the phase moments.

For every frequency and layer, this derives the removed forward-scattering
fraction and normalized Gaussian-peak moments.  The stored phase coefficients
must include moments through degree
``disort_settings.legendre_polynomial_dimension + 1``.  Use
*legendre_degreeFromDisortSettingsDeltaMPlus* when producing scattering input.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };

  wsm_data["disort_settingsNoSingleScatteringAlbedo"] = {
      .desc   = R"(Turns off single albedo scattering in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoSingleScatteringAlbedo"] = vdisort_method("disort_settingsNoSingleScatteringAlbedo");

  wsm_data["disort_settingsSubsurfaceScalarSingleScatteringAlbedo"] = {
      .desc   = R"(Turns off single albedo scattering in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings", "subsurf_profile"},
  };

  wsm_data["disort_settingsNoSurfaceScattering"] = {
      .desc   = R"(Turns off BDRF in Disort calculations.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in     = {"disort_settings"},
  };
  wsm_data["vdisort_settingsNoSurfaceScattering"] = vdisort_method("disort_settingsNoSurfaceScattering");

  wsm_data["disort_settingsSurfaceLambertian"] = {
      .desc      = R"(Sets the surface to Lambertian.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"value"},
      .gin_type  = {"Numeric,Vector"},
      .gin_value = {std::nullopt},
      .gin_desc  = {"The value of the BDRF in all directions (Numeric for constant, Vector for spectral)"},
  };
  wsm_data["vdisort_settingsSurfaceLambertian"] = vdisort_method("disort_settingsSurfaceLambertian");

  wsm_data["disort_settingsSurfaceHapke"] = {
      .desc     = R"(Sets a Hapke surface BRDF and computes its DISORT cosine Fourier modes.

The raw physical BRDF is converted to the Fourier convention used by
*DisortSettings*.  All parameters are frequency independent.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author   = {"Richard Larsson"},
      .out      = {"disort_settings"},
      .in       = {"disort_settings"},
      .gin      = {"opposition_amplitude", "opposition_width", "single_scattering_albedo", "azimuth_quadrature_points"},
      .gin_type = {"Numeric", "Numeric", "Numeric", "Index"},
      .gin_value = {Numeric{1.0}, Numeric{0.06}, Numeric{0.6}, Index{100}},
      .gin_desc  = {"Opposition-effect amplitude",
                    "Opposition-effect angular width parameter",
                    "Surface-particle single-scattering albedo",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceHapke"] = vdisort_method("disort_settingsSurfaceHapke");

  wsm_data["disort_settingsSurfaceHapkeSpectral"] = {
      .desc     = R"(Sets a spectrally varying Hapke surface BRDF.

Each parameter vector must have one value per frequency in *DisortSettings*.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author   = {"Richard Larsson"},
      .out      = {"disort_settings"},
      .in       = {"disort_settings"},
      .gin      = {"opposition_amplitude", "opposition_width", "single_scattering_albedo", "azimuth_quadrature_points"},
      .gin_type = {"Vector", "Vector", "Vector", "Index"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, Index{100}},
      .gin_desc  = {"Spectral opposition-effect amplitude",
                    "Spectral opposition-effect angular width parameter",
                    "Spectral surface-particle single-scattering albedo",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceHapkeSpectral"] = vdisort_method("disort_settingsSurfaceHapkeSpectral");

  wsm_data["disort_settingsSurfaceCoxMunk"] = {
      .desc      = R"(Sets a Cox-Munk ocean surface BRDF and computes its DISORT cosine Fourier modes.

All parameters are frequency independent.  Set ``shadowing`` to 0 or 1.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"wind_speed", "refractive_index", "shadowing", "azimuth_quadrature_points"},
      .gin_type  = {"Numeric", "Numeric", "Index", "Index"},
      .gin_value = {Numeric{12.0}, Numeric{1.34}, Index{0}, Index{100}},
      .gin_desc  = {"Wind speed in m/s",
                    "Relative refractive index",
                    "Whether to apply Cox-Munk facet shadowing (0 or 1)",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceCoxMunk"] = vdisort_method("disort_settingsSurfaceCoxMunk");

  wsm_data["disort_settingsSurfaceCoxMunkSpectral"] = {
      .desc      = R"(Sets a Cox-Munk ocean BRDF with a spectrally varying refractive index.

The refractive-index vector must have one value per frequency.  Wind speed and
shadowing are frequency independent.  Set ``shadowing`` to 0 or 1.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"wind_speed", "refractive_index", "shadowing", "azimuth_quadrature_points"},
      .gin_type  = {"Numeric", "Vector", "Index", "Index"},
      .gin_value = {Numeric{12.0}, std::nullopt, Index{0}, Index{100}},
      .gin_desc  = {"Wind speed in m/s",
                    "Spectral relative refractive index",
                    "Whether to apply Cox-Munk facet shadowing (0 or 1)",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceCoxMunkSpectral"] = vdisort_method("disort_settingsSurfaceCoxMunkSpectral");

  wsm_data["disort_settingsSurfaceRPV"] = {
      .desc      = R"(Sets an RPV surface BRDF and computes its DISORT cosine Fourier modes.

All parameters are frequency independent.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"rho0", "kappa", "asymmetry", "hotspot", "azimuth_quadrature_points"},
      .gin_type  = {"Numeric", "Numeric", "Numeric", "Numeric", "Index"},
      .gin_value = {Numeric{0.027}, Numeric{0.647}, Numeric{-0.169}, Numeric{0.1}, Index{100}},
      .gin_desc  = {"RPV amplitude",
                    "RPV Minnaert exponent",
                    "Henyey-Greenstein asymmetry parameter",
                    "Hot-spot strength",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceRPV"] = vdisort_method("disort_settingsSurfaceRPV");

  wsm_data["disort_settingsSurfaceRPVSpectral"] = {
      .desc      = R"(Sets a spectrally varying RPV surface BRDF.

Each parameter vector must have one value per frequency in *DisortSettings*.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"rho0", "kappa", "asymmetry", "hotspot", "azimuth_quadrature_points"},
      .gin_type  = {"Vector", "Vector", "Vector", "Vector", "Index"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, std::nullopt, Index{100}},
      .gin_desc  = {"Spectral RPV amplitude",
                    "Spectral RPV Minnaert exponent",
                    "Spectral Henyey-Greenstein asymmetry parameter",
                    "Spectral hot-spot strength",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceRPVSpectral"] = vdisort_method("disort_settingsSurfaceRPVSpectral");

  wsm_data["disort_settingsSurfaceRossLi"] = {
      .desc      = R"(Sets a Ross-Li surface BRDF and computes its DISORT cosine Fourier modes.

All kernel weights and the hot-spot angle are frequency independent.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"isotropic", "volumetric", "geometric", "hotspot_angle", "azimuth_quadrature_points"},
      .gin_type  = {"Numeric", "Numeric", "Numeric", "Numeric", "Index"},
      .gin_value = {Numeric{0.091}, Numeric{0.02}, Numeric{0.01}, Numeric{1.5}, Index{100}},
      .gin_desc  = {"Isotropic kernel weight",
                    "Ross-Thick volumetric kernel weight",
                    "Li-Sparse geometric kernel weight",
                    "Hot-spot angular width in degrees",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceRossLi"] = vdisort_method("disort_settingsSurfaceRossLi");

  wsm_data["disort_settingsSurfaceRossLiSpectral"] = {
      .desc      = R"(Sets a Ross-Li surface BRDF with spectrally varying kernel weights.

Each kernel-weight vector must have one value per frequency.  The hot-spot
angle is frequency independent.

The surface reflects the sun's beam at the sun's zenith angle, so set the sun first.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_settings"},
      .in        = {"disort_settings"},
      .gin       = {"isotropic", "volumetric", "geometric", "hotspot_angle", "azimuth_quadrature_points"},
      .gin_type  = {"Vector", "Vector", "Vector", "Numeric", "Index"},
      .gin_value = {std::nullopt, std::nullopt, std::nullopt, Numeric{1.5}, Index{100}},
      .gin_desc  = {"Spectral isotropic kernel weight",
                    "Spectral Ross-Thick volumetric kernel weight",
                    "Spectral Li-Sparse geometric kernel weight",
                    "Hot-spot angular width in degrees",
                    "Number of azimuth quadrature points used for each Fourier coefficient"},
  };
  wsm_data["vdisort_settingsSurfaceRossLiSpectral"] = vdisort_method("disort_settingsSurfaceRossLiSpectral");

  wsm_data["vdisort_settingsSurfaceFresnel"] = {
      .desc      = R"(Sets the surface to an ideal flat Fresnel surface.

The surface reflects specularly with the Fresnel reflection matrix of a medium of
the given complex refractive index under a medium of index 1.  It has no
counterpart in Disort.  A direct beam cannot be reflected by it (its mirror
image is an upward beam), so it is refused with *vdisort_settingsSetSun*.
)",
      .author    = {"Richard Larsson"},
      .out       = {"vdisort_settings"},
      .in        = {"vdisort_settings"},
      .gin       = {"refractive_index_real", "refractive_index_imag"},
      .gin_type  = {"Numeric", "Numeric"},
      .gin_value = {std::nullopt, Numeric{0.0}},
      .gin_desc  = {"Real part of the refractive index of the surface",
                    "Imaginary part of the refractive index of the surface"},
  };

  wsm_data["vdisort_settingsSurfaceFresnelSpectral"] = {
      .desc      = R"(Sets the surface to an ideal flat Fresnel surface with a spectral refractive index.

As *vdisort_settingsSurfaceFresnel*, with one refractive index per frequency.
)",
      .author    = {"Richard Larsson"},
      .out       = {"vdisort_settings"},
      .in        = {"vdisort_settings"},
      .gin       = {"refractive_index_real", "refractive_index_imag"},
      .gin_type  = {"Vector", "Vector"},
      .gin_value = {std::nullopt, std::nullopt},
      .gin_desc  = {"Real part of the refractive index of the surface, one per frequency",
                    "Imaginary part of the refractive index of the surface, one per frequency"},
  };

  wsm_data["disort_settingsInit"] = {
      .desc   = R"(Perform Disort calculations for spectral flux.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_settings"},
      .in =
          {"freq_grid", "ray_path", "quadrature_dimension", "legendre_polynomial_dimension", "fourier_mode_dimension"},
  };
  wsm_data["vdisort_settingsInit"] = vdisort_method("disort_settingsInit");

  wsm_data["disort_spectral_rad_fieldApplyUnit"] = {
      .desc   = R"(Convert units of the Disort spectral radiance field.
)",
      .author = {"Richard Larsson"},
      .out    = {"disort_spectral_rad_field"},
      .in     = {"disort_spectral_rad_field", "ray_point", "spectral_rad_transform_operator"},
  };
  wsm_data["vdisort_spectral_rad_fieldApplyUnit"] = vdisort_method("disort_spectral_rad_fieldApplyUnit");

  wsm_data["disort_spectral_rad_fieldCalc"] = {
      .desc      = R"(Perform Disort calculations for spectral radiance.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_spectral_rad_field", "quadrature"},
      .in        = {"disort_settings"},
      .gin       = {"azi_grid"},
      .gin_type  = {"AziGrid"},
      .gin_value = {AziGrid{{0.0}}},
      .gin_desc  = {"The azimuthal angles"},
  };
  wsm_data["vdisort_spectral_rad_fieldCalc"] = vdisort_method("disort_spectral_rad_fieldCalc");

  wsm_data["disort_spectral_rad_fieldCoupledCalc"] = {
      .desc      = R"(Perform Disort calculations for spectral radiance.

This effectively executed *disort_spectral_rad_fieldCalc* for both atmospheric
and subsurface calculations based on their settings.  It then couples the two
fields by setting the lower boundary of the atmospheric field to the upper boundary
of the subsurface field, and vice versa (in a relaxed linear interpolation way).
The coupling is iterated until the change in the coupled boundary is below some
relative tolerance or a maximum number of iterations is reached.
)",
      .author    = {"Richard Larsson"},
      .out       = {"disort_spectral_rad_field", "quadrature"},
      .in        = {"atm_disort_settings", "subsurf_disort_settings"},
      .gin       = {"azi_grid", "tolerance", "max_iterations", "relaxation"},
      .gin_type  = {"AziGrid", "Numeric", "Index", "Numeric"},
      .gin_value = {AziGrid{{0.0}}, Numeric{1e-4}, Index{20}, Numeric{0.5}},
      .gin_desc  = {"The azimuthal angles",
                    "Maximum relative change to be considered in the coupling",
                    "Maximum iterations in the coupling",
                    "The rate of approach to the coupled boundary"},
  };

#ifdef ENABLE_CDISORT
  wsm_data["disort_spectral_rad_fieldCalcCdisort"] = {
      .desc      = R"(Perform CDisort calculations for spectral radiance.

CDisort is only included for testing and comparisons with our own disort implementation.
)",
      .author    = {"Oliver Lemke"},
      .out       = {"disort_spectral_rad_field", "quadrature"},
      .in        = {"disort_settings", "atm_path", "freq_grid_path", "ray_path", "surf_field"},
      .gin       = {"azi_grid"},
      .gin_type  = {"AziGrid"},
      .gin_value = {AziGrid{{0.0}}},
      .gin_desc  = {"The azimuthal angles"},
  };
#endif

  wsm_data["spectral_flux_components_profileDisortCalc"] = {
      .desc   = R"(Perform Disort calculations for spectral flux.
)",
      .author = {"Richard Larsson"},
      .out    = {"spectral_flux_components_profile"},
      .in     = {"disort_settings"},
  };
  wsm_data["spectral_flux_components_profileVDisortCalc"] =
      vdisort_method("spectral_flux_components_profileDisortCalc");

  wsm_data["spectral_flux_components_profileDisortCoupledCalc"] = {
      .desc      = R"(Perform Disort calculations for spectral flux.

This effectively executed *spectral_flux_components_profileDisortCalc* for both atmospheric
and subsurface calculations based on their settings.  It then couples the two
fields by setting the lower boundary of the atmospheric field to the upper boundary
of the subsurface field, and vice versa (in a relaxed linear interpolation way).
The coupling is iterated until the change in the coupled boundary is below some
relative tolerance or a maximum number of iterations is reached.
)",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_flux_components_profile"},
      .in        = {"atm_disort_settings", "subsurf_disort_settings"},
      .gin       = {"tolerance", "max_iterations", "relaxation"},
      .gin_type  = {"Numeric", "Index", "Numeric"},
      .gin_value = {Numeric{1e-4}, Index{20}, Numeric{0.5}},
      .gin_desc  = {"Maximum relative change to be considered in the coupling",
                    "Maximum iterations in the coupling",
                    "The rate of approach to the coupled boundary"},
  };

  wsm_data["spectral_radFromDisort"] = {
      .desc =
          R"(Extract spectral radiance from the Disort field at the ray path point.
)",
      .author = {"Richard Larsson"},
      .out    = {"spectral_rad"},
      .in     = {"disort_spectral_rad_field", "ray_point"},
  };
  wsm_data["spectral_radFromVDisort"] = vdisort_method("spectral_radFromDisort");

  wsm_data["oemInit"] = {
      .desc   = R"(Start an empty OEM setup and reset *jac_targets*.

Initializes *oem*, including its owned pending covariance blocks. Call before
adding retrieval targets with oemAdd methods. Use *oemInitFromData* instead when
supplying an already constructed numerical problem without resetting targets.
)",
      .author = {"Richard Larsson"},
      .out    = {"jac_targets", "oem"},
  };

  wsm_data["oemFinalizeDiagonal"] = {
      .desc             = R"(Finalize the retrieval setup.

Calls *jac_targetsFinalize* to determine target sizes and state-vector offsets,
then adds the per-target covariance blocks collected in oem.covmat_diagonal_blocks by the oemAdd methods.
"Diagonal" refers to their positions on the block diagonal; the matrices inside
those blocks may be correlated. Add cross-target correlations afterwards with
*oemStateCovmatCorrelateConstant*. Finally calls *oemCheck*: observations, prior and
measurement-error covariance must already be set in oem. Success marks oem
checked; validation failure leaves it unchecked and reports the missing or
invalid data. This method does not select an oemCalc method.

If target offsets are needed to calculate the prior or a forward model before
this step, call *jac_targetsFinalize* first. This only finalizes the mapping;
*oemFinalizeDiagonal* completes and checks the numerical retrieval setup.
)",
      .author           = {"Richard Larsson"},
      .out              = {"oem", "jac_targets"},
      .in               = {"oem",
                           "jac_targets",
                           "atm_field",
                           "atm_spectral_field",
                           "surf_field",
                           "surf_spectral_field",
                           "subsurf_field",
                           "subsurf_spectral_field",
                           "abs_bands",
                           "measurement_sensors"},
      .size_constraints = false,
  };

  wsm_data["abs_bandsSetNonLTE"] = {
      .desc =
          R"--(Set all bands to use non-LTE calculations.
)--",
      .author = {"Richard Larsson"},
      .out    = {"abs_bands"},
      .in     = {"abs_bands"},
  };

  wsm_data["atm_fieldInitializeNonLTE"] = {
      .desc =
          R"--(Initialize the non-LTE atmospheric field from the LTE temperature field.

Note that the bands have to be 1-line long to work.

This is because of how non-LTE is implemented in ARTS.
)--",
      .author    = {"Richard Larsson"},
      .out       = {"atm_field"},
      .in        = {"atm_field", "abs_bands"},
      .gin       = {"normalization"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{0.0}},
      .gin_desc =
          {"Normalization factor for the non-LTE field - all species of same isotopologue will be summed to this value (non-positive means no normalization)"},
  };

  wsm_data["ray_path_observersFieldProfilePseudo2D"] = {
      .desc =
          R"(Get a list of observer positions and line of sights to represent observing all angles of a profile.

Three observer types are added:

- Downward looking.  At the top-of-atmosphere, cover [zen+e, 180] degrees zenith.
- Limb looking.  At top of the atmosphere, cover [90, zen-e] degrees zenith.
- Upward looking.  At the surface, cover [0, 90] degrees zenith.

Here zen is the surface tangent zenith angle from the top of the atmosphere. e indicates
the smallest possible numerical offset from that angle in the signed direction.

.. note::

    Each position has their zenith angle coverage linearly separated in degrees.
    To avoid the top-of-atmosphere limb singularity and bottom of atmosphere limb
    overlap, the limb zentih angle grid is divided into `nlimb+1` segments.
    The 90 degree angle is then discarded.

.. seealso::

    :func:`pyarts3.plots.ArrayOfPropagationPathPoint.plot` for a visualization of the geometry.
)",
      .author         = {"Richard Larsson"},
      .out            = {"ray_path_observers"},
      .in             = {"atm_field", "surf_field", "ray_path_observer_agenda", "lat", "lon"},
      .gin            = {"azi", "nup", "nlimb", "ndown"},
      .gin_type       = {"Numeric", "Index", "Index", "Index"},
      .gin_value      = {Numeric{0.0}, std::nullopt, std::nullopt, std::nullopt},
      .gin_desc       = {"Azimuth angle for the observer",
                         "Number of upward looking observers (min 2)",
                         "Number of limb looking observers (min 2)",
                         "Number of downward looking observers (min 2)"},
      .pass_workspace = true,
  };

  wsm_data["ray_path_observersFromSensor"] = {
      .desc =
          R"(Extract position and line of sights for a sensor.

This is a simple wrapper method useful in conjunction with *ray_path_fieldFromObserverAgenda*
to get the sensor geometry.  The 

The output ``ray_path_observers_weights`` contains the weights for the ray path observers.
It will have the dimension of *ray_path_observers* and sum to 1.  The values will be the summed weights
of the sensor element at ``idx`` at the chosen ``pol`` polarization.
)",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path_observers"},
      .gout      = {"ray_path_observers_weights"},
      .gout_type = {"Vector"},
      .gout_desc = {"The weights for the ray path field"},
      .in        = {"measurement_sensors"},
      .gin       = {"idx", "pol"},
      .gin_type  = {"Index", "Stokvec"},
      .gin_value = {Index{0}, Stokvec{1.0, 0.0, 0.0, 0.0}},
      .gin_desc  = {"The index of the sensor element to extract", "The polarization to extract"},
  };

  wsm_data["ray_path_observersFluxProfile"] = {
      .desc =
          R"(Add :math:`n` observers per altitude point.

The number :math:`n` must be uneven and larger than 2.
)",
      .author    = {"Richard Larsson"},
      .out       = {"ray_path_observers"},
      .in        = {"atm_field"},
      .gin       = {"azi", "n", "atm_key"},
      .gin_type  = {"Numeric", "Index", "AtmKey"},
      .gin_value = {Numeric{0.0}, std::nullopt, AtmKey::t},
      .gin_desc  = {"Azimuth angle for the observer",
                    "Number of limb looking observers (min 2).  :math:`n` above.",
                    "The altitude profile key in the atmosphere"},
  };

  wsm_data["ray_path_fieldFluxProfile"] = {
      .desc =
          R"(Adds observers that covers all zenith angles for each altitude point.

By default, up-looking from surface, downlooking from top of atmosphere and limb looking
just hitting the surface and just missing the surface are added.

In addition to these, all up-looking ppoints will have additional observers for max ``dzen``
resolution and all downlooking points will have additional observers for max ``dzen``
resolution.

Additional work is requires if proper coverage of the limb is required
)",
      .author         = {"Richard Larsson"},
      .out            = {"ray_path_field"},
      .in             = {"atm_field", "ray_path_observer_agenda"},
      .gin            = {"azi", "dzen", "atm_key"},
      .gin_type       = {"Numeric", "Numeric", "AtmKey"},
      .gin_value      = {Numeric{0.0}, Numeric{180.0}, AtmKey::t},
      .gin_desc       = {"Azimuth angle for the observer",
                         "The minimum step coverage in zenith angles",
                         "The altitude profile key in the atmosphere"},
      .pass_workspace = true,
  };

  wsm_data["ray_path_fieldFromObserverAgenda"] = {
      .desc =
          R"(Create a ray path field from a set of observers.
)",
      .author         = {"Richard Larsson"},
      .out            = {"ray_path_field"},
      .in             = {"ray_path_observers", "ray_path_observer_agenda"},
      .pass_workspace = true,
  };

  wsm_data["subsurf_profileFromPath"] = {
      .desc =
          R"(Extract a subsurface profile from a ray path.

The ray path is at altitudes, while *subsurf_field* is a function of the
altitude relative to the local surface, the surface elevation of
*surf_field*.  The profile at a ray path point is therefore the subsurface
field at the altitude of the point minus the surface elevation there.
)",
      .author = {"Richard Larsson"},
      .out    = {"subsurf_profile"},
      .in     = {"subsurf_field", "surf_field", "ray_path"},
  };

  wsm_data["Profile2Path"] = {
      .desc =
          R"(Turns profile data into path data.

A point of *ray_path* at an altitude of *alt_grid* takes the atmospheric
point of that altitude from *atm_profile*, but with the wind and rotation of
*atm_field* at its own position.  Its frequency grid is *freq_grid*
shifted by that wind and rotation, see *freq_gridWindShift*.  The propagation matrices,
the non-LTE source vectors and their derivatives of that altitude are
interpolated linearly from *freq_grid_profile* to the shifted frequencies.
The frequency derivatives of the wind targets are then turned into wind
derivatives by *spectral_propmatWindFix*.

The input ``f_extrapolfac`` limits the extrapolation beyond *freq_grid_profile*.
If *freq_grid_profile* is :math:`[f_0, f_1, \cdots, f_{n-1}, f_n]`, then
this method throws an error if a shifted frequency :math:`f` is

.. math::

    f < f_0 - \Delta f_e \left(f_1 - f_0\right)

or

.. math::

    f > f_n + \Delta f_e \left(f_n - f_{n-1}\right)

where :math:`\Delta f_e` is ``f_extrapolfac``.  Set it to an infinite value to
extrapolate linearly to any frequency.

Only valid when local spectral properties are identical in all directions,
and when the atmosphere, except for its wind and rotation, is the same at
all latitudes and longitudes.  Polarization is not possible with this method.

A point inside *alt_grid* but between its altitudes, such as the tangent
point of a limb path, is not in the profile.  Its atmospheric point and
frequency grid are those of *atm_pathFromPath* and *freq_grid_pathFromPath*.
Its propagation matrices, non-LTE source vectors and their derivatives are
those of the two altitudes of *alt_grid* around it, each interpolated to its
frequencies as above, and then interpolated linearly in altitude.  The error
of this falls with the spacing of *alt_grid*, which can be finer than the grid
of *atm_field* as long as it contains the altitudes of the other points of
the path.

The profile does not cover a point outside *alt_grid*, so its propagation
matrices, non-LTE source vectors and their derivatives are zero.  Its
atmospheric point and frequency grid are those of *atm_pathFromPath* and
*freq_grid_pathFromPath*.  The same holds for a path of fewer than two points,
which has no layer to propagate through.  Its point needs no altitude of
*alt_grid*, so a ray that misses the atmosphere needs none either.

.. note::
    The transmission of a layer depends on the propagation matrices at both
    of its ends, so a layer from a point outside *alt_grid* to a point inside
    it still absorbs.  *ray_pathRemoveOutsideAltitudeGrid* removes the points
    outside *alt_grid* from *ray_path*.
)",
      .author    = {"Richard Larsson"},
      .out       = {"spectral_propmat_path", "atm_path", "freq_grid_path", "freq_wind_shift_jac_path"},
      .in        = {"freq_grid",
                    "freq_grid_profile",
                    "alt_grid",
                    "ray_path",
                    "atm_field",
                    "jac_targets",
                    "atm_profile",
                    "spectral_propmat_profile"},
      .gin       = {"f_extrapolfac"},
      .gin_type  = {"Numeric"},
      .gin_value = {Numeric{0.5}},
      .gin_desc =
          {R"--(Frequency extrapolation factor (relative to grid spacing). :math:`\Delta f_e` in text above.)--"},
  };

  wsm_data["CoupledAtmosphereAndSubsurfaceDisortSettings"] = {
      .desc =
          R"(Use *alt_grid* to create a coupled atmospheric and subsurface *DisortSettings*.

The surface elevation at the input *lat* and *lon* must be within the *alt_grid* range.
When used to compute *disort_spectral_rad_field* or *spectral_flux_components_profile*, their
respective internal altitude grids will contain the surface elevation as a grid point.
)",
      .author         = {"Richard Larsson"},
      .out            = {"atm_disort_settings", "subsurf_disort_settings"},
      .in             = {"atm_disort_settings_agenda",
                         "subsurf_disort_settings_agenda",
                         "surf_field",
                         "freq_grid",
                         "alt_grid",
                         "lat",
                         "lon",
                         "quadrature_dimension",
                         "fourier_mode_dimension",
                         "legendre_polynomial_dimension"},
      .pass_workspace = true,
  };

  wsm_data["abs_estimate_operatorFromAltitude"] = {
      .desc =
          R"--(Sets *abs_estimate_operator* from the absorption of a profile.

The profile is that of *atm_field* at the altitudes of *alt_grid*, at *lat* and *lon*.
*spectral_propmat_agenda* computes its propagation matrices at *freq_grid*, without
Jacobian targets.  The estimate at each altitude is the largest absorption coefficient
of the frequencies.  The operator is linear in altitude between the altitudes of
*alt_grid*, and that of the nearest altitude outside them.  It is the same at all
latitudes and longitudes.
)--",
      .author         = {"Richard Larsson"},
      .out            = {"abs_estimate_operator"},
      .in             = {"spectral_propmat_agenda", "alt_grid", "atm_field", "freq_grid", "lat", "lon"},
      .pass_workspace = true,
  };

  wsm_data["ProfileFromAltitude"] = {
      .desc =
          R"(Computes the propagation matrices of a profile, once per altitude of *alt_grid*.

The atmosphere of the profile, *atm_profile*, is *atm_field* at *alt_grid*,
*lat* and *lon*, but without wind and rotation.  *alt_grid* must cover the
atmosphere from the surface of *surf_field* at *lat* and *lon* to the top of
*atm_field*.  The propagation matrices, the non-LTE source vectors and their
derivatives are computed for it by *spectral_propmat_agenda* on
*freq_grid_profile*.  *Profile2Path* turns them into path data, with the wind
and rotation of *atm_field* at each point of the path.

*freq_grid_profile* is *freq_grid* with points added beyond both ends, so that
*Profile2Path* can shift *freq_grid* by the wind and rotation.  The largest
shift is by the strongest wind and rotation of *atm_field* at the altitudes of
the profile, as if they blew along the line of sight.  For a
wind speed :math:`v`, the added points continue the spacing at either end of
*freq_grid* until they cover :math:`f_0 \left(1 - v / c\right)` below its first
frequency :math:`f_0` and :math:`f_n \left(1 + v / c\right)` above its last
frequency :math:`f_n`.  Without wind, *freq_grid_profile* is *freq_grid*.

The derivatives of the wind targets are kept as frequency derivatives, as they
are before *spectral_propmatWindFix* turns them into wind derivatives.  This
undoes *spectral_propmatWindFix*, so *spectral_propmat_agenda* must apply it,
as it must to give wind derivatives at all.

Only valid when local spectral properties are identical in all directions.
Polarization is not possible with this method.
)",
      .author = {"Richard Larsson"},
      .out    = {"atm_profile", "freq_grid_profile", "spectral_propmat_profile"},
      .in =
          {"spectral_propmat_agenda", "jac_targets", "alt_grid", "atm_field", "surf_field", "freq_grid", "lat", "lon"},
      .pass_workspace = true,
  };

  wsm_data["MCRadar"] = {
      .desc           = R"--(Simulates active-radar returns using Monte Carlo antenna sampling.

This ARTS3-native implementation uses *AtmField*, *SurfaceField*,
*ArrayOfScatteringSpecies*, and *ray_path_observer_agenda*.  Every sampled
antenna direction is solved with the same range gates, optical properties,
and two-way rtepack transmission as *measurement_vecFromRadarSingleScattering*,
so a pencil beam gives the same result.

``range_bins`` are the gate edges in the coordinate of ``range_mode``.  The
range includes the distance from the radar to the first path point, as for a
radar outside the atmosphere.  Gates are averaged over their full width.

The mean over the sampled directions is weighted by the antenna gain, so a
uniformly filled beam returns the same value as a pencil beam.  The outputs
contain one *Stokvec* per range bin, and the error contains the
component-wise standard error of the weighted mean.  *radar_time* is the mean
round-trip time of the part of each bin that the paths cover.  Bins that no
path reaches are NaN.

``unit`` may be ``"1"`` or ``"Ze"``.  A negative ``k2`` derives the
liquid-water dielectric factor at ``ze_tref`` using the Liebe-93
parameterization.  ``pext_scaling`` scales only particulate extinction, not
particle backscatter.  *rte_option* selects the transmission of every layer,
and of the part of a layer inside a gate.

The implementation currently supports single scattering
(``mc_max_scatorder=1``); the argument is retained so higher orders can be
added without changing the interface.
)--",
      .author         = {"Richard Larsson", "OpenAI Codex"},
      .out            = {"radar_signal", "radar_error", "radar_time"},
      .in             = {"atm_field",
                         "atm_spectral_field",
                         "surf_field",
                         "atm_scat_species",
                         "mc_antenna",
                         "ray_path_observer_agenda",
                         "spectral_propmat_agenda",
                         "rte_option"},
      .gin            = {"frequency",
                         "sensor_pos",
                         "sensor_los",
                         "mc_y_tx",
                         "range_bins",
                         "mc_seed",
                         "mc_max_iter",
                         "mc_max_scatorder",
                         "k2",
                         "unit",
                         "range_mode",
                         "ze_tref",
                         "pext_scaling"},
      .gin_type       = {"Numeric",
                         "Vector3",
                         "Vector2",
                         "Stokvec",
                         "AscendingGrid",
                         "Index",
                         "Index",
                         "Index",
                         "Numeric",
                         "RadarUnit",
                         "RadarRangeMode",
                         "Numeric",
                         "Numeric"},
      .gin_value      = {std::nullopt,
                         std::nullopt,
                         std::nullopt,
                         std::nullopt,
                         std::nullopt,
                         Index{0},
                         Index{1000},
                         Index{1},
                         Numeric{0.93},
                         RadarUnit::unit,
                         RadarRangeMode::Distance,
                         Numeric{273.15},
                         Numeric{1.0}},
      .gin_desc       = {"Radar frequency [Hz].",
                         "Sensor position [alt, lat, lon].",
                         "Sensor boresight [zenith, azimuth].",
                         "Transmitted Stokes vector.",
                         "Range-bin edges in the coordinate of range_mode.",
                         "Random seed.",
                         "Number of sampled antenna rays.",
                         "Maximum scattering order (currently must be 1).",
                         "Reference dielectric factor squared; negative selects Liebe-93.",
                         "Output unit: 1 or Ze.",
                         "Range coordinate: Altitude, Distance, RoundTripTime, or Legacy.",
                         "Liquid-water reference temperature [K] for automatic k2.",
                         "Multiplicative factor for particulate extinction (0 to 2)."},
      .pass_workspace = true,
  };

  wsm_data["measurement_sensorsAddSimpleRadar"] = {
      .desc      = R"--(Adds range-resolved pencil-beam radar observation elements.

For every frequency in *freq_grid*, one observation element is appended for
every interval in ``range_bins``.  The ordering is frequency first and range
bin second, matching the ARTS2 ``yRadar`` convention.  All generated elements
share their frequency and position/LOS grids.  The matching limits are
appended to *radar_range_limits*.  Each frequency is appended to
*measurement_sensors* as its own sensor, with the range grid as its meta.

The receiving polarization is a Stokes dot-product vector.  For example,
``[0.5, 0.5, 0, 0]`` is the old ARTS polarization index 5 (vertical linear).
)--",
      .author    = {"Patrick Eriksson", "OpenAI Codex"},
      .out       = {"measurement_sensors", "radar_range_limits"},
      .in        = {"measurement_sensors", "radar_range_limits", "freq_grid"},
      .gin       = {"pos", "los", "pol", "range_bins", "name"},
      .gin_type  = {"Vector3", "Vector2", "Stokvec", "AscendingGrid", "String"},
      .gin_value = {std::nullopt, std::nullopt, Stokvec{0.5, 0.5, 0.0, 0.0}, std::nullopt, String{}},
      .gin_desc =
          {"Radar position [altitude, latitude, longitude].",
           "Radar viewing direction [zenith, azimuth].",
           "Receiving-polarization Stokes weights.",
           "Common range-bin edges.",
           "The name of the sensor and of its meta, or empty to name it sensor-N, where N is its position in *measurement_sensors*"},
  };

  wsm_data["measurement_vecFromRadarSingleScattering"] = {
      .desc     = R"--(Deterministic polarized single-scattering active-radar forward model.

This is the ARTS3 counterpart of the ARTS2 ``yRadar`` and
``iyRadarSingleScat`` workflow.  It calculates particle backscatter and
two-way polarized attenuation by gases and particles along the propagation
paths of *measurement_sensors*.  Surface clutter and multiple scattering are
not included.

Each element of *measurement_sensors* is paired with the corresponding row of
*radar_range_limits*.  This keeps *measurement_vec* and *measurement_jac* in
the standard retrieval layout: one sensor observation element produces one
measurement.  Use *measurement_sensorsAddSimpleRadar* for the common
frequency/polarization/range-bin arrangement.

``range_mode`` may be ``"Altitude"`` [m], ``"Distance"`` [m one way],
``"RoundTripTime"`` [s, including path group refractive indices], or
``"Legacy"`` (the ARTS2 rule: altitude if the largest edge exceeds 1,
otherwise round-trip time).  Distance and round-trip time include the leg from
the radar to the first path point, as for a radar outside the atmosphere.

Every gate is integrated layer by layer.  The return at the midpoint of the
overlap of a layer and a gate uses the transmission of *rte_option* from the
layer edge, so the Magnus operator also applies to partial layers.  Gates are
averaged over their full width, so the parts of a gate without any path
contribute nothing.  Gates that no path reaches are NaN.  *radar_time* is the
mean round-trip time of the covered part of each gate.

The output unit may be ``"1"`` (backscatter coefficient, 1/(m sr)),
``"Ze"`` (mm6/m3), or ``"dBZe"``.  A negative ``k2`` derives the liquid-water
dielectric factor at ``ze_tref`` using the Liebe-93 parameterization, as in
ARTS2.  ``pext_scaling`` scales only particulate extinction, not particle
backscatter.

Atmospheric entries in finalized *jac_targets* are differentiated through the
complete range-gated calculation, including gas and particle attenuation and
particle backscatter.  The perturbation stored on each target is used; a
scale-aware default is selected when it is zero.  Gas propagation derivatives
come from *spectral_propmat_agenda*, scattering derivatives come from
*atm_scat_species*, and their ordered two-way transmission product is propagated
analytically through rtepack.  There is no production finite-difference loop.
Derivatives through an *AtmModelField* are not added.

The auxiliary quantities are listed by *RadarAuxiliary*.  They are returned
as rows of *radar_aux* in the requested order.  Extinction and background are
means over the covered part of each gate.  They and *radar_time* are weighted
by the geometry of the sensor elements, not by their polarization.  The weight
of a polarization selector is the larger of the absolute I and the length of
(Q, U, V).  This is I for a physical receiver, and positive also for pure Q, U,
and V selectors.
)--",
      .author   = {"Patrick Eriksson", "OpenAI Codex"},
      .out      = {"measurement_vec", "measurement_jac", "radar_aux", "radar_time"},
      .in       = {"measurement_sensors",
                   "radar_range_limits",
                   "jac_targets",
                   "atm_field",
                   "atm_spectral_field",
                   "surf_field",
                   "atm_scat_species",
                   "ray_path_observer_agenda",
                   "spectral_propmat_agenda",
                   "rte_option"},
      .gin      = {"transmitted_stokes", "range_mode", "unit", "ze_tref", "k2", "dbze_min", "pext_scaling", "aux_vars"},
      .gin_type = {"Stokvec",
                   "RadarRangeMode",
                   "RadarUnit",
                   "Numeric",
                   "Numeric",
                   "Numeric",
                   "Numeric",
                   "ArrayOfRadarAuxiliary"},
      .gin_value      = {Stokvec{1.0, 1.0, 0.0, 0.0},
                         RadarRangeMode::Legacy,
                         RadarUnit::unit,
                         Numeric{273.15},
                         Numeric{-1.0},
                         Numeric{-99.0},
                         Numeric{1.0},
                         ArrayOfRadarAuxiliary{}},
      .gin_desc       = {"Transmitted Stokes vector; its I component must equal one.",
                         "Range coordinate: Altitude, Distance, RoundTripTime, or Legacy.",
                         "Output unit: 1, Ze, or dBZe.",
                         "Liquid-water reference temperature [K] for automatic k2.",
                         "Reference dielectric factor squared; negative selects Liebe-93.",
                         "Lower clipping value for dBZe.",
                         "Multiplicative factor for particulate extinction (0 to 2).",
                         "Requested auxiliary quantities."},
      .pass_workspace = true,
  };

  wsm_data["model_state_vecFromRadarOnionPeeling"] = {
      .desc      = R"--(Retrieve an atmospheric radar profile by analytical onion peeling.

Range gates are processed from the sensor outwards.  At each gate, the
strongest not-yet-peeled atmospheric state coordinate is updated by a bounded
Newton iteration.  The forward value and derivative are provided by
*measurement_vecFromRadarSingleScattering*, so gaseous and particulate
attenuation, ARO polarization, non-commuting outgoing/return propagation
matrices, sensor polarization, and range-bin integration are identical to the
standard radar forward model.

Unlike the ARTS2 implementation, this method does not create or consume a
large dBZe/temperature inversion table.  Scattering properties are evaluated
directly through *atm_scat_species*.  *jac_targets* defines the retrieved state,
including its grids and transformations.  All targets must currently be
atmospheric targets.  The returned *model_state_vec*, updated *atm_field*,
*measurement_vec_fit*, and *measurement_jac* are mutually consistent and can
be used directly as the initial state and forward/Jacobian inputs of OEM.

Observations at or below ``measurement_noise_floor`` are ignored.  ``state_min``,
``state_max``, and ``max_step`` apply in model-state coordinates, after any
target transformation.  Gates with no sensitivity to an unpeeled state
coordinate are left unused.  A non-convergent gate is reported as an error.
This formulation is not restricted to the old two-species liquid/ice layout;
phase selection may instead be expressed by the scattering-species properties
and atmospheric state chosen by the caller.
              )--",
      .author    = {"Patrick Eriksson", "OpenAI Codex"},
      .out       = {"model_state_vec", "measurement_vec_fit", "measurement_jac", "atm_field", "atm_spectral_field"},
      .in        = {"measurement_vec",
                    "measurement_sensors",
                    "radar_range_limits",
                    "jac_targets",
                    "surf_field",
                    "atm_scat_species",
                    "ray_path_observer_agenda",
                    "spectral_propmat_agenda",
                    "rte_option"},
      .gin       = {"transmitted_stokes",
                    "range_mode",
                    "unit",
                    "ze_tref",
                    "k2",
                    "dbze_min",
                    "pext_scaling",
                    "measurement_noise_floor",
                    "state_min",
                    "state_max",
                    "max_step",
                    "tolerance",
                    "max_iterations",
                    "max_sweeps"},
      .gin_type  = {"Stokvec",
                    "RadarRangeMode",
                    "RadarUnit",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Numeric",
                    "Index",
                    "Index"},
      .gin_value = {Stokvec{1.0, 1.0, 0.0, 0.0},
                    RadarRangeMode::Legacy,
                    RadarUnit::unit,
                    Numeric{273.15},
                    Numeric{-1.0},
                    Numeric{-99.0},
                    Numeric{1.0},
                    Numeric{-1e99},
                    Numeric{0.0},
                    Numeric{1e99},
                    Numeric{1e99},
                    Numeric{1e-6},
                    Index{12},
                    Index{8}},
      .gin_desc  = {"Transmitted Stokes vector; its I component must equal one.",
                    "Range coordinate: Altitude, Distance, RoundTripTime, or Legacy.",
                    "Forward and observation unit: 1, Ze, or dBZe.",
                    "Liquid-water reference temperature [K] for automatic k2.",
                    "Reference dielectric factor squared; negative selects Liebe-93.",
                    "Lower clipping value for dBZe.",
                    "Multiplicative factor for particulate extinction (0 to 2).",
                    "Measurements at or below this value are ignored.",
                    "Lower bound in model-state coordinates.",
                    "Upper bound in model-state coordinates.",
                    "Maximum absolute Newton step in model-state coordinates.",
                    "Relative gate-fit convergence tolerance.",
                    "Maximum Newton iterations per gate.",
                    "Maximum repeated outward sweeps for interpolating state grids."},
      .pass_workspace = true,
  };

  wsm_data["MCGeneral"] = {
      .desc           = R"--(Backward passive Monte Carlo radiative-transfer calculation.

This ARTS3-native implementation samples antenna directions, extinction
collisions, thermal absorption, repeated particle scattering, and space or
surface background agendas.  It transports all four Stokes components using
laboratory-frame phase matrices, including the required polarization-basis
rotations.  Scattering directions use uniform solid-angle importance sampling.
)--",
      .author         = {"Cory Davis", "Patrick Eriksson", "OpenAI Codex"},
      .out            = {"mc_spectral_rad", "mc_error", "mc_iteration_count"},
      .in             = {"atm_field",
                         "atm_spectral_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_scat_species",
                         "mc_antenna",
                         "ray_path_observer_agenda",
                         "spectral_propmat_agenda",
                         "spectral_rad_space_agenda",
                         "spectral_rad_surface_agenda"},
      .gin            = {"frequency",
                         "sensor_pos",
                         "sensor_los",
                         "mc_seed",
                         "mc_min_iter",
                         "mc_max_iter",
                         "mc_max_scatorder",
                         "mc_std_err",
                         "mc_max_time"},
      .gin_type       = {"Numeric", "Vector3", "Vector2", "Index", "Index", "Index", "Index", "Numeric", "Numeric"},
      .gin_value      = {std::nullopt,
                         std::nullopt,
                         std::nullopt,
                         Index{0},
                         Index{100},
                         Index{10000},
                         Index{20},
                         Numeric{0.0},
                         Numeric{0.0}},
      .gin_desc       = {"Frequency [Hz].",
                         "Sensor position [alt, lat, lon].",
                         "Sensor boresight [zenith, azimuth].",
                         "Random seed.",
                         "Minimum histories.",
                         "Maximum histories.",
                         "Maximum scattering order.",
                         "Absolute standard-error stopping threshold in spectral-radiance units; zero disables it.",
                         "Wall-clock stopping time [s]; zero disables it."},
      .pass_workspace = true,
  };

  wsm_data["spectral_radMonteCarlo"] = {
      .desc           = R"--(Computes pencil-beam spectral radiance with passive Monte Carlo.

This is the observer-level interface used by *spectral_rad_observer_agenda* and
therefore by *measurement_vecFromSensor*. Frequency, polarization, and antenna
weighting are owned by *measurement_sensors*, so this method deliberately uses
a pencil beam internally. One Monte Carlo calculation is performed for every
frequency in *freq_grid*.

Atmospheric, surface, and subsurface Jacobians use common-random-number forward
perturbations in model-state space. Sensor frequency and geometry Jacobians are
added by the predefined observer agenda. Spectroscopic targets are perturbed
inside the propagation-matrix call using the returned propagation and NLTE
source derivatives, without modifying global catalogue state.
)--",
      .author         = {"OpenAI Codex"},
      .out            = {"spectral_rad", "spectral_rad_jac", "ray_path"},
      .in             = {"freq_grid",
                         "jac_targets",
                         "obs_pos",
                         "obs_los",
                         "atm_field",
                         "atm_spectral_field",
                         "surf_field",
                         "subsurf_field",
                         "atm_scat_species",
                         "ray_path_observer_agenda",
                         "spectral_propmat_agenda",
                         "spectral_rad_space_agenda",
                         "spectral_rad_surface_agenda"},
      .gin            = {"mc_seed", "mc_min_iter", "mc_max_iter", "mc_max_scatorder", "mc_std_err", "mc_max_time"},
      .gin_type       = {"Index", "Index", "Index", "Index", "Numeric", "Numeric"},
      .gin_value      = {Index{0}, Index{100}, Index{10000}, Index{20}, Numeric{0.0}, Numeric{0.0}},
      .gin_desc       = {"Base random seed; the frequency index is added to it.",
                         "Minimum histories per frequency.",
                         "Maximum histories per frequency.",
                         "Maximum scattering order.",
                         "Absolute standard-error threshold; zero disables it.",
                         "Wall-clock limit per frequency [s]; zero disables it."},
      .pass_workspace = true,
  };

  /* 
  MANUAL ENTRIES BELOW THIS POINT MESSES WITH THE LOGIC OF WSM_DATA
  */

  add_agenda_methods(wsm_data);

  {  // spectral_propmat_agendaAuto
    const std::string meta = "spectral_propmat_agendaAuto";
    if (wsm_data.contains(meta)) {
      throw std::runtime_error(
          arts::format("Method name collision: \"{}\" already exists in the workspace methods", meta));
    }

    std::vector<std::string> gin{"use_abs_lookup_data"};
    std::vector<std::string> gin_type{"Index"};
    std::vector<std::string> gin_desc{
        "Whether or not to use the lookup table instead of pure line-by-line calculations"};
    std::vector<std::optional<Wsv>> gin_value{Index{0}};

    for (auto& method : {"spectral_propmatInit",
                         "spectral_propmatAddCIA",
                         "spectral_propmatAddLines",
                         "spectral_propmatAddFaraday",
                         "spectral_propmatAddXsecFit",
                         "spectral_propmatAddPredefined",
                         "spectral_propmatAddLookup"}) {
      try {
        const auto& x = wsm_data.at(method);

        for (Size i = 0; i < x.gin.size(); i++) {
          if (auto ptr = stdr::find(gin, x.gin[i]); ptr != gin.end()) {
            gin_desc[ptr - gin.begin()] += arts::format(", *{}*", method);
          } else {
            gin.emplace_back(x.gin[i]);
            gin_type.emplace_back(x.gin_type[i]);
            gin_desc.emplace_back(arts::format("See *{}*", method));
            gin_value.emplace_back(x.gin_value[i]);
          }
        }
      } catch (std::out_of_range&) {
        throw std::runtime_error(arts::format(
            R"(Missing method: "{}",
cannot generate automatic method signature for "{}"
)",
            method,
            meta));
      }
    }

    wsm_data[meta] = {
        .desc =
            R"--(Sets the *spectral_propmat_agenda* automatically from absorption data on the workspace, and species tag meta information.

The following methods are considered for addition to the agenda:

- *spectral_propmatAddCIA*
- *spectral_propmatAddLines*
- *spectral_propmatAddFaraday*
- *spectral_propmatAddXsecFit*
- *spectral_propmatAddPredefined*

If ``use_abs_lookup_data`` evaluates to true, lookup table
calculations, via *spectral_propmatAddLookup*, are used instead of *spectral_propmatAddLines*.

Note that the signature of this method changes depending on the input methods.  This is important
because several generic input parameters are used in the methods.  Please see the individual methods
for more information.
)--",
        .author         = {"Richard Larsson"},
        .out            = {"spectral_propmat_agenda"},
        .gin            = gin,
        .gin_type       = gin_type,
        .gin_value      = gin_value,
        .gin_desc       = gin_desc,
        .pass_workspace = true,
    };
  }

  /*
  LEAVE THIS LAST AS IT REQUIRES THE DATA ABOVE TO FUNCTION
  */
  for (auto& m : internal_meta_methods()) {
    if (wsm_data.contains(m.name)) {
      throw std::runtime_error(
          arts::format("Method name collision: \"{}\" already exists in the workspace methods", m.name));
    }
    wsm_data[m.name] = m.create(wsm_data);
  }

  fix(wsm_data);
  return wsm_data;
} catch (std::exception& e) {
  throw std::runtime_error(arts::format("Cannot create workspace methods:\n\n{}", std::string_view(e.what())));
}
}  // namespace

const std::unordered_map<std::string, WorkspaceMethodInternalRecord>& internal_workspace_methods() {
  static const auto wsm_data = internal_workspace_methods_create();
  return wsm_data;
}
