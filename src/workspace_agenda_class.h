#pragma once

#include <array.h>
#include <xml.h>

#include <vector>

class Method;
struct Workspace;
class Wsv;

struct InAndOut {
  std::vector<std::string> ins_first, outs_first, in_then_out;
};

class Agenda {
  std::string              name{};
  std::vector<Method>      methods;
  std::vector<std::string> share{};
  std::vector<std::string> copy{};
  bool                     checked{false};

 public:
  Agenda(std::string name = "not-a-name");

  Agenda(std::string                     name,
         const std::vector<Method>&      methods,
         const std::vector<std::string>& share,
         const std::vector<std::string>& copy,
         bool                            checked);

  void add(const Method& method);

  void                   append_methods(const Agenda& method);
  void                   prepend_methods(const Agenda& method);
  void                   insert_methods(const Agenda& method, const std::string_view before);
  [[nodiscard]] InAndOut get_required_inputs() const;

  /** Must be called before named agendas, will deal with input and output variables for copy_workspace
   *
   * With expand_meta, each call of a meta-method is first replaced by the methods that the meta-method calls, and so
   * on for the meta-methods among those, so that what they compute is kept in the workspace of the agenda.  This is
   * done only to an agenda that is not finalized, so that finalizing it again, as setting it to a workspace
   * variable does, keeps the methods it has.
   */
  void finalize(bool fix = false, bool expand_meta = true);

  /** Sets the explicit input of the agenda in out to value, which is borrowed
   *
   * An input that the agenda writes to gets data of its own instead, created once if out is kept between executions,
   * that takes the values of value.
   */
  void set_input(Workspace& out, const std::string& input, const Wsv& value) const;

  /** Puts the variables of in that the agenda and the agendas in out use into out, after set_input
   *
   * The variables that the agenda modifies are copies, the others are shared.  Out may be kept from an earlier
   * execution: what it has from then is shared anew, and data of its own for the copies takes the values of in.
   */
  void copy_workspace(Workspace& out, const Workspace& in) const;

  //! Shares the variables of in that the agenda uses into out, except what taken has, adding their names to taken
  void share_workspace(Workspace& out, const Workspace& in, std::vector<std::string_view>& taken) const;

  //! Executes the agenda without checks on the current workspace
  void execute(Workspace& ws) const;

  [[nodiscard]] bool is_checked() const { return checked; }

  [[nodiscard]] const std::string& get_name() const { return name; }

  void set_name(const std::string& v, bool finalize_fix = false);

  [[nodiscard]] bool has_method(const std::string& method) const;

  [[nodiscard]] const std::vector<Method>&      get_methods() const { return methods; }
  [[nodiscard]] const std::vector<std::string>& get_share() const { return share; }
  [[nodiscard]] const std::vector<std::string>& get_copy() const { return copy; }

  [[nodiscard]] std::string sphinx_list(const std::string_view prep = "- ") const;

  void change_default(const std::string_view name, Wsv value);
};

template <> struct xml_io_stream<Agenda> {
  static constexpr std::string_view type_name = "Agenda"sv;

  static void write(std::ostream& os, const Agenda& x, bofstream* pbofs = nullptr, std::string_view name = ""sv);

  static void read(std::istream& is, Agenda& x, bifstream* pbifs = nullptr);
};
