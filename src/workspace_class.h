#pragma once

#include <enumsWorkspaceInitialization.h>
#include <format_tags.h>
#include <wsv_value_wrapper.h>

#include <memory>
#include <unordered_map>

const std::unordered_map<std::string, Wsv>& global_wsv_defaults();

struct Workspace {
  std::unordered_map<std::string, Wsv> wsv;

  //! The local workspaces of the agendas that methods of this workspace execute, by agenda, see kept()
  std::unordered_map<std::string, std::shared_ptr<Workspace>> kept_workspaces;

  Workspace(WorkspaceInitialization how_to_initialize = WorkspaceInitialization::FromGlobalDefaults) {
    if (WorkspaceInitialization::FromGlobalDefaults == how_to_initialize) {
      // Deep-copy the defaults -- a plain copy of the Wsv map would share the
      // underlying value objects between all workspaces and with the global
      // defaults, so that methods writing to their `out` variables would
      // silently corrupt every other workspace (see deepcopy() below).
      for (const auto& [name, def] : global_wsv_defaults()) { wsv.emplace(name, def.copied()); }
    }
  }

  //! Returns a shared pointer to the workspace variable with the given name.
  [[nodiscard]] const Wsv& share(const std::string& name) const;

  //! Returns a copy of the workspace variable with the given name.
  [[nodiscard]] Wsv copy(const std::string& name) const;

  //! Sets the workspace variable with the given name to the given value.
  void set(const std::string& name, const Wsv& data);

  //! Copy the workspace variable with the given name to the given value.
  template <WorkspaceGroup T> void set(const std::string& name, const T& data) { set(name, Wsv{data}); }

  //! Move the workspace variable with the given name to the given value.
  template <WorkspaceGroup T> void set(const std::string& name, T&& data) { set(name, Wsv{std::move(data)}); }

  //! Borrows the workspace variable with the given name to the given value.
  template <WorkspaceGroup T> void set(const std::string& name, T* data) { set(name, Wsv{data}); }

  //! Overwrites a variable with another variable of the same type
  void overwrite(const std::string& name, const Wsv& data);

  //! Copy the workspace variable with the given name to the given value.
  template <WorkspaceGroup T> void overwrite(const std::string& name, const T& data) { overwrite(name, Wsv{data}); }

  //! Move the workspace variable with the given name to the given value.
  template <WorkspaceGroup T> void overwrite(const std::string& name, T&& data) {
    overwrite(name, Wsv{std::move(data)});
  }

  //! Borrows the workspace variable with the given name to the given value.
  template <WorkspaceGroup T> void overwrite(const std::string& name, T* data) { overwrite(name, Wsv{data}); }

  //! Returns a type directly based on the name of the workspace variable.
  template <WorkspaceGroup T> [[nodiscard]] T& get(const std::string& name) const;

  //! Returns a type directly based on the name of the workspace variable, creating it in-place if it is not there
  template <WorkspaceGroup T> [[nodiscard]] std::shared_ptr<T> share_or(const std::string& name);

  //! Returns a type directly based on the name of the workspace variable, creating it in-place if it is not there
  template <WorkspaceGroup T> [[nodiscard]] T& get_or(const std::string& name);

  //! Checks if the workspace variable with the given name exists.
  [[nodiscard]] bool contains(const std::string& name) const;

  //! As contains, but also checks if the variable is a workspace variable
  [[nodiscard]] bool wsv_and_contains(const std::string& name) const;

  //! Removes the workspace variable with the given name.
  Size erase(const std::string& name);

  //! Removes the variables whose data is borrowed, see Wsv::borrowed
  void erase_borrowed();

  [[nodiscard]] auto begin() { return wsv.begin(); }

  [[nodiscard]] auto end() { return wsv.end(); }

  [[nodiscard]] auto begin() const { return wsv.begin(); }

  [[nodiscard]] auto end() const { return wsv.end(); }

  [[nodiscard]] auto size() const { return wsv.size(); }

  void init(const std::string& name);
  void init_if_new(const std::string& name);

  /** The local workspace that this workspace keeps for the agenda in its variable agenda, empty the first time
   *
   * An agenda executed by a method of this workspace runs in it, so that the variables that the agenda computes keep
   * their memory from one execution to the next.
   */
  [[nodiscard]] Workspace& kept(const std::string& agenda);

  [[nodiscard]] Workspace deepcopy() const;
};

template <> struct std::formatter<Workspace> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    std::format_parse_context::iterator v = parse_format_tags(tags, ctx);
    tags.newline                          = not tags.newline;
    return v;
  }

  template <class FmtContext> FmtContext::iterator format(const Workspace& v, FmtContext& ctx) const {
    const std::string_view sep   = tags.sep();
    const std::string_view quote = tags.quote();

    tags.add_if_bracket(ctx, "{"sv);
    for (auto& [name, wsv] : v) { tags.format(ctx, quote, name, quote, ": "sv, wsv, sep); }
    tags.add_if_bracket(ctx, "}"sv);

    return ctx.out();
  }
};

template <> struct xml_io_stream_name<Workspace> {
  static constexpr std::string_view name = "Workspace";
};

template <> struct xml_io_stream<Workspace> {
  constexpr static std::string_view type_name = xml_io_stream_name_v<Workspace>;

  static void write(std::ostream& os, const Workspace& x, bofstream* pbofs = nullptr, std::string_view name = ""sv);

  static void read(std::istream& is, Workspace& x, bifstream* pbifs = nullptr);
};
