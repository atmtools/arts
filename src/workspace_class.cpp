#include "workspace_class.h"

#include <auto_wsv.h>
#include <debug.h>

#include <ranges>
#include <stdexcept>

#include "enumsWorkspaceInitialization.h"

namespace {
std::unordered_map<std::string, Wsv> from_global_defaults() {
  std::unordered_map<std::string, Wsv> wsv{};
  for (const auto& [name, record] : workspace_variables()) {
    if (record.default_value.has_value()) { wsv[name] = Wsv{record.default_value.value()}; }
  }
  return wsv;
}
}  // namespace

const std::unordered_map<std::string, Wsv>& global_wsv_defaults() {
  static const auto wsv = from_global_defaults();
  return wsv;
}

const Wsv& Workspace::share(const std::string& name) const try { return wsv.at(name); } catch (std::out_of_range&) {
  throw std::runtime_error(arts::format("Cannot share workspace variable \"{}\" - is not set", name));
}

Wsv Workspace::copy(const std::string& name) const { return share(name).copied(); }

void Workspace::set(const std::string& name, const Wsv& data) {
  auto ptr = wsv.find(name);

  if (ptr == wsv.end()) {
    if (auto wsv_ptr = workspace_variables().find(name);
        wsv_ptr != workspace_variables().end() and wsv_ptr->second.type != data.type_name()) {
      throw std::runtime_error(
          arts::format(R"(Cannot set built-in workspace variable "{}" of workspace group "{}" to type "{}")",
                       name,
                       wsv_ptr->second.type,
                       data.type_name()));
    }

    wsv[name] = data;
  } else {
    if (not ptr->second.holds_same(data)) {
      throw std::runtime_error(arts::format(R"(Workspace variable "{}" is of type "{}". It cannot be set to be a "{}")",
                                            name,
                                            ptr->second.type_name(),
                                            data.type_name()));
    }

    ptr->second = data;
  }
}

void Workspace::overwrite(const std::string& name, const Wsv& data) try {
  if (auto wsv_ptr = workspace_variables().find(name);
      wsv_ptr != workspace_variables().end() and wsv_ptr->second.type != data.type_name())
    throw wsv_ptr->second.type;
  wsv[name] = data;
} catch (const std::string& type) {
  throw std::runtime_error(
      arts::format(R"(Cannot set built-in workspace variable "{}" of workspace group "{}" to type "{}")",
                   name,
                   type,
                   data.type_name()));
}

bool Workspace::contains(const std::string& name) const { return wsv.contains(name); }

bool Workspace::wsv_and_contains(const std::string& name) const {
  if (stdr::none_of(workspace_variables() | stdv::keys, [&name](const auto& n) { return n == name; }))
    arts::user_error("Invalid workspace variable: \"{}\"", name);
  return contains(name);
}

Size Workspace::erase(const std::string& name) { return wsv.erase(name); }

void Workspace::erase_borrowed() {
  std::erase_if(wsv, [](const auto& var) { return var.second.borrowed(); });
}

void Workspace::init(const std::string& name) try {
  set(name, Wsv::from_named_type(workspace_variables().at(name).type));
} catch (std::out_of_range&) {
  throw std::runtime_error(
      arts::format("Cannot initialize workspace variable \"{}\" - it is not a workspace variable", name));
} catch (std::exception& e) { throw std::runtime_error(arts::format("Error setting '{}'\n{}", name, e.what())); }

void Workspace::init_if_new(const std::string& name) {
  if (not contains(name)) init(name);
}

Workspace& Workspace::kept(const std::string& agenda) {
  std::shared_ptr<Workspace>& local = kept_workspaces[agenda];
  if (not local) local = std::make_shared<Workspace>(WorkspaceInitialization::Empty);
  return *local;
}

Workspace Workspace::deepcopy() const {
  Workspace ws = *this;
  for (auto& [_, value] : ws.wsv) { value = value.copied(); }
  ws.kept_workspaces.clear();
  return ws;
}

void xml_io_stream<Workspace>::write(std::ostream& os, const Workspace& x, bofstream* pbofs, std::string_view name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.wsv, pbofs, "WSVs"sv);

  tag.write_to_end_stream(os);
}

void xml_io_stream<Workspace>::read(std::istream& is, Workspace& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.wsv, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
