#include "workspace_variables_keywords.h"

#include <algorithm>
#include <ranges>
#include <string_view>
#include <vector>

#include "workspace_variable_shortnames.h"

namespace stdr = std::ranges;
namespace stdv = std::views;

bool workspace_variables_keywords_match(const std::string_view some_wsv, const std::string_view this_name) {
  static const std::vector<std::string> keywords = {std::from_range, workspace_variables_shortnames() | stdv::keys};

  const auto has_part = [](const std::string_view name, const std::string_view part) {
    return stdr::any_of(name | stdv::split('_'), [part](auto&& x) { return stdr::equal(x, part); });
  };

  return some_wsv != this_name and
         (some_wsv.find(this_name) != some_wsv.npos or stdr::any_of(keywords, [&](const std::string& keyname) {
            return has_part(some_wsv, keyname) and has_part(this_name, keyname);
          }));
}
