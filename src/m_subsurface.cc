#include <workspace.h>

#include <ranges>

void subsurf_profileFromPath(ArrayOfSubsurfacePoint&            subsurf_profile,
                             const SubsurfaceField&             subsurf_field,
                             const SurfaceField&                surf_field,
                             const ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  if (not surf_field.contains(SurfaceKey::h)) arts::user_error("The surface field has no elevation");

  auto [alt, lat, lon] = path::coordinates(ray_path);
  Vector h(ray_path.size());

  // The subsurface field is a function of the altitude relative to the local surface
  surf_field[SurfaceKey::h].at(h, lat, lon);
  alt -= h;

  subsurf_profile = subsurf_field.at(alt, lat, lon);
}

void ray_pathFromPointAndDepth(ArrayOfPropagationPathPoint& ray_path,
                               const PropagationPathPoint&  ray_point,
                               const DescendingGrid&        depth_profile) {
  ARTS_TIME_REPORT

  const auto to_ppp = stdv::transform([ray_point](const auto& d) {
    auto v    = ray_point;
    v.pos[0] += d;
    return v;
  });

  ray_path = depth_profile | to_ppp | stdr::to<ArrayOfPropagationPathPoint>();
}
