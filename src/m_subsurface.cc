#include <workspace.h>

#include <ranges>

void subsurf_profileFromPath(ArrayOfSubsurfacePoint&            subsurf_profile,
                             const SubsurfaceField&             subsurf_field,
                             const SurfaceField&                surf_field,
                             const ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  const auto to_vec3 = stdv::transform([](const auto& p) { return p.pos; });

  // The subsurface field is a function of the altitude relative to the local surface
  const auto extract = stdv::transform([&](Vector3 pos) {
    const Numeric h = surf_field.single_value(SurfaceKey::h, pos[1], pos[2]);
    return subsurf_field.at(pos[0] - h, pos[1], pos[2]);
  });

  subsurf_profile = ray_path | to_vec3 | extract | stdr::to<ArrayOfSubsurfacePoint>();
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
