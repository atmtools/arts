#pragma once

#include <auto_wsg.h>
#include <nanobind/nanobind.h>
#include <workspace_class.h>

NB_MAKE_OPAQUE(Array<lagrange_interp::lag_t<-1, lagrange_interp::grid_identity>>);
NB_MAKE_OPAQUE(Array<SpecmatMatrix>);
NB_MAKE_OPAQUE(Array<lagrange_interp::lag_t<-1, lagrange_interp::loncross>>);
NB_MAKE_OPAQUE(std::unordered_map<std::string, Wsv>);
NB_MAKE_OPAQUE(QuantumLevel);
NB_MAKE_OPAQUE(AtmKeyedFlatWeights);
NB_MAKE_OPAQUE(ArrayOfAtmKeyedFlatWeights);
NB_MAKE_OPAQUE(SurfaceKeyedFlatWeights);
NB_MAKE_OPAQUE(ArrayOfSurfaceKeyedFlatWeights);
NB_MAKE_OPAQUE(SubsurfaceKeyedFlatWeights);
NB_MAKE_OPAQUE(ArrayOfSubsurfaceKeyedFlatWeights);
NB_MAKE_OPAQUE(QuantumState);
NB_MAKE_OPAQUE(FileType);
NB_MAKE_OPAQUE(std::vector<Jacobian::AtmTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::SurfaceTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::SubsurfaceTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::AtmSpectralTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::SurfaceSpectralTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::SubsurfaceSpectralTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::LineTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::SensorTarget>);
NB_MAKE_OPAQUE(std::vector<Jacobian::ErrorTarget>);
NB_MAKE_OPAQUE(std::vector<sensor::SparseStokvecMatrix>);
NB_MAKE_OPAQUE(lbl::line_shape::species_model::map_t);
NB_MAKE_OPAQUE(lbl::line_shape::model::map_t);
