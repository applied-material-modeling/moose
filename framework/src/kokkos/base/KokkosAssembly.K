//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "KokkosAssembly.h"

#include "MooseMesh.h"
#include "FEProblemBase.h"
#include "NonlinearSystemBase.h"
#include "LinearSystem.h"
#include "AuxiliarySystem.h"
#include "Assembly.h"
#include "BoundaryRestrictable.h"

#include "libmesh/fe_interface.h"
#include "libmesh/reference_elem.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace Moose::Kokkos
{

Assembly::Assembly(FEProblemBase & problem)
  : MeshHolder(*problem.mesh().getKokkosMesh()),
    _problem(problem),
    _mesh(problem.mesh()),
    _dimension(_mesh.dimension())
{
}

void
Assembly::init()
{
  // Cache mesh information

  const auto num_subdomains = kokkosMesh().getNumSubdomains();

  _coord_type.create(num_subdomains);

  for (auto subdomain : _mesh.meshSubdomains())
    _coord_type[kokkosMesh().getContiguousSubdomainID(subdomain)] = _mesh.getCoordSystem(subdomain);

  _coord_type.copyToDevice();

  if (_mesh.usingGeneralAxisymmetricCoordAxes())
  {
    _rz_axis.create(num_subdomains);

    for (auto subdomain : _mesh.meshSubdomains())
      _rz_axis[kokkosMesh().getContiguousSubdomainID(subdomain)] =
          _mesh.getGeneralAxisymmetricCoordAxis(subdomain);

    _rz_axis.copyToDevice();
  }
  else
    _rz_radial_coord = _mesh.getAxisymmetricRadialCoord();

  // Initialize quadrature and shape data

  initQuadrature();
  certifyAffineSubdomains();
  initShape();
  cachePhysicalMap();
}

void
Assembly::initQuadrature()
{
  const auto num_subdomains = kokkosMesh().getNumSubdomains();
  const auto num_elem_types = kokkosMesh().getNumLocalElementTypes();

  _q_points.create(num_subdomains, num_elem_types);
  _q_points_face.create(num_subdomains, num_elem_types);
  _weights.create(num_subdomains, num_elem_types);
  _weights_face.create(num_subdomains, num_elem_types);

  // Find boundaries where material properties should be computed

  auto & boundary_objects =
      _problem.getKokkosMaterialPropertyStorageConsumers(Moose::BOUNDARY_MATERIAL_DATA);

  for (auto object : boundary_objects)
  {
    auto boundary_restriction = dynamic_cast<const BoundaryRestrictable *>(object);

    if (boundary_restriction)
      for (auto boundary : boundary_restriction->boundaryIDs())
        _material_boundaries.insert(boundary);
    else
      mooseError("Kokkos assembly error: ", object->name(), " is not boundary-restricted.");
  }

  // Cache quadrature data

  _max_qps_per_elem = 0;

  for (auto subdomain : _mesh.meshSubdomains())
  {
    auto sid = kokkosMesh().getContiguousSubdomainID(subdomain);

    auto & assembly = _problem.assembly(0, 0);
    auto qrule = assembly.writeableQRule(_dimension, subdomain, {});
    auto qrule_face = assembly.writeableQRuleFace(_dimension, subdomain, {});

    for (auto & [elem_type_and_p_level, elem_type_id] : kokkosMesh().getElementTypeMap())
    {
      const auto [elem_type, p_level] = elem_type_and_p_level;
      auto elem = &libMesh::ReferenceElem::get(elem_type);

      _q_points_face(sid, elem_type_id).create(elem->n_sides());
      _weights_face(sid, elem_type_id).create(elem->n_sides());

      // Cache volume quadrature of each reference element

      qrule->init(*elem, p_level);

      _q_points(sid, elem_type_id).create(qrule->n_points());
      _weights(sid, elem_type_id).create(qrule->n_points());

      for (const auto qp : make_range(qrule->n_points()))
      {
        _q_points(sid, elem_type_id)[qp] = qrule->qp(qp);
        _weights(sid, elem_type_id)[qp] = qrule->w(qp);
      }

      // Cache face quadrature of each reference element

      for (const auto side : elem->side_index_range())
      {
        qrule_face->init(*elem->side_ptr(side), p_level);

        _q_points_face(sid, elem_type_id)[side].create(qrule_face->n_points());
        _weights_face(sid, elem_type_id)[side].create(qrule_face->n_points());

        for (const auto qp : make_range(qrule_face->n_points()))
        {
          _q_points_face(sid, elem_type_id)[side][qp] = qrule_face->qp(qp);
          _weights_face(sid, elem_type_id)[side][qp] = qrule_face->w(qp);
        }
      }

      _max_qps_per_elem = std::max(_max_qps_per_elem, qrule->n_points());
    }
  }

  const auto num_elems_with_ghosts =
      kokkosMesh().getNumLocalAndPossiblyOneNeighborLayerGhostElements();

  _n_subdomain_qps.create(num_subdomains);
  _n_subdomain_qps_with_ghosts.create(num_subdomains);
  _n_subdomain_qps_face.create(num_subdomains);
  _n_elem_properties_with_ghosts.create(num_subdomains);
  _n_subdomain_qps = 0;
  _n_subdomain_qps_with_ghosts = 0;
  _n_subdomain_qps_face = 0;
  _n_elem_properties_with_ghosts = 0;

  _n_qps.create(num_elems_with_ghosts);
  _n_qps = 0;
  _n_qps_face.create(_mesh.getMaxSidesPerElem(), num_elems_with_ghosts);
  _n_qps_face = 0;

  _qp_offset.create(num_elems_with_ghosts);
  _qp_offset = libMesh::DofObject::invalid_id;
  _elem_property_idx.create(num_elems_with_ghosts);
  _elem_property_idx = libMesh::DofObject::invalid_id;
  _qp_offset_face.create(_mesh.getMaxSidesPerElem(), num_elems_with_ghosts);
  _qp_offset_face = libMesh::DofObject::invalid_id;

  _elem_face_property_idx.create(_mesh.getMaxSidesPerElem(), num_elems_with_ghosts);
  _elem_face_property_idx = libMesh::DofObject::invalid_id;

  _n_elem_face_properties.create(num_subdomains);
  _n_elem_face_properties = 0;

  for (auto elem : *_mesh.getActiveLocalElementRange())
  {
    auto eid = kokkosMesh().getContiguousElementID(elem);
    auto sid = kokkosMesh().getContiguousSubdomainID(elem->subdomain_id());
    const auto elem_type_id = kokkosMesh().getElementTypeID(elem);

    _n_qps[eid] = _q_points(sid, elem_type_id).size();
    _qp_offset[eid] = _n_subdomain_qps[sid];
    _n_subdomain_qps[sid] += _n_qps[eid];
    _elem_property_idx[eid] = _n_elem_properties_with_ghosts[sid]++;

    for (const auto side : elem->side_index_range())
      _n_qps_face(side, eid) = _q_points_face(sid, elem_type_id)[side].size();
  }

  for (const auto sid : make_range(num_subdomains))
    _n_subdomain_qps_with_ghosts[sid] = _n_subdomain_qps[sid];
  if (_problem.getKokkosMaterialPropertyStorage().hasGhostedProperties())
    for (const auto & [elem, eid] : kokkosMesh().getGhostElemIdMapping())
    {
      const auto sid = kokkosMesh().getContiguousSubdomainID(elem->subdomain_id());
      const auto elem_type_id = kokkosMesh().getElementTypeID(elem);

      _n_qps[eid] = _q_points(sid, elem_type_id).size();
      _qp_offset[eid] = _n_subdomain_qps_with_ghosts[sid];
      _n_subdomain_qps_with_ghosts[sid] += _n_qps[eid];
      _elem_property_idx[eid] = _n_elem_properties_with_ghosts[sid]++;

      for (const auto side : elem->side_index_range())
        _n_qps_face(side, eid) = _q_points_face(sid, elem_type_id)[side].size();
    }
  else
    for (const auto & [elem, eid] : kokkosMesh().getGhostElemIdMapping())
    {
      const auto sid = kokkosMesh().getContiguousSubdomainID(elem->subdomain_id());
      const auto elem_type_id = kokkosMesh().getElementTypeID(elem);

      // Ghost volume geometry is computed directly in a device kernel, but its quadrature count is
      // needed to average trial gradients for interface Jacobian columns.
      _n_qps[eid] = _q_points(sid, elem_type_id).size();

      for (const auto side : elem->side_index_range())
        _n_qps_face(side, eid) = _q_points_face(sid, elem_type_id)[side].size();
    }

  for (auto boundary : _material_boundaries)
    for (auto elem_id : _mesh.getBoundaryActiveSemiLocalElemIds(boundary))
    {
      auto elem = _mesh.elemPtr(elem_id);

      if (elem->processor_id() == _problem.processor_id())
      {
        auto sid = kokkosMesh().getContiguousSubdomainID(elem->subdomain_id());
        auto eid = kokkosMesh().getContiguousElementID(elem);

        // Allocate properties for every side carrying the material boundary.
        for (const auto side : elem->side_index_range())
        {
          const auto boundary_ids_on_side = _mesh.getBoundaryIDs(elem, side);
          if (std::find(boundary_ids_on_side.begin(), boundary_ids_on_side.end(), boundary) ==
              boundary_ids_on_side.end())
            continue;

          if (_qp_offset_face(side, eid) == libMesh::DofObject::invalid_id)
          {
            _qp_offset_face(side, eid) = _n_subdomain_qps_face[sid];
            _n_subdomain_qps_face[sid] += _n_qps_face(side, eid);

            _elem_face_property_idx(side, eid) = _n_elem_face_properties[sid];
            ++_n_elem_face_properties[sid];
          }

          const auto neighbor = elem->neighbor_ptr(side);
          // An off-process neighbor is addressable only if this rank holds a copy of it, which
          // KokkosMesh does only when element-side geometry data has been requested. Without that
          // request the ghost element ID does not exist, so such a neighbor is left to the rank
          // that owns it to register its own side.
          if (neighbor && neighbor != libMesh::remote_elem &&
              (neighbor->processor_id() == _problem.processor_id() ||
               kokkosMesh().getGhostElemIdMapping().count(neighbor)))
          {
            const auto neighbor_side = neighbor->which_neighbor_am_i(elem);
            const auto neighbor_sid =
                kokkosMesh().getContiguousSubdomainID(neighbor->subdomain_id());
            const auto neighbor_eid = kokkosMesh().getContiguousElementID(neighbor);

            if (_qp_offset_face(neighbor_side, neighbor_eid) == libMesh::DofObject::invalid_id)
            {
              _qp_offset_face(neighbor_side, neighbor_eid) = _n_subdomain_qps_face[neighbor_sid];
              _n_subdomain_qps_face[neighbor_sid] += _n_qps_face(neighbor_side, neighbor_eid);

              _elem_face_property_idx(neighbor_side, neighbor_eid) =
                  _n_elem_face_properties[neighbor_sid];
              ++_n_elem_face_properties[neighbor_sid];
            }
          }
        }
      }
    }

  _q_points.copyToDeviceNested();
  _q_points_face.copyToDeviceNested();
  _weights.copyToDeviceNested();
  _weights_face.copyToDeviceNested();

  _n_qps.copyToDevice();
  _n_qps_face.copyToDevice();
  _n_subdomain_qps.copyToDevice();
  _n_subdomain_qps_with_ghosts.copyToDevice();
  _n_subdomain_qps_face.copyToDevice();
  _n_elem_properties_with_ghosts.copyToDevice();
  _qp_offset.copyToDevice();
  _elem_property_idx.copyToDevice();
  _qp_offset_face.copyToDevice();

  _elem_face_property_idx.copyToDevice();
  _n_elem_face_properties.copyToDevice();
}

void
Assembly::certifyAffineSubdomains()
{
  // The certificate belongs to the mesh and quadrature of this assembly initialization.
  _subdomain_affine.destroy();
  _affine_inv_jacobian.destroy();
  _affine_jxw.destroy();
  _affine_qp_offset.destroy();

  if ((_dimension != 2 && _dimension != 3) || _problem.haveDisplaced() ||
      _problem.adaptivity().isOn())
    return;

  // Allow roundoff in coordinate differences and box extents, scaled separately on each axis.
  // Use the same relative threshold to reject boxes with a nearly singular aspect ratio.
  // The value matches the protected Elem::affine_tol (TOLERANCE^2) that libMesh uses in
  // Elem::has_affine_map(). It is relative to the element extent h, not to the coordinate
  // magnitude |x|, so coordinate roundoff eps * |x| passes only while |x| / h stays below about
  // 1e3. Meshes farther from the origin relative to their element size are not certified and keep
  // the per-point map.
  constexpr Real rel_tol = libMesh::TOLERANCE * libMesh::TOLERANCE;
  const unsigned int dim = _dimension;
  const auto elem_type = dim == 2 ? libMesh::QUAD4 : libMesh::HEX8;
  // QUAD4 and HEX8 share the vertex numbering of the bottom face, so nodes 1, 3 and 4 lie on the
  // reference x, y and z axes through node 0.
  constexpr std::array<unsigned int, 3> axis_nodes = {1, 3, 4};
  const auto & ref_elem = libMesh::ReferenceElem::get(elem_type);
  // Offsets from node 0 in units of the element extents. Components beyond the mesh dimension
  // stay zero: a 2D element must keep the out-of-plane coordinate of node 0.
  std::vector<Point> ref_offsets(ref_elem.n_vertices());
  for (const auto n : index_range(ref_offsets))
    for (const auto d : make_range(dim))
      ref_offsets[n](d) = 0.5 * (ref_elem.point(n)(d) + 1.0);

  const auto num_subdomains = kokkosMesh().getNumSubdomains();
  std::vector<int> eligible(num_subdomains, 0);
  std::vector<dof_id_type> local_count(num_subdomains, 0);
  std::vector<Real> min_extent(3 * num_subdomains, std::numeric_limits<Real>::max());
  std::vector<Real> max_extent(3 * num_subdomains, 0.0);
  std::vector<unsigned int> elem_type_ids(num_subdomains, libMesh::invalid_uint);

  for (const auto sid : make_range(num_subdomains))
    eligible[sid] = _coord_type[sid] == Moose::COORD_XYZ;

  auto checkElem = [&](const Elem * elem, const bool is_local)
  {
    const auto sid = kokkosMesh().getContiguousSubdomainID(elem->subdomain_id());
    if (!eligible[sid])
      return;

    if (elem->type() != elem_type || elem->p_level() != 0 ||
        elem->mapping_type() != libMesh::LAGRANGE_MAP)
    {
      eligible[sid] = 0;
      return;
    }

    // Extents beyond the mesh dimension stay zero.
    const auto & origin = elem->point(0);
    Point h;
    for (const auto d : make_range(dim))
      h(d) = elem->point(axis_nodes[d])(d) - origin(d);
    Real h_max = 0;
    Real h_min = std::numeric_limits<Real>::max();
    for (const auto d : make_range(dim))
    {
      h_max = std::max(h_max, h(d));
      h_min = std::min(h_min, h(d));
    }
    if (!(h_min > 0) || !std::isfinite(h_max) || h_min <= rel_tol * h_max)
    {
      eligible[sid] = 0;
      return;
    }

    // Match the oriented reference vertices, including the cross-axis coordinates. Coordinates
    // beyond the mesh dimension have no extent of their own and are compared against h_max.
    for (const auto n : index_range(ref_offsets))
      for (const auto d : make_range(3))
        if (!(std::abs((elem->point(n)(d) - origin(d)) - ref_offsets[n](d) * h(d)) <=
              rel_tol * (d < dim ? h(d) : h_max)))
        {
          eligible[sid] = 0;
          return;
        }

    for (const auto d : make_range(dim))
    {
      const auto index = 3 * sid + d;
      min_extent[index] = std::min(min_extent[index], h(d));
      max_extent[index] = std::max(max_extent[index], h(d));
      if (max_extent[index] - min_extent[index] > rel_tol * max_extent[index])
      {
        eligible[sid] = 0;
        return;
      }
    }

    auto & elem_type_id = elem_type_ids[sid];
    if (elem_type_id == libMesh::invalid_uint)
    {
      elem_type_id = kokkosMesh().getElementTypeID(elem);
      // A single reference rule is cached per subdomain and element type/p-level.
      const auto & points = _q_points(sid, elem_type_id);
      const auto & weights = _weights(sid, elem_type_id);
      if (!weights.size() || points.size() != weights.size())
        eligible[sid] = 0;
      else
        for (const auto qp : make_range(weights.size()))
        {
          const auto & xi = points[qp];
          if (!std::isfinite(xi(0)) || !std::isfinite(xi(1)) || !std::isfinite(xi(2)) ||
              !std::isfinite(weights[qp]))
          {
            eligible[sid] = 0;
            break;
          }
        }
    }

    if (is_local)
      ++local_count[sid];
  };

  for (const auto * elem : *_mesh.getActiveLocalElementRange())
    checkElem(elem, true);

  for (const auto & [elem, _] : kokkosMesh().getGhostElemIdMapping())
    checkElem(elem, false);

  _problem.comm().min(eligible);
  if (std::any_of(eligible.begin(), eligible.end(), [](const int candidate) { return candidate; }))
  {
    // Reduce the bounds of all inspected elements, then use the same extents on every rank.
    _problem.comm().min(min_extent);
    _problem.comm().max(max_extent);
  }

  std::vector<dof_id_type> counts = {0, kokkosMesh().getNumLocalElements()};
  for (const auto sid : make_range(num_subdomains))
  {
    const auto elem_type_id = elem_type_ids[sid];
    if (!eligible[sid] || elem_type_id == libMesh::invalid_uint)
      continue;

    const auto offset = 3 * sid;
    const Point h(max_extent[offset], max_extent[offset + 1], max_extent[offset + 2]);
    bool uniform = true;
    Real det_j = 1;
    Real33 inv_j(0.0);
    for (const auto d : make_range(dim))
    {
      uniform &= h(d) - min_extent[offset + d] <= rel_tol * h(d);
      det_j *= 0.5 * h(d);
      inv_j(d, d) = 2 / h(d);
      uniform &= std::isfinite(inv_j(d, d));
    }
    if (!uniform || !(det_j > 0) || !std::isfinite(det_j))
      continue;

    if (!_subdomain_affine.size())
    {
      _subdomain_affine.create(num_subdomains);
      _subdomain_affine = false;
      _affine_inv_jacobian.create(num_subdomains);
      _affine_jxw.create(num_subdomains);
      _affine_qp_offset.create(num_subdomains);
    }

    _subdomain_affine[sid] = true;
    _affine_inv_jacobian[sid] = inv_j;

    const auto & weights = _weights(sid, elem_type_id);
    const auto & points = _q_points(sid, elem_type_id);
    _affine_jxw[sid].create(weights.size());
    _affine_qp_offset[sid].create(points.size());
    for (const auto qp : make_range(weights.size()))
    {
      _affine_jxw[sid][qp] = det_j * weights[qp];
      const auto & xi = points[qp];
      // h is zero beyond the mesh dimension, so those offsets vanish.
      _affine_qp_offset[sid][qp] =
          Real3(0.5 * (xi(0) + 1.0) * h(0), 0.5 * (xi(1) + 1.0) * h(1), 0.5 * (xi(2) + 1.0) * h(2));
    }

    counts[0] += local_count[sid];
  }

  _problem.comm().sum(counts);
  if (counts[0])
    _problem.console() << "Kokkos assembly shares the affine " << (dim == 2 ? "QUAD4" : "HEX8")
                       << " volume physical map of " << counts[0] << " of " << counts[1]
                       << " elements." << std::endl;

  if (_subdomain_affine.size())
  {
    _subdomain_affine.copyToDevice();
    _affine_inv_jacobian.copyToDevice();
    _affine_jxw.copyToDeviceNested();
    _affine_qp_offset.copyToDeviceNested();
  }
}

void
Assembly::initShape()
{
  // Generate the list of unique FE types

  std::set<FEType> fe_types;

  auto getFETypes = [&](::System & system)
  {
    for (const auto var : make_range(system.n_vars()))
    {
      const auto fe_type = system.variable_type(var);
      const auto field_type = FEInterface::field_type(fe_type);

      if (field_type == libMesh::TYPE_VECTOR)
      {
        if (fe_type.family != libMesh::LAGRANGE_VEC)
          mooseError("Kokkos currently only supports LAGRANGE_VEC for vector FE families.");
      }
      else
      {
        if (fe_type.family != libMesh::LAGRANGE && fe_type.family != libMesh::L2_LAGRANGE &&
            fe_type.family != libMesh::MONOMIAL && fe_type.family != libMesh::SCALAR)
          mooseError("Kokkos currently only supports LAGRANGE, L2_LAGRNAGE, MONOMIAL, SCALAR for "
                     "scalar FE families.");
      }

      fe_types.insert(fe_type);
    }
  };

  for (const auto nl : make_range(_problem.numNonlinearSystems()))
    getFETypes(_problem.getNonlinearSystemBase(nl).system());

  for (const auto linear : make_range(_problem.numLinearSystems()))
    getFETypes(_problem.getLinearSystem(linear).system());

  getFETypes(_problem.getAuxiliarySystem().system());

  _fe_type_map.clear();

  for (auto & fet : fe_types)
    _fe_type_map[fet] = _fe_type_map.size();

  _is_vector_fe_type.create(_fe_type_map.size());

  for (auto & [fe_type, fe_type_id] : _fe_type_map)
    _is_vector_fe_type[fe_type_id] = FEInterface::field_type(fe_type) == libMesh::TYPE_VECTOR;

  _is_vector_fe_type.copyToDevice();

  // Cache reference shape data

  const auto num_subdomains = kokkosMesh().getNumSubdomains();
  const auto num_elem_types = kokkosMesh().getNumLocalElementTypes();

  _phi.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _phi_face.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _grad_phi.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _grad_phi_face.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _vector_phi.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _vector_phi_face.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _vector_grad_phi.create(num_subdomains, num_elem_types, _fe_type_map.size());
  _vector_grad_phi_face.create(num_subdomains, num_elem_types, _fe_type_map.size());

  _map_phi.create(num_subdomains, num_elem_types);
  _map_phi_face.create(num_subdomains, num_elem_types);
  _map_psi_face.create(num_subdomains, num_elem_types);
  _map_grad_phi.create(num_subdomains, num_elem_types);
  _map_grad_phi_face.create(num_subdomains, num_elem_types);
  _map_grad_psi_face.create(num_subdomains, num_elem_types);

  _normal_dx_dxi.create(num_subdomains, num_elem_types);
  _normal_dx_deta.create(num_subdomains, num_elem_types);

  _n_dofs.create(num_elem_types, _fe_type_map.size());
  _n_dofs = 0;

  auto buildReferenceElem = [](const libMesh::ElemType elem_type, const unsigned int p_level)
  {
    const auto & reference_elem = libMesh::ReferenceElem::get(elem_type);
    auto elem = libMesh::Elem::build(elem_type);

    for (const auto node : elem->node_index_range())
      elem->set_node(node, const_cast<libMesh::Node *>(reference_elem.node_ptr(node)));

    elem->set_p_level(p_level);
    return elem;
  };

  for (auto subdomain : _mesh.meshSubdomains())
  {
    auto sid = kokkosMesh().getContiguousSubdomainID(subdomain);

    auto & assembly = _problem.assembly(0, 0);
    auto qrule = assembly.writeableQRule(_dimension, subdomain, {});
    auto qrule_face = assembly.writeableQRuleFace(_dimension, subdomain, {});

    for (auto & [fe_type, fe_type_id] : _fe_type_map)
    {
      const bool is_vector_fe = FEInterface::field_type(fe_type) == libMesh::TYPE_VECTOR;

      std::unique_ptr<FEBase> fe;
      std::unique_ptr<FEBase> fe_face;
      std::unique_ptr<FEVectorBase> vector_fe;
      std::unique_ptr<FEVectorBase> vector_fe_face;

      if (is_vector_fe)
      {
        vector_fe = FEVectorBase::build(_dimension, fe_type);
        vector_fe_face = FEVectorBase::build(_dimension, fe_type);

        vector_fe->add_p_level_in_reinit(fe_type.p_refinement);
        vector_fe_face->add_p_level_in_reinit(fe_type.p_refinement);

        vector_fe->attach_quadrature_rule(qrule);
        vector_fe_face->attach_quadrature_rule(qrule_face);
      }
      else
      {
        fe = FEBase::build(_dimension, fe_type);
        fe_face = FEBase::build(_dimension, fe_type);

        fe->add_p_level_in_reinit(fe_type.p_refinement);
        fe_face->add_p_level_in_reinit(fe_type.p_refinement);

        fe->attach_quadrature_rule(qrule);
        fe_face->attach_quadrature_rule(qrule_face);
      }

      for (auto & [elem_type_and_p_level, elem_type_id] : kokkosMesh().getElementTypeMap())
      {
        const auto [elem_type, p_level] = elem_type_and_p_level;
        auto elem = buildReferenceElem(elem_type, p_level);

        if (is_vector_fe)
        {
          auto & phi = vector_fe->get_phi();
          auto & grad_phi = vector_fe->get_dphi();

          vector_fe->reinit(elem.get());

          _n_dofs(elem_type_id, fe_type_id) = phi.size();

          _vector_phi(sid, elem_type_id, fe_type_id).create(phi.size(), qrule->n_points());
          _vector_grad_phi(sid, elem_type_id, fe_type_id).create(phi.size(), qrule->n_points());

          for (const auto i : index_range(phi))
            for (const auto qp : make_range(qrule->n_points()))
            {
              _vector_phi(sid, elem_type_id, fe_type_id)(i, qp) = phi[i][qp];
              _vector_grad_phi(sid, elem_type_id, fe_type_id)(i, qp) = grad_phi[i][qp];
            }

          _vector_phi_face(sid, elem_type_id, fe_type_id).create(elem->n_sides());
          _vector_grad_phi_face(sid, elem_type_id, fe_type_id).create(elem->n_sides());

          for (const auto side : elem->side_index_range())
          {
            auto & phi = vector_fe_face->get_phi();
            auto & grad_phi = vector_fe_face->get_dphi();

            vector_fe_face->reinit(elem.get(), side);

            _vector_phi_face(sid, elem_type_id, fe_type_id)(side).create(phi.size(),
                                                                         qrule_face->n_points());
            _vector_grad_phi_face(sid, elem_type_id, fe_type_id)(side).create(
                phi.size(), qrule_face->n_points());

            for (const auto i : index_range(phi))
              for (const auto qp : make_range(qrule_face->n_points()))
              {
                _vector_phi_face(sid, elem_type_id, fe_type_id)(side)(i, qp) = phi[i][qp];
                _vector_grad_phi_face(sid, elem_type_id, fe_type_id)(side)(i, qp) = grad_phi[i][qp];
              }
          }
        }
        else
        {
          auto & phi = fe->get_phi();
          auto & grad_phi = fe->get_dphi();

          fe->reinit(elem.get());

          _n_dofs(elem_type_id, fe_type_id) = phi.size();

          _phi(sid, elem_type_id, fe_type_id).create(phi.size(), qrule->n_points());
          _grad_phi(sid, elem_type_id, fe_type_id).create(phi.size(), qrule->n_points());

          for (const auto i : index_range(phi))
            for (const auto qp : make_range(qrule->n_points()))
            {
              _phi(sid, elem_type_id, fe_type_id)(i, qp) = phi[i][qp];
              _grad_phi(sid, elem_type_id, fe_type_id)(i, qp) = grad_phi[i][qp];
            }

          _phi_face(sid, elem_type_id, fe_type_id).create(elem->n_sides());
          _grad_phi_face(sid, elem_type_id, fe_type_id).create(elem->n_sides());

          for (const auto side : elem->side_index_range())
          {
            auto & phi = fe_face->get_phi();
            auto & grad_phi = fe_face->get_dphi();

            fe_face->reinit(elem.get(), side);

            _phi_face(sid, elem_type_id, fe_type_id)(side).create(phi.size(),
                                                                  qrule_face->n_points());
            _grad_phi_face(sid, elem_type_id, fe_type_id)(side).create(phi.size(),
                                                                       qrule_face->n_points());

            for (const auto i : index_range(phi))
              for (const auto qp : make_range(qrule_face->n_points()))
              {
                _phi_face(sid, elem_type_id, fe_type_id)(side)(i, qp) = phi[i][qp];
                _grad_phi_face(sid, elem_type_id, fe_type_id)(side)(i, qp) = grad_phi[i][qp];
              }
          }
        }
      }
    }

    for (auto & [elem_type_and_p_level, elem_type_id] : kokkosMesh().getElementTypeMap())
    {
      const auto [elem_type, p_level] = elem_type_and_p_level;
      const auto & reference_elem = libMesh::ReferenceElem::get(elem_type);
      auto fe_type = FEType(reference_elem.default_order(), LAGRANGE);
      auto shape_deriv_ptr = libMesh::FEInterface::shape_deriv_function(fe_type, &reference_elem);

      std::unique_ptr<FEBase> fe(FEBase::build(_dimension, fe_type));
      std::unique_ptr<FEBase> fe_face(FEBase::build(_dimension, fe_type));

      fe->add_p_level_in_reinit(false);
      fe_face->add_p_level_in_reinit(false);

      fe->attach_quadrature_rule(qrule);
      fe_face->attach_quadrature_rule(qrule_face);

      auto elem = buildReferenceElem(elem_type, p_level);

      auto & phi = fe->get_phi();
      auto & grad_phi = fe->get_dphi();

      fe->reinit(elem.get());

      _map_phi(sid, elem_type_id).create(phi.size(), qrule->n_points());
      _map_grad_phi(sid, elem_type_id).create(phi.size(), qrule->n_points());

      for (const auto i : index_range(phi))
        for (const auto qp : make_range(qrule->n_points()))
        {
          _map_phi(sid, elem_type_id)(i, qp) = phi[i][qp];
          _map_grad_phi(sid, elem_type_id)(i, qp) = grad_phi[i][qp];
        }

      _map_phi_face(sid, elem_type_id).create(elem->n_sides());
      _map_grad_phi_face(sid, elem_type_id).create(elem->n_sides());
      _map_psi_face(sid, elem_type_id).create(elem->n_sides());
      _map_grad_psi_face(sid, elem_type_id).create(elem->n_sides());

      _normal_dx_dxi(sid, elem_type_id).create(elem->n_sides());
      _normal_dx_deta(sid, elem_type_id).create(elem->n_sides());

      for (const auto side : elem->side_index_range())
      {
        auto side_ptr = elem->build_side_ptr(side);

        auto & phi = fe_face->get_phi();
        auto & grad_phi = fe_face->get_dphi();

        fe_face->reinit(elem.get(), side);

        _map_phi_face(sid, elem_type_id)(side).create(phi.size(), qrule_face->n_points());
        _map_grad_phi_face(sid, elem_type_id)(side).create(phi.size(), qrule_face->n_points());

        for (const auto i : index_range(phi))
          for (const auto qp : make_range(qrule_face->n_points()))
          {
            _map_phi_face(sid, elem_type_id)(side)(i, qp) = phi[i][qp];
            _map_grad_phi_face(sid, elem_type_id)(side)(i, qp) = grad_phi[i][qp];
          }

        auto & psi = fe_face->get_fe_map().get_psi();
        auto & dpsidxi = fe_face->get_fe_map().get_dpsidxi();
        auto & dpsideta = fe_face->get_fe_map().get_dpsideta();

        _map_psi_face(sid, elem_type_id)(side).create(psi.size(), qrule_face->n_points());
        _map_grad_psi_face(sid, elem_type_id)(side).create(psi.size(), qrule_face->n_points());

        for (const auto i : index_range(psi))
          for (const auto qp : make_range(qrule_face->n_points()))
          {
            _map_psi_face(sid, elem_type_id)(side)(i, qp) = psi[i][qp];
            if (elem->dim() > 1)
              _map_grad_psi_face(sid, elem_type_id)(side)(i, qp)(0) = dpsidxi[i][qp];
            if (elem->dim() > 2)
              _map_grad_psi_face(sid, elem_type_id)(side)(i, qp)(1) = dpsideta[i][qp];
          }

        _normal_dx_dxi(sid, elem_type_id)(side).create(phi.size(), qrule_face->n_points());
        _normal_dx_deta(sid, elem_type_id)(side).create(phi.size(), qrule_face->n_points());

        for (const auto qp : make_range(qrule_face->n_points()))
        {
          Point reference_point;

          if (_dimension == 1)
            reference_point = side ? Point(1) : Point(-1);
          else if (_dimension == 2)
            for (const auto i : index_range(psi))
              reference_point.add_scaled(side_ptr->point(i), psi[i][qp]);

          for (const auto i : index_range(phi))
          {
            if (_dimension < 3)
              _normal_dx_dxi(sid, elem_type_id)(side)(i, qp) =
                  shape_deriv_ptr(fe_type, elem.get(), i, 0, reference_point, false);
            if (_dimension == 2)
              _normal_dx_deta(sid, elem_type_id)(side)(i, qp) =
                  shape_deriv_ptr(fe_type, elem.get(), i, 1, reference_point, false);
          }
        }
      }
    }
  }

  _phi.copyToDeviceNested();
  _phi_face.copyToDeviceNested();
  _grad_phi.copyToDeviceNested();
  _grad_phi_face.copyToDeviceNested();
  _vector_phi.copyToDeviceNested();
  _vector_phi_face.copyToDeviceNested();
  _vector_grad_phi.copyToDeviceNested();
  _vector_grad_phi_face.copyToDeviceNested();

  _map_phi.copyToDeviceNested();
  _map_phi_face.copyToDeviceNested();
  _map_psi_face.copyToDeviceNested();
  _map_grad_phi.copyToDeviceNested();
  _map_grad_phi_face.copyToDeviceNested();
  _map_grad_psi_face.copyToDeviceNested();

  _normal_dx_dxi.copyToDeviceNested();
  _normal_dx_deta.copyToDeviceNested();

  _n_dofs.copyToDevice();
}

void
Assembly::cachePhysicalMap()
{
  const auto num_subdomains = kokkosMesh().getNumSubdomains();
  const auto num_elems = kokkosMesh().getNumLocalElements();

  _jacobian.create(num_subdomains);
  _jxw.create(num_subdomains);
  _xyz.create(num_subdomains);

  bool needs_device_cache = false;
  for (auto subdomain : _mesh.meshSubdomains())
  {
    auto sid = kokkosMesh().getContiguousSubdomainID(subdomain);
    if (hasSharedAffinePhysicalMap(sid))
      continue;

    const auto n_qps = _n_subdomain_qps[sid];
    _jacobian[sid].createDevice(n_qps);
    _jxw[sid].createDevice(n_qps);
    _xyz[sid].createDevice(n_qps);
    needs_device_cache |= n_qps > 0;
  }

  _jacobian.copyToDeviceNested();
  _jxw.copyToDeviceNested();
  _xyz.copyToDeviceNested();

  if (needs_device_cache && num_elems > 0)
  {
    ::Kokkos::RangePolicy<ExecSpace, ::Kokkos::IndexType<ThreadID>> policy(0, num_elems);
    ::Kokkos::parallel_for(policy, *this);
    ::Kokkos::fence();
  }
}

KOKKOS_FUNCTION void
Assembly::operator()(const ThreadID tid) const
{
  auto info = kokkosMesh().getElementInfo(tid);
  if (hasSharedAffinePhysicalMap(info.subdomain))
    return;

  const auto offset = getQpOffset(info);
  for (unsigned int qp = 0; qp < getNumQps(info); ++qp)
    computePhysicalMap(info,
                       qp,
                       &_jacobian[info.subdomain][offset + qp],
                       &_jxw[info.subdomain][offset + qp],
                       &_xyz[info.subdomain][offset + qp]);
}

} // namespace Moose::Kokkos
