//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "KokkosSCZMStabilizationData.h"

#include "BoundaryShortestDistanceToSurface.h"
#include "FEProblemBase.h"
#include "KokkosInterfaceDatum.h"
#include "MaterialBase.h"
#include "SCZMNEML2TrialTractionProvider.h"

#ifdef NEML2_ENABLED
#include "MooseException.h"
#include "NEML2BatchIndexGenerator.h"
#include "NEML2ModelExecutor.h"
#include "NEML2ToKokkosMaterialProperty.h"
#endif

#include "libmesh/fe_map.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>

registerKokkosInterfaceUserObject("ShiftedBoundaryMethodApp", KokkosSCZMStabilizationData);

InputParameters
KokkosSCZMStabilizationData::validParams()
{
  auto params = Moose::Kokkos::InterfaceUserObject::validParams();
  params.addRequiredCoupledVar("displacements", "The displacement variables.");
  params.addParam<std::string>("base_name", "Material property base name.");
  params.addParam<MooseEnum>("strain",
                             MooseEnum("SMALL FINITE", "FINITE"),
                             "Kinematics of the cohesive zone. SMALL uses the fixed reference "
                             "rotation and no area change.");
  params.addParam<bool>("no_shifted", false, "Disable shifted geometry.");
  params.addParam<UserObjectName>("sbm_distance_uo", "Surrogate-interface mapping provider.");
  params.addParam<MooseEnum>("stress_recovery",
                             MooseEnum("none element_linear", "none"),
                             "Optional element-local affine recovery of adjacent PK1 stress.");
  params.addParam<MaterialPropertyName>("stress", "pk1_stress", "Interface PK1 stress.");
  params.addParam<MaterialPropertyName>(
      "tangent",
      "pk1_jacobian",
      "Interface derivative d(PK1)/d(F), whose normal stiffness sets the stabilization beta "
      "without recovery.");
  params.addParam<MaterialPropertyName>(
      "volume_stress", "pk1_stress", "Volume PK1 stress used by affine recovery.");
  params.addParam<MaterialPropertyName>(
      "volume_tangent",
      "dpk1_d_grad_u",
      "Complete volume derivative d(PK1)/d(grad(u)) used by affine recovery.");
  SCZMWeightedTractionStabilization::addParams(params);
  params.set<ExecFlagEnum>("execute_on", true) = {EXEC_NONE};
  params.addClassDescription(
      "Produces the shared Kokkos prepass data for weighted-traction shifted cohesive zones.");
  return params;
}

KokkosSCZMStabilizationData::KokkosSCZMStabilizationData(const InputParameters & parameters)
  : Moose::Kokkos::InterfaceUserObject(parameters),
    _ndisp(coupledComponents("displacements")),
    _finite_strain(getParam<MooseEnum>("strain") == "FINITE"),
    _shifted(!getParam<bool>("no_shifted")),
    _element_linear_recovery(getParam<MooseEnum>("stress_recovery") == "element_linear"),
    _settings(SCZMWeightedTractionStabilization::settings(*this)),
    _sbm_distance_uo(isParamValid("sbm_distance_uo")
                         ? &getUserObject<BoundaryShortestDistanceToSurface>("sbm_distance_uo")
                         : nullptr),
    _restartable_stabilization_beta(
        declareRestartableData<std::vector<Real>>("stabilization_beta")),
    _restartable_primary_weight(
        declareRestartableData<std::vector<Real>>("stabilization_primary_weight")),
    _restartable_candidate_side_scale(
        declareRestartableData<std::vector<Real>>("stabilization_candidate_side_scale")),
    _restartable_side_scale(declareRestartableData<std::vector<Real>>("stabilization_side_scale")),
    // Recoverable like the problem time step it is compared with: a restart resets both, so the
    // first restarted step promotes the candidate scales of the checkpointed converged state
    _stabilization_step(declareRecoverableData<int>("stabilization_step", 0)),
    _beta_initialized(declareRestartableData<bool>("beta_initialized", false))
{
  if (!_settings.enabled)
    paramError("stabilization",
               "The shared stabilization producer requires weighted stabilization.");
  if (_ndisp != _fe_problem.mesh().dimension() || _ndisp < 1 || _ndisp > 3)
    paramError("displacements", "One, two, or three displacements matching the mesh are required.");
  if (_shifted && !_sbm_distance_uo)
    paramError("sbm_distance_uo", "This parameter is required unless 'no_shifted = true'.");
  if (_element_linear_recovery && !_shifted)
    paramError("stress_recovery", "'element_linear' requires the true-interface mapping.");
  if (_element_linear_recovery && !_finite_strain)
    paramError("stress_recovery", "'element_linear' requires finite strain.");

  const auto prefix = isParamValid("base_name") && !getParam<std::string>("base_name").empty()
                          ? getParam<std::string>("base_name") + "_"
                          : "";
  if (_element_linear_recovery)
  {
    auto & volume_data = _fe_problem.getKokkosMaterialData(Moose::BLOCK_MATERIAL_DATA, this);
    const auto volume_stress_name = prefix + getParam<MaterialPropertyName>("volume_stress");
    _volume_stress = getKokkosMaterialPropertyByName<Real, 2>(volume_stress_name, volume_data);
    _fe_problem.getKokkosMaterialPropertyStorage().requestGhostedProperty(volume_stress_name);
    const auto volume_tangent_name = prefix + getParam<MaterialPropertyName>("volume_tangent");
    _volume_tangent = getKokkosMaterialPropertyByName<Real, 4>(volume_tangent_name, volume_data);
    _fe_problem.getKokkosMaterialPropertyStorage().requestGhostedProperty(volume_tangent_name);
  }
  else
  {
    const auto stress_name = prefix + getParam<MaterialPropertyName>("stress");
    _stress = getKokkosMaterialPropertyByName<Real, 2>(stress_name);
    _stress_neighbor = getKokkosNeighborMaterialPropertyByName<Real, 2>(stress_name);
    const auto tangent_name = prefix + getParam<MaterialPropertyName>("tangent");
    _tangent = getKokkosMaterialPropertyByName<Real, 4>(tangent_name);
    _tangent_neighbor = getKokkosNeighborMaterialPropertyByName<Real, 4>(tangent_name);
  }

  _displacement_jump_global =
      getKokkosMaterialPropertyByName<Real, 1>(prefix + "displacement_jump_global");
  _czm_total_rotation = getKokkosMaterialPropertyByName<Real, 2>(prefix + "czm_total_rotation");
  if (_finite_strain)
  {
    _czm_reference_rotation =
        getKokkosMaterialPropertyByName<Real, 2>(prefix + "czm_reference_rotation");
    _czm_rotation = getKokkosMaterialPropertyByName<Real, 2>(prefix + "czm_rotation");
    _F_czm = getKokkosMaterialPropertyByName<Real, 2>(prefix + "F_czm");
  }

  if (_sbm_distance_uo)
    _fe_problem.addKokkosMeshInitializationHook(
        std::bind(&KokkosSCZMStabilizationData::initializeSurrogateInterfaceMapping, this));
}

KokkosSCZMStabilizationData::KokkosSCZMStabilizationData(const KokkosSCZMStabilizationData & object)
  : Moose::Kokkos::InterfaceUserObject(object),
    _ndisp(object._ndisp),
    _finite_strain(object._finite_strain),
    _shifted(object._shifted),
    _element_linear_recovery(object._element_linear_recovery),
    _settings(object._settings),
    _sbm_distance_uo(object._sbm_distance_uo),
    _true_normals(object._true_normals),
    _surrogate_distance_vectors(object._surrogate_distance_vectors),
    _face_qp_offsets(object._face_qp_offsets),
    _bulk_traction(object._bulk_traction),
    _stabilization_beta(object._stabilization_beta),
    _restartable_stabilization_beta(object._restartable_stabilization_beta),
    _primary_weight(object._primary_weight),
    _restartable_primary_weight(object._restartable_primary_weight),
    _candidate_side_scale(object._candidate_side_scale),
    _restartable_candidate_side_scale(object._restartable_candidate_side_scale),
    _restartable_side_scale(object._restartable_side_scale),
    _stabilization_step(object._stabilization_step),
    _initial_stabilization(object._initial_stabilization),
    _stabilized_traction(object._stabilized_traction),
    _auxiliary_jump(object._auxiliary_jump),
    _robin_W(object._robin_W),
    _inverse_robin_tangent(object._inverse_robin_tangent),
    _robin_weighted_dF(object._robin_weighted_dF),
    _recovery_accessor(object._recovery_accessor),
    _displacement_jump_global(object._displacement_jump_global),
    _czm_total_rotation(object._czm_total_rotation),
    _czm_reference_rotation(object._czm_reference_rotation),
    _czm_rotation(object._czm_rotation),
    _F_czm(object._F_czm),
    _stress(object._stress),
    _stress_neighbor(object._stress_neighbor),
    _tangent(object._tangent),
    _tangent_neighbor(object._tangent_neighbor),
    _volume_stress(object._volume_stress),
    _volume_tangent(object._volume_tangent),
    _trial_provider(object._trial_provider),
    _mapping_ready(object._mapping_ready),
    _recovery_initialized(object._recovery_initialized),
    _beta_initialized(object._beta_initialized),
    _bulk_and_robin_valid(object._bulk_and_robin_valid),
    _robin_tangents_valid(object._robin_tangents_valid),
    _need_tangents(object._need_tangents),
    _prepass_failure(object._prepass_failure)
{
}

void
KokkosSCZMStabilizationData::initializeSurrogateInterfaceMapping()
{
  const auto & mapping = _sbm_distance_uo->registerKokkosSurrogateInterfaceMapping(
      boundaryIDs(), kokkosInterfaceFaces());
  _true_normals = mapping.true_normals;
  _surrogate_distance_vectors = mapping.surrogate_distance_vectors;
  _mapping_ready = true;
}

void
KokkosSCZMStabilizationData::initialSetup()
{
  Moose::Kokkos::InterfaceUserObject::initialSetup();
  allocateArrays();
  findTrialTractionProvider();
}

void
KokkosSCZMStabilizationData::findTrialTractionProvider()
{
  const auto prefix = isParamValid("base_name") && !getParam<std::string>("base_name").empty()
                          ? getParam<std::string>("base_name") + "_"
                          : "";
  const auto traction_name = prefix + "interface_traction";
  const MaterialBase * supplier = nullptr;
  for (const auto & material : _fe_problem.getKokkosMaterialsWarehouse().getActiveObjects())
  {
    if (!material->getSuppliedItems().count(traction_name))
      continue;
    const auto & material_boundaries = material->boundaryIDs();
    if (std::none_of(boundaryIDs().begin(),
                     boundaryIDs().end(),
                     [&](const auto id) { return material_boundaries.count(id); }))
      continue;
    if (supplier && supplier != material.get())
      mooseError("Weighted traction stabilization on '",
                 name(),
                 "' found two materials supplying '",
                 traction_name,
                 "' on its interface: '",
                 supplier->name(),
                 "' and '",
                 material->name(),
                 "'.");
    supplier = material.get();
  }
  if (!supplier)
    mooseError("Weighted traction stabilization on '",
               name(),
               "' found no Kokkos material supplying '",
               traction_name,
               "' on its interface.");
#ifdef NEML2_ENABLED
  // A NEML2 cohesive model is evaluated at trial jumps by replacing its local-jump input
  if (const auto * const neml2_supplier =
          dynamic_cast<const NEML2ToKokkosSideVectorMaterialProperty *>(supplier))
  {
    if (neml2_supplier->isParamValid("neml2_input_derivative") ||
        neml2_supplier->isParamValid("neml2_parameter_derivative"))
      mooseError("Weighted traction stabilization on '",
                 name(),
                 "' requires '",
                 traction_name,
                 "' to be a NEML2 output, but '",
                 supplier->name(),
                 "' retrieves a derivative.");
    const auto & executor = neml2_supplier->neml2Executor();
    const auto jump_name = prefix + "interface_displacement_jump";
    std::string jump_input;
    try
    {
      jump_input = executor.inputForMaterialProperty(jump_name);
    }
    catch (const MooseException & e)
    {
      mooseError(e.what());
    }
    if (jump_input.empty())
      mooseError("Weighted traction stabilization on '",
                 name(),
                 "' requires the NEML2 model of '",
                 executor.name(),
                 "' to gather its cohesive jump from the material property '",
                 jump_name,
                 "'.");
    const auto & generator = _fe_problem.getUserObject<NEML2BatchIndexGenerator>(
        executor.getParam<UserObjectName>("batch_index_generator"));
    // The provider publishes the evaluation at the auxiliary jump of a model with history
    auto & mutable_executor = _fe_problem.getUserObject<NEML2ModelExecutor>(executor.name());
    _owned_trial_provider = std::make_unique<SCZMNEML2TrialTractionProvider>(
        mutable_executor, generator, jump_input, neml2_supplier->neml2OutputName());
    _trial_provider = _owned_trial_provider.get();
  }
  else
#endif
    _trial_provider = dynamic_cast<const SCZMTrialTractionProvider *>(supplier);
  if (!_trial_provider)
    mooseError("Weighted traction stabilization requires the traction-separation material '",
               supplier->name(),
               "' (",
               supplier->type(),
               ") to evaluate its cohesive law at trial jumps, which it does not support.");
  _trial_provider->checkStabilizationLaw(*this);
}

void
KokkosSCZMStabilizationData::allocateArrays()
{
  dof_id_type n_qps = 0;
  _face_qp_offsets.create(_fe_problem.mesh().getMaxSidesPerElem(),
                          kokkosMesh().getNumLocalAndPossiblyOneNeighborLayerGhostElements());
  _face_qp_offsets = libMesh::DofObject::invalid_id;
  for (const auto & face : kokkosInterfaceFaces())
  {
    n_qps = std::max(n_qps, face.qp_map_offset + face.n_qps);
    _face_qp_offsets(face.side, face.elem) = face.qp_map_offset;
  }
  _face_qp_offsets.copyToDevice();
  _bulk_traction.create(n_qps);
  _stabilized_traction.create(n_qps);
  _auxiliary_jump.create(n_qps);
  _robin_W.create(n_qps);
  _inverse_robin_tangent.create(n_qps);
  if (_finite_strain)
    _robin_weighted_dF.create(n_qps, 27);
  _prepass_failure.create(1);
  _stabilization_beta.create(n_qps);
  _primary_weight.create(n_qps);
  if (_settings.timestep_update)
    _candidate_side_scale.create(2 * n_qps);
  if (_beta_initialized)
  {
    if (_restartable_stabilization_beta.size() != n_qps ||
        _restartable_primary_weight.size() != n_qps)
      mooseError("Recovered SCZM stabilization parameter size does not match the interface QP "
                 "layout.");
    if (_settings.timestep_update && (_restartable_candidate_side_scale.size() != 2 * n_qps ||
                                      _restartable_side_scale.size() != 2 * n_qps))
      mooseError("Recovered SCZM stabilization side scales do not match the interface QP layout; "
                 "'stabilization_update = timestep' cannot restart from a run without it.");
    for (const auto i : index_range(_restartable_stabilization_beta))
    {
      _stabilization_beta(i) = _restartable_stabilization_beta[i];
      _primary_weight(i) = _restartable_primary_weight[i];
    }
    _stabilization_beta.copyToDevice();
    _primary_weight.copyToDevice();
  }
}

void
KokkosSCZMStabilizationData::timestepSetup()
{
  Moose::Kokkos::InterfaceUserObject::timestepSetup();

  if (!_settings.timestep_update || !_beta_initialized)
    return;

  if (_fe_problem.timeStep() > _stabilization_step)
  {
    updateStabilizationParameters();
    _initial_stabilization = false;
  }
  else if (_initial_stabilization)
  {
    // A retry before the first accepted step must use the retry's initial tangent. It can depend
    // on the trial time through the time increment or a preset boundary displacement.
    _beta_initialized = false;
    invalidateAssemblyCache();
  }
}

void
KokkosSCZMStabilizationData::updateStabilizationParameters()
{
  // A side whose latest normal stiffness is not positive (e.g. a softening bulk) cannot set a
  // Robin scale; it keeps the scale it last contributed
  for (const auto i : index_range(_restartable_side_scale))
  {
    const Real candidate = _restartable_candidate_side_scale[i];
    if (candidate > 0.0 && std::isfinite(candidate))
      _restartable_side_scale[i] = candidate;
  }
  for (const auto i : index_range(_stabilization_beta))
  {
    const auto parameters = Moose::Kokkos::SCZM::automaticStabilization(
        _settings.gamma, _restartable_side_scale[2 * i], _restartable_side_scale[2 * i + 1]);
    _stabilization_beta(i) = parameters.beta;
    _primary_weight(i) = parameters.primary_weight;
  }
  adjustStabilizationParameters();
  for (const auto i : index_range(_stabilization_beta))
    if (!(_stabilization_beta(i) > 0.0) || !std::isfinite(_stabilization_beta(i)))
      mooseError("SCZM stabilization beta must be finite and positive; check the normal "
                 "directional bulk tangents and adjacent element volumes.");
  // Update in place: the interface kernels share these device arrays
  _stabilization_beta.copyToDevice();
  _primary_weight.copyToDevice();
  _restartable_stabilization_beta.assign(_stabilization_beta.begin(), _stabilization_beta.end());
  _restartable_primary_weight.assign(_primary_weight.begin(), _primary_weight.end());
  _stabilization_step = _fe_problem.timeStep();
  invalidateAssemblyCache();
}

void
KokkosSCZMStabilizationData::invalidateAssemblyCache()
{
  _bulk_and_robin_valid = false;
  _robin_tangents_valid = false;
}

void
KokkosSCZMStabilizationData::ensurePrepared(const bool need_tangents)
{
  // Recovery targets the true-interface point, whose distance vectors the distance user object
  // fills only on EXEC_INITIAL, after initialSetup()
  initializeRecovery();

  if (_bulk_and_robin_valid && (!need_tangents || _robin_tangents_valid))
    return;

  _need_tangents = need_tangents;
  const auto dispatch = [this]()
  {
    _prepass_dispatcher.reset();
    _prepass_dispatcher =
        Moose::Kokkos::DispatcherRegistry::build<Moose::Kokkos::InterfaceUserObject::InterfaceLoop>(
            this, type());
    _prepass_dispatcher->parallelFor(
        Moose::Kokkos::Policy(0, static_cast<Moose::Kokkos::ThreadID>(numFaces())));
    ::Kokkos::fence();
  };

  if (!_beta_initialized)
  {
    dispatch();
    _stabilization_beta.copyToHost();
    _primary_weight.copyToHost();
    adjustStabilizationParameters();
    _stabilization_beta.copyToDevice();
    _primary_weight.copyToDevice();
    for (const auto i : index_range(_stabilization_beta))
      if (!(_stabilization_beta(i) > 0.0) || !std::isfinite(_stabilization_beta(i)))
        mooseError("SCZM stabilization beta must be finite and positive; check the normal "
                   "directional bulk tangents and adjacent element volumes.");
    _restartable_stabilization_beta.assign(_stabilization_beta.begin(), _stabilization_beta.end());
    _restartable_primary_weight.assign(_primary_weight.begin(), _primary_weight.end());
    if (_settings.timestep_update)
    {
      _candidate_side_scale.copyToHost();
      _restartable_side_scale.assign(_candidate_side_scale.begin(), _candidate_side_scale.end());
      _initial_stabilization = true;
    }
    // A retry of this step after a failed solve must not adopt the scales of the failed solve
    _stabilization_step = _fe_problem.timeStep();
    _beta_initialized = true;
  }

  _prepass_failure[0] = 0;
  _prepass_failure.copyToDevice();
  dispatch();
  if (_settings.timestep_update)
  {
    // Two reals per interface QP; small next to the prepass itself
    _candidate_side_scale.copyToHost();
    _restartable_candidate_side_scale.assign(_candidate_side_scale.begin(),
                                             _candidate_side_scale.end());
  }
  _trial_provider->robinPrepass(*this);
  _prepass_failure.copyToHost();
  if (_prepass_failure[0])
  {
    invalidateAssemblyCache();
    _fe_problem.setException("Generalized SCZM Robin solve failed.");
    return;
  }

  _bulk_and_robin_valid = true;
  _robin_tangents_valid = need_tangents;
}

/// Device functor gathering the generalized Robin inputs on one interface face
struct SCZMGatherRobinInputs
{
  KokkosSCZMStabilizationData uo;
  KokkosSCZMStabilizationData::RobinInputs inputs;

  KOKKOS_FUNCTION void operator()(const Moose::Kokkos::ThreadID tid) const
  {
    uo.gatherRobinInputsFace(inputs, tid);
  }
};

/// Device functor storing the host generalized Robin result of one interface QP
struct SCZMStoreRobinResults
{
  KokkosSCZMStabilizationData uo;
  KokkosSCZMStabilizationData::RobinResults results;

  KOKKOS_FUNCTION void operator()(const Moose::Kokkos::ThreadID index) const
  {
    uo.storeRobinResult(results, index);
  }
};

void
KokkosSCZMStabilizationData::gatherRobinInputs(RobinInputs & inputs) const
{
  const auto n_qps = numQps();
  if (inputs.shifted_jump.size() != n_qps)
  {
    inputs.shifted_jump.create(n_qps);
    inputs.bulk_traction.create(n_qps);
    inputs.reference_normal.create(n_qps);
    inputs.beta.create(n_qps);
    inputs.total_rotation.create(n_qps);
    inputs.reference_rotation.create(n_qps);
    inputs.rotation.create(n_qps);
    inputs.deformation_gradient.create(n_qps);
  }

  ::Kokkos::parallel_for(Moose::Kokkos::Policy(0, static_cast<Moose::Kokkos::ThreadID>(numFaces())),
                         SCZMGatherRobinInputs{*this, inputs});
  ::Kokkos::fence();

  inputs.shifted_jump.copyToHost();
  inputs.bulk_traction.copyToHost();
  inputs.reference_normal.copyToHost();
  inputs.beta.copyToHost();
  inputs.total_rotation.copyToHost();
  inputs.reference_rotation.copyToHost();
  inputs.rotation.copyToHost();
  inputs.deformation_gradient.copyToHost();
}

KOKKOS_FUNCTION void
KokkosSCZMStabilizationData::gatherRobinInputsFace(const RobinInputs & inputs,
                                                   const Moose::Kokkos::ThreadID tid) const
{
  const auto & face = kokkosInterfaceFace(tid);
  auto primary =
      Moose::Kokkos::makePrimaryInterfaceDatum<Datum>(face, kokkosAssembly(), kokkosSystems());

  for (unsigned int qp = 0; qp < face.n_qps; ++qp)
  {
    const auto index = face.qp_map_offset + qp;
    const auto normal = _shifted ? _true_normals[index] : primary.normals(qp);
    const auto jump_property = _displacement_jump_global(primary, qp);
    const auto total_rotation_property = _czm_total_rotation(primary, qp);

    Moose::Kokkos::Real3 jump{};
    Moose::Kokkos::Real3 reference_normal{};
    Moose::Kokkos::Real33 total_rotation{};
    Moose::Kokkos::Real33 reference_rotation{};
    Moose::Kokkos::Real33 rotation{};
    Moose::Kokkos::Real33 deformation_gradient{};
    for (unsigned int i = 0; i < 3; ++i)
    {
      total_rotation(i, i) = 1.0;
      reference_rotation(i, i) = 1.0;
      rotation(i, i) = 1.0;
      deformation_gradient(i, i) = 1.0;
    }
    for (unsigned int i = 0; i < _ndisp; ++i)
    {
      jump(i) = jump_property(i);
      reference_normal(i) = normal(i);
      for (unsigned int j = 0; j < _ndisp; ++j)
        total_rotation(i, j) = total_rotation_property(i, j);
    }
    // Small strain keeps F = I and the identity rotations, as in robinFace()
    if (_finite_strain)
    {
      const auto reference_rotation_property = _czm_reference_rotation(primary, qp);
      const auto rotation_property = _czm_rotation(primary, qp);
      const auto deformation_gradient_property = _F_czm(primary, qp);
      for (unsigned int i = 0; i < _ndisp; ++i)
        for (unsigned int j = 0; j < _ndisp; ++j)
        {
          reference_rotation(i, j) = reference_rotation_property(i, j);
          rotation(i, j) = rotation_property(i, j);
          deformation_gradient(i, j) = deformation_gradient_property(i, j);
        }
    }

    inputs.shifted_jump[index] = jump;
    inputs.bulk_traction[index] = _bulk_traction[index];
    inputs.reference_normal[index] = reference_normal;
    inputs.beta[index] = _stabilization_beta(index);
    inputs.total_rotation[index] = total_rotation;
    inputs.reference_rotation[index] = reference_rotation;
    inputs.rotation[index] = rotation;
    inputs.deformation_gradient[index] = deformation_gradient;
  }
}

void
KokkosSCZMStabilizationData::storeRobinResults(const RobinResults & results) const
{
  ::Kokkos::parallel_for(Moose::Kokkos::Policy(0, static_cast<Moose::Kokkos::ThreadID>(numQps())),
                         SCZMStoreRobinResults{*this, results});
  ::Kokkos::fence();
}

KOKKOS_FUNCTION void
KokkosSCZMStabilizationData::storeRobinResult(const RobinResults & results,
                                              const dof_id_type index) const
{
  if (!results.converged[index])
  {
    ::Kokkos::atomic_exchange(&_prepass_failure[0], 1);
    return;
  }
  _stabilized_traction[index] = results.traction[index];
  _auxiliary_jump[index] = results.auxiliary_jump[index];
  if (!_need_tangents)
    return;
  _robin_W[index] = results.robin_W[index];
  _inverse_robin_tangent[index] = results.inverse_robin_tangent[index];
  // 27 = 3 x 3 x 3 entries (a, k, l) of the S-weighted d(traction_a)/d(F_kl)
  if (_finite_strain)
    for (unsigned int entry = 0; entry < 27; ++entry)
      _robin_weighted_dF(index, entry) = results.robin_weighted_dF(index, entry);
}

void
KokkosSCZMStabilizationData::initializeRecovery()
{
  if (!_element_linear_recovery || _recovery_initialized)
    return;

  TIME_SECTION("initializeRecovery", 2, "Initializing SCZM Stress Recovery");

  using CODType = Eigen::CompleteOrthogonalDecomposition<RealEigenMatrix>;
  struct CachedElementSamples
  {
    Point centroid;
    std::vector<Point> points;
    const CODType * cod = nullptr;
  };
  std::unordered_map<std::string, std::unique_ptr<CODType>> cod_cache;
  std::unordered_map<dof_id_type, CachedElementSamples> elem_sample_cache;

  using Recovery = Moose::Kokkos::SCZM::RecoveryAccessor;
  const auto & mesh = _fe_problem.mesh();
  const auto & assembly = kokkosAssembly();
  auto & recovery = _recovery_accessor;
  const auto dim = mesh.dimension();
  const auto tensor_qps = 1u << dim;
  const Real gauss = 1.0 / std::sqrt(3.0);
  // The cached reference rule is checked at roundoff, independently of physical mesh scale.
  // libMesh computes the Gauss coordinates with a few floating-point operations; 64 ulp absorbs
  // that roundoff while still rejecting any other rule, whose points differ at O(1).
  const Real rule_tol = 64 * std::numeric_limits<Real>::epsilon();
  // Per element, the sign pattern of each volume QP packed into dim bits per QP. Zero marks an
  // element without a usable rule; a valid rule has 2^dim distinct patterns, so it is never zero.
  std::unordered_map<dof_id_type, unsigned int> tensor_rules;
  std::unordered_map<dof_id_type, unsigned int> moment_rules;
  unsigned int min_rule = std::numeric_limits<unsigned int>::max();
  unsigned int max_rule = 0;
  const bool eligible_dimension = dim == _ndisp && (dim == 2 || dim == 3);
  dof_id_type n_elements = 0;

  dof_id_type n_qps = 0;
  dof_id_type n_weights = 0;
  Real maximum_amplification = 0.0;
  for (const auto & face : kokkosInterfaceFaces())
  {
    n_qps = std::max(n_qps, face.qp_map_offset + face.n_qps);
    for (const auto side : make_range(2))
    {
      const auto eid = side == 0 ? face.elem : face.neighbor;
      const auto other = side == 0 ? face.neighbor : face.elem;
      const auto id = side == 0 ? face.elem_id : face.neighbor_id;
      Datum volume(eid, libMesh::invalid_uint, other, assembly, kokkosSystems(), true);
      const auto [it, inserted] = tensor_rules.try_emplace(id, 0);
      if (!inserted)
      {
        if (!libmesh_map_find(moment_rules, static_cast<dof_id_type>(eid)))
          n_weights += 2 * face.n_qps * volume.n_qps();
        continue;
      }

      const auto & elem = *mesh.elemPtr(id);
      const auto & info = assembly.kokkosMesh().getElementInfo(eid);
      if (elem.mapping_type() == libMesh::LAGRANGE_MAP && elem.dim() == dim &&
          (elem.type() == HEX8 || elem.type() == QUAD4) && volume.n_qps() == tensor_qps)
      {
        unsigned int seen = 0;
        unsigned int order = 0;
        for (const auto qp : make_range(tensor_qps))
        {
          const auto & sample = assembly.getReferenceQPoint(info, qp);
          unsigned int signs = 0;
          bool gauss_point = true;
          for (const auto d : make_range(dim))
          {
            signs |= static_cast<unsigned int>(sample(d) > 0.0) << d;
            gauss_point &= std::abs(std::abs(sample(d)) - gauss) <= rule_tol;
          }
          if (!gauss_point || (seen & (1u << signs)))
            break;
          seen |= 1u << signs;
          order |= signs << (dim * qp);
        }
        if (seen == (1u << tensor_qps) - 1)
          it->second = order;
      }

      bool use_moments = eligible_dimension && it->second;
      if (use_moments && elem.type() == QUAD4)
      {
        // QUAD4 recovery is defined in physical x/y. Reference weights are equivalent only
        // under an invertible affine map in that plane.
        const auto a = elem.point(1) - elem.point(0);
        const auto b = elem.point(3) - elem.point(0);
        const auto scale = std::max(a.norm(), b.norm());
        const auto area = a(0) * b(1) - a(1) * b(0);
        const auto closure = elem.point(2) - elem.point(1) - b;
        // Scale roundoff in the affine-map check by the smallest altitude so that an
        // apparent parallelogram does not pass solely because one edge is long. The closure
        // carries coordinate roundoff eps * |x|, so it is compared with the libMesh affine
        // tolerance (TOLERANCE^2, as in Elem::has_affine_map()) rather than with rule_tol,
        // which would reject affine elements once |x| / h exceeds about 64.
        use_moments = a(2) == 0.0 && b(2) == 0.0 && closure(2) == 0.0 &&
                      area > rule_tol * scale * scale &&
                      closure.norm() * scale <= libMesh::TOLERANCE * libMesh::TOLERANCE * area;
      }
      const unsigned int moment_rule = use_moments ? it->second : 0;
      moment_rules.emplace(eid, moment_rule);
      n_elements = std::max(n_elements, static_cast<dof_id_type>(eid) + 1);
      min_rule = std::min(min_rule, moment_rule);
      max_rule = std::max(max_rule, moment_rule);
      if (!moment_rule)
        n_weights += 2 * face.n_qps * volume.n_qps();
    }
  }

  // MPI reductions select storage layout, not per-element eligibility. Empty ranks are neutral.
  mesh.comm().min(min_rule);
  mesh.comm().max(max_rule);
  const bool mixed_rules = max_rule && min_rule != max_rule;
  if (mesh.comm().rank() == 0)
  {
    if (mixed_rules)
      mooseInfoRepeated("Using mixed element-linear stress recovery.");
    else if (max_rule)
      mooseInfoRepeated("Using factorized element-linear stress recovery.");
    else
      mooseInfoRepeated("Using explicit element-linear stress recovery.");
  }

  if (max_rule)
  {
    recovery.dimension = dim;
    recovery.gauss = gauss;
    recovery.targets.create(4 * n_qps);
    if (mixed_rules)
    {
      // Contiguous local IDs also cover the ghost elements adjacent to interface faces.
      recovery.element_rules.create(n_elements);
      for (const auto & [eid, rule] : moment_rules)
        recovery.element_rules[eid] = rule;
    }
    else
    {
      recovery.shared_rule = max_rule;
      for (const auto qp : make_range(tensor_qps))
        for (const auto d : make_range(dim))
          recovery.reference_points[qp](d) =
              (max_rule & (1u << (dim * qp + d))) ? gauss : -gauss;
    }
  }
  if (!max_rule || mixed_rules)
  {
    recovery.offsets.create(4 * n_qps);
    recovery.weights.create(n_weights);
  }

  dof_id_type next_weight = 0;
  for (const auto & face : kokkosInterfaceFaces())
  {
    auto primary =
        Moose::Kokkos::makePrimaryInterfaceDatum<Datum>(face, kokkosAssembly(), kokkosSystems());
    Datum primary_volume(
        face.elem, libMesh::invalid_uint, face.neighbor, kokkosAssembly(), kokkosSystems(), true);
    Datum neighbor_volume(
        face.neighbor, libMesh::invalid_uint, face.elem, kokkosAssembly(), kokkosSystems(), true);

    for (const auto qp : make_range(face.n_qps))
    {
      const auto map_index = face.qp_map_offset + qp;
      const auto surrogate_point = primary.q_point(qp);
      const auto distance = _surrogate_distance_vectors[map_index];
      const Point true_point(surrogate_point(0) + distance(0),
                             surrogate_point(1) + distance(1),
                             surrogate_point(2) + distance(2));
      for (const auto component : make_range(dim))
        if (!std::isfinite(true_point(component)))
          paramError("stress_recovery",
                     "The true-interface point for element ",
                     face.elem_id,
                     " is non-finite.");

      for (const auto target_index : make_range(2))
      {
        const Point target_point =
            target_index == 0 ? true_point
                              : Point(surrogate_point(0), surrogate_point(1), surrogate_point(2));
        for (const auto side : make_range(2))
        {
          auto & volume = side == 0 ? primary_volume : neighbor_volume;
          const auto * const elem = mesh.elemPtr(side == 0 ? face.elem_id : face.neighbor_id);
          const auto n_volume_qps = volume.n_qps();
          const auto target_slot = Recovery::targetIndex(map_index, side == 0, target_index != 0);
          const auto moment_rule = recovery.ruleForElement(volume.elemID());
          const bool use_moments = moment_rule != 0;
          if (!use_moments)
            recovery.offsets[target_slot] = next_weight;

          RealEigenVector weights(n_volume_qps);
          std::vector<Point> reproduction_points(n_volume_qps);
          Point reproduction_target = target_point;
          // The HEX8 formulation uses reference-space recovery even on distorted elements.
          const auto rule = libmesh_map_find(tensor_rules, elem->id());
          if (use_moments || (elem->type() == HEX8 && rule))
          {
            const auto eid = side == 0 ? face.elem : face.neighbor;
            const auto & info = assembly.kokkosMesh().getElementInfo(eid);
            Point target;
            if (dim == 2)
            {
              // Invert the certified affine map in physical x/y, the coordinates of the
              // original QUAD4 fit. Solving in that plane avoids inverse-map normal equations.
              const auto & origin = elem->point(0);
              const auto a = elem->point(1) - origin;
              const auto b = elem->point(3) - origin;
              const auto delta = target_point - origin;
              const auto area = a(0) * b(1) - a(1) * b(0);
              target(0) = 2.0 * (delta(0) * b(1) - delta(1) * b(0)) / area - 1.0;
              target(1) = 2.0 * (a(0) * delta(1) - a(1) * delta(0)) / area - 1.0;
            }
            else if (assembly.hasSharedAffinePhysicalMap(info.subdomain))
            {
              const auto & inverse = assembly.getAffineJacobian(info.subdomain);
              for (const auto d : make_range(dim))
                target(d) = inverse(d, d) * (target_point(d) - elem->point(0)(d)) - 1.0;
            }
            else
              target = libMesh::FEMap::inverse_map(dim, elem, target_point);

            reproduction_target = target;
            for (const auto d : make_range(dim))
              if (!std::isfinite(target(d)))
                paramError("stress_recovery",
                           "The inverse-mapped interface point for element ",
                           elem->id(),
                           " is non-finite.");

            const Moose::Kokkos::Real3 t(target(0), target(1), target(2));
            if (use_moments)
              recovery.targets[target_slot] = t;
            for (const auto qp : make_range(n_volume_qps))
            {
              const auto xi = use_moments ? recovery.referencePoint(moment_rule, qp)
                                          : assembly.getReferenceQPoint(info, qp);
              reproduction_points[qp] = Point(xi(0), xi(1), xi(2));
              weights(qp) = Recovery::analyticalWeight(t, xi, dim);
            }
          }
          else
          {
            const auto basis_size = elem->dim() + 1;
            if (n_volume_qps < basis_size)
              paramError("stress_recovery",
                         "Element ",
                         elem->id(),
                         " has ",
                         n_volume_qps,
                         " volume quadrature points, fewer than the ",
                         basis_size,
                         " samples required for affine stress recovery.");

            auto elem_it = elem_sample_cache.find(elem->id());
            if (elem_it == elem_sample_cache.end())
            {
              CachedElementSamples samples;
              samples.points.resize(n_volume_qps);
              Point centroid;
              for (const auto volume_qp : make_range(n_volume_qps))
              {
                const auto point = volume.q_point(volume_qp);
                for (const auto component : make_range(elem->dim()))
                  if (!std::isfinite(point(component)))
                    paramError("stress_recovery",
                               "Element ",
                               elem->id(),
                               " has a non-finite volume quadrature point.");
                samples.points[volume_qp] = Point(point(0), point(1), point(2));
                centroid += samples.points[volume_qp];
              }
              centroid /= static_cast<Real>(n_volume_qps);
              samples.centroid = centroid;

              // Key by exact IEEE-754 bytes of the centered QP offsets so only identical design
              // matrices share a COD factorization.
              std::string cod_key;
              cod_key.reserve(sizeof(int) + 2 * sizeof(unsigned int) +
                              n_volume_qps * elem->dim() * sizeof(Real));
              const int elem_type_int = static_cast<int>(elem->type());
              const unsigned int dim_u = elem->dim();
              cod_key.append(reinterpret_cast<const char *>(&elem_type_int), sizeof(elem_type_int));
              cod_key.append(reinterpret_cast<const char *>(&dim_u), sizeof(dim_u));
              cod_key.append(reinterpret_cast<const char *>(&n_volume_qps), sizeof(n_volume_qps));
              for (const auto volume_qp : make_range(n_volume_qps))
                for (const auto component : make_range(elem->dim()))
                {
                  Real centered = samples.points[volume_qp](component) - centroid(component);
                  if (centered == 0.0)
                    centered = 0.0;
                  cod_key.append(reinterpret_cast<const char *>(&centered), sizeof(centered));
                }

              auto cod_it = cod_cache.find(cod_key);
              if (cod_it == cod_cache.end())
              {
                RealEigenMatrix design(n_volume_qps, basis_size);
                for (const auto volume_qp : make_range(n_volume_qps))
                {
                  design(volume_qp, 0) = 1.0;
                  for (const auto component : make_range(elem->dim()))
                    design(volume_qp, component + 1) =
                        samples.points[volume_qp](component) - centroid(component);
                }
                auto decomposition = std::make_unique<CODType>(design.transpose());
                if (decomposition->rank() != basis_size)
                  paramError("stress_recovery",
                             "Volume quadrature points on element ",
                             elem->id(),
                             " are rank deficient for affine stress recovery.");
                cod_it = cod_cache.emplace(std::move(cod_key), std::move(decomposition)).first;
              }
              samples.cod = cod_it->second.get();
              elem_it = elem_sample_cache.emplace(elem->id(), std::move(samples)).first;
            }

            const auto & cached = elem_it->second;
            reproduction_points = cached.points;
            // Shifting both the design matrix and the RHS by the element QP centroid preserves the
            // exact affine constraint set sum(w_q)=1, sum(w_q x_q)=x_t and therefore the same
            // minimum-norm least-squares weights.
            RealEigenVector rhs(basis_size);
            rhs(0) = 1.0;
            for (const auto component : make_range(elem->dim()))
              rhs(component + 1) = target_point(component) - cached.centroid(component);
            weights = cached.cod->solve(rhs);
          }

          Real coordinate_scale = std::max(1.0, reproduction_target.norm());
          for (const auto volume_qp : make_range(n_volume_qps))
            coordinate_scale = std::max(coordinate_scale, reproduction_points[volume_qp].norm());
          // This is the same scale as libMesh's geometric tolerance, enlarged to cover the
          // least-squares solve and inverse maps used to construct the weights.
          const Real constant_tolerance = 100.0 * libMesh::TOLERANCE;
          const Real affine_tolerance = constant_tolerance * coordinate_scale;
          Real constant = 0.0;
          Point affine;
          Real amplification = 0.0;
          for (const auto volume_qp : make_range(n_volume_qps))
          {
            const auto & point = reproduction_points[volume_qp];
            const Real weight = weights(volume_qp);
            if (!std::isfinite(weight))
              paramError("stress_recovery",
                         "Affine recovery produced a non-finite weight on element ",
                         elem->id(),
                         ".");
            constant += weight;
            amplification += std::abs(weight);
            for (const auto component : make_range(elem->dim()))
              affine(component) += weight * point(component);
            if (!use_moments)
              recovery.weights[next_weight++] = weight;
          }

          if (std::abs(constant - 1.0) > constant_tolerance)
            paramError("stress_recovery",
                       "Affine recovery failed constant reproduction on element ",
                       elem->id(),
                       ".");
          for (const auto component : make_range(elem->dim()))
            if (std::abs(affine(component) - reproduction_target(component)) > affine_tolerance)
              paramError("stress_recovery",
                         "Affine recovery failed linear reproduction on element ",
                         elem->id(),
                         ".");
          if (!std::isfinite(amplification))
            paramError("stress_recovery",
                       "Affine recovery has non-finite weight amplification on element ",
                       elem->id(),
                       ".");
          maximum_amplification = std::max(maximum_amplification, amplification);
        }
      }
    }
  }

  mooseAssert(next_weight == n_weights, "Explicit recovery weight count does not match allocation");
  mesh.comm().max(maximum_amplification);
  if (mesh.comm().rank() == 0)
    mooseInfoRepeated(
        "Maximum element-linear stress recovery weight amplification sum(abs(w_q)) = ",
        maximum_amplification);
  if (max_rule)
    recovery.targets.copyToDevice();
  if (mixed_rules)
    recovery.element_rules.copyToDevice();
  if (!max_rule || mixed_rules)
  {
    recovery.offsets.copyToDevice();
    recovery.weights.copyToDevice();
  }
  _recovery_initialized = true;
}
