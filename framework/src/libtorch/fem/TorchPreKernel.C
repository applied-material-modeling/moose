//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef NEML2_ENABLED

// MOOSE includes
#include "TorchPreKernel.h"

InputParameters
TorchPreKernel::validParams()
{
  InputParameters params = TorchKernel::validParams();
  params += MOOSEToNEML2::validParams();

  // A standalone Jacobian can precede the first residual, including on recovery.
  ExecFlagEnum & exec_enum = params.set<ExecFlagEnum>("execute_on", true);
  exec_enum = {EXEC_INITIAL, EXEC_LINEAR, EXEC_NONLINEAR};
  params.suppressParameter<ExecFlagEnum>("execute_on");

  return params;
}

TorchPreKernel::TorchPreKernel(const InputParameters & parameters)
  : TorchKernel(parameters), MOOSEToNEML2(parameters)
{
  if (name() != NEML2Name())
    paramError("to_neml2", "TorchPreKernel name must match to_neml2.");
}

void
TorchPreKernel::initialize()
{
  _fe.invalidateInterpolations();
}

#endif // NEML2_ENABLED
