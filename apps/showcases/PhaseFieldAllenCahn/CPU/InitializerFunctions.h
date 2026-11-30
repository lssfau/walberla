//======================================================================================================================
//
//  This file is part of waLBerla. waLBerla is free software: you can
//  redistribute it and/or modify it under the terms of the GNU General Public
//  License as published by the Free Software Foundation, either version 3 of
//  the License, or (at your option) any later version.
//
//  waLBerla is distributed in the hope that it will be useful, but WITHOUT
//  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
//  for more details.
//
//  You should have received a copy of the GNU General Public License along
//  with waLBerla (see COPYING.txt). If not, see <http://www.gnu.org/licenses/>.
//
//! \file InitializerFunctions.h
//! \author Markus Holzer <markus.holzer@fau.de>
//
//======================================================================================================================

#include "walberla/core/Environment.h"
#include "walberla/core/logging/Initialization.h"
#include "walberla/core/math/Constants.h"

#include "walberla/field/FlagField.h"
#include "walberla/field/communication/PackInfo.h"
#include "walberla/field/vtk/VTKWriter.h"

#include "walberla/python_coupling/DictWrapper.h"
#pragma once

namespace walberla
{
void initPhaseField_sphere(const shared_ptr< StructuredBlockStorage >& blocks,
                           BlockDataID phaseFieldID, BlockDataID velocityFieldID,
                           real_t R,
                           Vector3< real_t > bubbleMidPoint, bool bubble = true, real_t W = 5,
                           const Vector3< real_t >& initialVelocity = Vector3< real_t >(real_c(0)));

void initPhaseField_pool(const shared_ptr< StructuredBlockStorage >& blocks, BlockDataID phaseFieldID, real_t W,
                         real_t poolDepth);

void init_hydrostatic_pressure(const shared_ptr< StructuredBlockStorage >& blocks, BlockDataID densityFieldID,
                               real_t GravitationalAcceleration, real_t poolDepth);

void init_Taylor_bubble(const shared_ptr< StructuredBlockStorage >& blocks, BlockDataID phaseFieldID, real_t D = 5,
                        real_t H = 2, real_t DT = 20, real_t Donut_x0 = 40);

void init_Taylor_bubble_cylindric(const shared_ptr< StructuredBlockStorage >& blocks, const BlockDataID& phaseFieldID,
                                  real_t R, real_t H, real_t L, real_t W);

void init_bubble_field(const shared_ptr< StructuredBlockStorage >& blocks, BlockDataID phaseFieldID, real_t R,
                       real_t W = 5);

void initPhaseField_RTI(const shared_ptr< StructuredBlockStorage >& blocks, BlockDataID phaseFieldID, real_t W = 5,
                        const bool pipe = true);

void initTubeWithCylinder(const shared_ptr< StructuredBlockStorage >& blocks, BlockDataID flagFieldID,
                          field::FlagUID boundaryFlagUID, real_t R_in, real_t eccentricity, real_t start_transition,
                          real_t length_transition, bool const eccentricity_or_pipe_ratio);

} // namespace walberla
