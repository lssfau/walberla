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
//! \file Memory.hpp
//! \author Frederik Hennig <frederik.hennig@fau.de>
//
//======================================================================================================================

#pragma once

/**
 * @defgroup v8core-memory Memory Subsystem
 * @ingroup v8core
 * @brief Classes and functions for memory management and primary parallel simulation data structures.
 * 
 * ## Include
 * 
 * ```
 * #include "walberla/v8/Memory.hpp"
 * ```
 */

// IWYU pragma: begin_exports

#include "./memory/BufferSystem.hpp"
#include "./memory/Field.hpp"
#include "./memory/FieldVtkExport.hpp"
#include "./memory/Memcpy.hpp"
#include "./memory/MemoryTags.hpp"
#include "./memory/MemoryTraits.hpp"

// IWYU pragma: end_exports
