/// SPDX-License-Identifier: GPL-3.0-or-later
/// SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#pragma once

#   if defined(__CUDACC__) || defined(__HIPCC__)
// If this file is being compiled by nvcc or hipcc
#      define WALBERLA_HOST_DEVICE __host__ __device__
#      define WALBERLA_HOST __host__
#      define WALBERLA_DEVICE __device__
#   else
#      define WALBERLA_HOST_DEVICE
#      define WALBERLA_HOST
#      define WALBERLA_DEVICE
#   endif
