#pragma once

/*============================================================================
 * Building with profiling annotations.
 *============================================================================*/

/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2026 EDF S.A.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
  Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/*----------------------------------------------------------------------------*/

// Numeric values for different profiling libraries.

/// No profiling enabled.
#define CS_PROFILING_NONE 0

/// Enable NVTX profiling.
#define CS_PROFILING_NVTX 1

/// Enable ROCTX profiling.
#define CS_PROFILING_ROCTX 2

// No profiling library is used by default.
#ifndef CS_PROFILING
#define CS_PROFILING CS_PROFILING_NONE
#endif

// Make sure NVTX profiling is used in host code only, not CUDA.
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__) \
  || defined(__SYCL_DEVICE_ONLY__)
#undef CS_PROFILING
#define CS_PROFILING CS_PROFILING_NONE
#endif

#define CS_COMBINE_DETAIL(x, y) x##y
#define CS_COMBINE(x, y) CS_COMBINE_DETAIL(x, y)

#define CS_STRINGIFY_DETAIL(x) #x
#define CS_STRINGIFY(x) CS_STRINGIFY_DETAIL(x)

#if CS_PROFILING == CS_PROFILING_NONE

/*----------------------------------------------------------------------------
 * Default: no profiling library
 *----------------------------------------------------------------------------*/

// Start profiling, when activated y code.
#define CS_PROFILE_START()

// Stop profiling, when activated y code.
#define CS_PROFILE_STOP()

/// Annotates a whole function.
#define CS_PROFILE_FUNC_RANGE()

/// Adds a mark in a profile that corresponds to the current file and line.
#define CS_PROFILE_MARK_LINE()

/// Annotates the enclosing scope with a given name (string literal).
#define CS_PROFILE_RANGE(name)

/*----------------------------------------------------------------------------
 * Profiling with NVIDIA NVTX3
 *----------------------------------------------------------------------------*/

#elif CS_PROFILING == CS_PROFILING_NVTX

#include <cuda_profiler_api.h>

/* The C++ NVTX3 wrapper is not shipped with older CUDA toolkits;
   fall back to the (header-only) NVTX3 C API in that case. */

#if defined(__has_include)
#  if __has_include(<nvtx3/nvtx3.hpp>)
#    define CS_PROFILING_HAVE_NVTX3_HPP
#  endif
#endif

#if defined(CS_PROFILING_HAVE_NVTX3_HPP)

#include <nvtx3/nvtx3.hpp>

/// Annotates a whole function.
#define CS_PROFILE_FUNC_RANGE() NVTX3_FUNC_RANGE()

/// Adds a mark in a profile that corresponds to the current file and line.
#define CS_PROFILE_MARK_LINE() nvtx3::mark(__FILE__ ":" CS_STRINGIFY(__LINE__))

/// Annotates the enclosing scope with a given name (string literal).
#define CS_PROFILE_RANGE(name) \
  nvtx3::scoped_range CS_COMBINE(_cs_psr_, __LINE__){name};

#else

#include <nvtx3/nvToolsExt.h>

/* Helper class for scoped range
 *------------------------------*/

class cs_profiling_scoped_range {
public:
  // Constructor
  cs_profiling_scoped_range(const char *descr)
  { nvtxRangePushA(descr); }

  // Destructor
  ~cs_profiling_scoped_range()
  { nvtxRangePop(); }
};

/// Annotates a whole function.
#define CS_PROFILE_FUNC_RANGE() \
  cs_profiling_scoped_range _cs_psr = cs_profiling_scoped_range(__func__);

/// Adds a mark in a profile that corresponds to the current file and line.
#define CS_PROFILE_MARK_LINE() nvtxMarkA(__FILE__ ":" CS_STRINGIFY(__LINE__))

/// Annotates the enclosing scope with a given name (string literal).
#define CS_PROFILE_RANGE(name) \
  cs_profiling_scoped_range CS_COMBINE(_cs_psr_, __LINE__)(name);

#endif

// Start profiling, when activated by code.
#define CS_PROFILE_START() {cudaProfilerStart();}

// Stop profiling, when activated by code.
#define CS_PROFILE_STOP() {cudaProfilerStop();}

/*----------------------------------------------------------------------------
 * Profiling with AMD ROCTX
 *----------------------------------------------------------------------------*/

#elif CS_PROFILING == CS_PROFILING_ROCTX

#include <rocprofiler-sdk-roctx/roctx.h>

/* Helper class for scoped range
 *------------------------------*/

class cs_profiling_scoped_range {
public:
  // Constructor
  cs_profiling_scoped_range(const char *descr)
  { roctxRangePushA(descr); }

  // Destructor
  ~cs_profiling_scoped_range()
  { roctxRangePop(); }
};

// Start profiling, when activated by code.

#define CS_PROFILE_START() {roctxProfilerResume(0);}

// Stop profiling, when activated by code.
#define CS_PROFILE_STOP() {roctxProfilerPause(0);}

/// Annotates a whole function.
#define CS_PROFILE_FUNC_RANGE() \
  cs_profiling_scoped_range _cs_psr = cs_profiling_scoped_range(__func__);

/// Adds a mark in a profile that corresponds to the current file and line.
#define CS_PROFILE_MARK_LINE() roctxMarkA(__FILE__ ":" CS_STRINGIFY(__LINE__))

/// Annotates the enclosing scope with a given name (string literal).
#define CS_PROFILE_RANGE(name) \
  cs_profiling_scoped_range CS_COMBINE(_cs_psr_, __LINE__)(name);

/*----------------------------------------------------------------------------*/

#endif

/*----------------------------------------------------------------------------*/
