#ifndef CS_BASE_HIP_H
#define CS_BASE_HIP_H

/*============================================================================
 * Definitions, global variables, and base functions for HIP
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

#include "base/cs_defs.h"

#if defined(HAVE_HIP)

#if defined(__HIPCC__)
#include "hip/hip_runtime.h"
#endif

/*----------------------------------------------------------------------------
 * Standard library headers
 *----------------------------------------------------------------------------*/

#if defined(HAVE_NCCL) || defined(HAVE_RCCL)
#include <nccl.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base_accel.h"
#include "base/cs_log.h"

/*=============================================================================
 * Macro definitions
 *============================================================================*/

#define CS_HIP_CHECK(a) { \
    hipError_t _l_ret_code = a; \
    if (hipSuccess != _l_ret_code) { \
      bft_error(__FILE__, __LINE__, 0, "[HIP error] %d: %s\n  running: %s", \
                _l_ret_code, ::hipGetErrorString(_l_ret_code), #a); \
    } \
  }

#define CS_HIP_CHECK_CALL(a, file_name, line_num) { \
    hipError_t _l_ret_code = a; \
    if (hipSuccess != _l_ret_code) { \
      bft_error(file_name, line_num, 0, "[HIP error] %d: %s\n  running: %s", \
                _l_ret_code, ::hipGetErrorString(_l_ret_code), #a); \
    } \
  }

/* Test for CDNA family (device only) */
#if defined(__HIP_DEVICE_COMPILE__)
#if defined(__GFX8__) || defined(__GFX9__) || \
    defined(__gfx908__) || defined(__gfx90a__) || \
    defined(__gfx940__) || defined(__gfx941__) || defined(__gfx942__) || \
    defined(__gfx950__)
  #define CS_HIP_TARGET_IS_CDNA 1
#else
  #define CS_HIP_TARGET_IS_CDNA 0
#endif
#endif

/* Warp size and lane mask definitions */
#if defined(__AMDGCN__)
  #if defined(__AMDGCN_WAVEFRONT_SIZE) && (__AMDGCN_WAVEFRONT_SIZE == 64)
    #define CS_HIP_WARP_SIZE 64
    using cs_hip_mask_t = uint64_t;
  #elif defined(__AMDGCN_WAVEFRONT_SIZE) && (__AMDGCN_WAVEFRONT_SIZE == 32)
    #define CS_HIP_WARP_SIZE 32
    using cs_hip_mask_t = uint32_t;
  #elif defined(CS_HIP_TARGET_IS_CDNA) && (CS_HIP_TARGET_IS_CDNA == 1)
    #define CS_HIP_WARP_SIZE 64
    using cs_hip_mask_t = uint64_t;
  #else
    #define CS_HIP_WARP_SIZE 32
    using cs_hip_mask_t = uint32_t;
  #endif
#elif defined(CS_HIP_TARGET_IS_CDNA) && (CS_HIP_TARGET_IS_CDNA == 1)
  #define CS_HIP_WARP_SIZE 64
  using cs_hip_mask_t = uint64_t;
#else
  #define CS_HIP_WARP_SIZE 32
  using cs_hip_mask_t = uint32_t;
#endif

/*============================================================================
 * Type definitions
 *============================================================================*/

/*=============================================================================
 * Global variable definitions
 *============================================================================*/

extern int  cs_glob_hip_device_id;

/* Other device parameters */

extern int  cs_glob_hip_shared_mem_per_block;
extern int  cs_glob_hip_max_threads_per_block;
extern int  cs_glob_hip_max_block_size;
extern int  cs_glob_hip_max_blocks;
extern int  cs_glob_hip_n_mp;  /* Number of multiprocessors */

#if defined(HAVE_NCCL) || defined(HAVE_RCCL)

extern ncclComm_t    cs_glob_nccl_comm;

/* NCCL Datatypes associated with code_saturne datatypes */
extern ncclDataType_t  cs_datatype_to_nccl[];

#endif

/* Allow graphs for kernel launches ? May interfere with profiling (nsys),
   so can be deactivated. */

extern bool cs_glob_hip_allow_graph;

/*============================================================================
 * Semi-private function prototypes
 *
 * The following functions are intended to be used by the common
 * host-device memory management functions from cs_base_accel.c, and
 * not directly by the user.
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * \brief Copy data from host to device.
 *
 * This is simply a wrapper over hipMemcpy.
 *
 * A safety check is added.
 *
 * \param [out]  dst   pointer to destination data
 * \param [in]   src   pointer to source data
 * \param [in]   size  size of data to copy
 */
/*----------------------------------------------------------------------------*/

void
cs_hip_copy_h2d(void         *dst,
                 const void   *src,
                 size_t        size);

/*----------------------------------------------------------------------------*/
/*
 * \brief Copy data from host to device, possibly returning on the host
 *        before the copy is finished.
 *
 * This is simply a wrapper over hipMemcpyAsync.
 *
 * A safety check is added.
 *
 * \param [out]  dst   pointer to destination data
 * \param [in]   src   pointer to source data
 * \param [in]   size  size of data to copy
 *
 * \returns pointer to allocated memory.
 */
/*----------------------------------------------------------------------------*/

void
cs_hip_copy_h2d_async(void        *dst,
                       const void  *src,
                       size_t       size);

/*----------------------------------------------------------------------------*/
/*
 * \brief Copy data from device to host.
 *
 * This is simply a wrapper over hipMemcpy.
 *
 * A safety check is added.
 *
 * \param [out]  dst   pointer to destination data
 * \param [in]   src   pointer to source data
 * \param [in]   size  size of data to copy
 *
 * \returns pointer to allocated memory.
 */
/*----------------------------------------------------------------------------*/

void
cs_hip_copy_d2h(void        *dst,
                 const void  *src,
                 size_t       size);

/*----------------------------------------------------------------------------*/
/*
 * \brief Copy data from host to device.
 *
 * This is simply a wrapper over hipMemcpy.
 *
 * A safety check is added.
 *
 * \param [out]  dst   pointer to destination data
 * \param [in]   src   pointer to source data
 * \param [in]   size  size of data to copy
 *
 * \returns pointer to allocated memory.
 */
/*----------------------------------------------------------------------------*/

void
cs_hip_copy_d2h_async(void        *dst,
                       const void  *src,
                       size_t       size);

/*----------------------------------------------------------------------------*/
/*
 * \brief Copy data from device to device.
 *
 * This is simply a wrapper over hipMemcpy.
 *
 * A safety check is added.
 *
 * \param [out]  dst   pointer to destination data
 * \param [in]   src   pointer to source data
 * \param [in]   size  size of data to copy
 */
/*----------------------------------------------------------------------------*/

void
cs_hip_copy_d2d(void        *dst,
                 const void  *src,
                 size_t       size);

/*----------------------------------------------------------------------------*/
/*
 * \brief Get host pointer for a managed or device pointer.
 *
 * This function can be called with a pointer inside an allocated block of
 * memory, so is not restricted to values returned by CS_MALLOC_HD.
 *
 * This makes it possible to check whether a pointer to an array inside
 * a larger array is shared or accessible from the device only
 * (for example when grouping allocations).
 *
 * \param [in]   ptr   pointer to device data
 *
 * \return  pointer to host data if shared or mapped at the HIP level,
 *          NULL otherwise.
 */
/*----------------------------------------------------------------------------*/

void *
cs_hip_get_host_ptr(const void  *ptr);

/*=============================================================================
 * Inline function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute grid size for given array and block sizes.
 *
 * This assumes each thread on a given block handles a single array element.
 * For kernels in which each thread handles multiple elements, a grid size
 * divided by that multiple is sufficient.
 *
 * \param[in]  n           size of arrays
 * \param[in]  block_size  block size for kernels
 *
 * \return  grid size for kernels
 */
/*----------------------------------------------------------------------------*/

inline unsigned int
cs_hip_grid_size(cs_lnum_t     n,
                  unsigned int  block_size)
{
  return (n % block_size) ?  n/block_size + 1 : n/block_size;
}

#if defined(__HIPCC__)

/*----------------------------------------------------------------------------
 * Synchronize of copy a cs_real_t type array from the host to a device.
 *
 * parameters:
 *   val_h          <-- pointer to host data
 *   n_vals         <-- number of data values
 *   device_id      <-- associated device id
 *   stream         <-- associated stream (for async prefetch only)
 *   val_d          --> matching pointer on device
 *   buf_d          --> matching allocation pointer on device (should be freed
 *                      after use if non-null)
 *----------------------------------------------------------------------------*/

template <typename T>
void
cs_sync_or_copy_h2d(const T        *val_h,
                    cs_lnum_t       n_vals,
                    int             device_id,
                    hipStream_t    stream,
                    const T       **val_d,
                    void          **buf_d)
{
  const T  *_val_d = NULL;
  void     *_buf_d = NULL;

  if (val_h != NULL) {

    cs_alloc_mode_t alloc_mode = cs_check_device_ptr(val_h);
    size_t size = n_vals * sizeof(T);

    if (alloc_mode == CS_ALLOC_HOST) {
      CS_HIP_CHECK(hipMalloc(&_buf_d, size));
      cs_hip_copy_h2d(_buf_d, val_h, size);
      _val_d = (const T *)_buf_d;
    }
    else {
      _val_d = (const T *)cs_get_device_ptr_const((const void *)val_h);

      if (alloc_mode < CS_ALLOC_HOST_DEVICE_SHARED)
        cs_sync_h2d(val_h);
    }

  }

  *val_d = _val_d;
  *buf_d = _buf_d;
}

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * \brief Return stream handle from stream pool.
 *
 * If the requested stream id is higher than the current number of streams,
 * one or more new streams will be created, so that size of the stream pool
 * matches at least stream_id+1.
 *
 * By default, the first stream (with id 0) will be used for most operations,
 * while stream id 1 will be used for operations which can be done
 * concurrently, such as memory prefetching.
 *
 * Additional streams can be used for independent tasks, though opportunities
 * for this are limited in the current code (this would probably also require
 * associating different MPI communicators with each task).
 *
 * \param [in]  stream_id  id or requested stream
 *
 * \returns handle to requested stream
 */
/*----------------------------------------------------------------------------*/

hipStream_t
cs_hip_get_stream(int  stream_id);

/*----------------------------------------------------------------------------*/
/*
 * \brief Return stream handle used for prefetching.
 *
 * By default, a single stream is created specifically for prefetching.
 *
 * \returns handle to prefetching stream
 */
/*----------------------------------------------------------------------------*/

hipStream_t
cs_hip_get_stream_prefetch(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return stream id in stream pool matching a given HIP stream.
 *
 * If the stream is not presnet in the stream pool, return -1.
 *
 * \param [in]  handle to given streams
 *
 * \returns if of stream in pool, or -1.
 */
/*----------------------------------------------------------------------------*/

int
cs_hip_get_stream_id(hipStream_t  stream);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointers to reduction buffers needed for 2-stage reductions.
 *
 * These buffers are used internally by HIP 2-stage operations, and are
 * allocated and resized updon demand.
 *
 * \param[in]   stream_id   stream id in pool
 * \param[in]   n_elts      number of elements
 * \param[in]   elt_size    size of element or structure simultaneously reduced
 * \param[in]   grid_size   associated grid size
 * \param[out]  r_grid      first stage reduce buffer
 * \param[out]  r_reduce    second stage (final result) reduce buffer
 * \param[out]  r_host      final result reduce buffer on host
 */
/*----------------------------------------------------------------------------*/

void
cs_hip_get_2_stage_reduce_buffers(int            stream_id,
                                   cs_lnum_t      n_elts,
                                   size_t         elt_size,
                                   unsigned int   grid_size,
                                   void*         &r_grid,
                                   void*         &r_reduce,
                                   void*         &r_host);

#endif /* defined(__HIPCC__) */

/*----------------------------------------------------------------------------*/
/*
 * \brief  Log information on available HIP devices.
 *
 * \param[in]  log_id  id of log file in which to print information
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_base_hip_device_info(cs_log_t  log_id);

/*----------------------------------------------------------------------------*/
/*
 * \brief  Log information on available HIP version.
 *
 * \param[in]  log_id  id of log file in which to print information
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_base_hip_version_info(cs_log_t  log_id);

/*----------------------------------------------------------------------------*/
/*
 * \brief  Log information on HIP compiler.
 *
 * \param[in]  log_id  id of log file in which to print information
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_base_hip_compiler_info(cs_log_t  log_id);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Log information on NCCL.
 *
 * \param[in]  log_id  id of log file in which to print information
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_base_hip_nccl_info(cs_log_t  log_id);

/*----------------------------------------------------------------------------*/
/*
 * \brief Set HIP device based on MPI rank and number of devices.
 *
 * \return  selected device id, or -1 if no usable device is available
 */
/*----------------------------------------------------------------------------*/

extern "C" int
cs_base_hip_select_default_device(void);

/*----------------------------------------------------------------------------*/
/*
 * \brief Return currently selected HIP devices.
 *
 * \return  selected device id, or -1 if no usable device is available
 */
/*----------------------------------------------------------------------------*/

extern "C" int
cs_base_hip_get_device(void);

#endif  /* CS_HAVE_HIP */

/*----------------------------------------------------------------------------*/

#endif /* CS_BASE_HIP_H */
