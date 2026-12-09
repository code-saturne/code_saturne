#ifndef CS_BLAS_HIP_H
#define CS_BLAS_HIP_H

/*============================================================================
 * BLAS (Basic Linear Algebra Subroutine) functions using HIP.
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

/*----------------------------------------------------------------------------
 * External library headers
 *----------------------------------------------------------------------------*/

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_base_hip.h"

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*============================================================================
 * Templated function definitions
 *============================================================================*/

#if defined(__HIPCC__)

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Kernel for sum reduction within a warp (for warp size 32).
 *
 * \tparam  blockSize  size of HIP block
 * \tparam  stride     vector stride
 * \tparam  T          data type
 *
 * \param[in, out]  stmp  shared value to reduce
 * \param[in, out]  tid   thread id
 */
/*----------------------------------------------------------------------------*/

template <size_t blockSize, size_t stride, typename T>
__device__ static void __forceinline__
cs_blas_hip_warp_reduce_sum(volatile T  *stmp,
                             size_t       tid)
{
  if (stride == 1) {
#if CS_HIP_WARP_SIZE == 64
    if (blockSize >= 64) {
      if (tid < 32) stmp[tid] += stmp[tid + 32];
    }
#endif
    if (blockSize >= 32) {
      if (tid < 16) stmp[tid] += stmp[tid + 16];
    }
    if (blockSize >= 16) {
      if (tid < 8) stmp[tid] += stmp[tid + 8];
    }
    if (blockSize >= 8) {
      if (tid < 4) stmp[tid] += stmp[tid + 4];
    }
    if (blockSize >= 4) {
      if (tid < 2) stmp[tid] += stmp[tid + 2];
    }
    if (blockSize >= 2) {
      if (tid < 1) stmp[tid] += stmp[tid + 1];
    }

  }
  else {

#if CS_HIP_WARP_SIZE == 64
    if (blockSize >= 64) {
      if (tid < 32) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 32)*stride + i];
      }
    }
#endif
    if (blockSize >= 32) {
      if (tid < 16) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 16)*stride + i];
      }
    }
    if (blockSize >= 16) {
      if (tid < 8) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 8)*stride + i];
      }
    }
    if (blockSize >= 8) {
      if (tid < 4) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 4)*stride + i];
      }
    }
    if (blockSize >= 4) {
      if (tid < 2) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 2)*stride + i];
      }
    }
    if (blockSize >= 2) {
      if (tid < 1) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 1)*stride + i];
      }
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute dot product x.y, summing result over all threads of a block.
 *
 * blockSize must be a power of 2.
 *
 * \tparam  blockSize  size of HIP block
 * \tparam  stride     vector stride
 * \tparam  T          data type
 *
 * \param[in, out]  stmp       shared value to reduce
 * \param[in, out]  tid        thread id
 * \param[out]      sum_block  contribution of this block to the sum
 */
/*----------------------------------------------------------------------------*/

template <size_t blockSize, size_t stride, typename T>
__device__ static void __forceinline__
cs_blas_hip_block_reduce_sum(T       *stmp,
                              size_t   tid,
                              T       *sum_block)
{
  __syncthreads();

  /* Loop explicitely unrolled */

  if (stride == 1) { /* Scalar data */

    if (blockSize >= 1024) {
      if (tid < 512) {
        stmp[tid] += stmp[tid + 512];
      }
      __syncthreads();
    }
    if (blockSize >= 512) {
      if (tid < 256) {
        stmp[tid] += stmp[tid + 256];
      }
      __syncthreads();
    }
    if (blockSize >= 256) {
      if (tid < 128) {
        stmp[tid] += stmp[tid + 128];
      } __syncthreads();
    }
#if CS_HIP_WARP_SIZE == 32
    if (blockSize >= 128) {
      if (tid <  64) {
        stmp[tid] += stmp[tid +  64];
      } __syncthreads();
    }
    if (blockSize >= 64) {
      if (tid <  32) {
        stmp[tid] += stmp[tid +  32];
      } __syncthreads();
    }

    if (tid < 32) {
      cs_blas_hip_warp_reduce_sum<blockSize, stride>(stmp, tid);
    }
#else
    if (blockSize >= 128) {
      if (tid <  64) {
        stmp[tid] += stmp[tid +  64];
      } __syncthreads();
    }

    if (tid < 64) {
      cs_blas_hip_warp_reduce_sum<blockSize, stride>(stmp, tid);
    }
#endif

    // Output: b_res for this block

    if (tid == 0) sum_block[blockIdx.x] = stmp[0];

  }

  else { /* Vector data */

    if (blockSize >= 1024) {
      if (tid < 512) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 512)*stride + i];
      }
      __syncthreads();
    }
    if (blockSize >= 512) {
      if (tid < 256) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 256)*stride + i];
      }
      __syncthreads();
    }
    if (blockSize >= 256) {
      if (tid < 128) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 128)*stride + i];
      } __syncthreads();
    }
#if CS_HIP_WARP_SIZE == 32
    if (blockSize >= 128) {
      if (tid <  64) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 64)*stride + i];
      } __syncthreads();
    }
    if (blockSize >= 64) {
      if (tid <  32) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 32)*stride + i];
      } __syncthreads();
    }

    if (tid < 32)
      cs_blas_hip_warp_reduce_sum<blockSize, stride>(stmp, tid);
#else
    if (blockSize >= 128) {
      if (tid <  64) {
        #pragma unroll
        for (size_t i = 0; i < stride; i++)
          stmp[tid*stride + i] += stmp[(tid + 64)*stride + i];
      } __syncthreads();
    }

    if (tid < 64)
      cs_blas_hip_warp_reduce_sum<blockSize, stride>(stmp, tid);
#endif

    // Output: b_res for this block

    if (tid == 0) {
      #pragma unroll
      for (size_t i = 0; i < stride; i++)
        sum_block[(blockIdx.x)*stride + i] = stmp[i];
    }

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Kernel for sum reduction of vector data within a block.
 *
 * \tparam  stride  number of vector components
 *
 * \param[in, out]  n        number of vector values to reduce
 * \param[in, out]  g_idata  input array (size n)
 * \param[in, out]  g_odata  onput array (size 1)
 */
/*----------------------------------------------------------------------------*/

template <size_t blockSize, size_t stride, typename T>
__global__ static void
cs_blas_hip_reduce_single_block(size_t   n,
                                 T      *g_idata,
                                 T      *g_odata)
{
  __shared__ T sdata[blockSize * stride];

  size_t tid = threadIdx.x;
  T r_s[stride];

  if (stride == 1) {

    r_s[0] = 0;
    sdata[tid] = 0.;

    for (size_t i = threadIdx.x; i < n; i+= blockSize)
      r_s[0] += g_idata[i];

    sdata[tid] = r_s[0];
    __syncthreads();

    for (size_t j = blockSize/2; j >= CS_HIP_WARP_SIZE; j /= 2) {
      if (tid < j) {
        sdata[tid] += sdata[tid + j];
      }
      __syncthreads();
    }

    if (tid < CS_HIP_WARP_SIZE) cs_blas_hip_warp_reduce_sum<blockSize, stride>(sdata, tid);
    if (tid == 0) *g_odata = sdata[0];

  }
  else {

    #pragma unroll
    for (size_t k = 0; k < stride; k++) {
      r_s[k] = 0;
      sdata[tid*stride + k] = 0.;
    }

    for (size_t i = threadIdx.x; i < n; i+= blockSize) {
      #pragma unroll
      for (size_t k = 0; k < stride; k++) {
        r_s[k] += g_idata[i*stride + k];
      }
    }

    #pragma unroll
    for (size_t k = 0; k < stride; k++)
      sdata[tid*stride + k] = r_s[k];
    __syncthreads();

    for (size_t j = blockSize/2; j >= CS_HIP_WARP_SIZE; j /= 2) {
      if (tid < j) {
        #pragma unroll
        for (size_t k = 0; k < stride; k++)
            sdata[tid*stride + k] += sdata[(tid + j)*stride + k];
      }
      __syncthreads();
    }

    if (tid < CS_HIP_WARP_SIZE) cs_blas_hip_warp_reduce_sum<blockSize, stride>(sdata, tid);
    if (tid == 0) {
      #pragma unroll
      for (size_t k = 0; k < stride; k++)
        g_odata[k] = sdata[k];
    }

  }
}

#endif /* defined(__HIPCC__) */

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * \brief Finalize HIP BLAS API.
 *
 * This frees resources such as the hipBLAS handle, if used.
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_blas_hip_finalize(void);

#if defined(__HIPCC__)

/*----------------------------------------------------------------------------*/
/*
 * \brief Return the absolute sum of vector values using HIP.
 *
 * \param[in]  stream  associated HIP stream
 * \param[in]  n       size of array x
 * \param[in]  x       array of floating-point values (on device)
 *
 * \return  sum of absolute array values
 */
/*----------------------------------------------------------------------------*/

double
cs_blas_hip_asum(hipStream_t      stream,
                 cs_lnum_t        n,
                 const cs_real_t  x[]);

/*----------------------------------------------------------------------------*/
/*
 * \brief Return the dot product of 2 vectors: x.y using HIP.
 *
 * \param[in]  stream  associated HIP stream
 * \param[in]  n       size of arrays x and y
 * \param[in]  x       array of floating-point values (on device)
 * \param[in]  y       array of floating-point values (on device)
 *
 * \return  dot product
 */
/*----------------------------------------------------------------------------*/

double
cs_blas_hip_dot(hipStream_t      stream,
                cs_lnum_t        n,
                const cs_real_t  x[],
                const cs_real_t  y[]);

#if defined(HAVE_HIPBLAS)

/*----------------------------------------------------------------------------*/
/*
 * \brief Return the absolute sum of vector values using hipBLAS.
 *
 * \param[in]  stream  associated HIP stream
 * \param[in]  n       size of arrays x and y
 * \param[in]  x       array of floating-point values (on device)
 *
 * \return  sum of absolute array values
 */
/*----------------------------------------------------------------------------*/

double
cs_blas_hipblas_asum(hipStream_t      stream,
                     cs_lnum_t        n,
                     const cs_real_t  x[]);

/*----------------------------------------------------------------------------*/
/*
 * \brief Return the dot product of 2 vectors: x.y using hipBLAS.
 *
 * \param[in]  stream  associated HIP stream
 * \param[in]  n       size of arrays x and y
 * \param[in]  x       array of floating-point values (on device)
 * \param[in]  y       array of floating-point values (on device)
 *
 * \return  dot product
 */
/*----------------------------------------------------------------------------*/

double
cs_blas_hipblas_dot(hipStream_t      stream,
                    cs_lnum_t        n,
                    const cs_real_t  x[],
                    const cs_real_t  y[]);

#endif  /* defined(HAVE_HIPBLAS) */

/*----------------------------------------------------------------------------
 * Compute x <- alpha.x
 *
 * This function may be set to use either hipBLAS or a local kernel.
 *
 * \param[in]  stream  associated HIP stream
 * \param[in]  n       number of elements
 * \param[in]  alpha   constant value (on device)
 * \param[in]  x       vector of elements (on device)
 *----------------------------------------------------------------------------*/

void
cs_blas_hip_scal(hipStream_t       stream,
                 cs_lnum_t         n,
                 const cs_real_t  *alpha,
                 cs_real_t        *x);

#endif /* defined(__HIPCC__) */

/*----------------------------------------------------------------------------*/

#endif /* CS_BLAS_HIP_H */
