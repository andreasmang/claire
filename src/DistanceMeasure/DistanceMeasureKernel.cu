/*************************************************************************
 *  Copyright (c) 2018.
 *  All rights reserved.
 *  This file is part of the CLAIRE library.
 *
 *  CLAIRE is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  CLAIRE is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with CLAIRE. If not, see <http://www.gnu.org/licenses/>.
 ************************************************************************/

#include "DistanceMeasureKernel.hpp"
#include "cuda_helper.hpp"
#include "thrust/device_ptr.h"
#include "thrust/reduce.h"
#include "thrust/execution_policy.h"
#include "thrust/transform_reduce.h"
#include "thrust/iterator/counting_iterator.h"
#include "cublas_v2.h"

__global__ void VecSubMulGPU(ScalarType *pL, const ScalarType *pW, const ScalarType *pWts,
    const ScalarType *pMr, const ScalarType *pM, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  if (i < nl) {
    pL[k] = pW[i] * pWts[blockIdx.y] * (pMr[k] - pM[k]);
  }
}

__global__ void VecSubGPU(ScalarType *pL, const ScalarType *pWts, const ScalarType *pMr, 
    const ScalarType *pM, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  if (i < nl) {
    pL[k] = pWts[blockIdx.y] * (pMr[k] - pM[k]);
  }
}

__global__ void VecMulGPU(ScalarType *pML, const ScalarType *pW, const ScalarType *pWts, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  if (i < nl) {
    pML[k] = - pW[i] * pWts[blockIdx.y] * pML[k];
  }
}
__global__ void VecMulGPU(ScalarType *pL, const ScalarType *pW, const ScalarType *pWts,
    const ScalarType *pM, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  if (i < nl) {
    pL[k] = - pW[i] * pWts[blockIdx.y] * pM[k];
  }
}

__global__ void VecNegGPU(ScalarType *pML, const ScalarType *pWts, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  if (i < nl) {
    pML[k] = - pWts[blockIdx.y] * pML[k];
  }
}
__global__ void VecNegGPU(ScalarType *pL, const ScalarType *pWts, const ScalarType *pM, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  if (i < nl) {
    pL[k] = - pWts[blockIdx.y] * pM[k];
  }
}

// TODO I would rather use cuBlas functions for reduction for performace reasons
template<int N> inline __device__ void LocalReductionSum(ScalarType *shared) {
  if (threadIdx.x < N) {
    shared[threadIdx.x] += shared[threadIdx.x + N];
  }
  __syncthreads();
  LocalReductionSum<N/2>(shared);
}

template<> inline __device__ void LocalReductionSum<1>(ScalarType *shared) {
  if (threadIdx.x == 0) {
    shared[0] += shared[1];
  }
  __syncthreads();
}

template<int N> __global__ void ReductionSum(ScalarType *res, int n) {
  __shared__ ScalarType value[N];
  
  value[threadIdx.x] = 0.0;
  for (int i=threadIdx.x; i<n; i+=N) {
    value[threadIdx.x] += res[i];
  }
  
  __syncthreads();
  
  LocalReductionSum<N/2>(value);
  
  if (threadIdx.x == 0) {
    res[0] = value[0];
  }
}

template<int N>
__global__ void DistanceMeasureFunctionalGPU(ScalarType *res, 
    const ScalarType *pW, const ScalarType *pWts, 
    const ScalarType *pMr,const ScalarType *pM, 
    int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  __shared__ ScalarType value[N];
  
  ScalarType tmp;
  
  value[threadIdx.x] = 0.0;
  
  if (i < nl) {
    tmp = pMr[k] - pM[k];
    value[threadIdx.x] = tmp*tmp*pW[i]*pWts[blockIdx.y];
  }
  
  __syncthreads();
    
  LocalReductionSum<N/2>(value);
  
  if (threadIdx.x == 0) {
    res[blockIdx.x + blockIdx.y*gridDim.x] = value[0];
  }
}

template<int N>
__global__ void DistanceMeasureFunctionalGPU(ScalarType *res, 
    const ScalarType *pWts, const ScalarType *pMr, const ScalarType *pM, int nl) {
  int i = threadIdx.x + blockIdx.x*blockDim.x;
  int k = blockIdx.y*nl + i;
  
  __shared__ ScalarType value[N];
  ScalarType tmp;
  
  value[threadIdx.x] = 0.0;  
  if (i < nl) {
    tmp = (pMr[k] - pM[k]);
    value[threadIdx.x] = tmp*tmp*pWts[blockIdx.y];
  }
  
  __syncthreads();
    
  LocalReductionSum<N/2>(value);
  
  if (threadIdx.x == 0) {
    res[blockIdx.x + blockIdx.y*gridDim.x] = value[0];
  }
}

namespace reg {
namespace DistanceMeasureKernel {

/* Compute Masked Registration Functional */
PetscErrorCode EvaluateFunctionalSL2::ComputeFunctionalMask() {
  PetscErrorCode ierr = 0;
  dim3 block(256, 1, 1);
  dim3 grid((nl + 255)/256, nc, 1);
  PetscFunctionBegin;
  
  //ierr = AllocateMemoryOnce(res, grid.x*grid.y*sizeof(ScalarType)); CHKERRQ(ierr);
  
  DistanceMeasureFunctionalGPU<256><<<grid, block>>>(res, pW, pWts, pMr, pM, nl);
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  ReductionSum<1024><<<1, 1024>>>(res, grid.x*grid.y);
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  ierr = cudaMemcpy(reinterpret_cast<void*>(&value), reinterpret_cast<void*>(res), sizeof(ScalarType), cudaMemcpyDeviceToHost); CHKERRCUDA(ierr);
    
  PetscFunctionReturn(ierr);
}

/* Compute the Registration Functional */
PetscErrorCode EvaluateFunctionalSL2::ComputeFunctional() {
  PetscErrorCode ierr = 0;
  dim3 block(256, 1, 1);
  dim3 grid((nl + 255)/256, nc, 1);
  PetscFunctionBegin;
  
  //ierr = AllocateMemoryOnce(res, grid.x*grid.y*sizeof(ScalarType)); CHKERRQ(ierr);
  
  DistanceMeasureFunctionalGPU<256><<<grid, block>>>(res, pWts, pMr, pM, nl);
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  ReductionSum<1024><<<1, 1024>>>(res, grid.x*grid.y);
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  ierr = cudaMemcpy(reinterpret_cast<void*>(&value), reinterpret_cast<void*>(res), sizeof(ScalarType), cudaMemcpyDeviceToHost); CHKERRCUDA(ierr);
    
  PetscFunctionReturn(ierr);
}

IntType GetTempResSize(IntType nl, IntType nc) {
  return (nl + 255)/256 * nc;
}

/* Final Condition for Adjoint Equation */
PetscErrorCode FinalConditionSL2::ComputeFinalConditionAE() {
  PetscErrorCode ierr = 0;
  dim3 block(256, 1, 1);
  dim3 grid((nl + 255)/256, nc, 1);
  PetscFunctionBegin;
  
  VecSubGPU<<<grid, block>>>(pL, pWts, pMr, pM, nl);
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  PetscFunctionReturn(ierr);
}

/* Final Condition for Masked Adjoint Equation */
PetscErrorCode FinalConditionSL2::ComputeFinalConditionMaskAE() {
  PetscErrorCode ierr = 0;
  dim3 block(256, 1, 1);
  dim3 grid((nl + 255)/256, nc, 1);
  PetscFunctionBegin;
  
  VecSubMulGPU<<<grid, block>>>(pL, pW, pWts, pMr, pM, nl);
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  PetscFunctionReturn(ierr);
}

/* Final Condition for Incremental Adjoint Equation */
PetscErrorCode FinalConditionSL2::ComputeFinalConditionIAE(bool inplace) {
  PetscErrorCode ierr = 0;
  dim3 block(256, 1, 1);
  dim3 grid((nl + 255)/256, nc, 1);
  PetscFunctionBegin;
  
  if (inplace) {
    VecNegGPU<<<grid, block>>>(pL, pWts, nl);
  } else {
    VecNegGPU<<<grid, block>>>(pL, pWts, pM, nl);
  }
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  //cublasStatus_t stat;
  /*cublasHandle_t handle; 
  cublasCreate(&handle);
  cublasSnrm2(handle, nl*nc, pM, 1, &norm_mtilde_loc);
  cublasDestroy(handle);*/

  
  PetscFunctionReturn(ierr);
}

/* Final Condition for Masked Incremental Adjoint Equation */
PetscErrorCode FinalConditionSL2::ComputeFinalConditionMaskIAE(bool inplace) {
  PetscErrorCode ierr = 0;
  dim3 block(256, 1, 1);
  dim3 grid((nl + 255)/256, nc, 1);
  PetscFunctionBegin;
 
  if (inplace) {
    VecMulGPU<<<grid, block>>>(pL, pW, pWts, nl);
  } else {
    VecMulGPU<<<grid, block>>>(pL, pW, pWts, pM, nl);
  }
  cudaDeviceSynchronize();
  cudaCheckKernelError();
  
  PetscFunctionReturn(ierr);
}


////////////////////////////////////////////////////////////////////////
//> NCC Distance metric routines 
///////////////////////////////////////////////////////////////////////
// The sums of the NCC (NCCSums) are accumulated in double: the (co)variances are differences of
// sums (aa - a a/w), which lost all digits in single precision for images of almost constant
// intensity (e.g. smoothed with --scale-continuation, where the distance became negative).
// pW: the mask (--mask; one value per grid point, the same for all components) or null (w = 1).
// The final conditions (n = nl*nc values; the grid of the kernels is rounded up to whole blocks)
// are those of the NCC of the inner product weighted by the mask, times the mask; pMLtilde may be
// pLtilde (in place). mean_mtilde: the derivative of m1 - mean(m1) is mtilde - mean(mtilde)
// (previously the mean was missing; it is 0 only if the flow preserves the mean, e.g. div(v) = 0)
__global__ void FinalConditionAENCC_kernel (ScalarType *pL, const ScalarType *pW, const ScalarType *pMr, const ScalarType *pM, ScalarType const1, ScalarType const2, ScalarType mean_m1, ScalarType mean_mR, IntType nl, IntType n) {
  IntType k = static_cast<IntType>(threadIdx.x) + static_cast<IntType>(blockIdx.x)*blockDim.x;
  if (k < n) {
    const ScalarType w = (pW != nullptr) ? pW[k % nl] : ScalarType(1);
    pL[k] = w*(const1*(pMr[k]-mean_mR) - const2*(pM[k]-mean_m1));
  }
}
__global__ void FinalConditionIAENCC_kernel (ScalarType *pLtilde, const ScalarType *pW, const ScalarType *pMr, const ScalarType *pM, const ScalarType *pMLtilde, ScalarType const1tilde, ScalarType const3tilde, ScalarType const5, ScalarType mean_m1, ScalarType mean_mR, ScalarType mean_mtilde, IntType nl, IntType n) {
  IntType k = static_cast<IntType>(threadIdx.x) + static_cast<IntType>(blockIdx.x)*blockDim.x;
  if (k < n) {
    const ScalarType w = (pW != nullptr) ? pW[k % nl] : ScalarType(1);
    pLtilde[k] = w*(const1tilde*(pMr[k]-mean_mR) + const3tilde*(pM[k]-mean_m1) - const5*(pMLtilde[k]-mean_mtilde));
  }
}

// the terms of NCCSums of one value k (grid point k % nl, component k / nl)
struct NCCTerms {
  const ScalarType *pW, *pA, *pB, *pT, *pWts;
  IntType nl;
  __host__ __device__ NCCSums operator()(IntType k) const {
    const double w = pW != nullptr ? static_cast<double>(pW[k % nl]) : 1.0;
    const double a = pA[k], b = pB[k];
    const double t = pT != nullptr ? static_cast<double>(pT[k]) : 0.0;
    const double c = pWts != nullptr ? static_cast<double>(pWts[k / nl]) : 1.0;
    NCCSums s;
    s.w = w; s.a = w*a; s.b = w*b; s.aa = w*a*a; s.bb = w*b*b; s.ab = w*a*b;
    s.t = w*t; s.at = w*a*t; s.bt = w*b*t; s.l2 = w*c*(a - b)*(a - b);
    return s;
  }
};
struct NCCPlus {
  __host__ __device__ NCCSums operator()(const NCCSums& x, const NCCSums& y) const {
    NCCSums s;
    s.w = x.w + y.w; s.a = x.a + y.a; s.b = x.b + y.b; s.aa = x.aa + y.aa; s.bb = x.bb + y.bb;
    s.ab = x.ab + y.ab; s.t = x.t + y.t; s.at = x.at + y.at; s.bt = x.bt + y.bt; s.l2 = x.l2 + y.l2;
    return s;
  }
};

// NCCSums of a, b and (if pT is not null) t, over the nl*nc values of this task; pW: the mask
// (may be null); pWts: the weights of the components (for l2; may be null)
static NCCSums ComputeNCCSums(const ScalarType *pW, const ScalarType *pA, const ScalarType *pB,
                              const ScalarType *pT, const ScalarType *pWts, IntType nl, IntType nc) {
  NCCTerms terms;
  terms.pW = pW; terms.pA = pA; terms.pB = pB; terms.pT = pT; terms.pWts = pWts; terms.nl = nl;
  NCCSums zero;
  zero.w = zero.a = zero.b = zero.aa = zero.bb = zero.ab = zero.t = zero.at = zero.bt = zero.l2 = 0.0;
  return thrust::transform_reduce(thrust::device, thrust::counting_iterator<IntType>(0),
                                  thrust::counting_iterator<IntType>(nl*nc), terms, zero, NCCPlus());
}

/* sums for the scale: of the template (pMt) and the reference image, with l2 */
PetscErrorCode EvaluateFunctionalNCC::ComputeScale() {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  sums = ComputeNCCSums(pW, pMt, pMr, nullptr, pWts, nl, nc);
  cudaCheckKernelError();

  PetscFunctionReturn(ierr);
}

/* sums of the functional: of the deformed template (pM) and the reference image */
PetscErrorCode EvaluateFunctionalNCC::ComputeFunctional() {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  sums = ComputeNCCSums(pW, pM, pMr, nullptr, nullptr, nl, nc);
  cudaCheckKernelError();

  PetscFunctionReturn(ierr);
}

/* sums of the final condition of the adjoint equation: of the deformed template and the
   reference image */
PetscErrorCode FinalConditionNCC::ComputeInnerProductsFinalConditionAE() {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  sums = ComputeNCCSums(pW, pM, pMr, nullptr, nullptr, nl, nc);
  cudaCheckKernelError();

  PetscFunctionReturn(ierr);
}

/* and of the incremental state (pMtilde, or pLtilde if inplace) */
PetscErrorCode FinalConditionNCC::ComputeInnerProductsFinalConditionIAE(bool inplace) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  const ScalarType *pMLtilde = inplace ? pLtilde : pMtilde;
  sums = ComputeNCCSums(pW, pM, pMr, pMLtilde, nullptr, nl, nc);
  cudaCheckKernelError();

  PetscFunctionReturn(ierr);
}

/* Final Condition for Adjoint Equation (const1, const2, the means: from the sums) */
PetscErrorCode FinalConditionNCC::ComputeFinalConditionAE() {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  dim3 block(256,1,1);
  dim3 grid((nl*nc + 255)/256,1,1);

  FinalConditionAENCC_kernel<<<grid, block>>>(pL, pW, pMr, pM, const1, const2, mean_m1, mean_mR, nl, nl*nc);
  cudaCheckKernelError();

  PetscFunctionReturn(ierr);
}

/* Final Condition for Incremental Adjoint Equation */
PetscErrorCode FinalConditionNCC::ComputeFinalConditionIAE(bool inplace) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  dim3 block(256,1,1);
  dim3 grid((nl*nc + 255)/256,1,1);

  const ScalarType const1tilde = const1 - const2;
  const ScalarType const3tilde = const3 - const4;
  const ScalarType *pMLtilde = inplace ? pLtilde : pMtilde;
  FinalConditionIAENCC_kernel<<<grid, block>>>(pLtilde, pW, pMr, pM, pMLtilde, const1tilde, const3tilde, const5,
                                               mean_m1, mean_mR, mean_mtilde, nl, nl*nc);
  cudaCheckKernelError();

  PetscFunctionReturn(ierr);
}

} // namespace DistanceMeasureKernel
} // namespace reg
