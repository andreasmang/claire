/*************************************************************************
 *  Copyright (c) 2018. Malte Brunn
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
 *  along with CLAIRE.  If not, see <http://www.gnu.org/licenses/>.
 ************************************************************************/
 
#ifndef _SEMILAGRANGIANKERNEL_TXX_
#define _SEMILAGRANGIANKERNEL_TXX_

#include "KernelUtils.hpp"
#include "cuda_fp16.h"
#include "cuda_bf16.h"

__device__ inline float fp16_filter(float val) {
  return __half2float(__float2half_rz(val));
}
__device__ inline float bf16_filter(float val) {
  return __bfloat162float(__float2bfloat16(val));
}
__device__ inline float i16_filter(float val) {
  return static_cast<float>(static_cast<int16_t>(val*128.))/128.;
}

#define TYPE_FILTER(X) X
//#define TYPE_FILTER(X) i16_filter(X)

struct RK2Kernel {
  // Step1
  template<typename T> KernelOperator (int i, int3 p, 
                                       T *x, T *y, T *z, 
                                       const T *vx, const T *vy, const T *vz,
                                       const T ix, const T iy, const T iz,
                                       const T hx, const T hy, const T hz) {
    x[i] = ix*static_cast<T>(p.x) - hx*vx[i];
    y[i] = iy*static_cast<T>(p.y) - hy*vy[i];
    z[i] = iz*static_cast<T>(p.z) - hz*vz[i];
  }
  // Step2
  template<typename T> KernelOperator (int i, int3 p, 
                                       T *x, T *y, T *z, 
                                       const T *vx, const T *vy, const T *vz,
                                       const T *vxx, const T *vyx, const T *vzx,
                                       const T ix, const T iy, const T iz,
                                       const T hx, const T hy, const T hz) {
    x[i] = TYPE_FILTER(ix*static_cast<T>(p.x) - hx*(vx[i] + vxx[i]));
    y[i] = TYPE_FILTER(iy*static_cast<T>(p.y) - hy*(vy[i] + vyx[i]));
    z[i] = TYPE_FILTER(iz*static_cast<T>(p.z) - hz*(vz[i] + vzx[i]));
  }
  // Step2 inplace
  template<typename T> KernelOperator (int i, int3 p, 
                                       const T *vx, const T *vy, const T *vz,
                                       T *vxx, T *vyx, T *vzx,
                                       const T ix, const T iy, const T iz,
                                       const T hx, const T hy, const T hz) {
    vxx[i] = TYPE_FILTER(ix*static_cast<T>(p.x) - hx*(vx[i] + vxx[i]));
    vyx[i] = TYPE_FILTER(iy*static_cast<T>(p.y) - hy*(vy[i] + vyx[i]));
    vzx[i] = TYPE_FILTER(iz*static_cast<T>(p.z) - hz*(vz[i] + vzx[i]));
  }
};

#endif
