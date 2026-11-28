/*************************************************************************
 *  Copyright (c) 2016.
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
 
#ifndef _SPECTRALKERNEL_TXX_
#define _SPECTRALKERNEL_TXX_

#include "KernelUtils.hpp"
#include "cuda_fp16.h"
#include "cuda_bf16.h"

using KernelUtils::real3;
using KernelUtils::pow;
using KernelUtils::array3_t;

struct LowPassFilterKernel {
  KernelOperator(int i, real3 w, bool nyquist, ComplexType *x,
      ScalarType l1, ScalarType l2, ScalarType l3, ScalarType scale) {
    if (!(abs(w.x) < l1 && abs(w.y) < l2 && abs(w.z) < l3))
      scale = 0.;
      
    x[i][0] *= scale;
    x[i][1] *= scale;
  }
};

struct HighPassFilterKernel {
  KernelOperator(int i, real3 w, bool nyquist, ComplexType *x,
      ScalarType l1, ScalarType l2, ScalarType l3, ScalarType scale) {
    if (abs(w.x) < l1 && abs(w.y) < l2 && abs(w.z) < l3)
      scale = 0.;
    
    x[i][0] *= scale;
    x[i][1] *= scale;
  }
};

struct NyquistKernel {
  KernelOperator(int i, real3 w, bool nyquist, ComplexType *x) {
    if (nyquist) {
      x[i][0] = 0;
      x[i][1] = 0;
    }
  }
};

struct ScaleKernel {
  KernelOperator(int i, real3 w, bool nyquist, ComplexType *x, ScalarType scale) {
    x[i][0] *= scale;
    x[i][1] *= scale;
  }
};

struct NormKernel {
  ReductionFunctional (int i, real3 w, bool nyquist, ComplexType *x, ScalarType l1, ScalarType l2, ScalarType l3) {
    if (abs(w.x) < l1 && abs(w.y) < l2 && abs(w.z) < l3) 
      return x[i][0]*x[i][0] + x[i][1]*x[i][1];
    else 
      return 0.;
  }
};

struct SpectrumKernel {
  ReductionFunctional (int i, real3 w, bool nyquist, ComplexType *x, int3 w_min, int3 w_max, ScalarType scale) {
    ScalarType Re = x[i][0] * scale;
    ScalarType Im = x[i][1] * scale;
    if ( (abs(w.x) >= w_min.x && abs(w.x) <= w_max.x) || (abs(w.y) >= w_min.y && abs(w.y) <= w_max.y) || (abs(w.z) >= w_min.z && abs(w.z) <= w_max.z) )  {
      return sqrt(Re*Re + Im*Im);
    }
    else 
      return 0.;
  }
};

struct FP16Kernel {
  KernelOperator(int i, real3 w, bool nyquist, ComplexType *x) {
    x[i][0] = __half2float(__float2half_rz(x[i][0]));
    x[i][1] = __half2float(__float2half_rz(x[i][1]));
  }
};

union fp32 {
  float val;
  uint32_t bin;
};

struct BF16Kernel {
  KernelOperator(int i, real3 w, bool nyquist, ComplexType *x) {
    /*fp32 re, im;
    re.val = x[i][0];
    im.val = x[i][1];
    re.bin &= 0xFFFF0000;
    im.bin &= 0xFFFF0000;
    x[i][0] = re.val;
    x[i][1] = im.val;*/
    x[i][0] = __bfloat162float(__float2bfloat16(x[i][0]));
    x[i][1] = __bfloat162float(__float2bfloat16(x[i][1]));
  }
};

#endif // _SPECTRAL_KERNEL_
