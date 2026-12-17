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

#ifndef _DISTANCEMEASUREKERNEL_HPP_
#define _DISTANCEMEASUREKERNEL_HPP_

#include "RegOpt.hpp"
#include "CLAIREUtils.hpp"

namespace reg {
namespace DistanceMeasureKernel {
  
struct EvaluateFunctionalSL2 {
  const ScalarType *pW;
  const ScalarType *pM;
  const ScalarType *pMr;
  const ScalarType *pWts;
  
  ScalarType *res;
  
  IntType nl;
  IntType nc;
  
  ScalarType value;
  
  PetscErrorCode ComputeFunctional();
  PetscErrorCode ComputeFunctionalMask();
};

IntType GetTempResSize(IntType nl, IntType nc);

/* sums of the NCC, accumulated in double; with a mask (--mask), weighted by the mask w (one value
   per grid point, the same for all image components; without, w = 1), over all components. The
   (masked) NCC is the NCC of the inner product <a,b>_w = sum_x w(x) a(x) b(x): its means are a/w
   and b/w, its (co)variances ab - a b/w, aa - a a/w and bb - b b/w. a: the deformed template (or
   the template), b: the reference image, t: the incremental state (the Hessian) */
struct NCCSums {
  double w;    // sum w
  double a;    // sum w a
  double b;    // sum w b
  double aa;   // sum w a^2
  double bb;   // sum w b^2
  double ab;   // sum w a b
  double t;    // sum w t
  double at;   // sum w a t
  double bt;   // sum w b t
  double l2;   // sum w c_k (a - b)^2, c_k the weight of component k (the scale of the NCC)
};

struct EvaluateFunctionalNCC {
  const ScalarType *pW;     // the mask or null
  const ScalarType *pM;
  const ScalarType *pMr;
  const ScalarType *pMt;
  const ScalarType *pWts;
  NCCSums sums;             // of this task

  IntType nl;
  IntType nc;

  PetscErrorCode ComputeFunctional();   // sums of m1 (pM) and mR
  PetscErrorCode ComputeScale();        // sums of mT (pMt) and mR, with l2
};

struct FinalConditionSL2 {
  ScalarType *pL;
  const ScalarType *pM;
  const ScalarType *pMr;
  const ScalarType *pW;
  const ScalarType *pWts;
  ScalarType norm_mtilde_loc;
  
  IntType nl;
  IntType nc;
  
  PetscErrorCode ComputeFinalConditionAE();
  PetscErrorCode ComputeFinalConditionMaskAE();
  PetscErrorCode ComputeFinalConditionIAE(bool);
  PetscErrorCode ComputeFinalConditionMaskIAE(bool);
};

struct FinalConditionNCC {
  ScalarType *pL;
  ScalarType *pLtilde;
  const ScalarType *pMtilde;
  const ScalarType *pM;
  const ScalarType *pMr;
  const ScalarType *pW;     // the mask or null
  ScalarType const1;
  ScalarType const2;
  ScalarType const3;
  ScalarType const4;
  ScalarType const5;
  ScalarType mean_m1;
  ScalarType mean_mR;
  ScalarType mean_mtilde;
  NCCSums sums;             // of this task

  IntType nl;
  IntType nc;

  PetscErrorCode ComputeFinalConditionAE();
  PetscErrorCode ComputeFinalConditionIAE(bool);
  PetscErrorCode ComputeInnerProductsFinalConditionAE();       // sums of m1 and mR
  PetscErrorCode ComputeInnerProductsFinalConditionIAE(bool);  // and of mtilde
};

} // namespace DistanceMeasureKernel
} // namespace reg

#endif
