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
 *  along with CLAIRE.  If not, see <http://www.gnu.org/licenses/>.
 ************************************************************************/

#ifndef _DISTANCEMEASURENCC_CPP_
#define _DISTANCEMEASURENCC_CPP_

#include "DistanceMeasureNCC.hpp"
#include "DistanceMeasureKernel.hpp"




namespace reg {




/********************************************************************
 * @brief default constructor
 *******************************************************************/
DistanceMeasureNCC::DistanceMeasureNCC() : SuperClass() {
}




/********************************************************************
 * @brief default destructor
 *******************************************************************/
DistanceMeasureNCC::~DistanceMeasureNCC() {
    this->ClearMemory();
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
DistanceMeasureNCC::DistanceMeasureNCC(RegOpt* opt) : SuperClass(opt) {
}




/********************************************************************
 * @brief clean up
 *******************************************************************/
PetscErrorCode DistanceMeasureNCC::ClearMemory() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    PetscFunctionReturn(ierr);
}

namespace {
/********************************************************************
 * @brief the means, variances and covariances of the inner product
 * (weighted by the mask with --mask) from the sums of all tasks
 * (a: the deformed template or the template, b: the reference image,
 * t: the incremental state; see DistanceMeasureKernel::NCCSums)
 *******************************************************************/
struct NCCMoments {
    double meana, meanb, meant;   // means
    double cab, caa, cbb;         // covariance and variances of a and b
    double cat, cbt;              // covariances with t
    double l2;                    // sum w c_k (a - b)^2
};

PetscErrorCode ReduceNCCSums(const DistanceMeasureKernel::NCCSums& loc, NCCMoments& m) {
    PetscErrorCode ierr = 0;
    DistanceMeasureKernel::NCCSums s;
    PetscFunctionBegin;

    static_assert(sizeof(DistanceMeasureKernel::NCCSums) == 10*sizeof(double), "NCCSums: 10 doubles");
    int rval = MPI_Allreduce(const_cast<double*>(reinterpret_cast<const double*>(&loc)),
                             reinterpret_cast<double*>(&s), 10, MPI_DOUBLE, MPI_SUM, PETSC_COMM_WORLD);
    ierr = Assert(rval == MPI_SUCCESS, "mpi error"); CHKERRQ(ierr);
    if (!(s.w > 0.0)) {
        ierr = ThrowError("--mask: the mask is zero everywhere"); CHKERRQ(ierr);
    }
    m.meana = s.a/s.w;
    m.meanb = s.b/s.w;
    m.meant = s.t/s.w;
    m.cab = s.ab - s.a*s.b/s.w;
    m.caa = s.aa - s.a*s.a/s.w;
    m.cbb = s.bb - s.b*s.b/s.w;
    m.cat = s.at - s.a*s.t/s.w;
    m.cbt = s.bt - s.b*s.t/s.w;
    m.l2 = s.l2;

    PetscFunctionReturn(ierr);
}
}  // namespace




/********************************************************************
 * @brief Set up scale for NCC measure given by
 * scale = D_SL2(mR,mT)/D_NCC(mR,mT); with a mask, both weighted by
 * the mask (the NCC of the inner product weighted by the mask)
 *******************************************************************/
PetscErrorCode DistanceMeasureNCC::SetupScale(){
    PetscErrorCode ierr = 0;
    DistanceMeasureKernel::EvaluateFunctionalNCC kernel;
    NCCMoments mm;
    IntType nc;
    ScalarType hd;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_TemplateImage != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    // get sizes
    nc = this->m_Opt->m_Domain.nc;
    kernel.nc = nc;
    kernel.nl = this->m_Opt->m_Domain.nl;
    hd  = this->m_Opt->GetLebesgueMeasure();

    kernel.pW = NULL;
    ierr = this->m_TemplateImage->GetArrayRead(kernel.pMt); CHKERRQ(ierr);
    ierr = this->m_ReferenceImage->GetArrayRead(kernel.pMr); CHKERRQ(ierr);
    ierr = GetRawPointerRead(this->m_ObjWts, &kernel.pWts); CHKERRQ(ierr);
    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->GetArrayRead(kernel.pW); CHKERRQ(ierr);
    }

    ierr = kernel.ComputeScale(); CHKERRQ(ierr);

    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->RestoreArray(); CHKERRQ(ierr);
    }
    ierr = this->m_ReferenceImage->RestoreArray(); CHKERRQ(ierr);
    ierr = this->m_TemplateImage->RestoreArray(); CHKERRQ(ierr);
    ierr = RestoreRawPointerRead(this->m_ObjWts, &kernel.pWts); CHKERRQ(ierr);

    // the two distance measures and the scale
    ierr = ReduceNCCSums(kernel.sums, mm); CHKERRQ(ierr);
    const double l2distance = 0.5*static_cast<double>(hd)*mm.l2/static_cast<double>(nc);
    const double nccdistance = 0.5 - 0.5*(mm.cab*mm.cab)/(mm.caa*mm.cbb);
    this->m_Opt->m_Distance.scale = static_cast<ScalarType>(l2distance/nccdistance);

    if (this->m_Opt->m_Verbosity > 1) {
        std::stringstream ss;
        ss << "distance measure scale: " << this->m_Opt->m_Distance.scale;
        ierr = DbgMsg1(ss.str()); CHKERRQ(ierr);
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief evaluate the functional (i.e., the distance measure)
 * D = scale*(0.5 - 0.5*<m1,mR>^2/(<m1,m1> <mR,mR>)), m1 and mR minus
 * their means (with a mask: of the inner product weighted by the mask)
 *******************************************************************/
PetscErrorCode DistanceMeasureNCC::EvaluateFunctional(ScalarType* D) {
    PetscErrorCode ierr = 0;
    DistanceMeasureKernel::EvaluateFunctionalNCC kernel;
    NCCMoments mm;
    IntType nt;
    ScalarType scale;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_StateVariable != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    // Get sizes
    nt = this->m_Opt->m_Domain.nt;
    kernel.nc = this->m_Opt->m_Domain.nc;
    kernel.nl = this->m_Opt->m_Domain.nl;
    scale = this->m_Opt->m_Distance.scale;

    kernel.pW = NULL;
    ierr = this->m_StateVariable->GetArrayRead(kernel.pM, 0, nt); CHKERRQ(ierr);
    ierr = this->m_ReferenceImage->GetArrayRead(kernel.pMr); CHKERRQ(ierr);
    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->GetArrayRead(kernel.pW); CHKERRQ(ierr);
    }

    ierr = kernel.ComputeFunctional(); CHKERRQ(ierr);

    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->RestoreArray(); CHKERRQ(ierr);
    }
    ierr = this->m_ReferenceImage->RestoreArray(); CHKERRQ(ierr);
    ierr = this->m_StateVariable->RestoreArray(); CHKERRQ(ierr);

    // Objective value
    ierr = ReduceNCCSums(kernel.sums, mm); CHKERRQ(ierr);
    *D = static_cast<ScalarType>(static_cast<double>(scale)*(0.5 - 0.5*(mm.cab*mm.cab)/(mm.caa*mm.cbb)));

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set final condition for adjoint equation
 * (varies for different distance measures)
 *******************************************************************/
PetscErrorCode DistanceMeasureNCC::SetFinalConditionAE() {
    PetscErrorCode ierr = 0;
    IntType nt;
    ScalarType hd, scale;
    NCCMoments mm;
    DistanceMeasureKernel::FinalConditionNCC kernel;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_StateVariable != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_AdjointVariable != NULL, "null pointer"); CHKERRQ(ierr);

    nt = this->m_Opt->m_Domain.nt;
    kernel.nc = this->m_Opt->m_Domain.nc;
    kernel.nl = this->m_Opt->m_Domain.nl;
    hd  = this->m_Opt->GetLebesgueMeasure();
    scale = this->m_Opt->m_Distance.scale;

    // Index for final condition
    kernel.pW = NULL;
    ierr = this->m_StateVariable->GetArrayRead(kernel.pM, 0, nt); CHKERRQ(ierr);
    ierr = this->m_ReferenceImage->GetArrayRead(kernel.pMr); CHKERRQ(ierr);
    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->GetArrayRead(kernel.pW); CHKERRQ(ierr);
    }

    if (this->m_Opt->m_OptPara.method == FULLNEWTON) {
      ierr = this->m_AdjointVariable->GetArrayReadWrite(kernel.pL, 0, nt); CHKERRQ(ierr);
    } else {
      ierr = this->m_AdjointVariable->GetArrayReadWrite(kernel.pL); CHKERRQ(ierr);
    }

    /* compute terminal condition (m1, mR minus their means)
       lambda = (<m1,mR>/<m1,m1><mR,mR>) * (mR - (<m1,mR>/<m1,m1>)*m1)
       with a mask: of the inner product weighted by the mask, times the mask
    */
    ierr = kernel.ComputeInnerProductsFinalConditionAE(); CHKERRQ(ierr);
    ierr = ReduceNCCSums(kernel.sums, mm); CHKERRQ(ierr);
    const double c = static_cast<double>(scale)/static_cast<double>(hd);
    kernel.const1 = static_cast<ScalarType>(c*mm.cab/(mm.caa*mm.cbb));
    kernel.const2 = static_cast<ScalarType>(c*mm.cab*mm.cab/(mm.caa*mm.caa*mm.cbb));
    kernel.mean_m1 = static_cast<ScalarType>(mm.meana);
    kernel.mean_mR = static_cast<ScalarType>(mm.meanb);
    ierr = kernel.ComputeFinalConditionAE(); CHKERRQ(ierr);

    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->RestoreArray(); CHKERRQ(ierr);
    }
    ierr = this->m_AdjointVariable->RestoreArray(); CHKERRQ(ierr);
    ierr = this->m_ReferenceImage->RestoreArray(); CHKERRQ(ierr);
    ierr = this->m_StateVariable->RestoreArray(); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set final condition for incremental adjoint equation
 * (varies for different distance measures)
 *******************************************************************/
PetscErrorCode DistanceMeasureNCC::SetFinalConditionIAE() {
    PetscErrorCode ierr = 0;
    IntType nt;
    ScalarType hd, scale;
    NCCMoments mm;
    DistanceMeasureKernel::FinalConditionNCC kernel;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_IncAdjointVariable != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_IncStateVariable != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_StateVariable != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    nt = this->m_Opt->m_Domain.nt;
    kernel.nc = this->m_Opt->m_Domain.nc;
    kernel.nl = this->m_Opt->m_Domain.nl;
    hd  = this->m_Opt->GetLebesgueMeasure();
    scale = this->m_Opt->m_Distance.scale;

    bool inplace = (this->m_IncAdjointVariable == this->m_IncStateVariable);

    // Index for final condition
    kernel.pW = NULL;
    kernel.pMtilde = NULL;
    ierr = this->m_StateVariable->GetArrayRead(kernel.pM, 0, nt); CHKERRQ(ierr);
    ierr = this->m_ReferenceImage->GetArrayRead(kernel.pMr); CHKERRQ(ierr);
    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->GetArrayRead(kernel.pW); CHKERRQ(ierr);
    }

    if (this->m_Opt->m_OptPara.method == FULLNEWTON) {
        if (inplace) {
          ierr = ThrowError("full Newton Scheme can not be inplace"); CHKERRQ(ierr);
        }
        ierr = this->m_IncAdjointVariable->GetArrayReadWrite(kernel.pLtilde, 0, nt); CHKERRQ(ierr);
        ierr = this->m_IncStateVariable->GetArrayRead(kernel.pMtilde, 0, nt); CHKERRQ(ierr);
    } else {
      ierr = this->m_IncAdjointVariable->GetArrayReadWrite(kernel.pLtilde); CHKERRQ(ierr);
      if (!inplace) {
        ierr = this->m_IncStateVariable->GetArrayRead(kernel.pMtilde); CHKERRQ(ierr);
      }
    }

    // the terminal condition of lambda tilde (with a mask: of the inner product weighted by
    // the mask, times the mask)
    ierr = kernel.ComputeInnerProductsFinalConditionIAE(inplace); CHKERRQ(ierr);
    ierr = ReduceNCCSums(kernel.sums, mm); CHKERRQ(ierr);
    const double c = static_cast<double>(scale)/static_cast<double>(hd);
    const double c11 = mm.caa, cRR = mm.cbb, c1R = mm.cab, c1t = mm.cat, cRt = mm.cbt;
    kernel.const1 = static_cast<ScalarType>(c*cRt/(c11*cRR));
    kernel.const2 = static_cast<ScalarType>(2.0*c*c1R*c1t/(c11*c11*cRR));
    kernel.const3 = static_cast<ScalarType>(4.0*c*c1R*c1R*c1t/(c11*c11*c11*cRR));
    kernel.const4 = static_cast<ScalarType>(2.0*c*c1R*cRt/(c11*c11*cRR));
    kernel.const5 = static_cast<ScalarType>(c*c1R*c1R/(c11*c11*cRR));
    kernel.mean_m1 = static_cast<ScalarType>(mm.meana);
    kernel.mean_mR = static_cast<ScalarType>(mm.meanb);
    kernel.mean_mtilde = static_cast<ScalarType>(mm.meant);
    ierr = kernel.ComputeFinalConditionIAE(inplace); CHKERRQ(ierr);

    if (this->m_Mask != NULL) {
        ierr = this->m_Mask->RestoreArray(); CHKERRQ(ierr);
    }
    ierr = this->m_IncAdjointVariable->RestoreArray(); CHKERRQ(ierr);
    if (!inplace) {
      ierr = this->m_IncStateVariable->RestoreArray(); CHKERRQ(ierr);
    }
    ierr = this->m_StateVariable->RestoreArray(); CHKERRQ(ierr);
    ierr = this->m_ReferenceImage->RestoreArray(); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}

}  // namespace reg




#endif  // _DISTANCEMEASURENCC_CPP_
