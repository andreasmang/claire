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
 *  along with CLAIRE. If not, see <http://www.gnu.org/licenses/>.
 ************************************************************************/

#ifndef _CLAIREINTERFACE_CPP_
#define _CLAIREINTERFACE_CPP_

#include <algorithm>

#include "CLAIREInterface.hpp"




namespace reg {




/********************************************************************
 * @brief default constructor
 *******************************************************************/
CLAIREInterface::CLAIREInterface() {
    this->Initialize();
}




/********************************************************************
 * @brief default destructor
 *******************************************************************/
CLAIREInterface::~CLAIREInterface(void) {
    this->ClearMemory();
}




/********************************************************************
 * @brief constructor
 * @param[in] opt base class for registration options and arguments
 *******************************************************************/
CLAIREInterface::CLAIREInterface(RegOpt* opt) {
    this->Initialize();
    this->m_Opt = opt;
}




/********************************************************************
 * @brief init variables
 *******************************************************************/
PetscErrorCode CLAIREInterface::Initialize(void) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt = NULL;
    this->m_PreProc = NULL;
    this->m_ReadWrite = NULL;
    this->m_Optimizer = NULL;
    this->m_Precond = NULL;
    this->m_RegProblem = NULL;

    this->m_Mask = NULL;
    this->m_TemplateImage = NULL;
    this->m_ReferenceImage = NULL;

    this->m_TemplatePyramid = NULL;
    this->m_ReferencePyramid = NULL;

    this->m_Solution = NULL;

    this->m_CellDensity = NULL;
    this->m_AuxVariable = NULL;

    this->m_IsTemplateSet = false;
    this->m_IsReferenceSet = false;
    this->m_IsMaskSet = false;

    this->m_DeleteSolution = true;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief clean up
 *******************************************************************/
PetscErrorCode CLAIREInterface::ClearMemory(void) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    // delete class for registration problem
    if (this->m_RegProblem != NULL) {
        delete this->m_RegProblem;
        this->m_RegProblem = NULL;
    }

    // delete class for optimizer
    if (this->m_Optimizer != NULL) {
        delete this->m_Optimizer;
        this->m_Optimizer = NULL;
    }

    // delete class for pre-processing
    if (this->m_PreProc != NULL) {
        delete this->m_PreProc;
        this->m_PreProc = NULL;
    }

    // delete class for preconditioner
    if (this->m_Precond != NULL) {
        delete this->m_Precond;
        this->m_Precond = NULL;
    }

    if (this->m_DeleteSolution) {
        if (this->m_Solution != NULL) {
            delete this->m_Solution;
            this->m_Solution = NULL;
        }
    }

    if (this->m_ReferencePyramid != NULL) {
        delete this->m_ReferencePyramid;
        this->m_ReferencePyramid = NULL;
    }

    if (this->m_TemplatePyramid != NULL) {
        delete this->m_TemplatePyramid;
        this->m_TemplatePyramid = NULL;
    }

    // if we did not read/set the images, we can
    // destroy the containers
    if (!this->m_IsReferenceSet) {
        if (this->m_ReferenceImage != NULL) {
            ierr = VecDestroy(&this->m_ReferenceImage); CHKERRQ(ierr);
            this->m_ReferenceImage = NULL;
        }
    }

    if (!this->m_IsTemplateSet) {
        if (this->m_TemplateImage != NULL) {
            ierr = VecDestroy(&this->m_TemplateImage); CHKERRQ(ierr);
            this->m_TemplateImage = NULL;
        }
    }

    if (!this->m_IsMaskSet) {
        if (this->m_Mask != NULL) {
            ierr = VecDestroy(&this->m_Mask); CHKERRQ(ierr);
            this->m_Mask = NULL;
        }
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set initial guess
 * @param[in] x    vector field that contains initial guess
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetInitialGuess(VecField* x, bool copy) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    // the input better is not zero
    ierr = Assert(x != NULL, "null pointer"); CHKERRQ(ierr);

    if (copy) {
        // if we have not setup initial guess, do so
        if (this->m_Solution == NULL) {
            try {this->m_Solution = new VecField(this->m_Opt);}
            catch (std::bad_alloc& err) {
                ierr = reg::ThrowError(err); CHKERRQ(ierr);
            }
        }
        ierr = this->m_Solution->Copy(x); CHKERRQ(ierr);
        this->m_DeleteSolution = true;
    } else {
        this->m_Solution = x;
        this->m_DeleteSolution = false;
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief get solution of optimization problem
 * @param[out] x    vector field for solution; needs to be allocated
 * elswhere
 *******************************************************************/
PetscErrorCode CLAIREInterface::GetSolution(VecField* x, bool copy) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    // the input better is not zero
    ierr = Assert(x != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);

    if (copy) {
        ierr = x->Copy(this->m_Solution); CHKERRQ(ierr);
    } else {
        x = this->m_Solution;
    }
    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set read write operator
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetReadWrite(ReadWriteReg* readwrite) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = Assert(readwrite != NULL, "null pointer"); CHKERRQ(ierr);
    this->m_ReadWrite = readwrite;
    if (this->m_PreProc) {
        ierr = this->m_PreProc->SetReadWrite(this->m_ReadWrite); CHKERRQ(ierr);
    }
    // the normalization of the images set before (outputs in the units of the inputs)
    ierr = this->m_ReadWrite->SetNormalizationR(this->m_ShiftR, this->m_ScaleR); CHKERRQ(ierr);
    ierr = this->m_ReadWrite->SetNormalizationT(this->m_ShiftT, this->m_ScaleT); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set reference image (i.e., the fixed image)
 * we normalize the intensity values to [0,1]
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetReferenceImage(Vec mR) {
    PetscErrorCode ierr = 0;
    IntType nc;
    PetscFunctionBegin;

    ierr = Assert(mR != NULL, "null pointer"); CHKERRQ(ierr);

    nc = this->m_Opt->m_Domain.nc;

    // by default we rescale the intensity range to [0,1]
    if (this->m_Opt->m_RegFlags.applyrescaling) {
        if (this->m_Opt->m_Verbosity > 2) {
          ierr = DbgMsg2("normalize mR"); CHKERRQ(ierr);
        }
        ierr = Normalize(mR, nc, &this->m_ShiftR, &this->m_ScaleR); CHKERRQ(ierr);
    } else {
        this->m_ShiftR.clear(); this->m_ScaleR.clear();
    }
    // the outputs (WriteR, WriteT) in the units of the input
    if (this->m_ReadWrite != NULL) {
        ierr = this->m_ReadWrite->SetNormalizationR(this->m_ShiftR, this->m_ScaleR); CHKERRQ(ierr);
    }

//    ierr = ShowValues(mR, nc); CHKERRQ(ierr);

    this->m_ReferenceImage = mR;
    this->m_IsReferenceSet = true;

    PetscFunctionReturn(ierr);
}



/********************************************************************
 * @brief set the mask of the distance measure (the pointer, not copied)
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetMask(Vec mask) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = Assert(mask != NULL, "null pointer"); CHKERRQ(ierr);
    this->m_Mask = mask;
    this->m_IsMaskSet = true;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set template image
 * we normalize the intensity values to [0,1]
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetTemplateImage(Vec mT) {
    PetscErrorCode ierr = 0;
    IntType nc;
    PetscFunctionBegin;

    ierr = Assert(mT != NULL, "null pointer"); CHKERRQ(ierr);

    nc = this->m_Opt->m_Domain.nc;

    // by default we rescale the intensity range to [0,1]
    if (this->m_Opt->m_RegFlags.applyrescaling) {
        if (this->m_Opt->m_Verbosity > 2) {
          ierr = DbgMsg2("normalize mT"); CHKERRQ(ierr);
        }
        ierr = Normalize(mT, nc, &this->m_ShiftT, &this->m_ScaleT); CHKERRQ(ierr);
    } else {
        this->m_ShiftT.clear(); this->m_ScaleT.clear();
    }
    // the outputs (WriteR, WriteT) in the units of the input
    if (this->m_ReadWrite != NULL) {
        ierr = this->m_ReadWrite->SetNormalizationT(this->m_ShiftT, this->m_ScaleT); CHKERRQ(ierr);
    }

//    ierr = ShowValues(mT, nc); CHKERRQ(ierr);

    this->m_TemplateImage = mT;
    this->m_IsTemplateSet = true;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set the auxiliary variable (the pointer, not copied)
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetAuxVariable(Vec mQ) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = Assert(mQ != NULL, "null pointer"); CHKERRQ(ierr);
    // reset registration problem
//    if (this->m_RegProblem == NULL) {
//        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
//    }
//    ierr = this->m_RegProblem->SetCellDensity(mQ); CHKERRQ(ierr);
    this->m_AuxVariable = mQ;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set the cell density (the pointer, not copied)
 *******************************************************************/
PetscErrorCode CLAIREInterface::SetCellDensity(Vec mC) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = Assert(mC != NULL, "null pointer"); CHKERRQ(ierr);
    // reset registration problem
//    if (this->m_RegProblem == NULL) {
//        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
//    }
//    ierr = this->m_RegProblem->SetCellDensity(mC); CHKERRQ(ierr);
    this->m_CellDensity = mC;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief get final state at t=1 for current iterate v
 * (stored in state variable)
 *******************************************************************/
PetscErrorCode CLAIREInterface::GetFinalState(Vec m1) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = Assert(m1 != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = this->m_RegProblem->GetFinalState(m1); CHKERRQ(ierr);
    /*ierr = this->m_RegProblem->GetStateVariable(m); CHKERRQ(ierr);

    nc = this->m_Opt->m_Domain.nc;
    nl = this->m_Opt->m_Domain.nl;
    nt = this->m_Opt->m_Domain.nt;

    ierr = VecGetArray(m, &p_m); CHKERRQ(ierr);
    ierr = VecGetArray(m1, &p_m1); CHKERRQ(ierr);

    try {std::copy(p_m+nt*nc*nl, p_m+(nt+1)*nc*nl, p_m1);}
    catch (std::exception& err) {
        ierr = ThrowError(err); CHKERRQ(ierr);
    }

    ierr = VecRestoreArray(m, &p_m); CHKERRQ(ierr);
    ierr = VecRestoreArray(m1, &p_m1); CHKERRQ(ierr);*/

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set read/write object
 *******************************************************************/
PetscErrorCode CLAIREInterface::DispLevelMsg(std::string msg, int rank) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    if (rank == 0) {
        std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    }

    ierr = Msg(msg); CHKERRQ(ierr);

    if (rank == 0) {
        std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief evalute the regularization functional
 * @param[in] v velocity field
 * @param[out] value sobolev norm of velocity v
 *******************************************************************/
PetscErrorCode CLAIREInterface
::EvaluateRegularizationFunctional(ScalarType* value, VecField* v) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = Assert(v != NULL, "null pointer"); CHKERRQ(ierr);

    // reset registration problem
    if (this->m_RegProblem == NULL) {
        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    }

    ierr = this->m_RegProblem->EvaluateRegularizationFunctional(value, v); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief evalute the regularization functional
 * @param[in] v velocity field
 * @param[out] value sobolev norm of velocity v
 *******************************************************************/
PetscErrorCode CLAIREInterface
::EvaluateGradient(ScalarType* gnorm, VecField* vel) {
    PetscErrorCode ierr = 0;
    Vec g = NULL, v = NULL, mR = NULL, mT = NULL;
    ScalarType value;
    IntType nl, ng;
    PetscFunctionBegin;

    ierr = Assert(vel != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = vel->GetSize(nl, ng); CHKERRQ(ierr);

    ierr = VecCreate(g, 3*nl, 3*ng); CHKERRQ(ierr);
    ierr = VecCreate(v, 3*nl, 3*ng); CHKERRQ(ierr);

    ierr = vel->GetComponents(v); CHKERRQ(ierr);

    // reset registration problem
    if (this->m_RegProblem == NULL) {
        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    }

    ierr = this->SetupData(mR, mT); CHKERRQ(ierr);

    ierr = this->m_RegProblem->EvaluateObjective(&value, v); CHKERRQ(ierr);
    ierr = this->m_RegProblem->EvaluateGradient(g, v); CHKERRQ(ierr);

    ierr = VecNorm(g, NORM_2, gnorm); CHKERRQ(ierr);

    if (g != NULL) {ierr = VecDestroy(&g); CHKERRQ(ierr);}
    if (v != NULL) {ierr = VecDestroy(&v); CHKERRQ(ierr);}

    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr);}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr);}

    PetscFunctionReturn(ierr);
}






/********************************************************************
 * @brief set up the registration problem and optimizer
 ********************************************************************/
PetscErrorCode CLAIREInterface::SetupSolver() {
    PetscErrorCode ierr = 0;
    std::stringstream ss;
    ScalarType vn1, vn2, vn3;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    if (this->m_Opt->m_Verbosity > 2) {
        ierr = DbgMsg2("setting up solver"); CHKERRQ(ierr);
    }

    if (this->m_Opt->m_Verbosity > 2) {
        ierr = DbgMsg2(" >> allocation of optimizer"); CHKERRQ(ierr);
    }
    // reset optimizer
    if (this->m_Optimizer != NULL) {
        delete this->m_Optimizer;
        this->m_Optimizer = NULL;
    }
    try {this->m_Optimizer = new OptimizerType(this->m_Opt);}
    catch (std::bad_alloc& err) {
        ierr = reg::ThrowError(err); CHKERRQ(ierr);
    }

    // set up optimization/registration problem
    ierr = this->SetupRegProblem(); CHKERRQ(ierr);

    // reset/setup preprocessing
    if (this->m_PreProc != NULL) {
        delete this->m_PreProc; this->m_PreProc = NULL;
    }
    try {this->m_PreProc = new Preprocessing(this->m_Opt);}
    catch (std::bad_alloc& err) {
        ierr = reg::ThrowError(err); CHKERRQ(ierr);
    }
    if (this->m_ReadWrite) {
        ierr = this->m_PreProc->SetReadWrite(this->m_ReadWrite); CHKERRQ(ierr);
    }


    if (this->m_Opt->m_KrylovMethod.pctype != NOPC) {
        if (this->m_Opt->m_Verbosity > 2) {
            ierr = DbgMsg("allocating preconditioner"); CHKERRQ(ierr);
        }
        // reset/setup preconditioner
        if (this->m_Precond != NULL) {
            delete this->m_Precond; this->m_Precond = NULL;
        }
        try {this->m_Precond = new Preconditioner(this->m_Opt);}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
        ierr = this->m_Precond->SetPreProc(this->m_PreProc); CHKERRQ(ierr);
        ierr = this->m_Precond->SetProblem(this->m_RegProblem); CHKERRQ(ierr);
        ierr = this->m_Optimizer->SetPreconditioner(this->m_Precond); CHKERRQ(ierr);
    }

    // set up initial condition
    if (this->m_Solution == NULL) {
        if (this->m_Opt->m_Verbosity > 2) {
            ierr = DbgMsg2("allocating solution vector"); CHKERRQ(ierr);
        }
        try {this->m_Solution = new VecField(this->m_Opt);}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
        ierr = this->m_Solution->SetValue(0.0); CHKERRQ(ierr);
    }

    if (this->m_Opt->m_Verbosity > 1) {
        ierr = VecNorm(this->m_Solution->m_X1, NORM_2, &vn1); CHKERRQ(ierr);
        ierr = VecNorm(this->m_Solution->m_X2, NORM_2, &vn2); CHKERRQ(ierr);
        ierr = VecNorm(this->m_Solution->m_X3, NORM_2, &vn3); CHKERRQ(ierr);
        ss  << "norm of initial guess: "
            << std::scientific << "(" << vn1 << " " << vn2 << " " << vn3 << ")";
        ierr = DbgMsg1(ss.str()); CHKERRQ(ierr);
        ss.clear(); ss.str(std::string());
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set up the data (e.g., apply preprocessing)
 ********************************************************************/
PetscErrorCode CLAIREInterface::SetupData(Vec& mR, Vec& mT) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;
    IntType nc;

    this->m_Opt->Enter(__func__);
    
    nc = this->m_Opt->m_Domain.nc;
    // presmoothing, if necessary
    
    if (!this->m_Opt->m_RegFlags.runsynprob && this->m_IsTemplateSet && this->m_IsReferenceSet) {
        ierr = Assert(this->m_TemplateImage != NULL, "null pointer"); CHKERRQ(ierr);
        ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

        // allocate
        ierr = VecDuplicate(this->m_TemplateImage, &mT); CHKERRQ(ierr);
        ierr = VecDuplicate(this->m_ReferenceImage, &mR); CHKERRQ(ierr);
        
        ierr = VecCopy(this->m_ReferenceImage, mR); CHKERRQ(ierr);
        ierr = VecCopy(this->m_TemplateImage, mT); CHKERRQ(ierr);

        if (this->m_Opt->m_RegFlags.applysmoothing) {
            if (this->m_Opt->m_Verbosity > 2) {
              ierr = DbgMsg2("start smoothing"); CHKERRQ(ierr);
            }

            if (this->m_PreProc == NULL) {
                try{this->m_PreProc = new Preprocessing(this->m_Opt);}
                catch (std::bad_alloc& err) {
                    ierr = reg::ThrowError(err); CHKERRQ(ierr);
                }
            }
            ierr = this->m_PreProc->Smooth(mR, nc); CHKERRQ(ierr);
            ierr = this->m_PreProc->Smooth(mT, nc); CHKERRQ(ierr);
        } /*else {
            ierr = VecCopy(this->m_ReferenceImage, mR); CHKERRQ(ierr);
            ierr = VecCopy(this->m_TemplateImage, mT); CHKERRQ(ierr);
        }*/
        ierr = this->m_RegProblem->SetReferenceImage(mR); CHKERRQ(ierr);
        ierr = this->m_RegProblem->SetTemplateImage(mT); CHKERRQ(ierr);

        if (this->m_IsMaskSet) {
/*          if (this->m_PreProc == NULL) {
                try{this->m_PreProc = new Preprocessing(this->m_Opt);}
                catch (std::bad_alloc& err) {
                    ierr = reg::ThrowError(err); CHKERRQ(ierr);
                }
            }
            ierr = this->m_PreProc->Smooth(mask, this->m_Mask); CHKERRQ(ierr); */
            ierr = this->m_RegProblem->SetMask(this->m_Mask); CHKERRQ(ierr);
        }

    } else {
        // set up synthetic test problem
        ierr = this->m_RegProblem->SetupSyntheticProb(this->m_ReferenceImage, this->m_TemplateImage, this->m_Solution); CHKERRQ(ierr);
        ierr = this->m_RegProblem->SetReferenceImage(this->m_ReferenceImage); CHKERRQ(ierr);
        ierr = this->m_RegProblem->SetTemplateImage(this->m_TemplateImage); CHKERRQ(ierr);
    }

    if (this->m_CellDensity != NULL) {
        ierr = this->m_RegProblem->SetCellDensity(this->m_CellDensity); CHKERRQ(ierr);
    }
    if (this->m_AuxVariable != NULL) {
        ierr = this->m_RegProblem->SetAuxVariable(this->m_AuxVariable); CHKERRQ(ierr);
    }
    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set up the registration problem, which essentially is
 * equivalent to allocating the class
 ********************************************************************/
PetscErrorCode CLAIREInterface::SetupRegProblem() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // reset registration problem
    if (this->m_RegProblem != NULL) {
        delete this->m_RegProblem; this->m_RegProblem = NULL;
    }

    // allocate class for registration
    if (this->m_Opt->m_RegModel == COMPRESSIBLE) {
        try {this->m_RegProblem = new CLAIRE(this->m_Opt);}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
    } else if (this->m_Opt->m_RegModel == STOKES) {
        try {this->m_RegProblem = new CLAIREStokes(this->m_Opt);}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
    } else if (this->m_Opt->m_RegModel == RELAXEDSTOKES) {
        try {this->m_RegProblem = new CLAIREDivReg(this->m_Opt);}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
    } else {
        ierr = ThrowError("registration model not available"); CHKERRQ(ierr);
    }

    ierr = Assert(this->m_ReadWrite != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SetReadWrite(this->m_ReadWrite); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief main function to call in order to solve the optimization
 * problem
 ********************************************************************/
PetscErrorCode CLAIREInterface::Run() {
    PetscErrorCode ierr = 0;
    IntType nxmax, nx;
    std::stringstream ss;
    int rank;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    ierr = Msg("starting optimization"); CHKERRQ(ierr);
    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ierr = PetscPrintf(PETSC_COMM_WORLD," %s %s %s  %-18s %-18s %-18s %-18s %-18s\n",
                       "iter","hess","obj ", "objective (rel)", "mismatch (rel)",
                       "||gradient||_2,rel", "||gradient||_2", "step"); CHKERRQ(ierr);
    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    
    ZeitGeist_define(CLAIRE_ALL);
    ZeitGeist_tick(CLAIRE_ALL);

    // switch between solvers we have to solve optimization problem
    if (this->m_Opt->m_ParaCont.enabled) {
        if (this->m_Opt->m_Verbosity > 2) {
          ierr = DbgMsg2("run regularization parameter continuation (for betav)"); CHKERRQ(ierr);
        }
        // run regularization parameter continuation (for betav)
        ierr = this->RunSolverRegParaCont(); CHKERRQ(ierr);
    } else if (this->m_Opt->m_ScaleCont.enabled) {
        if (this->m_Opt->m_Verbosity > 2) {
          ierr = DbgMsg2("run scale-continuation (smoothing)"); CHKERRQ(ierr);
        }
        // run scale-continuation (smoothing)
        ierr = this->RunSolverScaleCont(); CHKERRQ(ierr);
    } else if (this->m_Opt->m_GridCont.enabled) {
        if (this->m_Opt->m_Verbosity > 2) {
          ierr = DbgMsg2("run grid-continuation"); CHKERRQ(ierr);
        }
        // run grid-continuation
        nxmax = PETSC_MIN_INT;
        for (int i = 0; i < 3; ++i) {
            nx = this->m_Opt->m_Domain.nx[i];
            nxmax = nx > nxmax ? nx : nxmax;
        }

        // run grid continuation
        if (nxmax >= 32) {
            ierr = this->RunSolverGridCont(); CHKERRQ(ierr);
        } else {
            ss << "max(nx) = " << nxmax << " too small for grid continuation; switching to default solver";
            ierr = WrngMsg(ss.str()); CHKERRQ(ierr);
            ss.str(std::string()); ss.clear();
            ierr = this->RunSolver(); CHKERRQ(ierr);
        }
    } else {
        if (this->m_Opt->m_Verbosity > 2) {
          ierr = DbgMsg2("run solver"); CHKERRQ(ierr);
        }
        ierr = this->RunSolver(); CHKERRQ(ierr);
    }
    
    ZeitGeist_tock(CLAIRE_ALL);

    ierr = this->DispLevelMsg("optimization done", rank); CHKERRQ(ierr);
    ierr = this->Finalize(); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief run single level solver (no grid, scale, or parameter
 * continuation is performed)
 ********************************************************************/
PetscErrorCode CLAIREInterface::RunSolver() {
    PetscErrorCode ierr = 0;
    Vec mT = NULL, mR = NULL, x = NULL;
    ScalarType beta, betastar;
    bool boundreached, monitor;
    int level = 0;
    std::stringstream ss;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // do the setup
    ierr = this->SetupSolver(); CHKERRQ(ierr);

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = this->SetupData(mR, mT); CHKERRQ(ierr);

    // initialize registration problem
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeSolver(); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    monitor = this->m_Opt->m_Monitor.detdgradenabled;

    // init solver
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // reset all the clocks we have used so far
    ierr = this->m_Opt->ResetTimers(); CHKERRQ(ierr);
    ierr = this->m_Opt->ResetCounters(); CHKERRQ(ierr);
    this->m_Opt->m_OptPara.solutionstatus = 0; // assume everything is good

    if (monitor) {
        boundreached = true; // enter search
        //betastar = this->m_Opt->m_RegNorm.beta[3];
        beta     = this->m_Opt->m_RegNorm.beta[0];

        // if not set by user, assume something
        //if (betastar == 0.0 || betastar == beta) betastar = beta/1E-1;
        betastar = beta/1E-1;
        ierr = Assert(betastar > beta, "parameter error"); CHKERRQ(ierr);

        // we will always enter here
        while (boundreached && level < 10) {
            // set initial guess
            ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

            // run the optimization
            ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

            // get the solution
            ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

            // check bounds on determinant of deformation gradient
            ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

            if (boundreached) {
                beta += (betastar - beta) / 2.0;

                ss << "increasing beta from " << this->m_Opt->m_RegNorm.beta[0] << " to " << beta;
                ierr = WrngMsg(ss.str()); CHKERRQ(ierr);
                ss.clear(); ss.str(std::string());

                this->m_Opt->m_RegNorm.beta[0] = beta;
                ++ level;
            }
        }

        if (level == 0) {
            // nothing happened (solution and beta are valid)
            if (boundreached == false) {
                this->m_Opt->m_OptPara.solutionstatus = 0; // assume everything is good
                ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
            } else {
                ierr = ThrowError("should never happen"); CHKERRQ(ierr);
            }
        } else {
            if (boundreached == false) {
                // search for beta worked, so accept the solution
                this->m_Opt->m_OptPara.solutionstatus = 1;
                ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
            } else {
                this->m_Opt->m_OptPara.solutionstatus = 2;
                this->m_Opt->m_RegNorm.beta[0] = betastar;
            }
        }

    } else {
        // set initial guess
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // get solution
        ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
        ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
    }

    // finalize registration
    ierr = this->m_RegProblem->Finalize(this->m_Solution); CHKERRQ(ierr);

    // destroy vectors if they were allocated
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr);}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr);}

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief main function to run the parameter continuation
 ********************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaCont() {
    PetscErrorCode ierr = 0;
    Vec mT = NULL, mR = NULL;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);
    // do the setup
    ierr = this->SetupSolver(); CHKERRQ(ierr);

    // check if setup was complete
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = this->SetupData(mR, mT); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeSolver(); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
    
    // reset all the clocks we have used so far
    ierr = this->m_Opt->ResetTimers(); CHKERRQ(ierr);
    ierr = this->m_Opt->ResetCounters(); CHKERRQ(ierr);

    // switch between the different strategies for
    // doing the parameter continuation (default one
    // is binary search)
    switch (this->m_Opt->m_ParaCont.strategy) {
        case PCONTBINSEARCH:
        {
            ierr = this->RunSolverRegParaContBinarySearch(); CHKERRQ(ierr);
            break;
        }
        case PCONTBINSEARCH2D:
        {
            ierr = this->RunSolverRegParaContBinarySearchBetaDiv(); CHKERRQ(ierr);
            break;
        }
        case PCONTREDUCESEARCH:
        {
            ierr = this->RunSolverRegParaContReductSearch(); CHKERRQ(ierr);
            break;
        }
        case PCONTINUATION:
        {
            ierr = this->RunSolverRegParaContReduction(false); CHKERRQ(ierr);
            break;
        }
        case PCONTINUATION2D:
        {
            ierr = this->RunSolverRegParaContReduction(true); CHKERRQ(ierr);
            break;
        }
        default:
        {
            ierr = ThrowError("parameter continuation strategy not valid"); CHKERRQ(ierr);
            break;
        }
    }

    // destroy vector
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr);}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr);}

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}



/********************************************************************
 * Parameter continuation: --beta-target (and --beta-div-target), and
 * the searches --beta-search binary, reduce and binary-beta-div. Each
 * strategy proposes the betas (and beta-divs); the solves ("trials"),
 * the check of the bound on det(grad(y)) and the report of the result
 * are shared (SolveTrial, CheckTrial, KeepTrial, FinishSearch). A
 * search returns the last solution within the bound; the printed beta
 * (and beta-div), det(grad(y)), "solver converged" and the exit code
 * are those of that solution.
 *******************************************************************/

/********************************************************************
 * @brief one solve of a continuation (beta and beta-div are set by
 * the caller): prints the level, recomputes the initial gradient if
 * init (InitializeOptimization), warm starts from m_Solution, and
 * returns whether the solver converged
 *******************************************************************/
PetscErrorCode CLAIREInterface::SolveTrial(const std::string& msg, bool init, bool& converged) {
    PetscErrorCode ierr = 0;
    int rank;
    PetscFunctionBegin;

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    ierr = this->DispLevelMsg(msg, rank); CHKERRQ(ierr);
    if (init) {
        ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
    }
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);
    ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief the solution x of the last trial, and whether det(grad(y))
 * is outside the bound (--jacobian-bound); with spectrum, also the
 * high-frequency spectrum of the velocity (--beta-search
 * binary-beta-div; written to velocity_spectrum_analysis.csv in the
 * output folder, if one is given)
 *******************************************************************/
PetscErrorCode CLAIREInterface::CheckTrial(Vec& x, bool& boundreached, bool spectrum) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
    if (spectrum) {
        const bool write = !this->m_Opt->m_FileNames.xfolder.empty();
        ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write); CHKERRQ(ierr);
    }
    boundreached = false;
    ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief keeps the solution x of the last trial: the warm start of
 * the next trial (m_Solution) and the best solution so far (best;
 * Tao changes m_Solution in later runs), and the report of its solve
 * (the convergence criteria, the objective, mismatch and gradient
 * norm), which FinishSearch prints for the returned solution
 *******************************************************************/
PetscErrorCode CLAIREInterface::KeepTrial(Vec x, VecField* best) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
    ierr = best->Copy(this->m_Solution); CHKERRQ(ierr);
    this->m_KeptCriteria = this->m_RegProblem->GetConvergenceMessage();
    this->m_KeptMonitor = this->m_Opt->m_Monitor;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief reports and finalizes the result of a search: the solution
 * best (the last one within the bound; if no beta was, the solution
 * of the last trial, with a warning), its beta (and beta-div),
 * det(grad(y)) and convergence (exit code 3 if not converged), and
 * the estimated parameters in parameter-continuation-estimated-beta.log
 * (in the output folder, if one is given); frees best
 *******************************************************************/
PetscErrorCode CLAIREInterface::FinishSearch(VecField* best, ScalarType betav, ScalarType betadiv,
                                             bool div, bool found, bool foundconverged) {
    PetscErrorCode ierr = 0;
    int rank;
    std::stringstream ss;
    std::ofstream logwriter;
    PetscFunctionBegin;

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (!found) {
        ierr = WrngMsg("det(grad(y)) is outside the bound (--jacobian-bound) for every beta tried"); CHKERRQ(ierr);
        ierr = best->Copy(this->m_Solution); CHKERRQ(ierr);
    }

    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss << std::scientific << "estimated regularization parameter betav=" << betav;
    ierr = Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();
    if (div) {
        ss << std::scientific << "estimated regularization parameter beta-div=" << betadiv;
        ierr = Msg(ss.str()); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();
    }
    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;

    // report the returned solution, not the last trial: its parameters, its det(grad(y))
    // (printed at the end) and whether its solve converged (exit code 3 if not); the convergence
    // criteria and the mismatch and gradient norm in registration_results_metrics.csv are those
    // of its solve (previously those of the last trial; without a solution within the bound,
    // the last trial is returned)
    this->m_Opt->m_RegNorm.beta[0] = betav;
    if (div) this->m_Opt->m_RegNorm.beta[2] = betadiv;
    if (found) {
        this->m_RegProblem->SetConvergenceMessage(this->m_KeptCriteria);
        this->m_Opt->m_Monitor = this->m_KeptMonitor;
    }
    ierr = this->m_Solution->Copy(best); CHKERRQ(ierr);
    ierr = this->m_RegProblem->ComputeDetDefGrad(best); CHKERRQ(ierr);
    this->m_RegProblem->Converged(found && foundconverged);

    if (!this->m_Opt->m_FileNames.xfolder.empty() && rank == 0) {
        std::string filename = this->m_Opt->m_FileNames.xfolder + "parameter-continuation-estimated-beta.log";
        logwriter.open(filename.c_str(), std::ofstream::out | std::ofstream::app);
        ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
        logwriter << std::scientific << "betav " << std::setw(3) << std::right << betav << std::endl;
        if (div) logwriter << std::scientific << "beta-div " << std::setw(3) << std::right << betadiv << std::endl;
        logwriter.close();
    }

    ierr = this->m_RegProblem->Finalize(best); CHKERRQ(ierr);
    ierr = Free(best); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief binary search for beta (beta-div fixed), from --beta-init:
 * increases beta while the initial beta violates the bound on
 * det(grad(y)); reduces beta by betascale until the bound is reached
 * or a solve does not converge (the last level is betamin, the
 * smallest beta allowed); then bisects between the last beta within
 * the bound and the first one outside until the update is below
 * dbetascale*beta. No beta below betamin is tried: if betamin stays
 * within the bound, it is the result (no bisection; previously the
 * bisection went on below betamin, down to betascale*betamin). On
 * return, betastar and best are the last beta and solution within the
 * bound (found; foundconverged: its solve converged), betalast the
 * last beta tried, and level the next level. suffix is added to the
 * level messages; spectrum: see CheckTrial
 *******************************************************************/
PetscErrorCode CLAIREInterface::SearchBetaBinary(VecField* best, ScalarType& betastar, ScalarType& betalast,
                                                 bool& found, bool& foundconverged, int& level,
                                                 const std::string& suffix, bool spectrum) {
    PetscErrorCode ierr = 0;
    int maxsteps, nincrease = 0;
    bool stop, boundreached, converged, atmin = false;
    std::stringstream ss;
    ScalarType beta, betamin, betascale, dbetascale, betahat, dbeta, dbetamin;
    Vec x = NULL;
    PetscFunctionBegin;

    betamin = this->m_Opt->GetBetaMinParaCont();
    betascale = this->m_Opt->m_ParaCont.betascale;
    dbetascale = this->m_Opt->m_ParaCont.dbetascale;
    maxsteps = this->m_Opt->m_ParaCont.maxsteps;
    ierr = Assert(betascale < 1.0 && betascale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(dbetascale < 1.0 && dbetascale > 0.0, "scale for delta betav not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betamin > 0.0 && betamin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);

    beta = this->m_Opt->m_ParaCont.beta0;
    betastar = beta;
    betalast = beta;
    found = false;
    foundconverged = false;

    if (this->m_Opt->m_Verbosity > 0) {
        ierr = DbgMsg("starting coarse search for regularization weight"); CHKERRQ(ierr);
    }
    // coarse search: reduce beta by betascale until the bound is reached
    stop = false;
    level = 0;
    while (level < maxsteps) {
        this->m_Opt->m_RegNorm.beta[0] = beta;
        betalast = beta;
        ss << std::scientific << std::setw(3) << "level " << level << " ( betav=" << beta
           << "; betav*=" << betastar << suffix << " )";
        ierr = this->SolveTrial(ss.str(), this->m_Opt->m_OptPara.fastsolve, converged); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        // a solve that does not converge ends the coarse search (except for the initial beta)
        if (!converged && level > 0) break;

        ierr = this->CheckTrial(x, stop, spectrum); CHKERRQ(ierr);
        if (stop) {
            if (level > 0) {
                break;  // the bound is reached
            } else {
                // the initial beta violates the bound: increase it (and start again at level 0)
                if (++nincrease > maxsteps) break;
                beta /= betascale;
                level = -1;
            }
        } else {
            betastar = beta;
            found = true;
            foundconverged = converged;
            ierr = this->KeepTrial(x, best); CHKERRQ(ierr);
            beta *= betascale;
        }

        if (beta < betamin) {
            if (found && betastar > betamin*(1.0 + dbetascale)) {
                beta = betamin;  // the last level: the smallest beta allowed
            } else {
                // betamin (or the last beta above it) is within the bound: the result
                atmin = true;
                if (this->m_Opt->m_Verbosity > 0) {
                    ss << std::scientific << "regularization parameter at its lower bound (betav="
                       << betastar << ", betavmin=" << betamin << "): no bisection";
                    ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                    ss.str(std::string()); ss.clear();
                }
                break;
            }
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    // fine search: bisection between betastar (within the bound) and betahat (outside it, or not
    // converged; not below betamin); nothing to refine without a solution within the bound, or
    // if betamin is within the bound
    if (this->m_Opt->m_Verbosity > 0 && found && !atmin) {
        ierr = DbgMsg("starting fine search for regularization weight"); CHKERRQ(ierr);
    }
    stop = !found || atmin;
    betahat = std::max(betascale*betastar, betamin);
    dbeta = (betastar - betahat)/2.0;
    beta = betastar - dbeta;
    ++level;
    this->m_Opt->IncrementCounter(LEVEL, 1);
    dbetamin = dbetascale*betastar;
    while (!stop) {
        this->m_Opt->m_RegNorm.beta[0] = beta;
        betalast = beta;
        ss << std::scientific << std::setw(3) << "level " << level << " ( betav=" << beta
           << "; betav*=" << betastar << suffix << " )";
        ierr = this->SolveTrial(ss.str(), this->m_Opt->m_OptPara.fastsolve, converged); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (converged) {
            ierr = this->CheckTrial(x, boundreached, spectrum); CHKERRQ(ierr);
            if (boundreached) {
                betahat = beta;
            } else {
                betastar = beta;  // new best estimate
                foundconverged = true;
                ierr = this->KeepTrial(x, best); CHKERRQ(ierr);
            }
        } else {
            ierr = WrngMsg("solver did not converge"); CHKERRQ(ierr);
            betahat = beta;
        }

        dbeta = (betastar - betahat)/2.0;
        beta = betastar - dbeta;
        if (fabs(dbeta) < dbetamin) {
            stop = true;
            if (this->m_Opt->m_Verbosity > 0) {
                ss << std::setw(3) << "update for beta too small ( dbeta="
                   << fabs(dbeta) << " < " << dbetamin << "=dbetamin )";
                ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief --beta-search binary: binary search for beta (see
 * SearchBetaBinary); returns the smallest beta found for which
 * det(grad(y)) stays within the bound
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContBinarySearch() {
    PetscErrorCode ierr = 0;
    int level;
    bool found, foundconverged;
    ScalarType betastar, betalast;
    VecField* best = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = AllocateOnce(best, this->m_Opt); CHKERRQ(ierr);

    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);
    // the objective and gradient for a zero velocity (the initial gradient of the tolerance)
    this->m_Opt->m_RegNorm.beta[0] = this->m_Opt->m_ParaCont.beta0;
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    ierr = this->SearchBetaBinary(best, betastar, betalast, found, foundconverged, level, "", false); CHKERRQ(ierr);
    ierr = this->FinishSearch(best, found ? betastar : betalast, 0, false, found, foundconverged); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief --beta-search binary-beta-div: binary search for beta with
 * beta-div fixed (see SearchBetaBinary), then beta-div is reduced by
 * one order of magnitude, with beta fixed, until the bound is reached,
 * two solves in a row do not converge, or beta-div < --beta-div-min;
 * returns the last beta and beta-div within the bound
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContBinarySearchBetaDiv() {
    PetscErrorCode ierr = 0;
    int level;
    bool found, foundconverged, converged, boundreached, stop, failedprev;
    std::stringstream ss;
    ScalarType betastar, betalast, betaw, betawmin, betawstar;
    const ScalarType betawscale = 1e-1;
    Vec x = NULL;
    VecField* best = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = AllocateOnce(best, this->m_Opt); CHKERRQ(ierr);

    betawmin = this->m_Opt->m_ParaCont.betawmin;
    ierr = Assert(betawmin > 0.0 && betawmin < 1.0, "lower bound for beta-div in (0,1)"); CHKERRQ(ierr);
    betaw = this->m_Opt->m_ParaCont.betaw0;
    betawstar = betaw;
    this->m_Opt->m_RegNorm.beta[2] = betaw;
    this->m_Opt->m_RegNorm.beta[0] = this->m_Opt->m_ParaCont.beta0;

    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    // beta, with beta-div fixed
    ss << std::scientific << "; beta-div=" << betaw;
    ierr = this->SearchBetaBinary(best, betastar, betalast, found, foundconverged, level, ss.str(), true); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // beta-div, with beta fixed (nothing to reduce without a solution within the bound); the
    // first step uses betascale (as before), the next ones a factor of 10
    if (this->m_Opt->m_Verbosity > 0 && found) {
        ierr = DbgMsg("starting search for beta-div"); CHKERRQ(ierr);
    }
    this->m_Opt->m_RegNorm.beta[0] = betastar;
    betaw *= this->m_Opt->m_ParaCont.betascale;
    stop = !found;
    failedprev = false;
    while (!stop && betaw >= betawmin) {
        this->m_Opt->m_RegNorm.beta[2] = betaw;
        ss << std::scientific << std::setw(3) << "level " << level << " (beta*=" << betastar
           << "; betaw=" << betaw << "; betaw*=" << betawstar << ")";
        ierr = this->SolveTrial(ss.str(), true, converged); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        ierr = this->CheckTrial(x, boundreached, true); CHKERRQ(ierr);
        if (boundreached) {
            stop = true;  // returns the last beta-div within the bound (betawstar)
        } else if (!converged) {
            if (failedprev) stop = true;  // two solves in a row did not converge
            failedprev = true;
        } else {
            betawstar = betaw;
            foundconverged = true;
            ierr = this->KeepTrial(x, best); CHKERRQ(ierr);
            failedprev = false;
        }
        betaw *= betawscale;
        ++level;
    }

    ierr = this->FinishSearch(best, found ? betastar : betalast, betawstar, true, found, foundconverged); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief --beta-search reduce: reduces beta (from --beta-init) by
 * betascale until the bound on det(grad(y)) is reached (if the
 * initial beta violates it, beta is increased first), a solve does
 * not converge, or beta < betamin (the last level is betamin, the
 * smallest beta allowed); returns the last beta within the bound
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContReductSearch() {
    PetscErrorCode ierr = 0;
    int maxsteps, level, nincrease = 0;
    bool stop, converged, found = false, foundconverged = false;
    std::stringstream ss;
    ScalarType beta, betamin, betastar, betascale;
    Vec x = NULL;
    VecField* best = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = AllocateOnce(best, this->m_Opt); CHKERRQ(ierr);

    betamin = this->m_Opt->GetBetaMinParaCont();
    maxsteps = this->m_Opt->m_ParaCont.maxsteps;
    betascale = this->m_Opt->m_ParaCont.betascale;
    ierr = Assert(betascale < 1.0 && betascale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betamin > 0.0 && betamin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);

    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);
    beta = this->m_Opt->m_ParaCont.beta0;
    betastar = beta;
    this->m_Opt->m_RegNorm.beta[0] = beta;
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    level = 0;
    while (level < maxsteps) {
        this->m_Opt->m_RegNorm.beta[0] = beta;
        ss << std::scientific << std::setw(3) << "level " << level << " (beta=" << beta << ")";
        ierr = this->SolveTrial(ss.str(), false, converged); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        // a solve that does not converge ends the search (once a beta within the bound was found)
        if (!converged && found) break;

        ierr = this->CheckTrial(x, stop, false); CHKERRQ(ierr);
        if (stop) {
            if (found) break;  // the bound is reached: return the last solution within it
            // the initial beta violates the bound: increase it
            if (++nincrease > maxsteps) break;
            beta /= betascale;
            continue;
        }
        betastar = beta;
        found = true;
        foundconverged = converged;
        ierr = this->KeepTrial(x, best); CHKERRQ(ierr);

        beta *= betascale;
        if (beta < betamin) {
            if (betastar > betamin*(1.0 + this->m_Opt->m_ParaCont.dbetascale)) {
                beta = betamin;  // the last level: the smallest beta allowed
            } else {
                if (this->m_Opt->m_Verbosity > 0) {
                    ss << std::scientific << "regularization parameter at its lower bound (betav="
                       << betastar << ", betavmin=" << betamin << ")";
                    ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                    ss.str(std::string()); ss.clear();
                }
                break;
            }
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    ierr = this->FinishSearch(best, found ? betastar : beta, 0, false, found, foundconverged); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief --beta-target (betadiv: also --beta-div-target): continuation
 * in beta from --beta-init down to the target, by one order of
 * magnitude per level, then (betadiv) in beta-div from --beta-div-init
 * down to its target; the levels before the target are presolves
 * (at most --presolve-krylov-max-iter Krylov iterations, if given);
 * the solution at the target is returned
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContReduction(bool betadiv) {
    PetscErrorCode ierr = 0;
    int level = 0, rank;
    std::stringstream ss;
    ScalarType beta, betastar, betaw = 0.0, betawstar = 0.0;
    Vec x;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    betastar = this->m_Opt->m_ParaCont.targetbeta;
    ierr = Assert(betastar > 0.0 && betastar <= 1.0, "target beta not in (0,1]"); CHKERRQ(ierr);
    if (betadiv) {
        betawstar = this->m_Opt->m_ParaCont.targetbetaw;
        ierr = Assert(betawstar > 0.0 && betawstar <= 1.0, "target beta-div not in (0,1]"); CHKERRQ(ierr);
    }

    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    beta = this->m_Opt->m_ParaCont.beta0;
    this->m_Opt->m_RegNorm.beta[0] = beta;
    if (betadiv) {
        betaw = this->m_Opt->m_ParaCont.betaw0;
        this->m_Opt->m_RegNorm.beta[2] = betaw;
    }
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    auto label = [&]() {
        std::stringstream s;
        s << std::scientific << std::setw(3) << "level " << level << " (beta=" << beta << "; beta*=" << betastar;
        if (betadiv) s << "; betaw=" << betaw << "; betaw*=" << betawstar << " )";
        else s << ")";
        return s.str();
    };

    // the levels before the target: presolves (Tao keeps the iterate from one run to the next)
    IntType ksp_maxit = this->m_Opt->m_KrylovMethod.maxiter;
    PrecondMeth ksp_pc = this->m_Opt->m_KrylovMethod.pctype;
    if (this->m_Opt->m_KrylovMethod.premaxiter > 0) {
        this->m_Opt->m_KrylovMethod.maxiter = this->m_Opt->m_KrylovMethod.premaxiter;
    }
    while (beta > betastar) {
        this->m_Opt->m_RegNorm.beta[0] = beta;
        ierr = this->DispLevelMsg(label(), rank); CHKERRQ(ierr);
        ierr = this->m_Optimizer->Run(true); CHKERRQ(ierr);
        beta *= 1e-1;
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }
    beta = betastar;
    this->m_Opt->m_RegNorm.beta[0] = beta;
    if (betadiv) {
        while (betaw > betawstar) {
            this->m_Opt->m_RegNorm.beta[2] = betaw;
            ierr = this->DispLevelMsg(label(), rank); CHKERRQ(ierr);
            ierr = this->m_Optimizer->Run(true); CHKERRQ(ierr);
            betaw *= 1e-1;
            ++level;
            this->m_Opt->IncrementCounter(LEVEL, 1);
        }
        betaw = betawstar;
        this->m_Opt->m_RegNorm.beta[2] = betaw;
    }
    this->m_Opt->m_KrylovMethod.maxiter = ksp_maxit;
    this->m_Opt->m_KrylovMethod.pctype = ksp_pc;

    // the solve at the target
    ierr = this->DispLevelMsg(label(), rank); CHKERRQ(ierr);
    ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);
    ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
    ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
    ierr = this->m_RegProblem->Finalize(this->m_Solution); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}



/********************************************************************
 * @brief run solver using a scale continuation scheme; that is, we
 * will successively reduce the smoothing of the images to be
 * registered to get to finer and finer scales; this is supposed to
 * reduce the non-linearity in the problem
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverScaleCont() {
    PetscErrorCode ierr = 0;
    Vec mT = NULL, mR = NULL, x = NULL;
    std::stringstream ss;
    int level, maxlevel = 6, rank;
    bool solve;
    ScalarType sigma[3], nxhalf;

    PetscFunctionBegin;

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // set up preprocessing
    if (this->m_PreProc == NULL) {
        try {this->m_PreProc = new Preprocessing(this->m_Opt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }

    // do the setup
    ierr = this->SetupSolver(); CHKERRQ(ierr);

    // check if everything has been set up correctly
    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    // set up synthetic problem if we did not read images
    if (!this->m_IsTemplateSet && !this->m_IsReferenceSet) {
        ierr = this->m_RegProblem->SetupSyntheticProb(this->m_ReferenceImage, this->m_TemplateImage); CHKERRQ(ierr);
    }

    // check if images have been set
    ierr = Assert(this->m_TemplateImage != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    // allocate local images
    ierr = VecDuplicate(this->m_TemplateImage, &mT); CHKERRQ(ierr);
    ierr = VecDuplicate(this->m_ReferenceImage, &mR); CHKERRQ(ierr);

    // set images
    ierr = this->m_RegProblem->SetReferenceImage(mR); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SetTemplateImage(mT); CHKERRQ(ierr);
    // the mask (previously not used with --scale-continuation)
    if (this->m_IsMaskSet) {
        ierr = this->m_RegProblem->SetMask(this->m_Mask); CHKERRQ(ierr);
    }

    // set up the solver of the registration problem (transport problem, trajectories) before the
    // first solve, as RunSolver does (for image files it was set up only during the first solve)
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeSolver(); CHKERRQ(ierr);

    // reset all the clocks we have used so far
    ierr = this->m_Opt->ResetTimers(); CHKERRQ(ierr);
    ierr = this->m_Opt->ResetCounters(); CHKERRQ(ierr);

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    level=0;
    while (level < maxlevel) {
        solve = true;
        for (int i = 0; i < 3; ++i) {
            // get and set sigma for current level
            sigma[i] = this->m_Opt->m_ScaleCont.sigma[i][level];
            this->m_Opt->m_Sigma[i] = sigma[i];

            // if sigma is bigger than half of the grid size, don't compute
            nxhalf = static_cast<ScalarType>(this->m_Opt->m_Domain.nx[i])/2.0;
            if (nxhalf <= sigma[i]) solve = false;
        }

        // solve problem
        if (solve) {
            ierr = this->m_PreProc->Smooth(mT, this->m_TemplateImage); CHKERRQ(ierr);
            ierr = this->m_PreProc->Smooth(mR, this->m_ReferenceImage); CHKERRQ(ierr);

            // rescale images (TODO: has to be removed, cause gaussian should be
            // scale invariant)
            //ierr = Rescale(mR, 0.0, 1.0); CHKERRQ(ierr);
            //ierr = Rescale(mT, 0.0, 1.0); CHKERRQ(ierr);

            // display message to user
            ss << std::scientific << std::setw(3)
               << "level " << level << " sigma=("
               << sigma[0] << "," << sigma[1] << "," << sigma[2] << ")";
            ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
            ss.str(std::string()); ss.clear();

            // set up the distance measure for the images of this level: the scale of ncc
            // (D_SL2/D_NCC of the images) was computed from the images of the first level only
            this->m_Opt->m_Distance.reset = true;

            // compute gradient, distance measure, and initial objective
            // value for zero velocity field, but updated images
            //ierr = this->m_RegProblem->InitializeOptimization(this->m_Solution); CHKERRQ(ierr);
            ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

            // run the optimization
            ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);
        } else {
            ss << std::scientific << std::setw(3)
                << "skipping level " << level << " sigma=("
                << sigma[0] << "," << sigma[1] << "," << sigma[2] << ")";
            ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
            ss.str(std::string()); ss.clear();
        }
        ++level;  // increment counter
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    // get the solution
    ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
    ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);

    // wrap up
    ierr = this->m_RegProblem->Finalize(this->m_Solution); CHKERRQ(ierr);

    // destroy vector
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr);}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr);}

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief run solver using a grid continuation scheme; that is, we
 * will successively increase the number of grid points of the
 * template and reference image
 ********************************************************************/
PetscErrorCode CLAIREInterface::RunSolverGridCont() {
    PetscErrorCode ierr = 0;
    int rank, level, nlevels, computelevel;
    std::stringstream ss;
    std::string ext;
    IntType nl, ng, isize[3], nx[3];
    Vec mT = NULL, mR = NULL, xstar = NULL;
    VecField *v = NULL;
    ScalarType greltol, tolscale = 10;
    bool solve;

    PetscFunctionBegin;

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // set up preprocessing
    if (this->m_PreProc == NULL) {
        try{this->m_PreProc = new Preprocessing(this->m_Opt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }
    this->m_PreProc->ResetGridChangeOps(true);

    if (!this->m_IsTemplateSet && !this->m_IsReferenceSet) {
        // do the setup
        ierr = this->SetupSolver(); CHKERRQ(ierr);

        // check if everything has been set up correctly
        ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
        ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

        // set up synthetic test problem
        ierr = this->m_RegProblem->SetupSyntheticProb(this->m_ReferenceImage,
                                                      this->m_TemplateImage); CHKERRQ(ierr);
    }

    // make sure images have not been set
    ierr = Assert(this->m_TemplateImage != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    // allocate multilevel pyramid for reference image
    if (this->m_Opt->m_Verbosity > 2) {
        ierr = DbgMsg2("setup: reference image multilevel pyramid"); CHKERRQ(ierr);
    }
    if (this->m_ReferencePyramid == NULL) {
        try {this->m_ReferencePyramid = new MultiLevelPyramid(this->m_Opt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }
    // setup multilevel pyramid for reference image
    ierr = this->m_ReferencePyramid->SetPreProc(this->m_PreProc); CHKERRQ(ierr);
    ierr = this->m_ReferencePyramid->DoSetup(this->m_ReferenceImage); CHKERRQ(ierr);

    // allocate multilevel pyramid for template image
    if (this->m_Opt->m_Verbosity > 2) {
        ierr = DbgMsg2("setup: template image multilevel pyramid"); CHKERRQ(ierr);
    }
    if (this->m_TemplatePyramid == NULL) {
        try {this->m_TemplatePyramid = new MultiLevelPyramid(this->m_Opt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }
    // setup multilevel pyramid for template image
    ierr = this->m_TemplatePyramid->SetPreProc(this->m_PreProc); CHKERRQ(ierr);
    ierr = this->m_TemplatePyramid->DoSetup(this->m_TemplateImage); CHKERRQ(ierr);

    // get grid size
    for (int i = 0; i < 3; ++i) {
        nx[i] = this->m_Opt->m_GridCont.nx[0][i];
    }
    ierr = this->m_Opt->GetSizes(nx, nl, ng); CHKERRQ(ierr);

    // TODO: allow for warm start
    try {v = new VecField(this->m_Opt, nl, ng);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }
    ierr = v->SetValue(0.0); CHKERRQ(ierr);

    // reset tolerance for gradient (optimization); we do not want
    // to solve as accurately when we solve on the coarse grid
    greltol = this->m_Opt->m_OptPara.tol[2];

    if (greltol < 0.01) {
        if (this->m_Opt->m_Verbosity > 1) {
            ss  << std::scientific << "increasing tolerance for gradient: "
                << greltol << " >> " << tolscale*greltol;
            ierr = DbgMsg1(ss.str()); CHKERRQ(ierr);
            ss.str(std::string()); ss.clear();
        }
        this->m_Opt->m_OptPara.tol[2] = tolscale*greltol;

    }

    // reset all the clocks we have used so far
    ierr = this->m_Opt->ResetTimers(); CHKERRQ(ierr);
    ierr = this->m_Opt->ResetCounters(); CHKERRQ(ierr);

    // get number of levels
    nlevels = this->m_Opt->m_GridCont.nlevels;

    // run multi-level solver
    computelevel = 0;
    level = 0; // this->m_Opt->m_GridCont.minlevel;
    while (level < nlevels) {
        // get number of grid points for current level
        for (int i = 0; i < 3; ++i) {
            nx[i] = this->m_Opt->m_GridCont.nx[level][i];
            isize[i] = this->m_Opt->m_GridCont.isize[level][i];
        }
        nl = this->m_Opt->m_GridCont.nl[level];
        ng = this->m_Opt->m_GridCont.ng[level];

        // display user message
        ss << std::scientific << "level " << std::setw(3) << level
           << "    nx=(" << nx[0] << "," << nx[1] << "," << nx[2]
           << "); (nl,ng)=(" << nl << "," << ng
           << "); isize=(" << isize[0] << ","
           << isize[1] << "," << isize[2] << ")";
         ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
         ss.str(std::string()); ss.clear();

        solve = true;
        if (this->m_Opt->m_PDESolver.type == SL) {
            if (isize[0] < 6 || isize[1] < 6) solve = false;
        }

        if (solve) {
            // get the individual images from the pyramid
            ierr = this->m_ReferencePyramid->GetLevel(&mR, level); CHKERRQ(ierr);
            ierr = Assert(mR != NULL, "null pointer"); CHKERRQ(ierr);
            ierr = this->m_TemplatePyramid->GetLevel(&mT, level); CHKERRQ(ierr);
            ierr = Assert(mT != NULL, "null pointer"); CHKERRQ(ierr);

            // initialize
            for (int i = 0; i < 3; ++i) {
                this->m_Opt->m_Domain.nx[i] = nx[i];
            }
            ierr = this->m_Opt->DoSetup(false); CHKERRQ(ierr);

            // store intermediate results
            if (this->m_Opt->m_ReadWriteFlags.iterates) {
                ext = this->m_Opt->m_FileNames.extension;
                ss << "reference-image-level=" << level << ext;
                ierr = this->m_ReadWrite->Write(mR, ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();

                ss << "template-image-level=" << level << ext;
                ierr = this->m_ReadWrite->Write(mT, ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }

            if (!this->m_Opt->m_GridCont.maxit.empty()) {
                int l = this->m_Opt->m_GridCont.maxit.size() - 1;
                l = computelevel > l ? l : computelevel;
                int maxit = this->m_Opt->m_GridCont.maxit[l];
                if (this->m_Opt->m_Verbosity > 1) {
                    ss  <<"setting max number of iterations to " << maxit;
                    ierr = DbgMsg1(ss.str()); CHKERRQ(ierr);
                    ss.str(std::string()); ss.clear();
                }
                this->m_Opt->m_OptPara.maxiter = maxit;
            }

            // do the setup
            ierr = this->SetupSolver(); CHKERRQ(ierr);

            // set images
            ierr = this->m_RegProblem->SetTemplateImage(mT); CHKERRQ(ierr);
            ierr = this->m_RegProblem->SetReferenceImage(mR); CHKERRQ(ierr);

            // compute initial gradient, objective and
            // distance mesure for zero velocity field
            ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

            // set initial guess and registraiton problem
            ierr = this->m_Optimizer->SetInitialGuess(v); CHKERRQ(ierr);
            ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

            // reset tolerances
            if ((level == (nlevels-1)) && (greltol < 0.01)) {
                if (this->m_Opt->m_Verbosity > 1) {
                    ss  << std::scientific << "reseting tolerance for gradient: "
                        << tolscale*greltol << " >> " << greltol;
                    ierr = DbgMsg1(ss.str()); CHKERRQ(ierr);
                    ss.str(std::string()); ss.clear();
                }
                this->m_Opt->m_OptPara.tol[2] = greltol;
            }

            // run the optimizer
            ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

            // get and parse solution
            ierr = this->m_Optimizer->GetSolution(xstar); CHKERRQ(ierr);
            ierr = v->SetComponents(xstar); CHKERRQ(ierr);

            ++computelevel;
        } else {
            ss << "skipping level " << level;
            ierr = WrngMsg(ss.str()); CHKERRQ(ierr);
            ss.str(std::string()); ss.clear();
        }
        ++level;  // increment level
        this->m_Opt->IncrementCounter(LEVEL, 1);

        if (level < nlevels) {
            ierr = this->ProlongVelocityField(v, level); CHKERRQ(ierr);
            if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr); mR = NULL;}
            if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr); mT = NULL;}
        }
    }

    // wrap up
    ierr = this->m_RegProblem->Finalize(v); CHKERRQ(ierr);

    if (v != NULL) {delete v; v = NULL;};
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr); mR = NULL;}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr); mT = NULL;}

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief prolong velocity field
 ********************************************************************/
PetscErrorCode CLAIREInterface::ProlongVelocityField(VecField*& v, int level) {
    PetscErrorCode ierr = 0;
    IntType nx_f[3], nx_c[3], nl, ng;
    VecField *v_f = NULL;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(v != NULL, "null pointer"); CHKERRQ(ierr);

    if (this->m_Opt->m_Verbosity > 2) {
        ierr = DbgMsg2("prolonging velocity field"); CHKERRQ(ierr);
    }

    // set up preprocessing
    if (this->m_PreProc == NULL) {
        try{this->m_PreProc = new Preprocessing(this->m_Opt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }
    this->m_PreProc->ResetGridChangeOps(true);

    // get number of grid points for current level
    for (int i = 0; i < 3; ++i) {
        nx_f[i] = this->m_Opt->m_GridCont.nx[level  ][i];
        nx_c[i] = this->m_Opt->m_GridCont.nx[level-1][i];
    }

    // get number of points to allocate
    ierr = this->m_Opt->GetSizes(nx_f, nl, ng); CHKERRQ(ierr);

    // allocate container for velocity field
    try {v_f = new reg::VecField(this->m_Opt, nl, ng);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // apply prolongation operator
    ierr = this->m_PreProc->Prolong(v_f, v, nx_f, nx_c); CHKERRQ(ierr);

    // allocate container for velocity field
    if (v != NULL) {delete v; v = NULL;}
    try {v = new reg::VecField(this->m_Opt, nl, ng);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }
    ierr = v->Copy(v_f); CHKERRQ(ierr);

    this->m_PreProc->ResetGridChangeOps(false);

    if (v_f != NULL) {delete v_f; v_f = NULL;}

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief finalize optimization (displays information for user)
 ********************************************************************/
PetscErrorCode CLAIREInterface::Finalize() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // finalize optimizer (show tao output)
    ierr = this->m_Optimizer->Finalize(); CHKERRQ(ierr);

    // display time to solution
    ierr = this->m_Opt->DisplayTimeToSolution(); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief run postprocessing of input data
 ********************************************************************/
PetscErrorCode CLAIREInterface::RunPostProcessing() {
    PetscErrorCode ierr = 0;
    Vec mR = NULL, mT = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    // user needs to set template and reference image and the solution
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_TemplateImage != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    // allocate image containers
    ierr = VecDuplicate(this->m_TemplateImage, &mT); CHKERRQ(ierr);
    ierr = VecDuplicate(this->m_ReferenceImage, &mR); CHKERRQ(ierr);

    if (this->m_Opt->m_RegFlags.applysmoothing) {
        // allocate preprocessing class
        ierr = AllocateOnce(this->m_PreProc, this->m_Opt); CHKERRQ(ierr);
        // apply smoothing
        ierr = this->m_PreProc->Smooth(mR, this->m_ReferenceImage); CHKERRQ(ierr);
        ierr = this->m_PreProc->Smooth(mT, this->m_TemplateImage); CHKERRQ(ierr);
    } else {
        // copy input images
        ierr = VecCopy(this->m_ReferenceImage, mR); CHKERRQ(ierr);
        ierr = VecCopy(this->m_TemplateImage, mT); CHKERRQ(ierr);
    }

    // set reference and template images
    ierr = this->m_RegProblem->SetReferenceImage(mR); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SetTemplateImage(mT); CHKERRQ(ierr);

    // compute stuff
    ierr = this->m_RegProblem->Finalize(this->m_Solution); CHKERRQ(ierr);

    // destroy vectors
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr);}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr);}

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}



/********************************************************************
 * @brief solve the forward problem, given some trial velocity
 * field v and a template image m0
 * @param[in] m0 initial condition/template image
 * @param[out] m1 transported template image
 ********************************************************************/
PetscErrorCode CLAIREInterface::SolveForwardProblem() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    if (this->m_RegProblem == NULL) {
        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    }
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_TemplateImage != NULL, "null pointer"); CHKERRQ(ierr);

    // set the control variable
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SetTemplateImage(this->m_TemplateImage); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SolveStateEquation(); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief solve the forward problem, given some trial velocity
 * field v and a template image m0
 * @param[in] m0 initial condition/template image
 * @param[out] m1 transported template image
 ********************************************************************/
PetscErrorCode CLAIREInterface::SolveForwardProblem(Vec m1, Vec m0) {
    PetscErrorCode ierr = 0;
    IntType nc;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(m0 != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(m1 != NULL, "null pointer"); CHKERRQ(ierr);

    if (this->m_RegProblem == NULL) {
        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    }
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);

    if (this->m_Opt->m_RegFlags.applysmoothing) {
        // allocate preprocessing class
        ierr = AllocateOnce(this->m_PreProc, this->m_Opt); CHKERRQ(ierr);
        // apply smoothing
        nc = this->m_Opt->m_Domain.nc;
        ierr = this->m_PreProc->Smooth(m1, m0, nc); CHKERRQ(ierr);
        ierr = VecCopy(m1, m0); CHKERRQ(ierr);
        ierr = VecSet(m1, 0.0); CHKERRQ(ierr);
    }

    // set the control variable
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SolveForwardProblem(m1, m0); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief solve the adjoint problem, given some trial velocity
 * field v and a deformed template image m1
 * @param[in] m1 deformed template image
 * @param[out] l0 adjoint variable at t=0
 ********************************************************************/
PetscErrorCode CLAIREInterface::SolveAdjointProblem(Vec l0, Vec m1) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_ReferenceImage != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    // user needs to set template and reference image and the solution
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);

    // set the control variable
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SetReferenceImage(this->m_ReferenceImage); CHKERRQ(ierr);
    ierr = this->m_RegProblem->SolveAdjointProblem(l0, m1); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute deformation map or deformation gradient
 ********************************************************************/
PetscErrorCode CLAIREInterface::ComputeDefFields() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    // user needs to set template and reference image and the solution
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);

    // compute stuff
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);

    ierr = this->m_RegProblem->ComputeDeformationMaps(true); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute determinant of deformation gradient
 ********************************************************************/
PetscErrorCode CLAIREInterface::ComputeDetDefGrad(Vec detj) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // the problem of the solve if there is one (previously set up anew, i.e., allocated again)
    if (this->m_RegProblem == NULL) {
        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    }
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    // user needs to set template and reference image and the solution
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);

    // compute stuff
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);

    ierr = Msg("computing determinant of deformation gradient"); CHKERRQ(ierr);
    ierr = this->m_RegProblem->ComputeDetDefGrad(false, detj); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute the deformation map y for the solution (pyclaire)
 ********************************************************************/
PetscErrorCode CLAIREInterface::ComputeDeformationMap(VecField* y) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(y != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);
    if (this->m_RegProblem == NULL) {
        ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    }
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->ComputeDeformationMap(y); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}



}  //  namespace reg




#endif  // _REGISTRATIONINTERFACE_CPP_
