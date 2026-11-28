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
        ierr = Normalize(mR, nc); CHKERRQ(ierr);
    }

//    ierr = ShowValues(mR, nc); CHKERRQ(ierr);

    this->m_ReferenceImage = mR;
    this->m_IsReferenceSet = true;

    PetscFunctionReturn(ierr);
}



/********************************************************************
 * @brief set reference image (i.e., the fixed image)
 * we normalize the intensity values to [0,1]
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
        ierr = Normalize(mT, nc); CHKERRQ(ierr);
    }

//    ierr = ShowValues(mT, nc); CHKERRQ(ierr);

    this->m_TemplateImage = mT;
    this->m_IsTemplateSet = true;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set reference image (i.e., the fixed image)
 * we normalize the intensity values to [0,1]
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
 * @brief set reference image (i.e., the fixed image)
 * we normalize the intensity values to [0,1]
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
            //ierr = this->RunSolverRegParaContBinarySearch2D(); CHKERRQ(ierr);
            ierr = this->RunSolverRegParaContBinarySearch2Dv2(); CHKERRQ(ierr);
            break;
        }
        case PCONTREDUCESEARCH:
        {
            ierr = this->RunSolverRegParaContReductSearch(); CHKERRQ(ierr);
            break;
        }
        case PCONTINUATION:
        {
            ierr = this->RunSolverRegParaContReduction(); CHKERRQ(ierr);
            break;
        }
        case PCONTINUATION2D:
        {
            ierr = this->RunSolverRegParaContReduction2D(); CHKERRQ(ierr);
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
 * @brief run the optimizer; we search for an optimal
 * regularization weight using a binary search; we reduce/lift the
 * regularization parameter until we found a deformation map that
 * is diffeomorphic and results in a map that is close to the bound
 * on jacobian set by user
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContBinarySearch() {
    PetscErrorCode ierr = 0;
    int maxsteps, level, rank, nincrease = 0;
    bool stop, boundreached, converged;
    bool found = false, foundconverged = false;  ///< m_SolutionStar is within the bound; its solve converged
    std::ofstream logwriter;
    std::stringstream ss;
    std::string filename, msg;
    ScalarType beta, betamin, betascale, dbetascale,
                betastar, betahat, dbeta, dbetamin;
    Vec x = NULL;
    VecField* m_SolutionStar = NULL;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    ierr = AllocateOnce(m_SolutionStar, this->m_Opt);  

    // get parameters
    betamin = this->m_Opt->GetBetaMinParaCont();
    betascale = this->m_Opt->m_ParaCont.betascale;
    maxsteps = this->m_Opt->m_ParaCont.maxsteps;

    ierr = Assert(betascale < 1.0 && betascale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betamin > 0.0 && betamin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    // initialize parameters (can be user defined)
    beta = this->m_Opt->m_ParaCont.beta0;
    betastar = beta;

    // initialize registration problem (evaluate objective and gradient
    // for zero velocity field)
    this->m_Opt->m_RegNorm.beta[0] = beta;
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    if (this->m_Opt->m_Verbosity > 0) {
        ierr = DbgMsg("starting coarse search for regularization weight"); CHKERRQ(ierr);
    }

    // reduce regularization parameter by one order of magnitude until
    // we hit tolerance
    stop = false; level = 0;
    while (level < maxsteps) {
        this->m_Opt->m_RegNorm.beta[0] = beta;
        //this->m_Opt->InitialGradNormSet(false);

        ss << std::scientific << std::setw(3)
            << "level " << level << " ( betav=" << beta
            << "; betav*=" << betastar << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (this->m_Opt->m_OptPara.fastsolve) {
//            ierr = this->m_RegProblem->InitializeOptimization(this->m_Solution); CHKERRQ(ierr);
            ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
        }

        // set initial guess for current level
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, we do not want to decrease
        // the regularization parameter
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
        if (!converged && level > 0) break;

        // get the solution
        ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

        // check bounds on jacobian
        ierr = this->m_RegProblem->CheckBounds(x, stop); CHKERRQ(ierr);

        // we have to make sure that the initial parameter was
        // not too small
        if (stop) {
            if (level > 0) {
                break;  ///< if bound reached go home
            } else {
                // we reached bound in first step -> increase beta (at most maxsteps
                // times: the bound may not be attainable, e.g., if it is close to 1)
                if (++nincrease > maxsteps) break;
                beta /= betascale;
                level = -1;  ///< reset level to 0
            }
        } else {
            // remember regularization parameter
            betastar = beta;
            found = true;
            foundconverged = converged;
            // if we got here, the solution is valid
            ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
            // m_Solution is updated by Tao after every run, so keep copy of valid solution in m_SolutionStar
            ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
            // reduce beta
            beta *= betascale;
        }

        // if regularization parameter is smaller than
        // lower bound, let's stop this
        if (beta < betamin) {
            if (this->m_Opt->m_Verbosity > 0) {
                ss << std::scientific
                   << "regularization parameter smaller than lower bound (betav="
                   << beta << " < " << betamin << "=betavmin)";
                ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }
            break;
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }  ///< until we hit the tolerance

    if (this->m_Opt->m_Verbosity > 0 && found) {
        ierr = DbgMsg("starting fine search for regularization weight"); CHKERRQ(ierr);
    }

    stop = !found;  ///< reset search (nothing to refine without a solution within the bound)

    // compute new trial beta
    betahat = betascale*betastar;
    dbeta = (betastar-betahat)/2.0;
    beta = betastar-dbeta;
    ++level;
    this->m_Opt->IncrementCounter(LEVEL, 1);

    ScalarType vnorm;

    // get scale for delta beta; this parameter determines how
    // accurate we solve (how many digits) with respect to the
    // order of magnitude of magnitude of the regularization
    // parameter)
    dbetascale = this->m_Opt->m_ParaCont.dbetascale;
    msg = "scale for delta betav not in (0,1)";
    ierr = Assert(dbetascale < 1.0 && dbetascale > 0.0, msg); CHKERRQ(ierr);
    dbetamin = dbetascale*betastar;

    while (!stop) {
        // set regularization parameter
        this->m_Opt->m_RegNorm.beta[0] = beta;

        // display regularization parameter to user
        ss << std::setw(3) << "level " << level << " ( betav="
           << beta << "; betav*=" << betastar << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (this->m_Opt->m_OptPara.fastsolve) {
//            ierr = this->m_RegProblem->InitializeOptimization(this->m_Solution); CHKERRQ(ierr);
            ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
        }

        // set initial guess for current level
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, beta is too small, also
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);

        if (converged) {
            // get the solution
            ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

            // check bounds on jacobian
            boundreached = false;
            ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

            // if bound is reached, the lower bound is now beta
            // if not, beta is our new best estimate
            if (boundreached) {
                betahat = beta;
            } else {
                betastar = beta;  // new best estimate
                foundconverged = true;

                // if we got here, the solution is valid
                ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
                ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
            }
        } else {
            ierr = WrngMsg("solver did not converge"); CHKERRQ(ierr);
            betahat = beta;
        }

        // increase or reduce beta
        dbeta = (betastar - betahat)/2.0;
        beta = betastar - dbeta;
        if (fabs(dbeta) < dbetamin) {
            stop = true;
            if (this->m_Opt->m_Verbosity > 0) {
                ss  << std::setw(3) << "update for beta too small ( dbeta="
                    << fabs(dbeta) << " < " << dbetamin << "=dbetamin )";
                ierr = DbgMsg(ss.str());
                ss.str(std::string()); ss.clear();
            }
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    if (!found) {
        // the bound was reached for every beta tried: return the last solution
        // (claire exits with code 3)
        ierr = WrngMsg("det(grad(y)) is outside the bound (--jacobian-bound) for every beta tried"); CHKERRQ(ierr);
        betastar = beta;
        ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
    }

    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss << std::scientific << "estimated regularization parameter betav=" << betastar;
    ierr = Msg(ss.str()); CHKERRQ(ierr);
    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss.str(std::string()); ss.clear();

    // report the returned solution, not the last trial: its beta, its det(grad(y))
    // (printed at the end), and whether its solve converged (exit code 3 if not)
    this->m_Opt->m_RegNorm.beta[0] = betastar;
    ierr = this->m_Solution->Copy(m_SolutionStar); CHKERRQ(ierr);
    ierr = this->m_RegProblem->ComputeDetDefGrad(m_SolutionStar); CHKERRQ(ierr);
    this->m_RegProblem->Converged(found && foundconverged);

    // if output folder is set
    if (!this->m_Opt->m_FileNames.xfolder.empty()) {
        if (rank == 0) {
            filename = this->m_Opt->m_FileNames.xfolder;
            filename += "parameter-continuation-estimated-beta.log";
            // create output file or append to output file
            logwriter.open(filename.c_str(), std::ofstream::out | std::ofstream::app);
            ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
            ss << std::scientific << "betav " << std::setw(3) << std::right << betastar;
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
    }

    // wrap up
    ierr = this->m_RegProblem->Finalize(m_SolutionStar); CHKERRQ(ierr);
    ierr = Free(m_SolutionStar); CHKERRQ(ierr);


    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief run the optimizer; we search for an optimal
 * regularization weight using a binary search; we reduce/lift the
 * regularization parameter until we found a deformation map that
 * is diffeomorphic and results in a map that is close to the bound
 * on jacobian set by user
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContBinarySearch2D() {
    PetscErrorCode ierr = 0;
    int maxsteps, level, rank, betaw_level;
    bool stop, boundreached, betav_success, converged, stop_betaw, failed_prev_level, write2file;
    std::ofstream logwriter;
    std::stringstream ss;
    std::string filename, msg;
    ScalarType beta, betamin, betascale, dbetascale,
                betastar, betahat, dbeta, dbetamin;
    ScalarType betaw0, betaw, betawmin, betawscale, betawstar;
    Vec x = NULL;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);
    
    // velocity spectrum write to file
    write2file = true;

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // get parameters
    betamin = this->m_Opt->GetBetaMinParaCont();
    betawmin = this->m_Opt->m_ParaCont.betawmin;
    betascale = this->m_Opt->m_ParaCont.betascale;
    betawscale = 1e-01;
    maxsteps = this->m_Opt->m_ParaCont.maxsteps;

    ierr = Assert(betascale < 1.0 && betascale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betamin > 0.0 && betamin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betawscale < 1.0 && betawscale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betawmin > 0.0 && betawmin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);
    
    // initialize betaw
    betaw0 = this->m_Opt->m_ParaCont.betaw0;
    betaw = betaw0;
    betawstar = betaw0;
    betaw_level = 0;
    stop_betaw = false;
    // flag to check convergence of solver in the previous level of search
    failed_prev_level = false;
    this->m_Opt->m_RegNorm.beta[2] = betaw;
    
    // initialize parameters (can be user defined)
    beta = this->m_Opt->m_ParaCont.beta0;
    betastar = beta;
    this->m_Opt->m_RegNorm.beta[0] = beta;
    // flag to check if the jacobian bound is breached at any level in the binary search for betav
    betav_success = false;

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level to zero i.e we start from scratch for the binary search for beta
    ierr = this->m_Solution->SetValue(0.0); CHKERRQ(ierr);
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    // initialize registration problem (evaluate objective and gradient
    // for zero velocity field)
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
    
    if (this->m_Opt->m_Verbosity > 0) {
        ierr = DbgMsg("starting coarse search for regularization weight betav (beta-div fixed)"); CHKERRQ(ierr);
    }

    stop = false; level = 0;
    // reduce betav by one order of magnitude until
    // we hit tolerance
    while (level < maxsteps) {
        this->m_Opt->m_RegNorm.beta[0] = beta;

        ss << std::scientific << std::setw(3)
            << "level " << level << " ( betav=" << beta
            << "; betav*=" << betastar << "; beta-div=" << betaw << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (this->m_Opt->m_OptPara.fastsolve) {
          ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
        }

        // set initial guess for current level as the solution
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, we do not want to decrease
        // the regularization parameter
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
        if (!converged && level > 0) break;

        // get the solution
        ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

        // check high frequency spectrum
        ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write2file); CHKERRQ(ierr);

        // check bounds on jacobian
        ierr = this->m_RegProblem->CheckBounds(x, stop); CHKERRQ(ierr);

        // we have to make sure that the initial parameter was
        // not too small
        if (stop) {
            if (level > 0) {
                betav_success = true;
                break;  ///< if bound reached go home
            } else {
                // we reached bound in first step -> increase beta
                beta /= betascale;
                level = -1;  ///< reset level to 0
            }
        } else {
            // remember regularization parameter
            betastar = beta;
            // if we got here, the solution is valid
            ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
            // reduce beta
            beta *= betascale;
        }

        // if regularization parameter is smaller than
        // lower bound, let's stop this
        if (beta < betamin) {
            if (this->m_Opt->m_Verbosity > 0) {
                ss << std::scientific
                  << "regularization parameter smaller than lower bound (betav="
                  << beta << " < " << betamin << "=betavmin)";
                ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }
            break;
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }  ///< coarse beta search

    if (this->m_Opt->m_Verbosity > 0) {
        ierr = DbgMsg("starting fine search for regularization weight"); CHKERRQ(ierr);
    }

    stop = false;  ///< reset search

    // compute new trial beta
    betahat = betascale*betastar;
    dbeta = (betastar-betahat)/2.0;
    beta = betastar-dbeta;
    ++level;
    this->m_Opt->IncrementCounter(LEVEL, 1);

    // get scale for delta beta; this parameter determines how
    // accurate we solve (how many digits) with respect to the
    // order of magnitude of magnitude of the regularization
    // parameter)
    dbetascale = this->m_Opt->m_ParaCont.dbetascale;
    msg = "scale for delta betav not in (0,1)";
    ierr = Assert(dbetascale < 1.0 && dbetascale > 0.0, msg); CHKERRQ(ierr);
    dbetamin = dbetascale*betastar;

    while (!stop) {
        // set regularization parameter
        this->m_Opt->m_RegNorm.beta[0] = beta;

        // display regularization parameter to user
        ss << std::scientific << std::setw(3)
            << "level " << level << " ( betav=" << beta
            << "; betav*=" << betastar << "; beta-div=" << betaw << "; beta-div*=" << betawstar << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (this->m_Opt->m_OptPara.fastsolve) {
            ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
        }

        // set initial guess for current level
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, beta is too small, also
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
        if (converged) {
            // get the solution
            ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

            // check high frequency spectrum
            ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write2file); CHKERRQ(ierr);

            // check bounds on jacobian
            boundreached = false;
            ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

            // if bound is reached, the lower bound is now beta
            // if not, beta is our new best estimate
            if (boundreached) {
                betahat = beta;
                betav_success = true;
            } else {
                betastar = beta;  // new best estimate

                // if we got here, the solution is valid
                ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
            }
        } else {
            ierr = WrngMsg("solver did not converge"); CHKERRQ(ierr);
            betahat = beta;
        }

        // increase or reduce beta
        dbeta = (betastar - betahat)/2.0;
        beta = betastar - dbeta;
        if (fabs(dbeta) < dbetamin) {
            stop = true;
            if (this->m_Opt->m_Verbosity > 0) {
                ss  << std::setw(3) << "update for beta too small ( dbeta="
                    << fabs(dbeta) << " < " << dbetamin << "=dbetamin )";
                ierr = DbgMsg(ss.str());
                ss.str(std::string()); ss.clear();
            }
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    // grid search for betaw 
    ierr = DbgMsg("Performing coarse grid search for betaw"); CHKERRQ(ierr);
    betaw = betaw0;
    betawstar = betaw0;
    stop_betaw = false;
    level = 0;

    VecField *m_SolutionStar = nullptr;
    if (m_SolutionStar == nullptr) {
        try {m_SolutionStar = new VecField(this->m_Opt);}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
    }
    ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
    
    while(!stop_betaw && betaw >= betawmin) {
      this->m_Opt->m_RegNorm.beta[2] = betaw;
      // initialize betav to beta0 for each betaw search
      beta = this->m_Opt->m_ParaCont.beta0;
      this->m_Opt->m_RegNorm.beta[0] = beta;
      ierr = this->m_Solution->SetValue(0.0); CHKERRQ(ierr);
      ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);
      ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

      // parameter continuation in beta or betav for current betaw
      while (beta > betastar) {
        this->m_Opt->m_RegNorm.beta[0] = beta;
        
        // display message to user
        ss << std::scientific << std::setw(3) << "level "
          << level << " (betav=" << beta << "; betav*=" << betastar << "; betaw=" << betaw << "; betawstar=" << betawstar << ")";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        // run the optimization
        ierr = this->m_Optimizer->Run(true); CHKERRQ(ierr);
        beta *= betascale;
      }
    
      beta = betastar;
      this->m_Opt->m_RegNorm.beta[0] = beta;

      // display message to user
      ss << std::scientific << std::setw(3) << "level "
        << level << " (beta=" << beta << "; beta*=" << betastar << "; betaw=" << betaw << "; betawstar=" << betawstar << ")";
      ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
      ss.str(std::string()); ss.clear();

      ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);
      ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
      ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
      ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write2file); CHKERRQ(ierr);
      boundreached = false;
      ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

      //ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);

      if (boundreached) { 
        // if bound is breached for current betaw, compute previous betaw and return that as betawstar
        betawstar = betaw/betawscale;
        stop_betaw = true;
      } else {
        if (!converged) {
          if (failed_prev_level) stop_betaw = true; 
          failed_prev_level = true;
        } else {
          // we can continue reducing betaw further
          betawstar = betaw;
          // if we reached here solution is valid
          ierr = m_SolutionStar->SetComponents(x); CHKERRQ(ierr);
          failed_prev_level = false;
        }
        betaw *= betawscale;
        level++;
      } 
    } // betaw search 

    ierr = this->m_Solution->Copy(m_SolutionStar); CHKERRQ(ierr);
    ierr = this->m_RegProblem->ComputeDetDefGrad(this->m_Solution); CHKERRQ(ierr);

    if (m_SolutionStar != nullptr) {
        delete m_SolutionStar;
        m_SolutionStar = nullptr;
    }

    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss << std::scientific << "estimated regularization parameter betav=" << betastar;
    ierr = Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();
    ss << std::scientific << "estimated regularization parameter beta-div=" << betawstar;
    ierr = Msg(ss.str()); CHKERRQ(ierr);
    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss.str(std::string()); ss.clear();

    // if output folder is set
    if (!this->m_Opt->m_FileNames.xfolder.empty()) {
        if (rank == 0) {
            filename = this->m_Opt->m_FileNames.xfolder;
            filename += "parameter-continuation-estimated-beta.log";
            // create output file or append to output file
            logwriter.open(filename.c_str(), std::ofstream::out | std::ofstream::app);
            ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
            ss << std::scientific << "betav " << std::setw(3) << std::right << betastar;
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
            ss << std::scientific << "beta-div " << std::setw(3) << std::right << betawstar;
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
    }

    // wrap up
    ierr = this->m_RegProblem->Finalize(this->m_Solution); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief run the optimizer; we search for an optimal
 * regularization weight using a binary search; we reduce/lift the
 * regularization parameter until we found a deformation map that
 * is diffeomorphic and results in a map that is close to the bound
 * on jacobian set by user
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContBinarySearch2Dv2() {
    PetscErrorCode ierr = 0;
    int maxsteps, level, rank, betaw_level;
    bool stop, boundreached, betav_success, converged, stop_betaw, failed_prev_level, write2file;
    std::ofstream logwriter;
    std::stringstream ss;
    std::string filename, msg;
    ScalarType beta, betamin, betascale, dbetascale,
                betastar, betahat, dbeta, dbetamin;
    ScalarType betaw0, betaw, betawmin, betawscale, betawstar;
    Vec x = NULL;
    VecField* m_SolutionStar = NULL;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);
    
    // write velocity spectrum info to file
    write2file = true; 

    ierr = Assert(this->m_Optimizer != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    ierr = AllocateOnce(m_SolutionStar, this->m_Opt); CHKERRQ(ierr);

    // get parameters
    betamin = this->m_Opt->GetBetaMinParaCont();
    betawmin = this->m_Opt->m_ParaCont.betawmin;
    betascale = this->m_Opt->m_ParaCont.betascale;
    betawscale = 1e-1;
    maxsteps = this->m_Opt->m_ParaCont.maxsteps;

    ierr = Assert(betascale < 1.0 && betascale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betamin > 0.0 && betamin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betawscale < 1.0 && betawscale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betawmin > 0.0 && betawmin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);
    
    // initialize betaw
    betaw0 = this->m_Opt->m_ParaCont.betaw0;
    betaw = betaw0;
    betawstar = betaw0;
    betaw_level = 0;
    // flag to check convergence of solver in the previous level of search
    failed_prev_level = false;
    this->m_Opt->m_RegNorm.beta[2] = betaw;
    
    // initialize parameters (can be user defined)
    beta = this->m_Opt->m_ParaCont.beta0;
    betastar = beta;
    this->m_Opt->m_RegNorm.beta[0] = beta;
    // flag to check if the jacobian bound is breached at any level in the binary search for betav
    betav_success = false;

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level to zero i.e we start from scratch for the binary search for beta
    ierr = this->m_Solution->SetValue(0.0); CHKERRQ(ierr);
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    // initialize registration problem (evaluate objective and gradient
    // for zero velocity field)
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
    
    if (this->m_Opt->m_Verbosity > 0) {
        ierr = DbgMsg("starting coarse search for regularization weight betav (beta-div fixed)"); CHKERRQ(ierr);
    }

    stop = false; level = 0;
    // reduce betav by one order of magnitude until
    // we hit tolerance
    while (level < maxsteps) {
        this->m_Opt->m_RegNorm.beta[0] = beta;

        ss << std::scientific << std::setw(3)
            << "level " << level << " ( betav=" << beta
            << "; betav*=" << betastar << "; beta-div=" << betaw << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (this->m_Opt->m_OptPara.fastsolve) {
          ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
        }

        // set initial guess for current level as the solution
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, we do not want to decrease
        // the regularization parameter
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
        if (!converged && level > 0) break;

        // get the solution
        ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

        // check high frequency spectrum
        ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write2file); CHKERRQ(ierr);

        // check bounds on jacobian
        ierr = this->m_RegProblem->CheckBounds(x, stop); CHKERRQ(ierr);

        // we have to make sure that the initial parameter was
        // not too small
        if (stop) {
            if (level > 0) {
                betav_success = true;
                break;  ///< if bound reached go home
            } else {
                // we reached bound in first step -> increase beta
                beta /= betascale;
                level = -1;  ///< reset level to 0
            }
        } else {
            // remember regularization parameter
            betastar = beta;
            // if we got here, the solution is valid
            ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
            ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
            // reduce beta
            beta *= betascale;
        }

        // if regularization parameter is smaller than
        // lower bound, let's stop this
        if (beta < betamin) {
            if (this->m_Opt->m_Verbosity > 0) {
                ss << std::scientific
                  << "regularization parameter smaller than lower bound (betav="
                  << beta << " < " << betamin << "=betavmin)";
                ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }
            break;
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }  ///< coarse beta search

    if (this->m_Opt->m_Verbosity > 0) {
        ierr = DbgMsg("starting fine search for regularization weight"); CHKERRQ(ierr);
    }

    stop = false;  ///< reset search

    // compute new trial beta
    betahat = betascale*betastar;
    dbeta = (betastar-betahat)/2.0;
    beta = betastar-dbeta;
    ++level;
    this->m_Opt->IncrementCounter(LEVEL, 1);

    // get scale for delta beta; this parameter determines how
    // accurate we solve (how many digits) with respect to the
    // order of magnitude of magnitude of the regularization
    // parameter)
    dbetascale = this->m_Opt->m_ParaCont.dbetascale;
    msg = "scale for delta betav not in (0,1)";
    ierr = Assert(dbetascale < 1.0 && dbetascale > 0.0, msg); CHKERRQ(ierr);
    dbetamin = dbetascale*betastar;

    while (!stop) {
        // set regularization parameter
        this->m_Opt->m_RegNorm.beta[0] = beta;

        // display regularization parameter to user
        ss << std::scientific << std::setw(3)
            << "level " << level << " ( betav=" << beta
            << "; betav*=" << betastar << "; beta-div=" << betaw << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        if (this->m_Opt->m_OptPara.fastsolve) {
            ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
        }

        // set initial guess for current level
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, beta is too small, also
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
        if (converged) {
            // get the solution
            ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

            // check high frequency spectrum
            ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write2file); CHKERRQ(ierr);

            // check bounds on jacobian
            boundreached = false;
            ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

            // if bound is reached, the lower bound is now beta
            // if not, beta is our new best estimate
            if (boundreached) {
                betahat = beta;
                betav_success = true;
            } else {
                betastar = beta;  // new best estimate

                // if we got here, the solution is valid
                ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
                ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
            }
        } else {
            ierr = WrngMsg("solver did not converge"); CHKERRQ(ierr);
            betahat = beta;
        }

        // increase or reduce beta
        dbeta = (betastar - betahat)/2.0;
        beta = betastar - dbeta;
        if (fabs(dbeta) < dbetamin) {
            stop = true;
            if (this->m_Opt->m_Verbosity > 0) {
                ss  << std::setw(3) << "update for beta too small ( dbeta="
                    << fabs(dbeta) << " < " << dbetamin << "=dbetamin )";
                ierr = DbgMsg(ss.str());
                ss.str(std::string()); ss.clear();
            }
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }

    // grid search for betaw 
    ierr = DbgMsg("Performing coarse grid search for betaw"); CHKERRQ(ierr);
    betawstar = betaw;
    betaw *= betascale;
    stop_betaw = false;
    this->m_Opt->m_RegNorm.beta[0] = betastar;

    while(!stop_betaw && betaw >= betawmin) {
      this->m_Opt->m_RegNorm.beta[2] = betaw;
      
      // display message to user
      ss << std::scientific << std::setw(3) << "level "
        << level << " (beta*=" << betastar << "; betaw=" << betaw << "; betaw*=" << betawstar << ")";
      ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
      ss.str(std::string()); ss.clear();
      
      ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);
      ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);


      ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);
      ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
      ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
      ierr = this->m_RegProblem->ComputeHighFrequencySpectrum(x, write2file); CHKERRQ(ierr);
      boundreached = false;
      ierr = this->m_RegProblem->CheckBounds(x, boundreached); CHKERRQ(ierr);

      if (boundreached) { 
        // if bound is breached for current betaw, compute previous betaw and return that as betawstar
        betawstar = betaw/betawscale;
        stop_betaw = true;
      } else {
        if (!converged) {
          if (failed_prev_level) stop_betaw = true; 
          failed_prev_level = true;
        } else {
          // we can continue reducing betaw further
          betawstar = betaw;
          // if we reached here solution is valid
          ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
          ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
          failed_prev_level = false;
        }
        betaw *= betawscale;
        level++;
      } 
    } // betaw search 

    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss << std::scientific << "estimated regularization parameter betav=" << betastar;
    ierr = Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();
    ss << std::scientific << "estimated regularization parameter beta-div=" << betawstar;
    ierr = Msg(ss.str()); CHKERRQ(ierr);
    if (rank == 0) std::cout << std::string(this->m_Opt->m_LineLength, '-') << std::endl;
    ss.str(std::string()); ss.clear();

    // if output folder is set
    if (!this->m_Opt->m_FileNames.xfolder.empty()) {
        if (rank == 0) {
            filename = this->m_Opt->m_FileNames.xfolder;
            filename += "parameter-continuation-estimated-beta.log";
            // create output file or append to output file
            logwriter.open(filename.c_str(), std::ofstream::out | std::ofstream::app);
            ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
            ss << std::scientific << "betav " << std::setw(3) << std::right << betastar;
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
            ss << std::scientific << "beta-div " << std::setw(3) << std::right << betawstar;
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
    }
    // wrap up
    ierr = this->m_RegProblem->ComputeDetDefGrad(m_SolutionStar); CHKERRQ(ierr);
    ierr = this->m_RegProblem->Finalize(m_SolutionStar); CHKERRQ(ierr);
    ierr = Free(m_SolutionStar); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief we solves the optimization problem by simply reducing
 * the regularization parameter until the mapping becomes
 * non-diffeomorphic/breaches the user defined bound; stored
 * velocity field (solution) is last iterate that resulted in
 * diffeomorphic deformation map (as judged by the determinant
 * of the deformation gradient)
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContReductSearch() {
    PetscErrorCode ierr = 0;
    std::stringstream ss;
    ScalarType beta, betamin, betastar, betascale;
    Vec x = NULL;
    VecField* m_SolutionStar = NULL;
    int maxsteps, rank, level, nincrease = 0;
    bool stop, converged;
    bool found = false, foundconverged = false;  ///< m_SolutionStar is within the bound; its solve converged

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // Tao writes every solution into m_Solution, so the last solution within the bound is kept here
    ierr = AllocateOnce(m_SolutionStar, this->m_Opt); CHKERRQ(ierr);

    // get parameters
    betamin = this->m_Opt->GetBetaMinParaCont();
    maxsteps = this->m_Opt->m_ParaCont.maxsteps;
    betascale = this->m_Opt->m_ParaCont.betascale;

    ierr = Assert(betascale < 1.0 && betascale > 0.0, "scale for beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betamin > 0.0 && betamin < 1.0, "lower bound for beta in (0,1)"); CHKERRQ(ierr);

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    // set initial regularization weight
    beta = this->m_Opt->m_ParaCont.beta0;
    betastar = beta;

    // initialize registration problem (evaluate objective and gradient
    // for zero velocity field)
    this->m_Opt->m_RegNorm.beta[0] = beta;
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);

    // reduce regularization parameter by one order of magnitude until
    // we hit user defined tolerances (which either is a lower bound
    // on the regularization parameter or a lower bound on the
    // determinant of the deformation gradient)
    level = 0;
    while (level < maxsteps) {
        // set regularization weight
        this->m_Opt->m_RegNorm.beta[0] = beta;
        
        // display message to user
        ss << std::scientific << std::setw(3) << "level " << level << " (beta=" << beta << ")";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        // set initial guess for current level
        ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

        // run the optimization
        ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

        // if we did not converge, we do not reduce beta further
        ierr = this->m_Optimizer->GetSolutionStatus(converged); CHKERRQ(ierr);
        if (!converged && found) break;

        // get the solution
        ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);

        // check bounds on jacobian
        stop = false;
        ierr = this->m_RegProblem->CheckBounds(x, stop); CHKERRQ(ierr);

        if (stop) {
            if (found) break; // if bound reached go home (with the last solution within the bound)

            // the bound is reached for the initial beta -> increase beta (at most
            // maxsteps times: the bound may not be attainable, e.g., if it is close to 1)
            if (++nincrease > maxsteps) break;
            beta /= betascale;
            continue;
        }

        // remember best estimate
        betastar = beta;
        found = true;
        foundconverged = converged;

        // if we got here, the solution is valid
        ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
        ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);

        beta *= betascale; // reduce beta

        // if the regularization parameter is smaller than
        // the lower bound, we're done
        if (beta < betamin) {
            if (this->m_Opt->m_Verbosity > 0) {
                ss << "regularization parameter smaller than lower bound (betav="
                   << beta << " < " << betamin << "=betavmin)";
                ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }
            break;
        }
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    }  ///< parameter reduction

    if (!found) {
        // the bound was reached for every beta tried: return the last solution
        // (claire exits with code 3)
        ierr = WrngMsg("det(grad(y)) is outside the bound (--jacobian-bound) for every beta tried"); CHKERRQ(ierr);
        betastar = beta;
        ierr = m_SolutionStar->Copy(this->m_Solution); CHKERRQ(ierr);
    }

    ss << std::scientific << "estimated regularization parameter betav=" << betastar;
    ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // report the returned solution, not the last trial: its beta, its det(grad(y))
    // (printed at the end), and whether its solve converged (exit code 3 if not)
    this->m_Opt->m_RegNorm.beta[0] = betastar;
    ierr = this->m_Solution->Copy(m_SolutionStar); CHKERRQ(ierr);
    ierr = this->m_RegProblem->ComputeDetDefGrad(m_SolutionStar); CHKERRQ(ierr);
    this->m_RegProblem->Converged(found && foundconverged);

    // wrap up
    ierr = this->m_RegProblem->Finalize(m_SolutionStar); CHKERRQ(ierr);
    ierr = Free(m_SolutionStar); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief we solves the optimization problem by simply reducing
 * the regularization parameter until we have reached the
 * target regularization weight set by the user
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContReduction() {
    PetscErrorCode ierr = 0;
    int level, rank;
    std::stringstream ss;
    ScalarType beta, betastar;
    Vec x;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // get target regularization weight
    betastar = this->m_Opt->m_ParaCont.targetbeta;
    ierr = Assert(betastar > 0.0 && betastar < 1.0, "target beta not in (0,1)"); CHKERRQ(ierr);

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    // reduce regularization parameter
    level = 0; beta = this->m_Opt->m_ParaCont.beta0;

    // initialize registration problem (evaluate objective and gradient
    // for zero velocity field)
    this->m_Opt->m_RegNorm.beta[0] = beta;
    //ierr = this->m_RegProblem->InitializeOptimization(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
    
    IntType ksp_maxit = this->m_Opt->m_KrylovMethod.maxiter;
    PrecondMeth ksp_pc    = this->m_Opt->m_KrylovMethod.pctype;
    if (this->m_Opt->m_KrylovMethod.premaxiter > 0)
      this->m_Opt->m_KrylovMethod.maxiter = this->m_Opt->m_KrylovMethod.premaxiter;
      //this->m_Opt->m_KrylovMethod.maxiter = this->m_Opt->m_KrylovMethod.premaxiter;
    //this->m_Opt->m_KrylovMethod.pctype = INVREG;

    while (beta > betastar) {
        // set regularization weight
        this->m_Opt->m_RegNorm.beta[0] = beta;

        // display message to user
        ss << std::scientific << std::setw(3) << "level "
           << level << " (beta=" << beta << "; beta*=" << betastar << ")";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();

        // run the optimization (TODO: make the fast solve modular)
        ierr = this->m_Optimizer->Run(true); CHKERRQ(ierr);

        // reduce by one order of magnitude
        beta *= 1e-1; // reduce beta
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    } // parameter reduction

    beta = betastar;
    
    this->m_Opt->m_KrylovMethod.maxiter = ksp_maxit;
    //this->m_Opt->m_KrylovMethod.maxiter = ksp_maxit;
    this->m_Opt->m_KrylovMethod.pctype = ksp_pc;

    // set regularization weight
    this->m_Opt->m_RegNorm.beta[0] = beta;

    // display message to user
    ss << std::scientific << std::setw(3)
        << "level " << level << " (beta="
        << beta << "; beta*=" << betastar << ")";
    ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // solve optimization problem for user defined regularization parameter
    ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

    // get the solution
    ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
    ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
    
    // wrap up
    ierr = this->m_RegProblem->Finalize(this->m_Solution); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief we solves the optimization problem by simply reducing
 * the regularization parameter until we have reached the
 * target regularization weight set by the user
 *******************************************************************/
PetscErrorCode CLAIREInterface::RunSolverRegParaContReduction2D() {
    PetscErrorCode ierr = 0;
    int level, rank;
    std::stringstream ss;
    ScalarType beta, betastar, betaw, betawstar;
    Vec x;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // get target regularization weight
    betastar = this->m_Opt->m_ParaCont.targetbeta;
    betawstar = this->m_Opt->m_ParaCont.targetbetaw;
    ierr = Assert(betastar > 0.0 && betastar < 1.0, "target beta not in (0,1)"); CHKERRQ(ierr);
    ierr = Assert(betawstar > 0.0 && betawstar < 1.0, "target betaw not in (0,1)"); CHKERRQ(ierr);

    // set optimization problem
    ierr = this->m_Optimizer->SetProblem(this->m_RegProblem); CHKERRQ(ierr);

    // set initial guess for current level
    ierr = this->m_Optimizer->SetInitialGuess(this->m_Solution); CHKERRQ(ierr);

    // reduce regularization parameter
    level = 0; 
    beta = this->m_Opt->m_ParaCont.beta0;
    betaw = this->m_Opt->m_ParaCont.betaw0;
   
    // initialize registration problem (evaluate objective and gradient
    // for zero velocity field)
    this->m_Opt->m_RegNorm.beta[0] = beta;
    this->m_Opt->m_RegNorm.beta[2] = betaw;
    //ierr = this->m_RegProblem->InitializeOptimization(this->m_Solution); CHKERRQ(ierr);
    ierr = this->m_RegProblem->InitializeOptimization(); CHKERRQ(ierr);
    
    IntType ksp_maxit = this->m_Opt->m_KrylovMethod.maxiter;
    PrecondMeth ksp_pc    = this->m_Opt->m_KrylovMethod.pctype;
    if (this->m_Opt->m_KrylovMethod.premaxiter > 0)
      this->m_Opt->m_KrylovMethod.maxiter = this->m_Opt->m_KrylovMethod.premaxiter;
  
    // first continuation in beta(v) keeping betaw fixed 
    while (beta > betastar) {
        // set regularization weight
        this->m_Opt->m_RegNorm.beta[0] = beta;

        // display message to user
        ss << std::scientific << std::setw(3) << "level "
           << level << " (beta=" << beta << "; beta*=" << betastar << "; betaw=" << betaw << "; betaw*=" << betawstar << " )";
        ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
        ss.str(std::string()); ss.clear();
        
        // run the optimization (TODO: make the fast solve modular)
        ierr = this->m_Optimizer->Run(true); CHKERRQ(ierr);

        // reduce by one order of magnitude
        beta *= 1e-01; // reduce beta
        ++level;
        this->m_Opt->IncrementCounter(LEVEL, 1);
    } // parameter reduction
     
    beta = betastar;
    this->m_Opt->m_RegNorm.beta[0] = beta;
    

    while (betaw > betawstar) {
      this->m_Opt->m_RegNorm.beta[2] = betaw;
      // display level message
      ss << std::scientific << std::setw(3) << "level "
          << level << " (beta=" << beta << "; beta*=" << betastar << "; betaw=" << betaw << "; betaw*=" << betawstar << " )";
      ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
      ss.str(std::string()); ss.clear();

      ierr = this->m_Optimizer->Run(true); CHKERRQ(ierr);

      // reduce by one order of magnitude
      betaw *= 1e-1; // reduce beta
      ++level;
      this->m_Opt->IncrementCounter(LEVEL, 1);
    }
    betaw = betawstar;
    this->m_Opt->m_RegNorm.beta[2] = betaw;
    // display level message
    ss << std::scientific << std::setw(3) << "level "
        << level << " (beta=" << beta << "; beta*=" << betastar << "; betaw=" << betaw << "; betaw*=" << betawstar << " )";
    ierr = this->DispLevelMsg(ss.str(), rank); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();
    this->m_Opt->m_KrylovMethod.maxiter = ksp_maxit;
    this->m_Opt->m_KrylovMethod.pctype = ksp_pc;
    ierr = this->m_Optimizer->Run(); CHKERRQ(ierr);

    // get the solution
    ierr = this->m_Optimizer->GetSolution(x); CHKERRQ(ierr);
    ierr = this->m_Solution->SetComponents(x); CHKERRQ(ierr);
  
    // wrap up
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

    ierr = this->SetupRegProblem(); CHKERRQ(ierr);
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
 * @brief compute deformation map
 ********************************************************************/
/*
PetscErrorCode CLAIREInterface::ComputeDeformationMap(VecField* y) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = this->SetupRegProblem(); CHKERRQ(ierr);
    ierr = Assert(this->m_RegProblem != NULL, "null pointer"); CHKERRQ(ierr);

    // user needs to set template and reference image and the solution
    ierr = Assert(this->m_Solution != NULL, "null pointer"); CHKERRQ(ierr);

    // compute stuff
    ierr = this->m_RegProblem->SetControlVariable(this->m_Solution); CHKERRQ(ierr);

    ierr = Msg("computing deformation map"); CHKERRQ(ierr);
//    ierr = this->m_RegProblem->ComputeDeformationMap(false, y); CHKERRQ(ierr);

    if (this->m_Opt->m_RegFlags.checkdefmapsolve) {
//        ierr = this->m_RegProblem->CheckDefMapConsistency(); CHKERRQ(ierr);
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}
*/



}  //  namespace reg




#endif  // _REGISTRATIONINTERFACE_CPP_
