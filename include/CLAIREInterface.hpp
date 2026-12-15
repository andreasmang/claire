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

#ifndef _REGISTRATIONINTERFACE_H_
#define _REGISTRATIONINTERFACE_H_

#include "RegOpt.hpp"
#include "CLAIREUtils.hpp"
#include "ReadWriteReg.hpp"
#include "Optimizer.hpp"
#include "Preconditioner.hpp"
#include "MultiLevelPyramid.hpp"
#include "CLAIREBase.hpp"
#include "CLAIRE.hpp"
#include "CLAIREStokes.hpp"
#include "CLAIREDivReg.hpp"




namespace reg {




class CLAIREInterface {
 public:
    typedef Optimizer OptimizerType;
    typedef ReadWriteReg ReadWriteType;
    typedef Preprocessing PreProcType;
    typedef CLAIREBase RegProblemType;

    CLAIREInterface();
    virtual ~CLAIREInterface();
    CLAIREInterface(RegOpt*);

    PetscErrorCode Run();
    PetscErrorCode Finalize();

    PetscErrorCode SetReadWrite(ReadWriteReg*);
    PetscErrorCode SetTemplateImage(Vec);
    PetscErrorCode SetAuxVariable(Vec);
    PetscErrorCode SetMask(Vec);
    PetscErrorCode SetCellDensity(Vec);
    PetscErrorCode SetReferenceImage(Vec);
    PetscErrorCode SetSolutionVector(VecField*);
    PetscErrorCode SetInitialGuess(VecField*, bool copy = false);
    PetscErrorCode GetSolution(VecField*, bool copy = false);

//    PetscErrorCode EvaluateDistanceMeasure(ScalarType&, VecField*);  // TODO
    PetscErrorCode EvaluateRegularizationFunctional(ScalarType*, VecField*);
    PetscErrorCode EvaluateGradient(ScalarType*, VecField*);

    PetscErrorCode GetFinalState(Vec);
    PetscErrorCode RunPostProcessing();
    PetscErrorCode ComputeDefFields();
    PetscErrorCode ComputeDetDefGrad(Vec);
    PetscErrorCode ComputeDeformationMap(VecField*);

    PetscErrorCode SolveForwardProblem();
    PetscErrorCode SolveForwardProblem(Vec, Vec);
    PetscErrorCode SolveAdjointProblem(Vec, Vec);

    // the normalization of the template image in the solver (Normalize: x -> (x - shift)/scale for
    // each component; empty without rescaling): pyclaire returns its images in the units of the input
    void GetNormalizationT(std::vector<ScalarType>& shift, std::vector<ScalarType>& scale) const {
        shift = this->m_ShiftT;
        scale = this->m_ScaleT;
    }

 private:
    PetscErrorCode Initialize();
    PetscErrorCode ClearMemory();
    PetscErrorCode SetupData(Vec&, Vec&);
    PetscErrorCode SetupSolver();
    PetscErrorCode SetupRegProblem();

    PetscErrorCode DispLevelMsg(std::string, int);

    PetscErrorCode RunSolver();
    PetscErrorCode RunSolverGridCont();
    PetscErrorCode RunSolverScaleCont();
    PetscErrorCode RunSolverRegParaCont();
    // parameter continuation (--beta-target, --beta-search; see CLAIREInterface.cpp)
    PetscErrorCode RunSolverRegParaContBinarySearch();         // --beta-search binary
    PetscErrorCode RunSolverRegParaContBinarySearchBetaDiv();  // --beta-search binary-beta-div
    PetscErrorCode RunSolverRegParaContReductSearch();         // --beta-search reduce
    PetscErrorCode RunSolverRegParaContReduction(bool betadiv); // --beta-target (and --beta-div-target)
    PetscErrorCode SearchBetaBinary(VecField* best, ScalarType& betastar, ScalarType& betalast, bool& found,
                                    bool& foundconverged, int& level, const std::string& suffix, bool spectrum);
    PetscErrorCode SolveTrial(const std::string& msg, bool init, bool& converged);
    PetscErrorCode CheckTrial(Vec& x, bool& boundreached, bool spectrum);
    PetscErrorCode KeepTrial(Vec x, VecField* best);
    PetscErrorCode FinishSearch(VecField* best, ScalarType betav, ScalarType betadiv, bool div, bool found,
                                bool foundconverged);

    PetscErrorCode ProlongVelocityField(VecField*&, int);

    RegOpt* m_Opt;
    PreProcType* m_PreProc;
    Preconditioner* m_Precond;
    ReadWriteType* m_ReadWrite;
    OptimizerType* m_Optimizer;
    RegProblemType* m_RegProblem;

    MultiLevelPyramid *m_TemplatePyramid;
    MultiLevelPyramid *m_ReferencePyramid;

    Vec m_TemplateImage;    ///< original template image (not overwritten)
    Vec m_ReferenceImage;   ///< original reference image (not overwritten)
    // the normalization of the images (Normalize), for the outputs in the units of the inputs
    std::vector<ScalarType> m_ShiftR, m_ScaleR, m_ShiftT, m_ScaleT;
    Vec m_Mask;             ///< mask image
    VecField* m_Solution;   ///< initial guess
    Vec m_AuxVariable;      ///< auxilariy variable
    Vec m_CellDensity;      ///< cell density

    bool m_IsTemplateSet;   ///< flag: delete the template image (allocated locally)
    bool m_IsReferenceSet;  ///< flag: delete the reference image (allocated locally)
    bool m_IsMaskSet;       ///< flag: delete the mask image (allocated locally)
    bool m_DeleteSolution;  ///< flag: delete the solution vector (allocated locally)

    // the solve of the solution that a search keeps (KeepTrial), reported for it (FinishSearch)
    std::string m_KeptCriteria;  ///< its convergence criteria
    Monitor m_KeptMonitor;       ///< its objective, mismatch and gradient norm
};




}  // namespace reg




#endif  // _REGISTRATIONINTERFACE_H_
