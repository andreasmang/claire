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


#include <string>

#include "RegToolsOpt.hpp"
#include "CLAIREUtils.hpp"
#include "Preprocessing.hpp"
#include "VecField.hpp"
#include "ReadWriteReg.hpp"
#include "SynProbRegistration.hpp"
#include "CLAIREInterface.hpp"
#include <algorithm>

template<typename T, typename E>
bool ElementInVec(const std::vector<T> &vec, E elem) {
  return std::find(vec.begin(), vec.end(), static_cast<T>(elem)) != vec.end();
}

PetscErrorCode Resample(reg::RegToolsOpt*);
PetscErrorCode ComputeDefFields(reg::RegToolsOpt*);
PetscErrorCode ComputeResidual(reg::RegToolsOpt*);
PetscErrorCode ComputeError(reg::RegToolsOpt*);
PetscErrorCode ComputeSynVel(reg::RegToolsOpt*);

PetscErrorCode TransportImage(reg::RegToolsOpt*);
PetscErrorCode TransportProbabilityMaps(reg::RegToolsOpt*);
PetscErrorCode TransportLabelMap(reg::RegToolsOpt*);
PetscErrorCode GetLabels(reg::RegToolsOpt*);
PetscErrorCode ComputeRavenMap(reg::RegToolsOpt*);

PetscErrorCode ConvertData(reg::RegToolsOpt*);

PetscErrorCode ReadData(reg::RegToolsOpt*, reg::ReadWriteReg*, Vec&);
PetscErrorCode ReadData(reg::RegToolsOpt*, reg::ReadWriteReg*, reg::VecField*&);

PetscErrorCode ApplySmoothing(reg::RegToolsOpt*);
PetscErrorCode AnalyzeScalarField(reg::RegToolsOpt*);




/********************************************************************
 * @brief main function for registration tools
 *******************************************************************/
int main(int argc, char **argv) {
    PetscErrorCode ierr = 0;

    reg::RegToolsOpt* regopt = NULL;

    // initialize petsc (user is not allowed to set petsc options)
    ierr = PetscInitialize(0, reinterpret_cast<char***>(NULL),
                              reinterpret_cast<char*>(NULL),
                              reinterpret_cast<char*>(NULL)); CHKERRMAIN(ierr);
#ifdef REG_HAS_CUDA
#if PETSC_VERSION_GE(3,14,0)
#if PETSC_VERSION_GE(3,17,0)
    PetscDeviceInitialize(PETSC_DEVICE_CUDA);
#else
    PetscCUDAInitialize(PETSC_COMM_WORLD, PETSC_DECIDE);
#endif
#endif
#endif
    // out of GPU memory: a message with advice and exit code 1 (reg::ExitOutOfGPUMemory)
    ierr = reg::SetErrorHandler(); CHKERRMAIN(ierr);

    PetscFunctionBegin;

    // allocate class for controlling everything; stops after --help/--version/--print-config
    // (exit code 0) or for invalid options (error message, exit code 2)
    try {regopt = new reg::RegToolsOpt(argc, argv);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRMAIN(ierr);
    } catch (const reg::OptionExit& e) {
        ierr = reg::Finalize(); CHKERRMAIN(ierr);
        return e.Code();
    } catch (const reg::OptionError& e) {
        reg::PrintOptionError(e);
        ierr = reg::Finalize(); CHKERRMAIN(ierr);
        return reg::kExitUsage;
    }

    if (regopt->m_RegToolFlags.computedeffields) {
        ierr = ComputeDefFields(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.resample) {
        ierr = Resample(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.deformimage) {
        ierr = TransportImage(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.tprobmaps) {
        ierr = TransportProbabilityMaps(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.tlabelmap) {
        ierr = TransportLabelMap(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.computeravensmap) {
        ierr = ComputeRavenMap(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.computeresidual) {
        ierr = ComputeResidual(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.computeerror) {
        ierr = ComputeError(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.computesynvel) {
        ierr = ComputeSynVel(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.convert) {
        ierr = ConvertData(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.applysmoothing) {
        ierr = ApplySmoothing(regopt); CHKERRMAIN(ierr);
    } else if (regopt->m_RegToolFlags.computeanalytics) {
        ierr = AnalyzeScalarField(regopt); CHKERRMAIN(ierr);
    }

    // clean up
    if (regopt != NULL) {delete regopt; regopt = NULL;}
    ierr = reg::Finalize(); CHKERRMAIN(ierr);

    return 0;
}




/********************************************************************
 * @brief read scalar field
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ReadData(reg::RegToolsOpt* regopt, reg::ReadWriteReg* rw, Vec& m) {
    PetscErrorCode ierr = 0;
    std::stringstream ss;
    std::vector <std::string> filename;

    PetscFunctionBegin;

    ierr = reg::Assert(rw != NULL, "null pointer"); CHKERRQ(ierr);

    if (!regopt->m_FileNames.isc.empty()) {
        filename.push_back(regopt->m_FileNames.isc);
        ierr = rw->ReadT(&m, filename); CHKERRQ(ierr);
        ierr = reg::Assert(m != NULL, "null pointer"); CHKERRQ(ierr);
        if (!regopt->m_SetupDone) {
            ierr = regopt->DoSetup(); CHKERRQ(ierr);
        }
        ss << "reading " << filename[0];
        ierr = reg::DbgMsg(ss.str()); CHKERRQ(ierr);
    }
    if (!regopt->m_FileNames.ivec.empty()) {
        ierr = rw->ReadT(&m, regopt->m_FileNames.ivec); CHKERRQ(ierr);
        if (!regopt->m_SetupDone) {
            ierr = regopt->DoSetup(); CHKERRQ(ierr);
        }
    }
    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read vector field
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ReadData(reg::RegToolsOpt* regopt, reg::ReadWriteReg* rw, reg::VecField*&v) {
    PetscErrorCode ierr = 0;
    std::vector <std::string> filename;
    Vec vxi = NULL;

    PetscFunctionBegin;

    if (   !regopt->m_FileNames.iv1.empty()
        && !regopt->m_FileNames.iv2.empty()
        && !regopt->m_FileNames.iv3.empty() ) {

        // read velocity components
        filename.push_back(regopt->m_FileNames.iv1);
        ierr = rw->Read(&vxi, regopt->m_FileNames.iv1); CHKERRQ(ierr);
        filename.clear();
        if (!regopt->m_SetupDone) {ierr = regopt->DoSetup(); CHKERRQ(ierr);}

        // allocate container for velocity field
        try {v = new reg::VecField(regopt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
        }
        ierr = VecCopy(vxi, v->m_X1); CHKERRQ(ierr);
        if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRQ(ierr); vxi = NULL;}

        filename.push_back(regopt->m_FileNames.iv2);
        ierr = rw->Read(&vxi, regopt->m_FileNames.iv2); CHKERRQ(ierr);
        filename.clear();
        ierr = VecCopy(vxi, v->m_X2); CHKERRQ(ierr);
        if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRQ(ierr); vxi = NULL;}

        filename.push_back(regopt->m_FileNames.iv3);
        ierr = rw->Read(&vxi, regopt->m_FileNames.iv3); CHKERRQ(ierr);
        filename.clear();
        ierr = VecCopy(vxi, v->m_X3); CHKERRQ(ierr);
        if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRQ(ierr); vxi = NULL;}

    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute deformation measures from velocity field
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ComputeDefFields(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    reg::VecField* v = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::CLAIREInterface* registration = NULL;

    PetscFunctionBegin;

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    ierr = ReadData(regopt, readwrite, v); CHKERRQ(ierr);
    ierr = reg::Assert(v != NULL, "set input velocity field"); CHKERRQ(ierr);

    // allocate class for registration interface
    try {registration = new reg::CLAIREInterface(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // set all we need
    ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);
    ierr = registration->SetInitialGuess(v); CHKERRQ(ierr);

    // run post processing
    ierr = registration->ComputeDefFields(); CHKERRQ(ierr);

    if (v != NULL) {delete v; v = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (registration != NULL) {delete registration; registration = NULL;}

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief allocate x with the sizes of y, as a vector of the solver's type (reg::VecCreate:
 * VECCUDA in the GPU build); VecDuplicate would copy the type of y
 *******************************************************************/
static PetscErrorCode AllocateLike(Vec& x, Vec y) {
    PetscErrorCode ierr = 0;
    PetscInt nl, ng;
    PetscFunctionBegin;
    ierr = VecGetLocalSize(y, &nl); CHKERRQ(ierr);
    ierr = VecGetSize(y, &ng); CHKERRQ(ierr);
    ierr = reg::VecCreate(x, nl, ng); CHKERRQ(ierr);
    ierr = VecSet(x, 0.0); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief solve forward problem
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode TransportImage(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::vector <std::string> filename;
    reg::VecField* v = NULL;
    Vec m0 = NULL, m1 = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::CLAIREInterface* registration = NULL;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    ierr = ReadData(regopt, readwrite, m0); CHKERRQ(ierr);
    ierr = reg::Assert(m0 != NULL, "template image is NULL"); CHKERRQ(ierr);
    ierr = ReadData(regopt, readwrite, v); CHKERRQ(ierr);
    ierr = reg::Assert(v != NULL, "velocity field is NULL"); CHKERRQ(ierr);

    // allocate output image, of the solver's vector type (GPU in the GPU build): GetFinalState
    // copies on the GPU
    ierr = AllocateLike(m1, m0); CHKERRQ(ierr);

    // allocate class for registration interface
    try {registration = new reg::CLAIREInterface(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // no rescaling
    regopt->m_RegFlags.applyrescaling = false;
    regopt->m_RegFlags.applysmoothing = false;

    // solve forward problem
    ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);

    // map from template space to reference space (i.e., compute inverse
    // deformation)
    if (regopt->m_RegToolFlags.reference2template) {
        ierr = v->Scale(-1.0); CHKERRQ(ierr);
    }

    ierr = registration->SetInitialGuess(v); CHKERRQ(ierr);
    ierr = registration->SolveForwardProblem(m1, m0); CHKERRQ(ierr);

    // write transported scalar field to file
    ierr = readwrite->WriteT(m1, regopt->m_FileNames.xsc); CHKERRQ(ierr);

    // clean up
    if (v != NULL) {delete v; v = NULL;}
    if (m0 != NULL) {ierr = VecDestroy(&m0); CHKERRQ(ierr); m0 = NULL;}
    if (m1 != NULL) {ierr = VecDestroy(&m1); CHKERRQ(ierr); m1 = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (registration != NULL) {delete registration; registration = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief solve forward problem (for label images)
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode TransportProbabilityMaps(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::vector <std::string> filename;
    reg::VecField* v = NULL;
    Vec m1 = NULL, probmap = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::CLAIREInterface* registration = NULL;
    reg::Preprocessing* preproc = NULL;
    IntType nc;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    regopt->m_RegFlags.applyrescaling = false;
    regopt->m_RegFlags.runinversion = false;
    ierr = ReadData(regopt, readwrite, probmap); CHKERRQ(ierr);
    ierr = reg::Assert(probmap != NULL, "set input probability maps"); CHKERRQ(ierr);
    ierr = ReadData(regopt, readwrite, v); CHKERRQ(ierr);
    ierr = reg::Assert(v != NULL, "set input velocity field"); CHKERRQ(ierr);

    // allocate class for registration interface
    try {registration = new reg::CLAIREInterface(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }
    try {preproc = new reg::Preprocessing(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // get number of grid points and components
    nc = regopt->m_Domain.nc;

    // allocate images for  solution of transport problem (see TransportImage)
    ierr = AllocateLike(m1, probmap); CHKERRQ(ierr);

    // solve forward problem
    ierr = reg::DbgMsg("computing solution of transport problem"); CHKERRQ(ierr);
    ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);

    // map from template space to reference space (i.e., compute inverse
    // deformation)
    if (regopt->m_RegToolFlags.reference2template) {
        ierr = v->Scale(-1.0); CHKERRQ(ierr);
    }

    ierr = registration->SetInitialGuess(v); CHKERRQ(ierr);
    ierr = registration->SolveForwardProblem(m1, probmap); CHKERRQ(ierr);

    // write transported multi-component scalar field to file: in floating point (like the Ravens
    // map), with the header of the input; previously in the data type of the input, so that the
    // probabilities transported from masks in uint8 were cut to 0 or 1
    ierr = readwrite->Write(m1, regopt->m_FileNames.xsc, nc); CHKERRQ(ierr);

    // clean up
    if (v != NULL) {delete v; v = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (probmap != NULL) {ierr = VecDestroy(&probmap); CHKERRQ(ierr); probmap = NULL;}
    if (m1 != NULL) {ierr = VecDestroy(&m1); CHKERRQ(ierr); m1 = NULL;}
    if (registration != NULL) {delete registration; registration = NULL;}
    if (preproc != NULL) {delete preproc; preproc = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}

PetscErrorCode ComputeDice(ScalarType* p_mr, ScalarType* p_mt, reg::RegToolsOpt* regopt, int nlbl, std::string dice_str) {
    PetscErrorCode ierr = 0;
    IntType cntmr, cntmt, cnt_common;
    IntType gcntmr, gcntmt, gcnt_common;
    IntType gcntmr_union = 0, gcntmt_union = 0, gcnt_common_union = 0;
    IntType nl;
    double dice_score;
    std::ofstream dice_score_file;
    int rank;
    bool root;
    std::stringstream ss;

    PetscFunctionBegin;

    regopt->Enter(__func__);


    nl = regopt->m_Domain.nl;

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    root = rank == 0;
    // open file to write dice scores
    if (root) {
      // dice_pre.csv: before the transport, dice_post.csv: after it (in the output folder)
      const std::string csv = regopt->m_FileNames.xfolder + "dice_" + dice_str + ".csv";
      std::cout << " writing Dice scores to " << csv << std::endl;
      dice_score_file.open(csv);
      dice_score_file << "label,dice\n";
    }

    for (IntType l = 0; l < nlbl; l++) {

      cntmr = 0;
      cntmt = 0;
      cnt_common = 0;
      gcntmr = 0;
      gcntmt = 0;
      gcnt_common = 0;

      for (IntType i = 0; i < nl; ++i) {
          bool mrInLabels = regopt->m_LabelIDs[l] == p_mr[i];
          bool mtInLabels = regopt->m_LabelIDs[l] == p_mt[i];
          if (mrInLabels) cntmr++;
          if (mtInLabels) cntmt++;
          if (mrInLabels && mtInLabels) {
              cnt_common += 1;
          }
      }

      MPI_Reduce((const void*)&cntmr, (void*)&gcntmr, 1, MPI_INT, MPI_SUM, 0, PETSC_COMM_WORLD);
      MPI_Reduce((const void*)&cntmt, (void*)&gcntmt, 1, MPI_INT, MPI_SUM, 0, PETSC_COMM_WORLD);
      MPI_Reduce((const void*)&cnt_common, (void*)&gcnt_common, 1, MPI_INT, MPI_SUM, 0, PETSC_COMM_WORLD);

      gcntmt_union += gcntmt;
      gcntmr_union += gcntmr;
      gcnt_common_union += gcnt_common;

      dice_score = static_cast<double>(2*gcnt_common)/static_cast<double>(gcntmr+gcntmt);
      MPI_Barrier(MPI_COMM_WORLD);
      if (root) {
        dice_score_file << regopt->m_LabelIDs[l] << "," << dice_score << "\n";
      }
      ss << "Label ID " << regopt->m_LabelIDs[l] << ", DICE " << dice_str << ": "<< dice_score;
      ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
      ss.str( std::string() ); ss.clear();
    }

    cntmr = 0;
    cntmt = 0;
    cnt_common = 0;
    gcntmr = 0;
    gcntmt = 0;
    gcnt_common = 0;
    for (IntType i = 0; i < nl; ++i) {
        bool mrInLabels = ElementInVec(regopt->m_LabelIDs, p_mr[i]);
        bool mtInLabels = ElementInVec(regopt->m_LabelIDs, p_mt[i]);
        if (mrInLabels) cntmr++;
        if (mtInLabels) cntmt++;
        if (mrInLabels && mtInLabels) {
            cnt_common += 1;
        }
    }
    MPI_Reduce((const void*)&cntmr, (void*)&gcntmr, 1, MPI_INT, MPI_SUM, 0, PETSC_COMM_WORLD);
    MPI_Reduce((const void*)&cntmt, (void*)&gcntmt, 1, MPI_INT, MPI_SUM, 0, PETSC_COMM_WORLD);
    MPI_Reduce((const void*)&cnt_common, (void*)&gcnt_common, 1, MPI_INT, MPI_SUM, 0, PETSC_COMM_WORLD);

  if (nlbl > 1) {
    dice_score = static_cast<double>(2*gcnt_common_union)/static_cast<double>(gcntmr_union+gcntmt_union);
    MPI_Barrier(MPI_COMM_WORLD);
    if (root) {
      dice_score_file << "individual," << dice_score << "\n";
    }
    ss << "Individual Label Dice " << dice_str << ": " << dice_score;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str( std::string() ); ss.clear();
    dice_score = static_cast<double>(2*gcnt_common)/static_cast<double>(gcntmr+gcntmt);
    MPI_Barrier(MPI_COMM_WORLD);
    if (root) {
      dice_score_file << "union," << dice_score << "\n";
    }
    ss << "Label Union Dice " << dice_str << ": " << dice_score;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str( std::string() ); ss.clear();
  }

  if (root) {
    dice_score_file.close();
  }
  regopt->Exit(__func__);

  PetscFunctionReturn(ierr);

}

/********************************************************************
 * @brief solve forward problem (for label images)
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode TransportLabelMap(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::vector <std::string> filename;
    reg::VecField* v = NULL;
    Vec m0 = NULL, m1 = NULL, labelmap = NULL, labelref = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::CLAIREInterface* registration = NULL;
    reg::Preprocessing* preproc = NULL;
    IntType nl, ng, nc;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    regopt->m_RegFlags.applyrescaling = false;
    ierr = ReadData(regopt, readwrite, labelmap); CHKERRQ(ierr);
    ierr = reg::Assert(labelmap != NULL, "set input label map"); CHKERRQ(ierr);
    ierr = ReadData(regopt, readwrite, v); CHKERRQ(ierr);
    ierr = reg::Assert(v != NULL, "set input velocity field"); CHKERRQ(ierr);

    // treat individual labels as components
    regopt->m_Domain.nc = 1;
    int nlbl = regopt->m_LabelIDs.size();
    // make sure we apply smoothing before we solve the forward problem
    regopt->m_RegFlags.applysmoothing = true;
    regopt->m_RegFlags.runinversion = false;

    // allocate class for registration interface
    try {registration = new reg::CLAIREInterface(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }
    try {preproc = new reg::Preprocessing(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }


    // if user did not assigne specific labels, determine lables automatically
    if (nlbl == 0) {
        ierr = preproc->GetLabels( labelmap ); CHKERRQ(ierr);
        // update number of labels
        nlbl = regopt->m_LabelIDs.size();
    }

    // get number of grid points and components
    nl = regopt->m_Domain.nl;
    ng = regopt->m_Domain.ng;
    nc = regopt->m_Domain.nc;

    if (regopt->m_RegToolFlags.computedice) {
        std::string tmp = regopt->m_FileNames.isc;
        regopt->m_FileNames.isc = regopt->m_FileNames.iref;
        regopt->m_Domain.nc = 1;
        ierr = ReadData(regopt, readwrite, labelref); CHKERRQ(ierr);
        regopt->m_Domain.nc = nc;
        regopt->m_FileNames.isc = tmp;

        ScalarType *p_mr = nullptr, *p_mt = nullptr;

        ierr = VecGetArray(labelref, &p_mr); CHKERRQ(ierr);
        ierr = VecGetArray(labelmap, &p_mt); CHKERRQ(ierr);

        ierr = ComputeDice(p_mr, p_mt, regopt, nlbl, "pre"); CHKERRQ(ierr);

        ierr = VecRestoreArray(labelref, &p_mr); CHKERRQ(ierr);
        ierr = VecRestoreArray(labelmap, &p_mt); CHKERRQ(ierr);
    }

    Vec mmax = nullptr;
    Vec msum = nullptr;
    Vec labelm = nullptr;

    // allocate images for individual labels
    ierr = reg::VecCreate(m0, nl*nc, ng*nc); CHKERRQ(ierr);
    ierr = reg::VecCreate(m1, nl*nc, ng*nc); CHKERRQ(ierr);
    ierr = reg::VecCreate(mmax, nl*nc, ng*nc); CHKERRQ(ierr);
    ierr = reg::VecCreate(msum, nl*nc, ng*nc); CHKERRQ(ierr);
    ierr = VecDuplicate(labelmap, &labelm); CHKERRQ(ierr);

    ierr = VecCopy(labelmap, labelm); CHKERRQ(ierr);
    ierr = VecSet(labelmap, 0); CHKERRQ(ierr);

    {
        ScalarType *p1, *p2, *p3;

        ierr = VecGetArray(msum, &p1); CHKERRQ(ierr);
        ierr = VecGetArray(mmax, &p2); CHKERRQ(ierr);
        ierr = VecGetArray(labelmap, &p3); CHKERRQ(ierr);

        for (IntType i = 0; i < nl; ++i) {
            p1[i] = 1.;
            p2[i] = 0.;
            p3[i] = 0.;
        }

        ierr = VecRestoreArray(msum, &p1); CHKERRQ(ierr);
        ierr = VecRestoreArray(mmax, &p2); CHKERRQ(ierr);
        ierr = VecRestoreArray(labelmap, &p3); CHKERRQ(ierr);
    }

    // solve forward problem
    ierr = reg::DbgMsg("computing solution of transport problem"); CHKERRQ(ierr);
    ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);

    for (int l = 0; l < nlbl; ++l) {

        // map label image / hard segmentation to multi component image
        ierr = reg::DbgMsg("extracting individual label maps"); CHKERRQ(ierr);
        //ierr = preproc->Labels2MultiCompImage(m0, labelmap); CHKERRQ(ierr);
        ierr = preproc->Labels2MultiCompImage(m0, labelm, l); CHKERRQ(ierr);
        //ierr = readwrite->WriteT(m0, regopt->m_FileNames.xsc, nc); CHKERRQ(ierr);


        // map from template space to reference space (i.e., compute inverse deformation)
        if (regopt->m_RegToolFlags.reference2template) {
            ierr = v->Scale(-1.0); CHKERRQ(ierr);
        }

        ierr = registration->SetInitialGuess(v); CHKERRQ(ierr);
        ierr = registration->SolveForwardProblem(m1, m0); CHKERRQ(ierr);

        ierr = VecAXPY(msum, -1., m1); CHKERRQ(ierr);

        // map transported "probability maps" (smooth classes)
        // to a hard segmentation
        ierr = reg::DbgMsg("generating hard segmentation"); CHKERRQ(ierr);
        ierr = preproc->MultiCompImage2Labels(labelmap, mmax, m1, l); CHKERRQ(ierr);
    }

    ierr = reg::DbgMsg("generating hard segmentation"); CHKERRQ(ierr);
    ierr = preproc->MultiCompImage2Labels(labelmap, mmax, msum, -1); CHKERRQ(ierr);

    // write probability maps
    /*if (regopt->m_RegToolFlags.saveprob) {
        ierr = preproc->EnsurePatitionOfUnity(m1);
        ierr = readwrite->Write(m1, regopt->m_FileNames.xsc, nc); CHKERRQ(ierr);
    }
    // map transported "probability maps" (smooth classes)
    // to a hard segmentation*/
    //ierr = reg::DbgMsg("generating hard segmentation"); CHKERRQ(ierr);
    //ierr = preproc->MultiCompImage2Labels(labelmap, m1); CHKERRQ(ierr);

    if (regopt->m_RegToolFlags.computedice) {
        ScalarType *p_mr = nullptr, *p_mt = nullptr;
        std::stringstream ss;

        ierr = VecGetArray(labelref, &p_mr); CHKERRQ(ierr);
        ierr = VecGetArray(labelmap, &p_mt); CHKERRQ(ierr);

        ierr = ComputeDice(p_mr, p_mt, regopt, nlbl, "post"); CHKERRQ(ierr);

        ierr = VecRestoreArray(labelref, &p_mr); CHKERRQ(ierr);
        ierr = VecRestoreArray(labelmap, &p_mt); CHKERRQ(ierr);
    }

    if (!regopt->m_FileNames.xsc.empty()) {
      // write transported scalar field to file
      ierr = reg::DbgMsg("writing transported label to " + regopt->m_FileNames.xsc); CHKERRQ(ierr);
      ierr = readwrite->WriteT(labelmap, regopt->m_FileNames.xsc); CHKERRQ(ierr);
    }

    // clean up
    if (v != NULL) {delete v; v = NULL;}
    if (labelmap != NULL) {VecDestroy(&labelmap); labelmap = NULL;}
    if (labelref != NULL) {VecDestroy(&labelref); labelref = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (m0 != NULL) {ierr = VecDestroy(&m0); CHKERRQ(ierr); m0 = NULL;}
    if (m1 != NULL) {ierr = VecDestroy(&m1); CHKERRQ(ierr); m1 = NULL;}
    if (mmax != NULL) {ierr = VecDestroy(&mmax); CHKERRQ(ierr); mmax = NULL;}
    if (msum != NULL) {ierr = VecDestroy(&msum); CHKERRQ(ierr); msum = NULL;}
    if (labelm != NULL) {ierr = VecDestroy(&labelm); CHKERRQ(ierr); labelm = NULL;}
    if (registration != NULL) {delete registration; registration = NULL;}
    if (preproc != NULL) {delete preproc; preproc = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief solve forward problem (for label images/continuity equation)
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ComputeRavenMap(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::vector <std::string> filename;
    reg::VecField* v = NULL;
    Vec m0 = NULL, m1 = NULL, labelmap = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::CLAIREInterface* registration = NULL;
    reg::Preprocessing* preproc = NULL;
    IntType nl, ng, nc;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    ierr = regopt->m_RegFlags.applyrescaling = false;
    ierr = ReadData(regopt, readwrite, labelmap); CHKERRQ(ierr);
    ierr = reg::Assert(labelmap != NULL, "set input label map"); CHKERRQ(ierr);
    ierr = ReadData(regopt, readwrite, v); CHKERRQ(ierr);
    ierr = reg::Assert(v != NULL, "set input velocity field"); CHKERRQ(ierr);

    // treat individual labels as components
    regopt->m_Domain.nc = regopt->m_LabelIDs.size();
    ierr = reg::Assert(regopt->m_Domain.nc > 0, "number of labels is zero"); CHKERRQ(ierr);

    // make sure we apply smoothing before we solve the forward problem
    regopt->m_RegFlags.applysmoothing = true;

    // allocate class for registration interface
    try {registration = new reg::CLAIREInterface(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }
    try {preproc = new reg::Preprocessing(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // get number of grid points and components
    nl = regopt->m_Domain.nl;
    ng = regopt->m_Domain.ng;
    nc = regopt->m_Domain.nc;

    // allocate images for individual labels
    ierr = reg::VecCreate(m0, nl*nc, ng*nc); CHKERRQ(ierr);
    ierr = reg::VecCreate(m1, nl*nc, ng*nc); CHKERRQ(ierr);

    // map label image / hard segmentation to multi component image
    ierr = reg::DbgMsg("extracting individual label maps"); CHKERRQ(ierr);
    ierr = preproc->Labels2MultiCompImage(m0, labelmap); CHKERRQ(ierr);
//    ierr = readwrite->WriteT(m0, regopt->m_FileNames.xsc, nc); CHKERRQ(ierr);

    // solve forward problem
    ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);

    // map from template space to reference space (i.e., compute inverse
    // deformation)
    if (regopt->m_RegToolFlags.reference2template) {
        ierr = reg::DbgMsg("applying inverse deformation map"); CHKERRQ(ierr);
        ierr = v->Scale(-1.0); CHKERRQ(ierr);
    }

    // set pde type to continuity equation
    regopt->m_PDESolver.pdetype = reg::CONTINUITYEQ;

    ierr = reg::DbgMsg("computing solution of transport problem"); CHKERRQ(ierr);
    ierr = registration->SetInitialGuess(v); CHKERRQ(ierr);
    ierr = registration->SolveForwardProblem(m1, m0); CHKERRQ(ierr);

    // write transported scalar field (ravens map) to file
//    ierr = readwrite->WriteT(m1, regopt->m_FileNames.xsc, nc); CHKERRQ(ierr);
    ierr = readwrite->Write(m1, regopt->m_FileNames.xsc, nc); CHKERRQ(ierr);

    // clean up
    if (v != NULL) {delete v; v = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (m0 != NULL) {ierr = VecDestroy(&m0); CHKERRQ(ierr); m0 = NULL;}
    if (m1 != NULL) {ierr = VecDestroy(&m1); CHKERRQ(ierr); m1 = NULL;}
    if (registration != NULL) {delete registration; registration = NULL;}
    if (preproc != NULL) {delete preproc; preproc = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}






/********************************************************************
 * @brief resample scalar field
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode Resample(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::string filename;
    std::stringstream ss;
    IntType nl, ng, nx[3], nxl[3];
    ScalarType scale, value, hd[2];
    bool pro, res;
    int rscaleflag;
    Vec m = NULL, ml = NULL;
    reg::VecField *v = NULL, *vl = NULL;
    reg::Preprocessing* preproc = NULL;
    reg::ReadWriteReg* readwrite = NULL;

    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // read input data
    ierr = ReadData(regopt, readwrite, m); CHKERRQ(ierr);
    ierr = ReadData(regopt, readwrite, v); CHKERRQ(ierr);

    if      (v != NULL) rscaleflag = 0;
    else if (m != NULL) rscaleflag = 1;
    else                rscaleflag = 2;

    if (rscaleflag == 2) {
        ierr = reg::ThrowError("set input data"); CHKERRQ(ierr);
    } else {
        // compute grid size
        scale = regopt->m_ResamplingPara.gridscale;
        for (int i = 0; i < 3; ++i) {
            nx[i]  = regopt->m_Domain.nx[i];
            nxl[i] = regopt->m_ResamplingPara.nx[i];
        }

        pro = false; res = false;
        if (scale != 1.0) {
            if (scale == -1.0) {
                for (int i = 0; i < 3; ++i) {
                    if      (nxl[i] > nx[i]) pro = true;
                    else if (nxl[i] <= nx[i]) res = true;
                }
            } else {
                for (int i = 0; i < 3; ++i) {
                    value  = scale*static_cast<ScalarType>(nx[i]);
                    nxl[i] = static_cast<IntType>(ceil(value));
                }
                if      (scale > 1) pro = true;
                else if (scale < 1) res = true;
            }
        }
        ierr = regopt->GetSizes(nxl, nl, ng); CHKERRQ(ierr);

        hd[0] = (2.0*PETSC_PI/nx[0])*(2.0*PETSC_PI/nx[1])*(2.0*PETSC_PI/nx[2]);
        hd[1] = (2.0*PETSC_PI/nxl[0])*(2.0*PETSC_PI/nxl[1])*(2.0*PETSC_PI/nxl[2]);

        if (pro || res) {
            // allocate object to perform restriction/prolongation
            try {preproc = new reg::Preprocessing(regopt);}
            catch (std::bad_alloc&) {
                ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
            }
            preproc->ResetGridChangeOps(true);

            ss << "resampling: ("<< nx[0] << "," << nx[1] << "," << nx[2] << ")"
               << " -> (" << nxl[0] << "," << nxl[1] << "," << nxl[2] << ")";
            ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
            ss.str(std::string()); ss.clear();

            if (m != NULL) {
                ierr = reg::VecCreate(ml, nl, ng); CHKERRQ(ierr);

                // restrict of prolong the vector field
                if (pro) {
                    ierr = preproc->Prolong(&ml, m, nxl, nx); CHKERRQ(ierr);
                } else {
                    ierr = preproc->Restrict(&ml, m, nxl, nx); CHKERRQ(ierr);
                }

                // reset io
                if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
                for (int i = 0; i < 3; ++i) {
                    regopt->m_Domain.nx[i] = nxl[i];
                }
                ierr = regopt->DoSetup(false); CHKERRQ(ierr);

                try {readwrite = new reg::ReadWriteReg(regopt);}
                catch (std::bad_alloc&) {
                    ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
                }

                ierr = VecShift(ml, regopt->m_ResamplingPara.shift); CHKERRQ(ierr);
                ierr = VecScale(ml, regopt->m_ResamplingPara.scale); CHKERRQ(ierr);
                
                if (regopt->m_ResamplingPara.fit) {
                  ScalarType xmin, xmax;
                  ScalarType xminold, xmaxold;
                  ierr = VecMin(m, NULL, &xminold); CHKERRQ(ierr);
                  ierr = VecMin(ml, NULL, &xmin); CHKERRQ(ierr);
                  ierr = VecMax(m, NULL, &xmaxold); CHKERRQ(ierr);
                  ierr = VecMax(ml, NULL, &xmax); CHKERRQ(ierr);
                  ierr = VecScale(ml, (xmaxold-xminold)/(xmax-xmin)); CHKERRQ(ierr);
                  ierr = VecMin(ml, NULL, &xmin); CHKERRQ(ierr);
                  ierr = VecShift(ml, xminold-xmin); CHKERRQ(ierr);
                }

                if (regopt->m_ResamplingPara.clip) {
                  ScalarType *p_x;
                  ierr = VecGetArray(ml, &p_x); CHKERRQ(ierr);
                  for (IntType i = 0; i < nl; ++i) {
                    if (p_x[i] < 0.0) p_x[i] = 0.0;
                  }
                  ierr = VecRestoreArray(ml, &p_x); CHKERRQ(ierr);
                }

                if (regopt->m_ResamplingPara.normalize) {
                  ScalarType xmin, xmax;
                  ierr = VecMin(ml, NULL, &xmin); CHKERRQ(ierr);
                  ierr = VecMax(ml, NULL, &xmax); CHKERRQ(ierr);
                  ierr = VecShift(ml, -xmin); CHKERRQ(ierr);
                  ierr = VecScale(ml, 1.0/(xmax-xmin)); CHKERRQ(ierr);
                }

                // write resampled scalar field to file
                filename = regopt->m_FileNames.xsc;
                ierr = readwrite->Write(ml, filename); CHKERRQ(ierr);

                ierr = VecTDot(m, m, &value); CHKERRQ(ierr);
                ss << "norm (" << nx[0] << " " << nx[1] << " " << nx[2] << "): " << value*hd[0];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();

                ierr = VecTDot(ml, ml, &value); CHKERRQ(ierr);
                ss << "norm (" << nxl[0] << " " << nxl[1] << " " << nxl[2] << "): " << value*hd[1];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();
            }

            if (v != NULL) {
                try {vl = new reg::VecField(regopt, nl, ng);}
                catch (std::bad_alloc&) {
                    ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
                }

                // restrict of prolong the vector field
                if (pro) {
                    ierr = preproc->Prolong(vl, v, nxl, nx); CHKERRQ(ierr);
                } else {
                    ierr = preproc->Restrict(vl, v, nxl, nx); CHKERRQ(ierr);
                }

                // reset io
                if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
                for (int i = 0; i < 3; ++i) {
                    regopt->m_Domain.nx[i] = nxl[i];
                }
                ierr = regopt->DoSetup(false); CHKERRQ(ierr);
                try {readwrite = new reg::ReadWriteReg(regopt);}
                catch (std::bad_alloc&) {
                    ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
                }
                ierr = readwrite->Write(vl->m_X1, regopt->m_FileNames.xv1); CHKERRQ(ierr);
                ierr = readwrite->Write(vl->m_X2, regopt->m_FileNames.xv2); CHKERRQ(ierr);
                ierr = readwrite->Write(vl->m_X3, regopt->m_FileNames.xv3); CHKERRQ(ierr);

                ierr = VecTDot(v->m_X1, v->m_X1, &value); CHKERRQ(ierr);
                ss << std::scientific << "norm x1 (" << nx[0] << " " << nx[1] << " " << nx[2] << "): " << value*hd[0];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();

                ierr = VecTDot(vl->m_X1, vl->m_X1, &value); CHKERRQ(ierr);
                ss << std::scientific << "norm x1 (" << nxl[0] << " " << nxl[1] << " " << nxl[2] << "): " << value*hd[1];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();


                ierr = VecTDot(v->m_X2, v->m_X2, &value); CHKERRQ(ierr);
                ss << std::scientific << "norm x2 (" << nx[0] << " " << nx[1] << " " << nx[2] << "): " << value*hd[0];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();

                ierr = VecTDot(vl->m_X2, vl->m_X2, &value); CHKERRQ(ierr);
                ss << std::scientific << "norm x2 (" << nxl[0] << " " << nxl[1] << " " << nxl[2] << "): " << value*hd[1];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();


                ierr = VecTDot(v->m_X3, v->m_X3, &value); CHKERRQ(ierr);
                ss << std::scientific << "norm x3 (" << nx[0] << " " << nx[1] << " " << nx[2] << "): " << value*hd[0];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();

                ierr = VecTDot(vl->m_X3, vl->m_X3, &value); CHKERRQ(ierr);
                ss << std::scientific << "norm x3 (" << nxl[0] << " " << nxl[1] << " " << nxl[2] << "): " << value*hd[1];
                ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
                ss.str(std::string()); ss.clear();

            }
        }
    }

    if (m != NULL) {ierr = VecDestroy(&m); CHKERRQ(ierr);}
    if (ml != NULL) {ierr = VecDestroy(&ml); CHKERRQ(ierr);}
    if (v != NULL) {delete v; v = NULL; }
    if (vl != NULL) {delete vl; vl = NULL;}
    if (preproc != NULL) {delete preproc; preproc = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute values of scalar field
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode AnalyzeScalarField(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::string filename;
    std::stringstream ss;
    ScalarType value;
    Vec m = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    ierr = ReadData(regopt, readwrite, m); CHKERRQ(ierr);

    // compute min
    ierr = VecMin(m, NULL, &value); CHKERRQ(ierr);
    ss  << std::scientific << std::setw(14)
        << std::left << "min value" << value;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // compute max
    ierr = VecMax(m, NULL, &value); CHKERRQ(ierr);
    ss  << std::scientific << std::setw(14)
        << std::left << "max value" << value;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // compute mean
    ierr = VecSum(m, &value); CHKERRQ(ierr);
    ss  << std::scientific << std::setw(14) << std::left << "mean value"
        << value / static_cast<ScalarType>(regopt->m_Domain.ng);
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // compute 2-norm mean
    ierr = VecNorm(m, NORM_2, &value); CHKERRQ(ierr);
    ss  << std::scientific << std::setw(14)
        << std::left << "norm" << value;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();
    
    // compute spectral histogram
    reg::ScaField* field = nullptr;
    reg::ScaField* work = nullptr;
    ierr = reg::AllocateOnce(field, regopt, m);
    ierr = reg::AllocateOnce(work, regopt);
    
    //field->DebugInfo("", __LINE__, __FILE__);
    
    const ScalarType *pV;
    ComplexType *pX = regopt->m_FFT.fft->m_WorkSpace;
    ScalarType *pW = nullptr;
    
    ierr = field->GetArrayRead(pV); CHKERRQ(ierr);
    ierr = regopt->m_FFT.fft->FFT_R2C(pV, pX); CHKERRQ(ierr);
    ierr = field->RestoreArray(); CHKERRQ(ierr);
    
    IntType nyq;
    nyq = (regopt->m_Domain.nx[0] / 2) + 1;
    nyq = std::max(nyq, (regopt->m_Domain.nx[1] / 2) + 1);
    nyq = std::max(nyq, (regopt->m_Domain.nx[2] / 2) + 1);
    
    printf("\nSpectrum\nw,wrel,histx,histy,histz,hist\n");
    
    ierr = work->GetArrayWrite(pW); CHKERRQ(ierr);
    for (int w = 0; w < nyq; ++w) {
      IntType wlow[3]; ScalarType hist;
      
      printf("%i,%e", w, ScalarType(w)/ScalarType(nyq));
      
      wlow[0] = w; wlow[1] = nyq+1; wlow[2] = nyq+1;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);
      
      wlow[0] = nyq+1; wlow[1] = w; wlow[2] = nyq+1;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);
      
      wlow[0] = nyq+1; wlow[1] = nyq+1; wlow[2] = w;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);
      
      wlow[0] = w; wlow[1] = w; wlow[2] = w;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e\n", hist);
    }
    ierr = work->RestoreArray(); CHKERRQ(ierr);
    
#if 1 // derivative spectrum
    reg::DifferentiationSM *m_sm = nullptr;
    reg::DifferentiationFD *m_fd = nullptr;
    reg::VecField *v = nullptr;
    const ScalarType *pV1, *pV2, *pV3;

    ierr = reg::AllocateOnce(v, regopt); CHKERRQ(ierr);    
    ierr = reg::AllocateOnce(m_sm, regopt); CHKERRQ(ierr);
    ierr = reg::AllocateOnce(m_fd, regopt); CHKERRQ(ierr);
    
    ierr = field->GetArrayRead(pV); CHKERRQ(ierr);
    ierr = m_sm->Gradient(v, pV);
    ierr = field->RestoreArray(); CHKERRQ(ierr);
    
    ierr = v->GetArraysRead(pV1, pV2, pV3); CHKERRQ(ierr);
    
    printf("\nSpectrum grad SM\nw,wrel,histx,histy,histz\n");
    ierr = work->GetArrayWrite(pW); CHKERRQ(ierr);
    for (int w = 0; w < nyq; ++w) {
      IntType wlow[3]; ScalarType hist;
      
      printf("%i,%e", w, ScalarType(w)/ScalarType(nyq));
      
      ierr = regopt->m_FFT.fft->FFT_R2C(pV1, pX); CHKERRQ(ierr);
      wlow[0] = w; wlow[1] = nyq+1; wlow[2] = nyq+1;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);
      
      ierr = regopt->m_FFT.fft->FFT_R2C(pV2, pX); CHKERRQ(ierr);
      wlow[0] = nyq+1; wlow[1] = w; wlow[2] = nyq+1;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);
      
      ierr = regopt->m_FFT.fft->FFT_R2C(pV3, pX); CHKERRQ(ierr);
      wlow[0] = nyq+1; wlow[1] = nyq+1; wlow[2] = w;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e\n", hist);
      
      //wlow[0] = w; wlow[1] = w; wlow[2] = w;
      //regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      //printf(",%e\n", hist);
    }
    ierr = work->RestoreArray(); CHKERRQ(ierr);
    ierr = v->RestoreArrays(); CHKERRQ(ierr);
    
    ierr = field->GetArrayRead(pV); CHKERRQ(ierr);
    ierr = m_fd->Gradient(v, pV);
    ierr = field->RestoreArray(); CHKERRQ(ierr);
    
    ierr = v->GetArraysRead(pV1, pV2, pV3); CHKERRQ(ierr);
    
    printf("\nSpectrum grad FD\nw,wrel,histx,histy,histz\n");
    ierr = work->GetArrayWrite(pW); CHKERRQ(ierr);
    for (int w = 0; w < nyq; ++w) {
      IntType wlow[3]; ScalarType hist;
      
      printf("%i,%e", w, ScalarType(w)/ScalarType(nyq));
      
      ierr = regopt->m_FFT.fft->FFT_R2C(pV1, pX); CHKERRQ(ierr);
      wlow[0] = w; wlow[1] = nyq+1; wlow[2] = nyq+1;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);
      
      ierr = regopt->m_FFT.fft->FFT_R2C(pV2, pX); CHKERRQ(ierr);
      wlow[0] = nyq+1; wlow[1] = w; wlow[2] = nyq+1;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e", hist);

      ierr = regopt->m_FFT.fft->FFT_R2C(pV3, pX); CHKERRQ(ierr);
      wlow[0] = nyq+1; wlow[1] = nyq+1; wlow[2] = w;
      regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      printf(",%e\n", hist);
      
      //wlow[0] = w; wlow[1] = w; wlow[2] = w;
      //regopt->m_FFT.fft->Spectrum(hist, pX, wlow, wlow, pW);
      //printf(",%e\n", hist);
    }
    ierr = v->RestoreArrays(); CHKERRQ(ierr);
    ierr = work->RestoreArray(); CHKERRQ(ierr);
    
    ierr = reg::Free(v);
    ierr = reg::Free(m_sm);
    ierr = reg::Free(m_fd);
#endif
    
    ierr = reg::Free(field);

    if (m != NULL) {ierr = VecDestroy(&m); CHKERRQ(ierr); m = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}






/********************************************************************
 * @brief compute error
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ComputeError(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::stringstream ss;
    Vec mR = NULL, mT = NULL;
    ScalarType value, minval, maxval, ell2norm, ell8norm;
    reg::ReadWriteReg* readwrite = NULL;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // read reference image
    ierr = readwrite->ReadR(&mR, regopt->m_FileNames.mr); CHKERRQ(ierr);
    ierr = reg::Assert(mR != NULL, "null pointer"); CHKERRQ(ierr);
    if (!regopt->m_SetupDone) {
        ierr = regopt->DoSetup(); CHKERRQ(ierr);
    }

    // read template image
    ierr = readwrite->ReadT(&mT, regopt->m_FileNames.mt); CHKERRQ(ierr);
    ierr = reg::Assert(mT != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = VecNorm(mR, NORM_2, &ell2norm); CHKERRQ(ierr);
    ell2norm = ell2norm <= 0.0 ? 1.0 : ell2norm;

    ierr = VecNorm(mR, NORM_INFINITY, &ell8norm); CHKERRQ(ierr);
    ell8norm = ell8norm <= 0.0 ? 1.0 : ell8norm;

    ierr = VecMin(mR, NULL, &minval); CHKERRQ(ierr);
    ierr = VecMax(mR, NULL, &maxval); CHKERRQ(ierr);
    ss << std::scientific << "mr (min, max) = (" << minval << "," << maxval << ")";
    ierr = reg::DbgMsg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    ierr = VecMin(mT, NULL, &minval); CHKERRQ(ierr);
    ierr = VecMax(mT, NULL, &maxval); CHKERRQ(ierr);
    ss << std::scientific << "mt (min, max) = (" << minval << "," << maxval << ")";
    ierr = reg::DbgMsg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    ierr = VecAXPY(mR, -1.0, mT); CHKERRQ(ierr);
    ierr = VecNorm(mR, NORM_2, &value); CHKERRQ(ierr);
    ss << std::scientific << "ell2-norm " << value/ell2norm << " (" << value << ")";
    ierr = reg::DbgMsg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    ierr = VecNorm(mR, NORM_INFINITY, &value); CHKERRQ(ierr);
    ss << std::scientific << "ell8-norm " << value/ell8norm << " (" << value << ")";
    ierr = reg::DbgMsg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr); mR = NULL;}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr); mT = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}





/********************************************************************
 * @brief compute residual
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ComputeResidual(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    IntType nl;
    std::stringstream ss;
    int rank;
    Vec mR = NULL, mT = NULL;
    ScalarType *p_mr = NULL, *p_mt = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // read reference image
    ierr = readwrite->ReadR(&mR, regopt->m_FileNames.mr); CHKERRQ(ierr);
    ierr = reg::Assert(mR != NULL, "null pointer"); CHKERRQ(ierr);

    if (!regopt->m_SetupDone) {
        ierr = regopt->DoSetup(); CHKERRQ(ierr);
    }
    nl = regopt->m_Domain.nl;

    // read template image
    ierr = readwrite->ReadT(&mT, regopt->m_FileNames.mt); CHKERRQ(ierr);
    ierr = reg::Assert(mT != NULL, "null pointer"); CHKERRQ(ierr);

    // both images in [0,1] (previously Rescale, which only scaled an image whose minimum is not 0)
    ierr = reg::RescaleToRange(mR, 0, 1); CHKERRQ(ierr);
    ierr = reg::RescaleToRange(mT, 0, 1); CHKERRQ(ierr);

    ierr = VecGetArray(mR, &p_mr); CHKERRQ(ierr);
    ierr = VecGetArray(mT, &p_mt); CHKERRQ(ierr);
#pragma omp parallel
{
#pragma omp for
    for (IntType i = 0; i < nl; ++i) {  // for all grid points
        p_mt[i] = 1.0 - PetscAbs(p_mt[i] - p_mr[i]);
    }
}  // pragma omp
    ierr = VecRestoreArray(mR, &p_mr); CHKERRQ(ierr);
    ierr = VecRestoreArray(mT, &p_mt); CHKERRQ(ierr);

    // write resampled scalar field to file
    ierr = readwrite->Write(mT, regopt->m_FileNames.xsc); CHKERRQ(ierr);

    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRQ(ierr); mT = NULL;}
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRQ(ierr); mR = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute synthetic velocity field
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ComputeSynVel(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    int problem = 3;
    reg::VecField* v = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    ScalarType *p_vx1 = NULL, *p_vx2 = NULL, *p_vx3 = NULL;
    ScalarType hx[3];
    std::string filename;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    ierr = regopt->DoSetup(); CHKERRQ(ierr);

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // allocate class for io
    try {v = new reg::VecField(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    for (int i = 0; i < 3; ++i) {
        hx[i] = regopt->m_Domain.hx[i];
    }

    // the loop below runs on the CPU: use the host arrays (VecField::GetArrays returns device
    // pointers in the GPU build); PETSc copies them to the GPU when needed
    ierr = VecGetArray(v->m_X1, &p_vx1); CHKERRQ(ierr);
    ierr = VecGetArray(v->m_X2, &p_vx2); CHKERRQ(ierr);
    ierr = VecGetArray(v->m_X3, &p_vx3); CHKERRQ(ierr);
#pragma omp parallel
{
    ScalarType x1, x2, x3;
    IntType i1, i2, i3, i;
#pragma omp for
    for (i1 = 0; i1 < regopt->m_Domain.isize[0]; ++i1) {  // x1
        for (i2 = 0; i2 < regopt->m_Domain.isize[1]; ++i2) {  // x2
            for (i3 = 0; i3 < regopt->m_Domain.isize[2]; ++i3) {  // x3
                // compute coordinates (nodal grid)
                x1 = hx[0]*static_cast<ScalarType>(i1 + regopt->m_Domain.istart[0]);
                x2 = hx[1]*static_cast<ScalarType>(i2 + regopt->m_Domain.istart[1]);
                x3 = hx[2]*static_cast<ScalarType>(i3 + regopt->m_Domain.istart[2]);

                // compute linear / flat index
                i = reg::GetLinearIndex(i1, i2, i3, regopt->m_Domain.isize);
                // compute the velocity field
                if (problem == 0) {
                    ScalarType v0 = 0.5;
                    p_vx1[i] = v0*sin(x3)*cos(x2)*sin(x2);
                    p_vx2[i] = v0*sin(x1)*cos(x3)*sin(x3);
                    p_vx3[i] = v0*sin(x2)*cos(x1)*sin(x1);
                } else if (problem == 1) {
                    p_vx1[i] = sin(2.0*x1)*cos(2.0*x2)*sin(2.0*x3);
                    p_vx2[i] = sin(2.0*x1)*cos(2.0*x2)*sin(2.0*x3);
                    p_vx3[i] = sin(2.0*x1)*cos(2.0*x2)*sin(2.0*x3);
                } else if (problem == 2) {
                    p_vx1[i] = cos(x1)*sin(x2);
                    p_vx2[i] = cos(x2)*sin(x1);
                    p_vx3[i] = cos(x1)*sin(x3);
                } else if (problem == 3) {
                    p_vx1[i] = cos(x2)*cos(x3);
                    p_vx2[i] = sin(x3)*sin(x1);
                    p_vx3[i] = cos(x1)*cos(x2);
                } else if (problem == 4) {
                    ScalarType v0 = 0.5;
                    p_vx1[i] = v0;
                    p_vx2[i] = v0;
                    p_vx3[i] = v0;
                }
            }  // i1
        }  // i2
    }  // i3
}  // pragma omp parallel
    ierr = VecRestoreArray(v->m_X1, &p_vx1); CHKERRQ(ierr);
    ierr = VecRestoreArray(v->m_X2, &p_vx2); CHKERRQ(ierr);
    ierr = VecRestoreArray(v->m_X3, &p_vx3); CHKERRQ(ierr);

    // write computed vectorfield to file
    filename = "velocity-field" + regopt->m_FileNames.extension;
    ierr = readwrite->Write(v, filename); CHKERRQ(ierr);

    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (v != NULL) {delete v; v = NULL;}

    regopt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief convert the data
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ConvertData(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    Vec m = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    PetscFunctionBegin;

    regopt->Enter(__func__);

    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    // the values as they are read, without rescaling
    regopt->m_RegFlags.applyrescaling = false;

    // read the image (ReadT: its header is kept as that of the template image)
    ierr = ReadData(regopt, readwrite, m); CHKERRQ(ierr);
    ierr = reg::Assert(m != NULL, "null pointer"); CHKERRQ(ierr);

    // output file name: RegToolsOpt::CheckArguments. Written with the header of the input: its
    // data type, voxel size, orientation and intensity scaling. Previously WriteR, which uses the
    // header of a reference image, which is not read here: a new header (float32, without the
    // geometry of the input)
    ierr = readwrite->WriteT(m, regopt->m_FileNames.xsc); CHKERRQ(ierr);

    regopt->Exit(__func__);

    if (m != NULL) {ierr = VecDestroy(&m); CHKERRQ(ierr); m = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief apply smoothing to data
 * @param[in] regopt container for user defined options
 *******************************************************************/
PetscErrorCode ApplySmoothing(reg::RegToolsOpt* regopt) {
    PetscErrorCode ierr = 0;
    std::string path, filename, extension;
    std::vector <std::string> filenames;
    Vec m = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::Preprocessing* preproc = NULL;
    PetscFunctionBegin;

    regopt->Enter(__func__);


    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }

    ierr = ReadData(regopt, readwrite, m); CHKERRQ(ierr);
    ierr = reg::Assert(m != NULL, "set input scalar field"); CHKERRQ(ierr);
    if (!regopt->m_SetupDone) {ierr = regopt->DoSetup(); CHKERRQ(ierr);}

    ierr = reg::DbgMsg("applying smoothing"); CHKERRQ(ierr);

    // allocate preprocessing class
    try {preproc = new reg::Preprocessing(regopt);}
    catch (std::bad_alloc&) {
        ierr = reg::ThrowError("allocation failed"); CHKERRQ(ierr);
    }
    
    ScalarType value;
    std::stringstream ss;
    
    ierr = VecNorm(m, NORM_2, &value); CHKERRQ(ierr);
    ss  << std::scientific << std::setw(14)
        << std::left << "pre norm" << value;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // apply smoothing
    ierr = preproc->Smooth(m, m); CHKERRQ(ierr);
    
    ierr = VecNorm(m, NORM_2, &value); CHKERRQ(ierr);
    ss  << std::scientific << std::setw(14)
        << std::left << "post norm" << value;
    ierr = reg::Msg(ss.str()); CHKERRQ(ierr);
    ss.str(std::string()); ss.clear();

    // construct filename
    ierr = reg::GetFileName(path, filename, extension, regopt->m_FileNames.isc); CHKERRQ(ierr);

    // next to the input image, or in the output folder (--output)
    filename = regopt->OutputFileName(regopt->m_FileNames.isc, filename + "_smooth" + regopt->m_FileNames.extension);

    // write smooth image to file: in floating point, with the voxel size and orientation of the
    // input (Write). Previously WriteT, in the data type of the input: smoothed masks in uint8 were
    // cut back to 0 or 1 (and the result was stretched to the range of the input)
    ierr = readwrite->Write(m, filename); CHKERRQ(ierr);

    regopt->Exit(__func__);

    if (m != NULL) {ierr = VecDestroy(&m); CHKERRQ(ierr); m = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (preproc != NULL) {delete preproc; preproc = NULL;}

    PetscFunctionReturn(ierr);
}


