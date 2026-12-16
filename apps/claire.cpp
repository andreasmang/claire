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

#include <memory>
#include "RegOpt.hpp"
#include "CLAIREUtils.hpp"
#include "ReadWriteReg.hpp"
#include "CLAIREInterface.hpp"




/********************************************************************
 * @brief main function to run registration
 *******************************************************************/
int main(int argc, char **argv) {
    PetscErrorCode ierr = 0;
    int procid, nprocs;
    Vec mT = NULL, mR = NULL, vxi = NULL, mask = NULL;
    reg::VecField* v = NULL;
    reg::RegOpt* regopt = NULL;
    reg::ReadWriteReg* readwrite = NULL;
    reg::CLAIREInterface* registration = NULL;
    std::stringstream ss;

    // initialize petsc (user is not allowed to set petsc options)
    ierr = PetscInitialize(0, reinterpret_cast<char***>(NULL),
                              reinterpret_cast<char*>(NULL),
                              reinterpret_cast<char*>(NULL)); CHKERRMAIN(ierr);

#ifdef REG_HAS_CUDA
#if (PETSC_VERSION_MAJOR >= 3) && (PETSC_VERSION_MINOR >= 14) && (PETSC_VERSION_MINOR < 17)
    PetscCUDAInitialize(PETSC_COMM_WORLD, PETSC_DECIDE);
#elif (PETSC_VERSION_MAJOR >= 3) && (PETSC_VERSION_MINOR >= 17)
    PetscDeviceInitialize(PETSC_DEVICE_CUDA);
#endif
#endif
    // out of GPU memory: a message with advice and exit code 1 (reg::ExitOutOfGPUMemory)
    ierr = reg::SetErrorHandler(); CHKERRMAIN(ierr);

    PetscFunctionBegin;

    MPI_Comm_size(PETSC_COMM_WORLD, &nprocs);
    MPI_Comm_rank(PETSC_COMM_WORLD, &procid);

    // allocate class for controlling everything; stops after --help/--version/--print-config
    // (exit code 0) or for invalid options (error message, exit code 2)
    try {regopt = new reg::RegOpt(argc, argv);}
    catch (std::bad_alloc& err) {
        ierr = reg::ThrowError(err); CHKERRMAIN(ierr);
    } catch (const reg::OptionExit& e) {
        ierr = reg::Finalize(); CHKERRMAIN(ierr);
        return e.Code();
    } catch (const reg::OptionError& e) {
        reg::PrintOptionError(e);
        ierr = reg::Finalize(); CHKERRMAIN(ierr);
        return reg::kExitUsage;
    }

    if (regopt->m_Log.memoryusage) {
        ierr = PetscMemorySetGetMaximumUsage(); CHKERRMAIN(ierr);
    }

    // allocate class for io
    try {readwrite = new reg::ReadWriteReg(regopt);}
    catch (std::bad_alloc& err) {
        ierr = reg::ThrowError(err); CHKERRMAIN(ierr);
    }

    // allocate class for io
    try {registration = new reg::CLAIREInterface(regopt);}
    catch (std::bad_alloc& err) {
        ierr = reg::ThrowError(err); CHKERRMAIN(ierr);
    }

    // read reference and template image
    if (regopt->m_ReadWriteFlags.readfiles) {
        if (regopt->m_Verbosity > 1) {
            ierr = reg::DbgMsg1("reading reference image"); CHKERRMAIN(ierr);
        }
        ierr = readwrite->ReadR(&mR, regopt->m_FileNames.mr); CHKERRMAIN(ierr);

        ierr = reg::Assert(mR != NULL, "null pointer"); CHKERRMAIN(ierr);
        if (regopt->m_Verbosity > 1) {
            ierr = reg::DbgMsg1("reading template image"); CHKERRMAIN(ierr);
        }
        ierr = readwrite->ReadT(&mT, regopt->m_FileNames.mt); CHKERRMAIN(ierr);
        ierr = reg::Assert(mT != NULL, "null pointer"); CHKERRMAIN(ierr);

        // pass to registration
        ierr = registration->SetReferenceImage(mR); CHKERRMAIN(ierr);
        ierr = registration->SetTemplateImage(mT); CHKERRMAIN(ierr);
    } else {
        ierr = regopt->DoSetup(); CHKERRMAIN(ierr);
    }

    // read velocity field
    if (regopt->m_ReadWriteFlags.readvelocity) {
        try {v = new reg::VecField(regopt);}
        catch (std::bad_alloc&) {
            ierr = reg::ThrowError("allocation failed"); CHKERRMAIN(ierr);
        }

        if (regopt->m_Verbosity > 1) {
            ierr = reg::DbgMsg1("reading velocity field"); CHKERRMAIN(ierr);
        }
        ierr = readwrite->Read(&vxi, regopt->m_FileNames.iv1); CHKERRMAIN(ierr);
        ierr = reg::Assert(vxi != NULL, "null pointer"); CHKERRMAIN(ierr);
        ierr = VecCopy(vxi, v->m_X1); CHKERRMAIN(ierr);
        if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRMAIN(ierr); vxi = NULL;}
        if (regopt->m_Verbosity > 2) {
            ierr = reg::ShowValues(v->m_X1); CHKERRMAIN(ierr);
        }

        //std::cout << regopt->m_ReadWriteFlags.vx2 << std::endl;
        ierr = readwrite->Read(&vxi, regopt->m_FileNames.iv2); CHKERRMAIN(ierr);
        ierr = reg::Assert(vxi != NULL, "null pointer"); CHKERRMAIN(ierr);
        ierr = VecCopy(vxi, v->m_X2); CHKERRMAIN(ierr);
        if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRMAIN(ierr); vxi = NULL;}
        if (regopt->m_Verbosity > 2) {
            ierr = reg::ShowValues(v->m_X2); CHKERRMAIN(ierr);
        }

        //std::cout << regopt->m_ReadWriteFlags.vx3 << std::endl;
        ierr = readwrite->Read(&vxi, regopt->m_FileNames.iv3); CHKERRMAIN(ierr);
        ierr = reg::Assert(vxi != NULL, "null pointer"); CHKERRMAIN(ierr);
        ierr = VecCopy(vxi, v->m_X3); CHKERRMAIN(ierr);
        if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRMAIN(ierr); vxi = NULL;}
        if (regopt->m_Verbosity > 2) {
            ierr = reg::ShowValues(v->m_X3); CHKERRMAIN(ierr);
        }
        ierr = registration->SetInitialGuess(v); CHKERRMAIN(ierr);
    }

    if (!regopt->m_FileNames.mask.empty()) {
        if (regopt->m_Verbosity > 1) {
            ierr = reg::DbgMsg1("reading mask image"); CHKERRMAIN(ierr);
        }
        ierr = readwrite->Read(&mask, regopt->m_FileNames.mask); CHKERRMAIN(ierr);
        ierr = registration->SetMask(mask); CHKERRMAIN(ierr);
        ierr = reg::Assert(mask != NULL, "null pointer"); CHKERRMAIN(ierr);
    }

    ierr = registration->SetReadWrite(readwrite); CHKERRMAIN(ierr);

    ierr = registration->Run(); CHKERRMAIN(ierr);

    if (regopt->m_Log.memoryusage) {
        PetscLogDouble mem;
        ierr = PetscMemoryGetMaximumUsage(&mem); CHKERRMAIN(ierr);
        ss << "memory usage (estimate) " << std::scientific << mem/1E9 << " GB";
        ierr = reg::DbgMsg(ss.str()); CHKERRMAIN(ierr);
        ss.str(std::string()); ss.clear();
    }
    // exit code 3 if the solver did not converge
    const bool converged = regopt->m_SolverConverged;

    // clean up
    if (v != NULL) {delete v; v = NULL;}
    if (mT != NULL) {ierr = VecDestroy(&mT); CHKERRMAIN(ierr); mT = NULL;}
    if (mR != NULL) {ierr = VecDestroy(&mR); CHKERRMAIN(ierr); mR = NULL;}
    if (mask != NULL) {ierr = VecDestroy(&mask); CHKERRMAIN(ierr); mask = NULL;}
    if (vxi != NULL) {ierr = VecDestroy(&vxi); CHKERRMAIN(ierr); vxi = NULL;}
    if (regopt != NULL) {delete regopt; regopt = NULL;}
    if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
    if (registration != NULL) {delete registration; registration = NULL;}

    ierr = reg::Finalize(); CHKERRMAIN(ierr);

    return converged ? reg::kExitOk : reg::kExitNotConverged;
}




