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

#ifndef _REGOPT_CPP_
#define _REGOPT_CPP_

#include "RegOpt.hpp"
#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>
#include <iostream>
#include <sstream>
#include "cuda_helper.hpp"

#define _TO_STR(s) #s
#define TO_STR(s) _TO_STR(s)

// trim from start
// (lambdas instead of std::ptr_fun/std::not1, which are deprecated and removed in C++17;
// unsigned char avoids undefined behavior of std::isspace for negative char values)
static inline std::string &ltrim(std::string &s) {
    s.erase(s.begin(), std::find_if(s.begin(), s.end(),
            [](unsigned char c) { return !std::isspace(c); }));
    return s;
}

// trim from end
static inline std::string &rtrim(std::string &s) {
    s.erase(std::find_if(s.rbegin(), s.rend(),
            [](unsigned char c) { return !std::isspace(c); }).base(), s.end());
    return s;
}

// trim from both ends
static inline std::string &trim(std::string &s) {
    return ltrim(rtrim(s));
}


namespace reg {




/********************************************************************
 * @brief default constructor
 *******************************************************************/
RegOpt::RegOpt() {
    this->Initialize();
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
RegOpt::RegOpt(int argc, char** argv) {
    this->Initialize();
    // an error while applying the options (the PETSc error handler has printed it) stops the
    // program with exit code 1; previously, claire ran on with the settings it had (exit code 0)
    if (this->ParseArguments(argc, argv) != 0) throw OptionExit(kExitRuntimeError);
}

/********************************************************************
 * @brief constructor
 *******************************************************************/
RegOpt::RegOpt(const std::vector<std::string>& args) {
    this->Initialize();
    if (this->ParseArguments(args) != 0) throw OptionExit(kExitRuntimeError);
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
RegOpt::RegOpt(const RegOpt& opt) {
    this->Initialize();
    this->Copy(opt);
}




/********************************************************************
 * @brief copy entries of input options
 *******************************************************************/
void RegOpt::Copy(const RegOpt& opt) {
    this->m_SetupDone = false;
    //this->m_FFT.plan = NULL;
    this->m_StoreCheckPoints = opt.m_StoreCheckPoints;
    this->m_SolverConverged = opt.m_SolverConverged;

    this->m_FFT.osize[0] = opt.m_FFT.osize[0];
    this->m_FFT.osize[1] = opt.m_FFT.osize[1];
    this->m_FFT.osize[2] = opt.m_FFT.osize[2];

    this->m_FFT.ostart[0] = opt.m_FFT.ostart[0];
    this->m_FFT.ostart[1] = opt.m_FFT.ostart[1];
    this->m_FFT.ostart[2] = opt.m_FFT.ostart[2];

    this->m_Diff.diffPDE = opt.m_Diff.diffPDE;
    this->m_Diff.fastLeray = opt.m_Diff.fastLeray;

    this->m_Domain.nl = opt.m_Domain.nl;
    this->m_Domain.ng = opt.m_Domain.ng;
    this->m_Domain.isize[0] = opt.m_Domain.isize[0];
    this->m_Domain.isize[1] = opt.m_Domain.isize[1];
    this->m_Domain.isize[2] = opt.m_Domain.isize[2];
    this->m_Domain.istart[0] = opt.m_Domain.istart[0];
    this->m_Domain.istart[1] = opt.m_Domain.istart[1];
    this->m_Domain.istart[2] = opt.m_Domain.istart[2];

    this->m_Domain.nx[0] = opt.m_Domain.nx[0];
    this->m_Domain.nx[1] = opt.m_Domain.nx[0];
    this->m_Domain.nx[2] = opt.m_Domain.nx[0];

    this->m_Domain.nt = opt.m_Domain.nt;
    this->m_Domain.nc = opt.m_Domain.nc;

    this->m_Domain.timehorizon[0] = opt.m_Domain.timehorizon[0];
    this->m_Domain.timehorizon[1] = opt.m_Domain.timehorizon[1];

    this->m_Domain.mpicomm = MPI_COMM_NULL;
    this->m_Domain.rowcomm = MPI_COMM_NULL;
    this->m_Domain.colcomm = MPI_COMM_NULL;

    this->m_Distance.type = opt.m_Distance.type;
    this->m_Distance.reset = opt.m_Distance.reset;
    this->m_Distance.scale = opt.m_Distance.scale;

    this->m_RegNorm.type = opt.m_RegNorm.type;
    this->m_RegNorm.beta[0] = opt.m_RegNorm.beta[0];  // weight for regularization operator A[v]
    this->m_RegNorm.beta[1] = opt.m_RegNorm.beta[1];  // weight for identity operator in regularization norms (constant)
    this->m_RegNorm.beta[2] = opt.m_RegNorm.beta[2];  // weight for regularization operator A[div(v)] (incompressibility)
    this->m_RegNorm.beta[3] = opt.m_RegNorm.beta[3];  // former regularization weight (for monitor)

    this->m_PDESolver.type = opt.m_PDESolver.type;
    this->m_PDESolver.rkorder = opt.m_PDESolver.rkorder;
    this->m_PDESolver.iporder = opt.m_PDESolver.iporder;
    this->m_PDESolver.cflnumber = opt.m_PDESolver.cflnumber;
    this->m_PDESolver.monitorcflnumber = opt.m_PDESolver.monitorcflnumber;
    this->m_PDESolver.adapttimestep = opt.m_PDESolver.adapttimestep;
    this->m_PDESolver.fastpde = opt.m_PDESolver.fastpde;
    this->m_PDESolver.pdetype = opt.m_PDESolver.pdetype;

    this->m_RegModel = opt.m_RegModel;

    // smoothing
    this->m_Sigma[0] = opt.m_Sigma[0];
    this->m_Sigma[1] = opt.m_Sigma[1];
    this->m_Sigma[2] = opt.m_Sigma[2];

    this->m_KrylovMethod.tol[0] = opt.m_KrylovMethod.tol[0];
    this->m_KrylovMethod.tol[1] = opt.m_KrylovMethod.tol[1];
    this->m_KrylovMethod.tol[2] = opt.m_KrylovMethod.tol[2];
    this->m_KrylovMethod.pcmaxit = opt.m_KrylovMethod.pcmaxit;
    this->m_KrylovMethod.pctolint[0] = opt.m_KrylovMethod.pctolint[0];
    this->m_KrylovMethod.pctolint[1] = opt.m_KrylovMethod.pctolint[1];
    this->m_KrylovMethod.pctolint[2] = opt.m_KrylovMethod.pctolint[2];
    this->m_KrylovMethod.reesteigvals = opt.m_KrylovMethod.reesteigvals;
    this->m_KrylovMethod.usepetsceigest = opt.m_KrylovMethod.usepetsceigest;
    this->m_KrylovMethod.pctol[0] = opt.m_KrylovMethod.pctol[0];
    this->m_KrylovMethod.pctol[1] = opt.m_KrylovMethod.pctol[1];
    this->m_KrylovMethod.pctol[2] = opt.m_KrylovMethod.pctol[2];
    this->m_KrylovMethod.matvectype = opt.m_KrylovMethod.matvectype;
    this->m_KrylovMethod.checkhesssymmetry = opt.m_KrylovMethod.checkhesssymmetry;
    this->m_KrylovMethod.hessshift = opt.m_KrylovMethod.hessshift;
    this->m_KrylovMethod.maxiter = opt.m_KrylovMethod.maxiter;
    this->m_KrylovMethod.premaxiter = opt.m_KrylovMethod.premaxiter;
    this->m_KrylovMethod.h0init = opt.m_KrylovMethod.h0init;

    this->m_OptPara.maxiter = opt.m_OptPara.maxiter;
    this->m_OptPara.maxiterset = opt.m_OptPara.maxiterset;
    this->m_OptPara.miniter = opt.m_OptPara.miniter;
    this->m_OptPara.gtolbound = opt.m_OptPara.gtolbound;
    this->m_OptPara.stopcond = opt.m_OptPara.stopcond;
    this->m_OptPara.tol[0] = opt.m_OptPara.tol[0];
    this->m_OptPara.tol[1] = opt.m_OptPara.tol[1];
    this->m_OptPara.tol[2] = opt.m_OptPara.tol[2];
    this->m_OptPara.presolvemaxit = opt.m_OptPara.presolvemaxit;
    this->m_OptPara.presolvetol[0] = opt.m_OptPara.presolvetol[0];
    this->m_OptPara.presolvetol[1] = opt.m_OptPara.presolvetol[1];
    this->m_OptPara.presolvetol[2] = opt.m_OptPara.presolvetol[2];
    this->m_OptPara.fastsolve = opt.m_OptPara.fastsolve;
    this->m_OptPara.fastpresolve = opt.m_OptPara.fastpresolve;
    this->m_OptPara.method = opt.m_OptPara.method;
    this->m_OptPara.usezeroinitialguess = opt.m_OptPara.usezeroinitialguess;
    this->m_OptPara.derivativecheckenabled = opt.m_OptPara.derivativecheckenabled;
    this->m_OptPara.glmethod = opt.m_OptPara.glmethod;

    this->m_SolveType = opt.m_SolveType;

    // flags
    this->m_ReadWriteFlags.readfiles = opt.m_ReadWriteFlags.readfiles;
    this->m_ReadWriteFlags.readvelocity = opt.m_ReadWriteFlags.readvelocity;

    this->m_ReadWriteFlags.templateim = opt.m_ReadWriteFlags.templateim;
    this->m_ReadWriteFlags.referenceim = opt.m_ReadWriteFlags.referenceim;
    this->m_ReadWriteFlags.timeseries = opt.m_ReadWriteFlags.timeseries;
    this->m_ReadWriteFlags.iterates = opt.m_ReadWriteFlags.iterates;
    this->m_ReadWriteFlags.velocity = opt.m_ReadWriteFlags.velocity;
    this->m_ReadWriteFlags.defmap = opt.m_ReadWriteFlags.defmap;
    this->m_ReadWriteFlags.defgrad = opt.m_ReadWriteFlags.defgrad;
    this->m_ReadWriteFlags.detdefgrad = opt.m_ReadWriteFlags.detdefgrad;
    this->m_ReadWriteFlags.deffield = opt.m_ReadWriteFlags.deffield;
    this->m_ReadWriteFlags.invdeffield = opt.m_ReadWriteFlags.invdeffield;
    this->m_ReadWriteFlags.divdeffield = opt.m_ReadWriteFlags.divdeffield;
    this->m_ReadWriteFlags.residual = opt.m_ReadWriteFlags.residual;
    this->m_ReadWriteFlags.invresidual = opt.m_ReadWriteFlags.invresidual;
    this->m_ReadWriteFlags.velnorm = opt.m_ReadWriteFlags.velnorm;
    this->m_ReadWriteFlags.deftemplate = opt.m_ReadWriteFlags.deftemplate;

    this->m_FileNames.mr = opt.m_FileNames.mr;
    this->m_FileNames.mt = opt.m_FileNames.mt;
    this->m_FileNames.mask = opt.m_FileNames.mask;
    this->m_FileNames.iv1 = opt.m_FileNames.iv1;
    this->m_FileNames.iv2 = opt.m_FileNames.iv2;
    this->m_FileNames.iv3 = opt.m_FileNames.iv3;
    this->m_FileNames.xv1 = opt.m_FileNames.xv1;
    this->m_FileNames.xv2 = opt.m_FileNames.xv2;
    this->m_FileNames.xv3 = opt.m_FileNames.xv3;
    this->m_FileNames.isc = opt.m_FileNames.isc;
    this->m_FileNames.xsc = opt.m_FileNames.xsc;
    this->m_FileNames.extension = opt.m_FileNames.extension;
    this->m_FileNames.xfolder = opt.m_FileNames.xfolder;
    this->m_FileNames.ifolder = opt.m_FileNames.ifolder;

    this->m_RegFlags.applysmoothing = opt.m_RegFlags.applysmoothing;
    this->m_RegFlags.applyrescaling = opt.m_RegFlags.applyrescaling;
    this->m_RegFlags.detdefgradfromdeffield = opt.m_RegFlags.detdefgradfromdeffield;
    this->m_RegFlags.invdefgrad = opt.m_RegFlags.invdefgrad;
    this->m_RegFlags.checkdefmapsolve = opt.m_RegFlags.checkdefmapsolve;
    this->m_RegFlags.registerprobmaps = opt.m_RegFlags.registerprobmaps;

    // memory options
    this->m_Mem.reducedmemory = opt.m_Mem.reducedmemory;
    this->m_Mem.savestategrad = opt.m_Mem.savestategrad;
    this->m_Mem.savestategradx = opt.m_Mem.savestategradx;

    // parameter continuation
    this->m_ParaCont.strategy = opt.m_ParaCont.strategy;
    this->m_ParaCont.enabled = opt.m_ParaCont.enabled;
    this->m_ParaCont.targetbeta = opt.m_ParaCont.targetbeta;
    this->m_ParaCont.targetbetaw = opt.m_ParaCont.targetbetaw;
    this->m_ParaCont.beta0 = opt.m_ParaCont.beta0;
    this->m_ParaCont.betaw0 = opt.m_ParaCont.betaw0;

    // grid continuation
    this->m_GridCont.nxmin = opt.m_GridCont.nxmin;
    this->m_GridCont.enabled = opt.m_GridCont.enabled;
    this->m_GridCont.nlevels = opt.m_GridCont.nlevels;
    this->m_GridCont.minlevel = opt.m_GridCont.minlevel;

    // scale continuation
    this->m_ScaleCont.enabled = opt.m_ScaleCont.enabled;
    for (IntType i = 0; i < 3; ++i) {
        for (IntType j = 0; j < 6; ++j) {
            this->m_ScaleCont.sigma[i][j] = opt.m_ScaleCont.sigma[i][j];
        }
    }

    // monitor for registration
    this->m_Monitor.detdgradenabled = opt.m_Monitor.detdgradenabled;
    this->m_Monitor.detdgradcomputed = opt.m_Monitor.detdgradcomputed;
    this->m_Monitor.detdgradmin = opt.m_Monitor.detdgradmin;
    this->m_Monitor.detdgradmax = opt.m_Monitor.detdgradmax;
    this->m_Monitor.detdgradmean = opt.m_Monitor.detdgradmean;
    this->m_Monitor.detdgradbound = opt.m_Monitor.detdgradbound;
    this->m_Monitor.jval = opt.m_Monitor.jval;
    this->m_Monitor.jval0 = opt.m_Monitor.jval0;
    this->m_Monitor.jvalold = opt.m_Monitor.jvalold;
    this->m_Monitor.dval = opt.m_Monitor.dval;
    this->m_Monitor.dval0 = opt.m_Monitor.dval0;
    this->m_Monitor.rval = opt.m_Monitor.rval;
    this->m_Monitor.gradnorm = opt.m_Monitor.gradnorm;
    this->m_Monitor.gradnorm0 = opt.m_Monitor.gradnorm0;

    this->m_Log.finalresidual[0] = 0;
    this->m_Log.finalresidual[1] = 0;
    this->m_Log.finalresidual[2] = 0;
    this->m_Log.finalresidual[3] = 0;
    this->m_Log.memoryusage = false;

    this->m_NumThreads = opt.m_NumThreads;
    this->m_CartGridDims[0] = opt.m_CartGridDims[0];
    this->m_CartGridDims[1] = opt.m_CartGridDims[1];

    this->ResetTimers();
    this->ResetCounters();
    for (IntType i = 0; i < NLOGFLAGS; ++i) {
        this->m_Log.enabled[i] = opt.m_Log.enabled[i];
    }

    this->m_Verbosity = opt.m_Verbosity;
    this->m_Indent = opt.m_Indent;

    this->m_GPUtime = 0;
}






/********************************************************************
 * @brief default constructor
 *******************************************************************/
RegOpt::~RegOpt() {
    this->ClearMemory();
}




/********************************************************************
 * @brief clean up
 *******************************************************************/
PetscErrorCode RegOpt::ClearMemory() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = this->DestroyFFT(); CHKERRQ(ierr);


    // clear vectors
    if (this->m_Log.krylovresidual.size()) {
        this->m_Log.krylovresidual.clear();
        std::vector<ScalarType>().swap(this->m_Log.krylovresidual);
    }
    if (this->m_Log.kryloviterations.size()) {
        this->m_Log.kryloviterations.clear();
        std::vector<int>().swap(this->m_Log.kryloviterations);
    }
    if (this->m_Log.newtoniterations.size()) {
        this->m_Log.newtoniterations.clear();
        std::vector<int>().swap(this->m_Log.newtoniterations);
    }
    if (this->m_Log.distance.size()) {
        this->m_Log.distance.clear();
        std::vector<ScalarType>().swap(this->m_Log.distance);
    }
    if (this->m_Log.regularization.size()) {
        this->m_Log.regularization.clear();
        std::vector<ScalarType>().swap(this->m_Log.regularization);
    }
    if (this->m_Log.objective.size()) {
        this->m_Log.objective.clear();
        std::vector<ScalarType>().swap(this->m_Log.objective);
    }
    if (this->m_Log.gradnorm.size()) {
        this->m_Log.gradnorm.clear();
        std::vector<ScalarType>().swap(this->m_Log.gradnorm);
    }
    if (this->m_Log.krylovresidual.size()) {
        this->m_Log.krylovresidual.clear();
        std::vector<ScalarType>().swap(this->m_Log.krylovresidual);
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief clean up fourier transform and mpi communicator
 *******************************************************************/
PetscErrorCode RegOpt::DestroyFFT() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

//    if (this->m_FFT.plan != NULL) {
//        accfft_destroy_plan(this->m_FFT.plan);
//        accfft_cleanup();
//        this->m_FFT.plan = NULL;
//    }

    ierr = Free(this->m_FFT_coarse.fft); CHKERRQ(ierr);
    ierr = Free(this->m_FFT.fft); CHKERRQ(ierr);

//    if (this->m_FFT.mpicommexists) {
        //MPI_Comm_free(&this->m_Domain.mpicomm);
//    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief setup fourier transform and mpi communicator
 *******************************************************************/
PetscErrorCode RegOpt::InitializeFFT() {
    PetscErrorCode ierr = 0;
    int iporder;
    std::stringstream ss;
    ScalarType fftsetuptime;

    PetscFunctionBegin;

    this->Enter(__func__);

    if (this->m_Verbosity > 2) {
      #ifdef REG_HAS_CUDA
        cudaDeviceProp prop;
        cudaGetDeviceProperties(&prop, this->m_gpu_id);
        //printf(", with CUDA on GPU ");
        //char pciID[32];
        //cudaDeviceGetPCIBusId(pciID, 32, this->m_gpu_id);
        char line[1024];
        sprintf(line, "Rank %i, GPU %i, UUID %02x%02x%02x%02x-%02x%02x-%02x%02x-%02x%02x-%02x%02x%02x%02x%02x%02x", 
            this->rank, this->m_gpu_id,
           (uint8_t)prop.uuid.bytes[0],  (uint8_t)prop.uuid.bytes[1],  (uint8_t)prop.uuid.bytes[2],  (uint8_t)prop.uuid.bytes[3],
           (uint8_t)prop.uuid.bytes[4],  (uint8_t)prop.uuid.bytes[5],  (uint8_t)prop.uuid.bytes[6],  (uint8_t)prop.uuid.bytes[7],
           (uint8_t)prop.uuid.bytes[8],  (uint8_t)prop.uuid.bytes[9],  (uint8_t)prop.uuid.bytes[10], (uint8_t)prop.uuid.bytes[11],
           (uint8_t)prop.uuid.bytes[12], (uint8_t)prop.uuid.bytes[13], (uint8_t)prop.uuid.bytes[14], (uint8_t)prop.uuid.bytes[15]
           );
        DbgMsgCall(line, __LINE__, __FILE__, -1);
      #endif
        ierr = DbgMsg("initializing data distribution"); CHKERRQ(ierr);
    }

    // if communicator is not set up
    if (this->m_Domain.mpicomm == MPI_COMM_NULL) {
        ierr = InitializeDataDistribution(this->m_NumThreads, this->m_CartGridDims,
                                          this->m_Domain.mpicomm, false); CHKERRQ(ierr);
    }

    // parse grid size for setup
    for (int i = 0; i < 3; ++i) {
        this->m_FFT.nx[i]    = this->m_Domain.nx[i];
        this->m_Domain.hx[i] = PETSC_PI*2.0/static_cast<ScalarType>(this->m_Domain.nx[i]);
    }

    // the semi-Lagrangian interpolation needs iporder+1 grid planes on each task in the two
    // distributed directions (dimensions 0 and 1, over m_CartGridDims[0] x m_CartGridDims[1]
    // tasks). Checked before the FFT plans, which fail for tasks without grid planes (a CUDA
    // error, exit code 1), and again with the sizes of the plans; every task stops with exit
    // code 2 (previously only the tasks with too few planes stopped: a PETSc error, exit code 60)
    iporder = this->m_PDESolver.iporder;
    auto toosmall = [&](long n0, long n1) -> PetscErrorCode {
        if (this->m_PDESolver.type != SL || (n0 >= iporder+1 && n1 >= iporder+1)) return 0;
        int nranks = 1;
        MPI_Comm_size(PETSC_COMM_WORLD, &nranks);
        std::stringstream msg;
        msg << "the grid " << this->m_Domain.nx[0] << "x" << this->m_Domain.nx[1] << "x" << this->m_Domain.nx[2]
            << " is too small for " << nranks << (nranks == 1 ? " MPI task" : " MPI tasks") << ": a task gets "
            << n0 << "x" << n1 << " grid planes in the two distributed directions and needs at least "
            << iporder+1 << "x" << iporder+1 << " (interpolation)" << (nranks > 1 ? "; use fewer tasks" : "");
        return CommandLineError(msg.str());
    };
    ierr = toosmall(static_cast<long>(this->m_Domain.nx[0]/std::max(this->m_CartGridDims[0], 1)),
                    static_cast<long>(this->m_Domain.nx[1]/std::max(this->m_CartGridDims[1], 1))); CHKERRQ(ierr);

    fftsetuptime = -MPI_Wtime();
    ierr = Free(this->m_FFT.fft); CHKERRQ(ierr);
    ierr = AllocateOnce(this->m_FFT.fft, this, &this->m_FFT); CHKERRQ(ierr);
    fftsetuptime += MPI_Wtime();
    this->m_Timer[FFTSETUP][LOG] += fftsetuptime;

    if (this->m_Verbosity > 2) {
        ierr = DbgMsg("setting up sizes"); CHKERRQ(ierr);
    }
    // compute global and local size
    this->m_FFT.fft->SetDomain();

    this->m_FFT.fft->InitFFT();

    // the same check with the sizes of the plans (the smallest over all tasks, so that every
    // task stops)
    {
        long local[2] = {static_cast<long>(this->m_Domain.isize[0]), static_cast<long>(this->m_Domain.isize[1])};
        long smallest[2] = {0, 0};
        MPI_Allreduce(local, smallest, 2, MPI_LONG, MPI_MIN, PETSC_COMM_WORLD);
        ierr = toosmall(smallest[0], smallest[1]); CHKERRQ(ierr);
    }

    if (this->m_Verbosity > 2) {
        ss << "data distribution: nx=("
           << this->m_Domain.nx[0] << "," << this->m_Domain.nx[1] << "," << this->m_Domain.nx[2]
           << "); isize=(" << this->m_Domain.isize[0] << "," << this->m_Domain.isize[1]
           << "," << this->m_Domain.isize[2] << "); nalloc=" << this->m_FFT.nalloc;
        ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
        ss.clear(); ss.str(std::string());
    }

    this->m_FFT_coarse.nx[0] = this->m_FFT.nx[0]/2;
    this->m_FFT_coarse.nx[1] = this->m_FFT.nx[1]/2;
    this->m_FFT_coarse.nx[2] = this->m_FFT.nx[2]/2;

    fftsetuptime = -MPI_Wtime();
    ierr = Free(this->m_FFT_coarse.fft); CHKERRQ(ierr);
    ierr = AllocateOnce(this->m_FFT_coarse.fft, this, &this->m_FFT_coarse); CHKERRQ(ierr);
    fftsetuptime += MPI_Wtime();
    this->m_Timer[FFTSETUP][LOG] += fftsetuptime;

    this->m_FFT_coarse.fft->InitFFT();

    if (this->m_Domain.nl > 1024*1024*1024) {
      ierr = ThrowError("local domain size to large"); CHKERRQ(ierr);
    }

    //printf("%p\n", this->m_FFT_coarse.fft);

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief initialize class variables
 *******************************************************************/
PetscErrorCode RegOpt::Initialize() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_SetupDone = false;

    this->m_FFT = {};
    this->m_FFT.fft = nullptr;
    this->m_FFT_coarse = {};
    this->m_FFT_coarse.fft = nullptr;
//    this->m_FFT.plan = NULL;
    this->m_FFT.osize[0] = 0;
    this->m_FFT.osize[1] = 0;
    this->m_FFT.osize[2] = 0;
    this->m_FFT.ostart[0] = 0;
    this->m_FFT.ostart[1] = 0;
    this->m_FFT.ostart[2] = 0;
#if defined(PETSC_USE_REAL_SINGLE)
    this->m_FFT.threshold = 0.;
#else
    this->m_FFT.threshold = 0.;
#endif

  this->m_FFT_coarse = this->m_FFT;

    this->m_Diff.diffPDE = SPECTRAL;
    this->m_Diff.fastLeray = false;

    this->m_Domain = {};
    this->m_Domain.nl = 0;
    this->m_Domain.ng = 0;
    this->m_Domain.isize[0] = 0;
    this->m_Domain.isize[1] = 0;
    this->m_Domain.isize[2] = 0;
    this->m_Domain.istart[0] = 0;
    this->m_Domain.istart[1] = 0;
    this->m_Domain.istart[2] = 0;
    this->m_Domain.nt = 4;                          ///< number of time points
    this->m_Domain.nc = 1;                          ///< number of components (vector valued images)
    this->m_Domain.nx[0] = 32;
    this->m_Domain.nx[1] = 32;
    this->m_Domain.nx[2] = 32;
    this->m_Domain.timehorizon[0] = 0.0;
    this->m_Domain.timehorizon[1] = 1.0;
    this->m_Domain.level = 0;
    this->m_Domain.mpicomm = MPI_COMM_NULL;
    this->m_Domain.rowcomm = MPI_COMM_NULL;
    this->m_Domain.colcomm = MPI_COMM_NULL;

    this->m_RegModel = RELAXEDSTOKES;               ///< default registration model
    //this->m_RegModel = RELAXEDSTOKES;

    this->m_RegNorm = {};
    this->m_RegNorm.type = H1SN;
//    this->m_RegNorm.type = H1SN;                  ///< default regularization norm
    this->m_RegNorm.beta[0] = 1E-2;                 ///< default regularization parameter for velocity
    this->m_RegNorm.beta[1] = 1E-4;                 ///< default regularization parameter for norm (idenity)
    this->m_RegNorm.beta[2] = 1E-4;                 ///< default regularization parameter for divergence of velocity
    this->m_RegNorm.beta[3] = 5e-2;                 ///< used for solver of preconditioner

    this->m_Distance = {};
    this->m_Distance.type = SL2;                    ///< default distance measure (squared l2 distance)
    this->m_Distance.reset = false;                 ///< re-allocate distance measure
    this->m_Distance.scale = 0;                     ///< set default scale for distance measure

    this->m_PDESolver = {};
    this->m_PDESolver.type = SL;                    ///< PDE solver (semi-lagrangian or rk2)
    this->m_PDESolver.cflnumber = 0.5;              ///< CFL number used for adaptive time stepping
    this->m_PDESolver.monitorcflnumber = false;     ///< show CFL number during solve
    this->m_PDESolver.adapttimestep = false;        ///< use adaptive time stepping (based on CFL number)
    this->m_PDESolver.fastpde = false;              ///< use more accurate (slower) PDE solvers
    this->m_PDESolver.rkorder = 2;                  ///< order of RK method
    this->m_PDESolver.iporder = 3;                  ///< order of interpolation model
    this->m_PDESolver.pdetype = TRANSPORTEQ;        ///< PDE constraint type (transport or continuity equation)

    // smoothing (for image data)
    this->m_Sigma[0] = 1.0;
    this->m_Sigma[1] = 1.0;
    this->m_Sigma[2] = 1.0;

    this->m_Mem.reducedmemory = false;             ///< save m for all nt
    this->m_Mem.savestategrad = false;             ///< don't save gradient of state variable
    this->m_Mem.savestategradx = false;             ///< don't save interpolated gradient of state variable

#if defined(PETSC_USE_REAL_SINGLE)
    this->m_KrylovMethod = {};
    // as in master
    this->m_KrylovMethod.tol[0] = 1E-16;     ///< relative tolerance
    this->m_KrylovMethod.tol[1] = 1E-20;
    //this->m_KrylovMethod.tol[0] = 1E-5;     ///< relative tolerance
    //this->m_KrylovMethod.tol[1] = 1E-7;     ///< absolute tolerance
    this->m_KrylovMethod.tol[2] = 1E+06;    ///< divergence tolerance
#else
    this->m_KrylovMethod = {};
    // as in master
    this->m_KrylovMethod.tol[0] = 1E-16;     ///< relative tolerance
    this->m_KrylovMethod.tol[1] = 1E-20;
    //this->m_KrylovMethod.tol[0] = 1E-12;     ///< relative tolerance
    //this->m_KrylovMethod.tol[1] = 1E-16;     ///< absolute tolerance
    this->m_KrylovMethod.tol[2] = 1E+06;     ///< divergence tolerance
#endif
    //this->m_KrylovMethod.maxiter = 1000;     ///< max number of iterations
    this->m_KrylovMethod.maxiter = 50;         ///< max number of iterations
    this->m_KrylovMethod.premaxiter = 0;         ///< max number of iterations
#if defined(PETSC_USE_REAL_SINGLE)
    // as in master
    this->m_KrylovMethod.reltol = 1E-12;
    //this->m_KrylovMethod.reltol = 1E-9;      ///< relative tolerance (actually computed in solver)
#else
    this->m_KrylovMethod.reltol = 1E-12;     ///< relative tolerance (actually computed in solver)
#endif
    this->m_KrylovMethod.fseqtype = SLFS;
    this->m_KrylovMethod.pctype = INVREG;
    this->m_KrylovMethod.solver = PCG;
    this->m_KrylovMethod.pcsetupdone = false;
    this->m_KrylovMethod.g0norm = 0;
    this->m_KrylovMethod.g0normset = false;
    this->m_KrylovMethod.iter = 0;
    this->m_KrylovMethod.pcsolver = PCG;
    this->m_KrylovMethod.pctolint[0] = 5E-2;
    this->m_KrylovMethod.pctolint[1] = 0;
    this->m_KrylovMethod.pctolint[2] = 0;
    this->m_KrylovMethod.pctolscale = 1E-1;
    //this->m_KrylovMethod.pcmaxit = 1000;
    this->m_KrylovMethod.pcmaxit = 10;
    this->m_KrylovMethod.pcgridscale = 2;
#if defined(PETSC_USE_REAL_SINGLE)
    // as in master
    this->m_KrylovMethod.pctol[0] = 1E-12;    ///< relative tolerance
    this->m_KrylovMethod.pctol[1] = 1E-16;    ///< absolute tolerance
    //this->m_KrylovMethod.pctol[0] = 1E-5;    ///< relative tolerance
    //this->m_KrylovMethod.pctol[1] = 1E-5;    ///< absolute tolerance
    this->m_KrylovMethod.pctol[2] = 1E+06;   ///< divergence tolerance
#else
    this->m_KrylovMethod.pctol[0] = 1E-12;   ///< relative tolerance
    this->m_KrylovMethod.pctol[1] = 1E-16;   ///< absolute tolerance
    this->m_KrylovMethod.pctol[2] = 1E+06;   ///< divergence tolerance
#endif
    this->m_KrylovMethod.monitorpcsolver = false;

    this->m_KrylovMethod.usepetsceigest = true;
    this->m_KrylovMethod.matvectype = DEFAULTMATVEC;
//    this->m_KrylovMethod.matvectype = PRECONDMATVEC;
//    this->m_KrylovMethod.matvectype = PRECONDMATVECSYM;
    this->m_KrylovMethod.reesteigvals = 0;
    this->m_KrylovMethod.eigvalsestimated = false;
    this->m_KrylovMethod.checkhesssymmetry = false;
    this->m_KrylovMethod.hessshift = 0.0;
    this->m_KrylovMethod.h0init = INITM1;

    // tolerances for optimization
    this->m_OptPara = {};
    this->m_OptPara.stopcond = GRAD;                ///< identifier for stopping conditions
#if defined(PETSC_USE_REAL_SINGLE)
    // as in master
    this->m_OptPara.tol[0] = 1E-6;                  ///< grad abs tol ||g(x)|| < tol
    this->m_OptPara.tol[1] = 1E-16;                  ///< grad rel tol ||g(x)||/J(x) < tol
    //this->m_OptPara.tol[0] = 1E-5;                  ///< grad abs tol ||g(x)|| < tol
    //this->m_OptPara.tol[1] = 1E-5;                  ///< grad rel tol ||g(x)||/J(x) < tol
#else
    this->m_OptPara.tol[0] = 1E-6;                  ///< grad abs tol ||g(x)|| < tol
    this->m_OptPara.tol[1] = 1E-16;                 ///< grad rel tol ||g(x)||/J(x) < tol
#endif
//    this->m_OptPara.tol[2] = 1E-2;                    ///< grad rel tol ||g(x)||/||g(x0)|| < tol
    this->m_OptPara.tol[2] = 5E-2;                    ///< grad rel tol ||g(x)||/||g(x0)|| < tol
    this->m_OptPara.maxiter = 50;                     ///< max number of iterations
    this->m_OptPara.maxiterset = false;               ///< reaching the default limit: not converged
    this->m_OptPara.iterbound = 250;                  ///< max number of iterations allowed
    this->m_OptPara.miniter = 0;                      ///< min number of iterations (used for inaccurate presolves)
    this->m_OptPara.gtolbound = 0.8;                  ///< min relative change of gradient (for loose stopping conditions)
    this->m_OptPara.method = GAUSSNEWTON;             ///< optmization method
    this->m_OptPara.gradtype = L2GRAD;                ///< gradient type
    this->m_OptPara.fastsolve = false;                ///< switch on fast solver (less accurate)
    this->m_OptPara.fastpresolve = true;              ///< enable fast (inaccurate) solve for first steps
    this->m_OptPara.usezeroinitialguess = true;       ///< use zero initial guess for optimization
    this->m_OptPara.derivativecheckenabled = false;   ///< perform derivative check
    this->m_OptPara.glmethod = ARMIJOLS;              ///< globalization method (default is line search)
    this->m_OptPara.solutionstatus = 0;               ///< flag for status of solution

    // tolerances for presolve
    this->m_OptPara.presolvetol[0] = this->m_OptPara.tol[0];    ///< grad abs tol ||g(x)|| < tol
    this->m_OptPara.presolvetol[1] = this->m_OptPara.tol[1];    ///< grad rel tol ||g(x)||/J(x) < tol
    this->m_OptPara.presolvetol[2] = 1E-1;                      ///< grad rel tol ||g(x)||/||g(x0)|| < tol
    this->m_OptPara.presolvemaxit = this->m_OptPara.maxiter;    ///< max number of iterations (multilevel; parameter continuation)

    this->m_SolveType = NOTSET;

    // flags
    this->m_ReadWriteFlags = {};                    ///< read template image from file
    this->m_ReadWriteFlags.templateim = false;      ///< read template image from file
    this->m_ReadWriteFlags.referenceim = false;     ///< read reference image from file
    this->m_ReadWriteFlags.readfiles = false;       ///< read images from file
    this->m_ReadWriteFlags.readvelocity = false;    ///< read velocity from file
    this->m_ReadWriteFlags.timeseries = false;      ///< write time series to file (time dependent variables; use with caution) to file
    this->m_ReadWriteFlags.iterates = false;        ///< write iterates (velocity field; use with caution) to file
    this->m_ReadWriteFlags.velocity = false;        ///< write results (velocity field) to file
    this->m_ReadWriteFlags.defgrad = false;         ///< write deformation gradient (entire tensor) to file
    this->m_ReadWriteFlags.detdefgrad = false;      ///< write deformation gradient (determinant of deformation gradient) to file
    this->m_ReadWriteFlags.residual = false;        ///< write residual images to file
    this->m_ReadWriteFlags.invresidual = false;     ///< write inverse of residual images to file
    this->m_ReadWriteFlags.defmap = false;          ///< write deformation map to file
    this->m_ReadWriteFlags.deffield = false;        ///< write deformation field / displacement field to file
    this->m_ReadWriteFlags.invdeffield = false;        ///< write deformation field / displacement field to file
    this->m_ReadWriteFlags.divdeffield = false;        ///< write deformation field / displacement field to file
    this->m_ReadWriteFlags.velnorm = false;         ///< write norm of velocity field to file
    this->m_ReadWriteFlags.deftemplate = false;     ///< write deformed template image to file

    this->m_FileNames = {};
    this->m_FileNames.mr.clear();
    this->m_FileNames.mt.clear();
    this->m_FileNames.iv1.clear();
    this->m_FileNames.iv2.clear();
    this->m_FileNames.iv3.clear();
    this->m_FileNames.xv1.clear();
    this->m_FileNames.xv2.clear();
    this->m_FileNames.xv3.clear();
    this->m_FileNames.isc.clear();
    this->m_FileNames.xsc.clear();
    this->m_FileNames.mask.clear();
    this->m_FileNames.xfolder.clear();
    this->m_FileNames.ifolder.clear();
    this->m_FileNames.extension.clear();
    this->m_FileNames.extension = ".nii.gz";            ///< default file extension for output

    this->m_RegFlags = {};
    this->m_RegFlags.applysmoothing = true;             ///< enable/disable image smoothing
    this->m_RegFlags.applyrescaling = true;             ///< enable/disable image rescaling (for output)
    this->m_RegFlags.detdefgradfromdeffield = false;    ///< compute det(grad(y)) via displacement field u
    this->m_RegFlags.invdefgrad = false;                ///< compute inverse of det(grad(y))^{-1}
    this->m_RegFlags.checkdefmapsolve = false;          ///< check computation of deformation map y; error = x - (y^-1 \circ y)(x)
    this->m_RegFlags.runinversion = true;               ///< flag indicating that we run the inversion (switches on storage of m)
    this->m_RegFlags.registerprobmaps = false;          ///< flag indicating that we run the registration on probabilty maps (allows us to ensure partition of unity when writing results to file)
    this->m_RegFlags.synprobid = 0;                     ///< id to select synthetic problem to be performed
    this->m_RegFlags.runsynprob = false;
    this->m_RegFlags.zeroinit = true;

    // parameter continuation
    this->m_ParaCont = {};
    this->m_ParaCont.strategy = PCONTOFF;     ///< no continuation
    this->m_ParaCont.enabled = false;         ///< flag for parameter continuation
    this->m_ParaCont.targetbeta = 0.0;        ///< has to be set by user
    this->m_ParaCont.targetbetaw = 0.0;        ///< has to be set by user
    this->m_ParaCont.beta0 = 1.0;             ///< default initial parameter for parameter continuation
    this->m_ParaCont.betaw0 = 1e-4;             ///< default initial parameter for parameter continuation
    this->m_ParaCont.betawmin = 1e-7;             ///< default initial parameter for parameter continuation

    // grid continuation
    //this->m_GridCont = {};
    this->m_GridCont = {};
    this->m_GridCont.nxmin = 16;
    this->m_GridCont.enabled = false;
    this->m_GridCont.nlevels = 0;

    // scale continuation
    this->m_ScaleCont = {};
    this->m_ScaleCont.enabled = false;
    for (int i = 0; i < 3; ++i) {
        this->m_ScaleCont.sigma[i][0] = 32.0;
        this->m_ScaleCont.sigma[i][1] = 16.0;
        this->m_ScaleCont.sigma[i][2] =  8.0;
        this->m_ScaleCont.sigma[i][3] =  4.0;
        this->m_ScaleCont.sigma[i][4] =  2.0;
        this->m_ScaleCont.sigma[i][5] =  1.0;
    }

    // monitor for registration
    this->m_Monitor = {};
    this->m_Monitor.detdgradmin = 0.0;
    this->m_Monitor.detdgradmax = 0.0;
    this->m_Monitor.detdgradmean = 0.0;
    this->m_Monitor.detdgradbound = 1e-1;   // --beta-search: det(grad(y)) in [0.1, 10] (previously 0.25)
    this->m_Monitor.detdgradenabled = false;
    this->m_Monitor.detdgradcomputed = false;
    this->m_Monitor.jval = 0.0;
    this->m_Monitor.jval0 = 0.0;
    this->m_Monitor.jvalold = 0.0;
    this->m_Monitor.dval = 0.0;
    this->m_Monitor.dval0 = 0.0;
    this->m_Monitor.rval = 0.0;
    this->m_Monitor.qmval = -1.0;
    this->m_Monitor.gradnorm = 0.0;
    this->m_Monitor.gradnorm0 = 0.0;

    this->m_Log = {};
    for (int i = 0; i < NLOGFLAGS; ++i) {
        this->m_Log.enabled[i] = false;
    }
    this->m_Log.memoryusage = false;

    this->m_Indent = 0;
    this->m_NumThreads = 1;
    this->m_CartGridDims[0] = 1;
    this->m_CartGridDims[1] = 1;

    this->m_LineLength = 101;
    this->m_StoreCheckPoints = false;
    this->m_SolverConverged = true;

    this->m_Verbosity = 0;                          ///< verbosity level: 0,1,2

    ierr = this->ResetTimers(); CHKERRQ(ierr);
    ierr = this->ResetCounters(); CHKERRQ(ierr);

#ifdef REG_HAS_CUDA
    cudaGetDevice(&this->m_gpu_id);
#endif
    MPI_Comm_size(PETSC_COMM_WORLD, &this->rank_cnt);
    MPI_Comm_rank(PETSC_COMM_WORLD, &this->rank);

    // ierr = this->SetupParser(); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}


/*PetscErrorCode RegOpt::SetupParser() {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  this->m_Parser.bind("-mr", [&](int ac, char **av) -> int {
    if (ac != 1) return -1;
    this->m_FileNames.mr.push_back(av[0]);
    return 1;
  });
  this->m_Parser.add_help("-mr <file>", "reference image (*.nii, *.nii.gz, *.hdr)");
  this->m_Parser.bind("-mt", [&](int ac, char **av) -> int {
    if (ac != 1) return -1;
    this->m_FileNames.mt.push_back(av[0]);
    return 1;
  });
  this->m_Parser.add_help("-mt <file>", "template image (*.nii, *.nii.gz, *.hdr)");
  this->m_Parser.bind("-v1", this->m_FileNames.iv1);
  this->m_Parser.add_help("-v1 <file>", "x1 component of velocity field (*.nii, *.nii.gz, *.hdr, *.nc)");
  this->m_Parser.bind("-v2", this->m_FileNames.iv2);
  this->m_Parser.add_help("-v2 <file>", "x2 component of velocity field (*.nii, *.nii.gz, *.hdr, *.nc)");
  this->m_Parser.bind("-v3", this->m_FileNames.iv3);
  this->m_Parser.add_help("-v3 <file>", "x3 component of velocity field (*.nii, *.nii.gz, *.hdr, *.nc)");
  this->m_Parser.bind("-mrc", [&](int ac, char **av) -> int {
    if (ac < 1) return -1;
    this->m_Domain.nc = static_cast<IntType>(atoi(av[0]));
    if (this->m_Domain.nc < 1) {
        printf("\n\x1b[31m number of components has to be larger than 1: %s\x1b[0m\n", av[0]);
        return -1;
    }
    if (ac != this->m_Domain.nc + 1) return -1;
    for (IntType i = 0; i < this->m_Domain.nc; ++i) {
        this->m_FileNames.mr.push_back(av[i+1]);
    }
    return ac;
  }, 2);
  this->m_Parser.add_help("-mrc <int> <files>", "list of reference images (*.nii, *.nii.gz, *.hdr), where <int> is the number of images for (registration of vector valued data)");
  this->m_Parser.bind("-mtc", [&](int ac, char **av) -> int {
    if (ac < 1) return -1;
    this->m_Domain.nc = static_cast<IntType>(atoi(av[0]));
    if (this->m_Domain.nc < 1) {
        printf("\n\x1b[31m number of components has to be larger than 1: %s\x1b[0m\n", av[0]);
        return -1;
    }
    if (ac != this->m_Domain.nc + 1) return -1;
    for (IntType i = 0; i < this->m_Domain.nc; ++i) {
        this->m_FileNames.mt.push_back(av[i+1]);
    }
    return ac;
  }, 2);
  this->m_Parser.add_help("-mrc <int> <files>", "list of template images (*.nii, *.nii.gz, *.hdr), where <int> is the number of images for (registration of vector valued data)");
  this->m_Parser.bind("-mask", this->m_FileNames.mask);
  this->m_Parser.add_help("-mask <file>", "file that contains an indicator function to mask the evaluation of the distance measure; the mask should be smooth (*.nii, *.nii.gz, *.hdr, *.nc)");

  this->m_Parser.bind("-nx", [&](int ac, char **av) -> int {
    if (ac != 1) return -1;
    const std::string nxinput = av[0];
    // strip the "x" in the string to get the numbers
    std::vector<int> nx = String2Vec(nxinput);

    if (nx.size() == 1) {
        for(int i=0; i < 3; ++i) {
            this->m_Domain.nx[i] = static_cast<IntType>(nx[0]);
        }
    } else if (nx.size() == 3) {
        for(int i=0; i < 3; ++i) {
            this->m_Domain.nx[i] = static_cast<IntType>(nx[i]);
        }
    } else {
        printf("\n\x1b[31m error in grid size argument: %s\x1b[0m\n", av[0]);
        return -1;
    }
    return 1;
  });
  this->m_Parser.bind("-nt", this->m_Domain.nt);

  PetscFunctionReturn(ierr);
}*/







/********************************************************************
 * @brief check the arguments set by user
 *******************************************************************/
PetscErrorCode RegOpt::CheckArguments() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    const bool readmT = !this->m_FileNames.mt.empty();
    const bool readmR = !this->m_FileNames.mr.empty();
    const bool readvx1 = !this->m_FileNames.iv1.empty();
    const bool readvx2 = !this->m_FileNames.iv2.empty();
    const bool readvx3 = !this->m_FileNames.iv3.empty();
    auto real = [](ScalarType v) { return OptionTable::FormatReal(v, 6); };

#ifndef REG_HAS_PNETCDF
    if (this->m_FileNames.extension == ".nc") {
        ierr = CommandLineError("--format netcdf needs a build with PnetCDF (WITH_PNETCDF=yes)"); CHKERRQ(ierr);
    }
#endif

    if (this->m_KrylovMethod.pctype == H0 || this->m_KrylovMethod.pctype == H0MG) {
        if (this->m_RegNorm.type != H1SN) {
            ierr = CommandLineError("--preconditioner h0 and h0mg need an H1-seminorm (--regularization)"); CHKERRQ(ierr);
        }
    }

    // input images
    if (readmT && readmR) {
        for (const std::string& f : this->m_FileNames.mr) {
            if (!FileExists(f)) {ierr = CommandLineError("reference image '" + f + "' does not exist"); CHKERRQ(ierr);}
        }
        for (const std::string& f : this->m_FileNames.mt) {
            if (!FileExists(f)) {ierr = CommandLineError("template image '" + f + "' does not exist"); CHKERRQ(ierr);}
        }
        this->m_ReadWriteFlags.readfiles = true;
    } else if (readmR) {
        ierr = CommandLineError("a template image is needed (--template <file>)"); CHKERRQ(ierr);
    } else if (readmT) {
        ierr = CommandLineError("a reference image is needed (--reference <file>)"); CHKERRQ(ierr);
    } else {
        this->m_ReadWriteFlags.readfiles = false;
        if (this->m_RegFlags.runsynprob == false) {
            ierr = CommandLineError("give the images (--reference <file> --template <file>) "
                                    "or a synthetic problem (--synthetic <int>)"); CHKERRQ(ierr);
        }
    }

    // initial guess for the velocity
    if (readvx1 && readvx2 && readvx3) {
        for (const std::string& f : {this->m_FileNames.iv1, this->m_FileNames.iv2, this->m_FileNames.iv3}) {
            if (!FileExists(f)) {ierr = CommandLineError("velocity component '" + f + "' does not exist"); CHKERRQ(ierr);}
        }
        this->m_ReadWriteFlags.readvelocity = true;
    } else if (readvx1 || readvx2 || readvx3) {
        ierr = CommandLineError("all components of the velocity are needed "
                                "(--velocity-x1, --velocity-x2, --velocity-x3)"); CHKERRQ(ierr);
    } else {
        this->m_ReadWriteFlags.readvelocity = false;
        if (this->m_Verbosity > 2) {
            ierr = DbgMsg("no input velocity set"); CHKERRQ(ierr);
        }
    }

    if (!this->m_FileNames.mask.empty() && !FileExists(this->m_FileNames.mask)) {
        ierr = CommandLineError("mask '" + this->m_FileNames.mask + "' does not exist"); CHKERRQ(ierr);
    }

    // weights of the image components
    if (!this->m_ObjWts.empty() && static_cast<IntType>(this->m_ObjWts.size()) != this->m_Domain.nc) {
        ierr = CommandLineError("the number of --component-weights (" + std::to_string(this->m_ObjWts.size())
                                + ") differs from the number of image components ("
                                + std::to_string(static_cast<long>(this->m_Domain.nc)) + ")"); CHKERRQ(ierr);
    }
    if (this->m_ObjWts.size() == 1) {
        WrngMsg("--component-weights is only used for several image components; using 1");
        this->m_ObjWts[0] = 1;
    }
    // if the user does not provide weights, they are 1
    if (this->m_ObjWts.empty()) {
        for (int i = 0; i < this->m_Domain.nc; ++i) this->m_ObjWts.push_back(1);
    }

    // choice of the regularization parameter
    const ParaContType strategy = this->m_ParaCont.strategy;
    if (strategy == PCONTINUATION || strategy == PCONTINUATION2D) {
        const ScalarType betav = this->m_ParaCont.targetbeta;
        if (betav <= 0.0 || betav > 1.0) {
            ierr = CommandLineError("--beta-target must be in (0, 1], got " + real(betav)); CHKERRQ(ierr);
        }
    }
    if (strategy == PCONTINUATION2D) {
        const ScalarType betaw = this->m_ParaCont.targetbetaw;
        if (betaw <= 0.0 || betaw > 1.0) {
            ierr = CommandLineError("--beta-div-target must be in (0, 1], got " + real(betaw)); CHKERRQ(ierr);
        }
    }
    const bool search = strategy == PCONTBINSEARCH || strategy == PCONTBINSEARCH2D || strategy == PCONTREDUCESEARCH;
    if (search) {
        // det(grad(y)) is 1 on average, so a bound >= 1 is always reached
        const ScalarType bound = this->m_Monitor.detdgradbound;
        if (bound <= 0.0 || bound >= 1.0) {
            ierr = CommandLineError("--jacobian-bound must be in (0, 1), got " + real(bound)); CHKERRQ(ierr);
        }
    }
    if (search || strategy == PCONTINUATION) {
        const ScalarType betav = this->m_ParaCont.beta0, betaw = this->m_ParaCont.betaw0;
        if (betav <= 0.0 || betav > 1.0) {
            ierr = CommandLineError("--beta-init must be in (0, 1], got " + real(betav)); CHKERRQ(ierr);
        }
        if (betaw <= 0.0 || betaw > 1.0) {
            ierr = CommandLineError("--beta-div-init must be in (0, 1], got " + real(betaw)); CHKERRQ(ierr);
        }
    }
    if (this->m_ScaleCont.enabled && this->m_ParaCont.enabled) {
        ierr = CommandLineError("--scale-continuation cannot be combined with --beta-search or --beta-target"); CHKERRQ(ierr);
    }

    // output and logging need an output folder
    const ReadWriteFlags& w = this->m_ReadWriteFlags;
    if ((w.velocity || w.defgrad || w.detdefgrad || w.defmap || w.residual || w.timeseries || w.iterates)
        && this->m_FileNames.xfolder.empty()) {
        ierr = CommandLineError("--save needs an output folder (--output)"); CHKERRQ(ierr);
    }
    bool loggingenabled = false;
    for (int i = 0; i < NLOGFLAGS; ++i) {
        if (this->m_Log.enabled[i]) loggingenabled = true;
    }
    if (this->m_Log.enabled[LOGKSPRES] || this->m_Log.enabled[LOGRELKSPRES]) {
        if (this->m_Verbosity <= 1) this->m_Verbosity = 2;
    }
    if (loggingenabled && this->m_FileNames.xfolder.empty()) {
        ierr = CommandLineError("--log needs an output folder (--output)"); CHKERRQ(ierr);
    }
    // the output folder must exist before the solve (see OutputFolderError)
    if (!this->m_FileNames.xfolder.empty()) {
        const std::string msg = OutputFolderError(this->m_FileNames.xfolder);
        if (!msg.empty()) {ierr = CommandLineError(msg + " (--output " + this->m_FileNames.xfolder + ")"); CHKERRQ(ierr);}
    }

    if (this->m_PDESolver.rkorder != 2 && this->m_PDESolver.rkorder != 4) {
        ierr = CommandLineError("--rk-order must be 2 or 4, got " + std::to_string(this->m_PDESolver.rkorder)); CHKERRQ(ierr);
    }
    if (this->m_KrylovMethod.pctolscale < 0.0 || this->m_KrylovMethod.pctolscale >= 1.0) {
        ierr = CommandLineError("--pc-rtol-factor must be in [0, 1), got " + real(this->m_KrylovMethod.pctolscale)); CHKERRQ(ierr);
    }

    ierr = Assert(this->m_NumThreads > 0, "omp threads < 0"); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief setup options and accfft
 *******************************************************************/
PetscErrorCode RegOpt::DoSetup(bool dispteaser) {
    PetscErrorCode ierr = 0;
    std::stringstream ss;

    PetscFunctionBegin;

    this->Enter(__func__);

    ierr = this->InitializeFFT(); CHKERRQ(ierr);

    // display the options to the user
    if (dispteaser) {
        ierr = this->DisplayOptions(); CHKERRQ(ierr);
    }

    this->m_SetupDone = true;

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief preset solver parameters (--preset): the numbers of iterations
 * and the tolerances. Options given on the command line or in a config
 * file take precedence. The H1-type ("aggressive") and H2-type ("smooth")
 * presets have the same parameters; they differ only in the norm, which
 * they set only without --regularization (smooth: h2-norm; aggressive:
 * the default, an H1-type norm). --preset fast takes the fast parameters
 * for any norm. Previously, the presets overwrote --regularization (e.g.,
 * --preset fast turned h2-seminorm into h2-norm and failed for
 * h3-seminorm), --newton-rtol and the numbers of iterations, and the
 * smooth presets combined h2-norm with the penalty on div(v) of the
 * default (a model --regularization does not offer)
 *******************************************************************/
PetscErrorCode RegOpt::SetPresetParameters(const OptionTable& table) {
    PetscErrorCode ierr = 0;

    PetscFunctionBegin;

    this->Enter(__func__);

    const bool fast = this->m_OptPara.fastsolve || this->m_SolveType == FAST_AGG
                   || this->m_SolveType == FAST_SMOOTH;
    const bool smooth = this->m_SolveType == FAST_SMOOTH || this->m_SolveType == ACC_SMOOTH;

    if (smooth && !table.Given("--regularization")) {
        this->m_RegNorm.type = H2;
        this->m_RegModel = COMPRESSIBLE;
    }
    if (!table.Given("--krylov-forcing")) this->m_KrylovMethod.fseqtype = QDFS;
    if (!table.Given("--krylov-max-iter")) this->m_KrylovMethod.maxiter = fast ? 5 : 50;
    if (!table.Given("--newton-max-iter")) this->m_OptPara.maxiter = fast ? 20 : 50;
    if (!table.Given("--presolve-max-iter")) this->m_OptPara.presolvemaxit = fast ? 10 : 20;
    if (!table.Given("--newton-rtol")) this->m_OptPara.tol[2] = fast ? 5E-2 : 1E-2;
    if (!table.Given("--presolve-rtol")) this->m_OptPara.presolvetol[2] = fast ? 5E-1 : 1E-1;
    // the presets set the numbers of iterations: reaching them counts as converged
    this->m_OptPara.maxiterset = true;

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief display registration options
 *******************************************************************/
ScalarType RegOpt::GetBetaMinParaCont() {
    if (this->m_RegNorm.type == H1) {
        return this->m_ParaCont.betavminh1;
    } else if (this->m_RegNorm.type == H2) {
        return this->m_ParaCont.betavminh2;
    } else if (this->m_RegNorm.type == H2SN) {
        return this->m_ParaCont.betavminh2;
    } else if (this->m_RegNorm.type == H1SN) {
        return this->m_ParaCont.betavminh1;
    } else { return 1E-9; }
}




/********************************************************************
 * @brief set up grid continuation
 *******************************************************************/
PetscErrorCode RegOpt::SetupGridCont() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

#if defined(REG_HAS_CUDA)
    ierr = DbgMsg("Grid continuation not implemented for GPU"); CHKERRQ(ierr);
#else
    IntType nxmin, nxi, nl, ng, nalloc;
    int nx[3], isize[3], istart[3], ostart[3], osize[3];
    IntType nlevels, level, j;
    ScalarType value;


    // compute number of levels
    nxmin = this->m_Domain.nx[0];
    for (IntType i = 1; i < 3; ++i) {
        nxi = this->m_Domain.nx[i];
        nxmin = nxmin < nxi ? nxmin : nxi;
    }

    nlevels  = static_cast<int>(std::ceil(PetscLog2Real(static_cast<ScalarType>(nxmin))));
    nlevels -= static_cast<int>(this->m_GridCont.minlevels);
    ierr = Assert(nlevels > 0, "error in size"); CHKERRQ(ierr);
    this->m_GridCont.nlevels = nlevels;

    // allocate arrays for sizes
    this->m_GridCont.nx.resize(nlevels);        ///< grid size per level
    this->m_GridCont.isize.resize(nlevels);     ///< grid size per level (spatial domain)
    this->m_GridCont.istart.resize(nlevels);    ///< start index per level (spatial domain)
    this->m_GridCont.osize.resize(nlevels);     ///< grid size per level (spectral domain)
    this->m_GridCont.ostart.resize(nlevels);    ///< start index per level (spectral domain)

    for (IntType i = 0; i < nlevels; ++i) {
        this->m_GridCont.nx[i].resize(3);
        this->m_GridCont.istart[i].resize(3);
        this->m_GridCont.isize[i].resize(3);
        this->m_GridCont.ostart[i].resize(3);
        this->m_GridCont.osize[i].resize(3);
    }

    this->m_GridCont.nl.resize(nlevels);    ///< local points (MPI task) per level
    this->m_GridCont.ng.resize(nlevels);   ///< global points per level
    this->m_GridCont.nalloc.resize(nlevels);    ///< alloc size in fourier domain

    level = 0;
    while (level < nlevels) {
        j = nlevels-(level+1);
        nl = 1;  // reset local size
        ng = 1;  // reset global size

        // compute number of grid points for current level
        for (IntType i = 0; i < 3; ++i) {
            if (level == 0) {
                this->m_GridCont.nx[j][i] = this->m_Domain.nx[i];
            } else {
                value = static_cast<ScalarType>(this->m_GridCont.nx[j+1][i]);
                this->m_GridCont.nx[j][i] = static_cast<IntType>(std::ceil(value/2.0));
            }

            // compute global size
            ng *= this->m_GridCont.nx[j][i];
            nx[i] = static_cast<int>(this->m_GridCont.nx[j][i]);
        }

        this->m_GridCont.ng[j] = ng;  // set global size

        // get the local sizes
        nalloc = accfft_local_size_dft_r2c_t<ScalarType>(nx, isize, istart, osize, ostart, this->m_Domain.mpicomm);
        this->m_GridCont.nalloc[j] = nalloc;

        // compute local sizes
        for (IntType i = 0; i < 3; ++i) {
            // compute number of local points
            nl *= static_cast<IntType>(isize[i]);

            // sizes in spatial domain
            this->m_GridCont.isize[j][i] = static_cast<IntType>(isize[i]);
            this->m_GridCont.istart[j][i] = static_cast<IntType>(istart[i]);

            // sizes in spectral domain
            this->m_GridCont.osize[j][i] = static_cast<IntType>(osize[i]);
            this->m_GridCont.ostart[j][i] = static_cast<IntType>(ostart[i]);
        }

        this->m_GridCont.nl[j] = nl;  // set local size

        nxmin = nx[0];
        for (IntType i = 1; i < 3; ++i) {
            nxi = nx[i];
            nxmin = nxmin < nxi ? nxmin : nxi;
        }
        if (nxmin >= this->m_GridCont.nxmin) {
            this->m_GridCont.minlevel = j;
        }
        ++level;  // increment
    }
#endif

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief this function allows users to reset the distance measure;
 * the distance measure will be deallocated and re-allocated
 * using defined type
 *******************************************************************/
PetscErrorCode RegOpt::ResetDM(DMType type) {
    PetscErrorCode ierr = 0;

    this->m_Distance.type = type;
    this->m_Distance.reset = true;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief display registration options
 *******************************************************************/
PetscErrorCode RegOpt::DisplayOptions() {
    PetscErrorCode ierr;
    int rank, indent, align;
    std::string line;
    bool newtontype;

    PetscFunctionBegin;

    this->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    indent = 40;
    align = 30;
    line = std::string(this->m_LineLength, '-');

    // display the parameters (only on rank 0)
    if (rank == 0) {
        std::cout << std::endl;
        std::cout << line << std::endl;
        std::cout << " CLAIRE: Constrained Large Deformation Diffeomorphic Registration" << std::endl;
        std::cout << line << std::endl;
        std::time_t result = std::time(NULL);
#ifdef GIT_VERSION
        std::cout << " Version " << TO_STR(GIT_VERSION) << " " << std::asctime(std::localtime(&result));
#else
        std::cout << " " << std::asctime(std::localtime(&result));
#endif
#ifdef REG_HAS_CUDA
        std::cout << " compiled for GPU" << std::endl;
#endif
        std::cout << line << std::endl;
        std::cout << " problem setup" << std::endl;
        std::cout << line << std::endl;
        std::cout << std::left << std::setw(indent) << " precision"
#if defined(PETSC_USE_REAL_SINGLE)
                  << "single" << std::endl;
#else
                  << "double" << std::endl;
#endif
        if (this->m_Domain.nc == 1) {
            std::cout << std::left << std::setw(indent) << " problem dimensions"
                      << "(nx1,nx2,nx3,nt)=(" << this->m_Domain.nx[0] << ","
                      <<  this->m_Domain.nx[1] << ","
                      <<  this->m_Domain.nx[2] << ","
                      <<  this->m_Domain.nt << ")" << std::endl;
        } else {
            std::cout << std::left << std::setw(indent) << " problem dimensions"
                      << "(nx1,nx2,nx3,nc,nt)=(" << this->m_Domain.nx[0] << ","
                      <<  this->m_Domain.nx[1] << ","
                      <<  this->m_Domain.nx[2] << ","
                      <<  this->m_Domain.nc << ","
                      <<  this->m_Domain.nt << ")" << std::endl;
        }
        std::cout << std::left << std::setw(indent) <<" network dimensions"
                  << this->m_CartGridDims[0] << "x"
                  << this->m_CartGridDims[1] << std::endl;
        std::cout << std::left << std::setw(indent) << " threads"
                  << omp_get_max_threads() << std::endl;
        std::cout << std::left << std::setw(indent) << " (ng,nl)"
                  << "(" << this->m_Domain.ng
                  << "," << this->m_Domain.nl << ")" << std::endl;

        std::cout << line << std::endl;
        std::cout << " parameters" << std::endl;
        std::cout << line << std::endl;

        // display distance measure
        std::cout << std::left << std::setw(indent) <<" distance measure";

        switch (this->m_Distance.type) {
            case SL2:
            {
                std::cout << "squared l2-distance" << std::endl;
                break;
            }
            case NCC:
            {
                std::cout << "normalized cross-correlation" << std::endl;
                break;
            }
            case SL2AUX:
            {
                std::cout << "squared l2-distance measure for coupling" << std::endl;
                break;
            }
            default:
            {
                ierr = ThrowError("selected distance measure not implemented"); CHKERRQ(ierr);
                break;
            }
        }

        //std::stringstream objwts;
        //std::copy(this->m_ObjWts.begin(), this->m_ObjWts.end(), std::ostream_iterator<ScalarType>(objwts, ","));
        //std::cout << std::left << std::setw(indent) << " objective function weights"
        //          << objwts.str().c_str() << std::endl;

        // display distance measure
        std::cout << std::left << std::setw(indent) <<" regularization model v";
        if ((this->m_ParaCont.strategy == PCONTBINSEARCH) || (this->m_ParaCont.strategy == PCONTREDUCESEARCH)) {
            switch (this->m_RegNorm.type) {
                case L2:
                {
                    std::cout << "l2-norm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                case H1:
                {
                    std::cout << "h1-norm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                case H2:
                {
                    std::cout << "h2-norm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                case H3:
                {
                    std::cout << "h3-norm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                case H1SN:
                {
                    std::cout << "h1-seminorm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                case H2SN:
                {
                    std::cout << "h2-seminorm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                case H3SN:
                {
                    std::cout << "h3-seminorm (regularization parameter beta estimated)" << std::endl;
                    break;
                }
                default:
                {
                    ierr = ThrowError("regularization model not implemented"); CHKERRQ(ierr);
                    break;
                }
            }

            // display parameters and tolerances
            std::cout << std::left << std::setw(indent) << " parameter continuation";
            if (this->m_ParaCont.strategy == PCONTBINSEARCH) {
                std::cout << "binary search" << std::endl;
            } else if (this->m_ParaCont.strategy == PCONTREDUCESEARCH) {
                std::cout << "search by reduction" << std::endl;
            }
            else if (this->m_ParaCont.strategy == PCONTBINSEARCH2D) {
                std::cout << "2D binary search" << std::endl;
            }
            std::cout << std::left << std::setw(indent) << " "
                      << std::setw(align) << "bound det(grad(y))"
                      << this->m_Monitor.detdgradbound << std::endl;
        } else {
            switch (this->m_RegNorm.type) {
                case L2:
                {
                    std::cout   << std::scientific << "l2-norm (beta="
                                << this->m_RegNorm.beta[0]
                                << ")" << std::endl;
                    break;
                }
                case H1:
                {
                    std::cout   << std::scientific << "h1-norm (beta="
                                << this->m_RegNorm.beta[0]
                                << ", " << this->m_RegNorm.beta[1]
                                << ") " << std::endl;
                    break;
                }
                case H2:
                {
                    std::cout   << std::scientific << "h2-norm (beta="
                                << this->m_RegNorm.beta[0]
                                << ", " << this->m_RegNorm.beta[1]
                                << ")" << std::endl;
                    break;
                }
                case H3:
                {
                    std::cout   << std::scientific << "h3-norm (beta="
                                << this->m_RegNorm.beta[0]
                                << ", " << this->m_RegNorm.beta[1]
                                << ")" << std::endl;
                    break;
                }
                case H1SN:
                {
                    std::cout   << std::scientific <<  "h1-seminorm (beta="
                                <<  this->m_RegNorm.beta[0]
                                << ")" << std::endl;
                    break;
                }
                case H2SN:
                {
                    std::cout   << std::scientific << "h2-seminorm (beta="
                                << this->m_RegNorm.beta[0]
                                << ")" << std::endl;
                    break;
                }
                case H3SN:
                {
                    std::cout   << std::scientific << "h3-seminorm (beta="
                                << this->m_RegNorm.beta[0]
                                << ")" << std::endl;
                    break;
                }
                default: {ierr = ThrowError("regularization model not implemented"); CHKERRQ(ierr); break;}
            }

            // display parameters and tolerances
            std::cout << std::left << std::setw(indent) <<" parameter continuation";
            if (this->m_ParaCont.strategy == PCONTINUATION or this->m_ParaCont.strategy == PCONTINUATION2D) {
                std::cout << "enabled" << std::endl;
            } else if (this->m_ParaCont.strategy == PCONTOFF) {
                std::cout << "disabled" << std::endl;
            }
        }

        if (this->m_RegModel == reg::RELAXEDSTOKES) {
            // display regularization model
            std::cout << std::left << std::setw(indent) << " regularization model w";
            std::cout << "h1-seminorm (betaw="
                      << this->m_RegNorm.beta[2]<< ")" << std::endl;
        }

        // display regularization model
        std::cout << std::left << std::setw(indent) << " pde solver (hyperbolic)";
        switch (this->m_PDESolver.type) {
            case RK2:
            {
                std::cout << "2nd order RK method" << std::endl;
                break;
            }
            case RK2A:
            {
                std::cout << "antisymmetric 2nd order RK method" << std::endl;
                break;
            }
            case SL:
            {
                std::cout << "semi-lagrangian method" << std::endl;
                break;
            }
            default:
            {
                ierr = ThrowError("solver not implemented"); CHKERRQ(ierr);
                break;
            }
        }

        // display type of optimization method
        newtontype = false;
        std::cout << std::left << std::setw(indent) << " optimization method";
        switch (this->m_OptPara.method) {
            case GRADDESCENT:
            {
                std::cout << "preconditioned gradient descent method" << std::endl;
                break;
            }
            case FULLNEWTON:
            {
                std::cout << "newton method" << std::endl;
                newtontype = true;
                break;
            }
            case GAUSSNEWTON:
            {
                std::cout << "gauss-newton method" << std::endl;
                newtontype = true;
                break;
            }
            default:
            {
                ierr = ThrowError("optimization method not implemented"); CHKERRQ(ierr);
                break;
            }
        }

        std::cout << std::left << std::setw(indent) << " convergence tolerances";
        if (this->m_OptPara.stopcond == GRAD) {
            std::cout <<  std::setw(align) << "||g(v)||/||g(v0)|| <= tol"
                      << this->m_OptPara.tol[2] << std::endl;

        } else if (this->m_OptPara.stopcond == GRADOBJ) {
            std::cout <<  std::setw(align) << "|dJ|/|1+J| <= tol"
                      << this->m_OptPara.tol[2] << std::endl;
            std::cout << std::left << std::setw(indent) << " "
                      << std::setw(align) << "||g(v)||/|1+J| <= sqrt(tol)"
                      << std::sqrt(this->m_OptPara.tol[2]) << std::endl;
            std::cout << std::left << std::setw(indent) << " "
                      << std::setw(align) << "||dx||/(1+||x||) <= sqrt(tol)"
#if __cplusplus > 199711L
                      << std::cbrt(this->m_OptPara.tol[2]) << std::endl;
#else
                      << std::pow(this->m_OptPara.tol[2],1.0/3.0) << std::endl;
#endif
        }
        std::cout << std::left << std::setw(indent) << " "
                  << std::setw(align) << "||g(v)|| <= tol"
                  << this->m_OptPara.tol[0] << std::endl;

        std::cout << std::left << std::setw(indent) << " "
                  << std::setw(align) << "max newton iterations"
                  << this->m_OptPara.maxiter << std::endl;

        std::cout << std::left << std::setw(indent) << " linesearch";
        switch (this->m_OptPara.glmethod) {
            case NOGM:
                std::cout << std::setw(align) << "none" << std::endl;
                break;
            case ARMIJOLS:
                std::cout << std::setw(align) << "armijo" << std::endl;
                break;
            case MTLS:
                std::cout << std::setw(align) << "more thuente" << std::endl;
                break;
            case GPCGLS:
                std::cout << std::setw(align) << "gradient projection cg" << std::endl;
                break;
            case IPMLS:
                std::cout << std::setw(align) << "interior point method" << std::endl;
                break;
            default:
                ierr = ThrowError("globalization method not defined"); CHKERRQ(ierr);
        }

        // display parameters for newton type optimization methods
        if (newtontype) {
            std::cout << std::left << std::setw(indent)
                      << " hessian system"
                      << std::setw(align) << "solver";

            switch (this->m_KrylovMethod.solver) {
                case PCG:
                    this->m_KrylovMethod.name = "PCG";
                    break;
                case FCG:
                    this->m_KrylovMethod.name = "FPCG";
                    break;
                case GMRES:
                    this->m_KrylovMethod.name = "GMRES";
                    break;
                case FGMRES:
                    this->m_KrylovMethod.name = "FGMRES";
                    break;
                default:
                    ierr = ThrowError("solver not defined"); CHKERRQ(ierr);
                    break;
            }

            std::cout << this->m_KrylovMethod.name << std::endl;

            std::cout << std::left << std::setw(indent) <<" "
                      << std::setw(align) << "forcing sequence";

            switch (this->m_KrylovMethod.fseqtype) {
                case NOFS:
                {
                    std::cout << std::setw(align) << "disabled" << std::endl;
                    std::cout << std::left << std::setw(indent) << " "
                              << std::setw(align) << "absolute"
                              << this->m_KrylovMethod.tol[0] << std::endl;
                    std::cout << std::left << std::setw(indent) << " "
                              << std::setw(align) << "relative"
                              << this->m_KrylovMethod.tol[1] << std::endl;
                    break;
                }
                case QDFS:
                {
                    std::cout << "quadratic" << std::endl;
                    break;
                }
                case SLFS:
                {
                    std::cout << "superlinear" << std::endl;
                    break;
                }
                default:
                {
                    ierr = ThrowError("forcing sequence not implemented"); CHKERRQ(ierr);
                    break;
                }
            }

            std::cout << std::left << std::setw(indent) << " "
                      << std::setw(align) << "max krylov iterations"
                      << this->m_KrylovMethod.maxiter << std::endl;

            bool twolevel = false;
            std::cout << std::left << std::setw(indent) << " "
                      << std::setw(align) << "preconditioner";

            switch (this->m_KrylovMethod.pctype) {
                case INVREG:
                {
                    std::cout << "regularization operator" << std::endl;
                    break;
                }
                case TWOLEVEL:
                {
                    std::cout << "2-level multigrid" << std::endl;
                    twolevel = true;
                    break;
                }
                case H0:
                {
                    std::cout << "H(v=0)^-1" << std::endl;
                    twolevel = true;
                    break;
                }
                case H0MG:
                {
                    std::cout << "H(v=0)^-1 (multi-grid)" << std::endl;
                    twolevel = true;
                    break;
                }
                case SYMMG:
                {
                    std::cout << "2 level (multi-grid) with default MatVec" << std::endl;
                    twolevel = true;
                    break;
                }
                case NOPC:
                {
                    std::cout << "none" << std::endl;
                    break;
                }
                default:
                {
                    ierr = ThrowError("preconditioner not defined"); CHKERRQ(ierr);
                    break;
                }
            }

            if (twolevel) {
                std::cout << std::left << std::setw(indent) << " "
                          << std::setw(align) << "solver (preconditioner)";

                switch (this->m_KrylovMethod.pcsolver) {
                    case PCG:
                    {
                        this->m_KrylovMethod.pcname = "PCG";
                        break;
                    }
                    case FCG:
                    {
                        this->m_KrylovMethod.pcname = "FPCG";
                        break;
                    }
                    case GMRES:
                    {
                        this->m_KrylovMethod.pcname = "GMRES";
                        break;
                    }
                    case FGMRES:
                    {
                        this->m_KrylovMethod.pcname = "FGMRES";
                        break;
                    }
                    case CHEB:
                    {
                        this->m_KrylovMethod.pcname = "CHEB";
                        break;
                    }
                    default:
                    {
                        ierr = ThrowError("solver not defined"); CHKERRQ(ierr);
                        break;
                    }
                }
                std::cout << this->m_KrylovMethod.pcname << std::endl;
            }
/*          std::cout << std::left << std::setw(indent) <<" "
                      << std::setw(align) <<"divergence"
                      << this->m_KrylovMethod.tol[2] << std::endl;*/
        }
        std::cout << line << std::endl;
    }

    this->Exit(__func__);

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief compute sizes
 *******************************************************************/
PetscErrorCode RegOpt::GetSizes(IntType* nx, IntType& nl, IntType& ng) {
    PetscErrorCode ierr = 0;
#ifdef REG_HAS_CUDA
    size_t nxi[3], isize[3], istart[3], osize[3], ostart[3];
#else
    int nxi[3], isize[3], istart[3], osize[3], ostart[3];
#endif

    PetscFunctionBegin;

    this->Enter(__func__);

    ierr = Assert(nx[0] > 0, "error in size"); CHKERRQ(ierr);
    ierr = Assert(nx[1] > 0, "error in size"); CHKERRQ(ierr);
    ierr = Assert(nx[2] > 0, "error in size"); CHKERRQ(ierr);

    nxi[0] = static_cast<int>(nx[0]);
    nxi[1] = static_cast<int>(nx[1]);
    nxi[2] = static_cast<int>(nx[2]);

#ifdef REG_HAS_CUDA
    MPIcuFFT<ScalarType>::getSizes(nxi, isize, istart, osize, ostart);
#else
    accfft_local_size_dft_r2c_t<ScalarType>(nxi, isize, istart, osize, ostart, this->m_Domain.mpicomm);
#endif

    nl = 1; ng = 1;
    for (int i = 0; i < 3; ++i) {
        ng *= static_cast<IntType>(nx[i]);
        nl *= static_cast<IntType>(isize[i]);
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute sizes
 *******************************************************************/
PetscErrorCode RegOpt::GetSizes(IntType* nx, IntType* istart, IntType* isize) {
    PetscErrorCode ierr = 0;
#ifdef REG_HAS_CUDA
    size_t nxi[3], isizei[3], istarti[3], osize[3], ostart[3];
#else
    int nxi[3], isizei[3], istarti[3], osize[3], ostart[3];
#endif
    PetscFunctionBegin;

    this->Enter(__func__);

    ierr = Assert(nx[0] > 0, "error in size"); CHKERRQ(ierr);
    ierr = Assert(nx[1] > 0, "error in size"); CHKERRQ(ierr);
    ierr = Assert(nx[2] > 0, "error in size"); CHKERRQ(ierr);

    nxi[0] = static_cast<int>(nx[0]);
    nxi[1] = static_cast<int>(nx[1]);
    nxi[2] = static_cast<int>(nx[2]);

#ifdef REG_HAS_CUDA
    MPIcuFFT<ScalarType>::getSizes(nxi, isizei, istarti, osize, ostart);
#else
    accfft_local_size_dft_r2c_t<ScalarType>(nxi, isizei, istarti, osize, ostart, this->m_Domain.mpicomm);
#endif

    for (int i = 0; i < 3; ++i) {
        isize[i] = static_cast<IntType>(isizei[i]);
        istart[i] = static_cast<IntType>(istarti[i]);
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief compute weight for FFT
 *******************************************************************/
ScalarType RegOpt::ComputeFFTScale() {
    ScalarType scale = 1.0;
    for (int i = 0; i < 3; ++i) {
        scale *= static_cast<ScalarType>(this->m_Domain.nx[i]);
    }
    return 1.0/scale;
}




/********************************************************************
 * @brief resets all timers
 *******************************************************************/
PetscErrorCode RegOpt::ResetTimers() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

    if (this->m_Verbosity > 2) {
        ierr = DbgMsg("resetting timers"); CHKERRQ(ierr);
    }

#ifdef ZEITGEIST
    for (auto zg : ZeitGeist::zgMap()) {
      zg.second.Reset();
    }
#endif

    for (int i = 0; i < NTIMERS; ++i) {
        if (i != FFTSETUP) {
            for (int j = 0; j < NVALTYPES; ++j) {
                this->m_Timer[i][j] = 0.0;
            }
        }
        this->m_TimerIsRunning[i] = false;
        this->m_TempTimer[i] = 0.0;
    }

    for (int i = 0; i < NFFTTIMERS; ++i) {
        for (int j = 0; j < NVALTYPES; ++j) {
            this->m_FFTTimers[i][j] = 0.0;
        }
    }
    this->m_FFTAccumTime = 0.0;

    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < NVALTYPES; ++j) {
            this->m_InterpTimers[i][j] = 0.0;
        }
    }
    this->m_IPAccumTime = 0.0;



    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief resets timer
 *******************************************************************/
PetscErrorCode RegOpt::ResetTimer(TimerType id) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

    for (int j = 0; j < NVALTYPES; ++j) {
        this->m_Timer[id][j] = 0.0;
    }
    this->m_TimerIsRunning[id] = false;
    this->m_TempTimer[id] = 0.0;

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief start the timer (checks if running)
 *******************************************************************/
PetscErrorCode RegOpt::StartTimer(TimerType id) {
    PetscErrorCode ierr = 0;
    std::string msg;

    PetscFunctionBegin;

    this->Enter(__func__);

    msg = "fatal error: timer has already been started";
    ierr = Assert(this->m_TimerIsRunning[id] == false, msg); CHKERRQ(ierr);

    this->m_TempTimer[id] = -MPI_Wtime();
    this->m_TimerIsRunning[id] = true;

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief time of a running timer (error if it is not running)
 *******************************************************************/
PetscErrorCode RegOpt::GetTimer(TimerType id, double& val) {
    PetscErrorCode ierr = 0;
    std::string msg;

    PetscFunctionBegin;

    this->Enter(__func__);

    msg = "fatal error: timer has not been started";
    ierr = Assert(this->m_TimerIsRunning[id], msg); CHKERRQ(ierr);

    double tmp = this->m_TempTimer[id] + MPI_Wtime();
    val = this->m_Timer[id][LOG] + tmp;


    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief stop setup timer (checks if running)
 *******************************************************************/
PetscErrorCode RegOpt::StopTimer(TimerType id) {
    PetscErrorCode ierr = 0;
    std::string msg;

    PetscFunctionBegin;

    this->Enter(__func__);

    msg = "fatal error: timer has not been started";
    ierr = Assert(this->m_TimerIsRunning[id], msg); CHKERRQ(ierr);

    this->m_TempTimer[id] += MPI_Wtime();
    this->m_Timer[id][LOG] += this->m_TempTimer[id];

    // tell the world that we stop the timer
    this->m_TimerIsRunning[id] = false;

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}





/********************************************************************
 * @brief process the timers
 *******************************************************************/
PetscErrorCode RegOpt::ProcessTimers() {
    PetscErrorCode ierr = 0;
    int rval, rank, nproc;
    double *fftall = NULL, *interpall = NULL, *ttsall = NULL;
    double ival = 0.0, xval = 0.0, ivalsum = 0.0;

    PetscFunctionBegin;

    this->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &nproc);

    for (int id = 0; id < NTIMERS; ++id) {
        // remember input value
        ival = this->m_Timer[id][LOG];

        // get maximal execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_MIN, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_Timer[id][MIN] = xval;

        // get maximal execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_Timer[id][MAX] = xval;

        // get mean execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_SUM, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_Timer[id][AVG] = xval;

        if (rank == 0) {
            this->m_Timer[id][AVG] /= static_cast<double>(nproc);
        }
    }


    ivalsum = 0.0;
    for (int i = 0; i < NFFTTIMERS; ++i) {
        // remember input value
        ival = this->m_FFTTimers[i][LOG];

        if ((i == FFTTRANSPOSE) || (i == FFTEXECUTE) || (i == FFTHADAMARD)){
            ivalsum += ival;
        }

        // get maximal execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_MIN, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_FFTTimers[i][MIN] = xval;

        // get maximal execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_FFTTimers[i][MAX] = xval;

        // get mean execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_SUM, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_FFTTimers[i][AVG] = xval;

        if (rank == 0) {
            this->m_FFTTimers[i][AVG] /= static_cast<double>(nproc);
        }
    }

    // get max of accumulated time accross all procs
    rval = MPI_Reduce(&ivalsum, &xval, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
    ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
    this->m_FFTAccumTime = xval;


    ivalsum = 0.0;
    for (int i = 0; i < 4; ++i) {
        // remember input value
        ival = this->m_InterpTimers[i][LOG];
        ivalsum += ival;

        // get maximal execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_MIN, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_InterpTimers[i][MIN] = xval;

        // get maximal execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_InterpTimers[i][MAX] = xval;

        // get mean execution time
        rval = MPI_Reduce(&ival, &xval, 1, MPI_DOUBLE, MPI_SUM, 0, PETSC_COMM_WORLD);
        ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
        this->m_InterpTimers[i][AVG] = xval;

        if (rank == 0) {
            this->m_InterpTimers[i][AVG] /= static_cast<double>(nproc);
        }
    }

    // get the timings that correspond to the slowest proc
    if (rank == 0) {
        try {ttsall = new double[nproc];}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
        try {fftall = new double[nproc];}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
        try {interpall = new double[nproc];}
        catch (std::bad_alloc& err) {
            ierr = reg::ThrowError(err); CHKERRQ(ierr);
        }
    }

    ival = this->m_Timer[FFTSELFEXEC][LOG];
    rval = MPI_Gather(&ival, 1, MPI_DOUBLE, fftall, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);

    ival = this->m_Timer[IPSELFEXEC][LOG];
    rval = MPI_Gather(&ival, 1, MPI_DOUBLE, interpall, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);

    ival = this->m_Timer[T2SEXEC][LOG];
    rval = MPI_Gather(&ival, 1, MPI_DOUBLE, ttsall, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);

    this->m_TTSSlowest = 0.0;
    if (rank == 0) {
        for (int i = 0; i < nproc; ++i) {
            if (this->m_TTSSlowest < ttsall[i]) {
                this->m_IPSlowest  = interpall[i];
                this->m_FFTSlowest = fftall[i];
                this->m_TTSSlowest = ttsall[i];
                this->m_IDSlowest  = i;
            }
        }
    }


    // get max of accumulated time accross all procs
    rval = MPI_Reduce(&ivalsum, &xval, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
    ierr = Assert(rval == MPI_SUCCESS, "mpi reduce returned error"); CHKERRQ(ierr);
    this->m_IPAccumTime = xval;

    if (ttsall != NULL) {delete [] ttsall; ttsall = NULL;}
    if (fftall != NULL) {delete [] fftall; fftall = NULL;}
    if (interpall != NULL) {delete [] interpall; interpall = NULL;}


    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief resets counters
 *******************************************************************/
PetscErrorCode RegOpt::ResetCounters() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

    if (this->m_Verbosity > 2) {
        ierr = DbgMsg("resetting counters"); CHKERRQ(ierr);
    }
    for (int i = 0; i < NCOUNTERS; ++i) {
        this->m_Counter[i] = 0;
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief resets counter
 *******************************************************************/
PetscErrorCode RegOpt::ResetCounter(CounterType id) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

    this->m_Counter[id] = 0;

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write log results to file
 *******************************************************************/
PetscErrorCode RegOpt::WriteLogFile(bool coarse) {
    PetscErrorCode ierr = 0;

    if (coarse) {
        this->m_PostFix = "_coarse";
    } else {
        this->m_PostFix = "";
    }

    if (this->m_Log.enabled[LOGLOAD]) {
        ierr = this->WriteWorkLoadLog(); CHKERRQ(ierr);
    }

    if (this->m_Log.enabled[LOGKSPRES]) {
        ierr = this->WriteKSPLog(false); CHKERRQ(ierr);
    }
    
    if (this->m_Log.enabled[LOGRELKSPRES]) {
        ierr = this->WriteKSPLog(true); CHKERRQ(ierr);
    }

    if (this->m_Log.enabled[LOGCONV] || this->m_Log.enabled[LOGDIST] || this->m_Log.enabled[LOGGRAD]) {
        ierr = this->WriteConvergenceLog(); CHKERRQ(ierr);
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write log file for workload
 *******************************************************************/
PetscErrorCode RegOpt::WriteWorkLoadLog() {
    PetscErrorCode ierr = 0;
    std::string fn, path;
    std::ofstream logwriter;
    int rank;
    PetscFunctionBegin;

    this->Enter(__func__);

    // get rank
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    path = this->m_FileNames.xfolder;

    // write out logfile
    if (rank == 0) {
        fn = path + "registration-performance" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
//        std::cout << std::endl;
//        ierr = this->WriteWorkLoadLog(std::cout); CHKERRQ(ierr);
//        std::cout << std::endl;
        ierr = this->WriteWorkLoadLog(logwriter); CHKERRQ(ierr);
        logwriter.close();
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief write log file for workload
 *******************************************************************/
PetscErrorCode RegOpt::WriteWorkLoadLog(std::ostream& logwriter) {
    PetscErrorCode ierr = 0;
    std::string line, path;
    int rank, nproc, count = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

    // get rank
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &nproc);

    line = std::string(this->m_LineLength, '-');
    path = this->m_FileNames.xfolder;

    // write out logfile
    if (rank == 0) {
        std::time_t result = std::time(NULL);
        logwriter << "# run finished on " << std::asctime(std::localtime(&result));
#ifdef GIT_VERSION
        logwriter << "# git version " << TO_STR(GIT_VERSION) << std::endl;
#endif
        logwriter << "# problem size (nx1,nx2,nx3,nc,nt,nl,ng)=("
                  << this->m_Domain.nx[0] << ","
                  << this->m_Domain.nx[1] << ","
                  << this->m_Domain.nx[2] << ","
                  << this->m_Domain.nc << ","
                  << this->m_Domain.nt << ","
                  << this->m_Domain.nl << ","
                  << this->m_Domain.ng << ")"
                  << std::endl;

        logwriter << "# processors " << nproc
                  << " " << this->m_CartGridDims[0]
                  << "x" << this->m_CartGridDims[1] << std::endl;
        logwriter << "# eventname count minp maxp avgp maxp_by_count" << std::endl;

        count = 1;
        logwriter << "\"time to solution\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[T2SEXEC][MIN]
                  << " " << this->m_Timer[T2SEXEC][MAX]
                  << " " << this->m_Timer[T2SEXEC][AVG]
                  << " " << this->m_Timer[T2SEXEC][MAX]
                  << std::endl;

        ierr = Assert(this->m_Counter[PDESOLVE] > 0, "bug in counter"); CHKERRQ(ierr);
        count = this->m_Counter[PDESOLVE];
        count = count > 0 ? count : 1;
        logwriter << "\"pde solves\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[PDEEXEC][MIN]
                  << " " << this->m_Timer[PDEEXEC][MAX]
                  << " " << this->m_Timer[PDEEXEC][AVG]
                  << " " << this->m_Timer[PDEEXEC][MAX] / static_cast<double>(count)
                  << std::endl;

        count = this->m_Counter[OBJEVAL];
        count = count > 0 ? count : 1;
        logwriter << "\"objective eval\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[OBJEXEC][MIN]
                  << " " << this->m_Timer[OBJEXEC][MAX]
                  << " " << this->m_Timer[OBJEXEC][AVG]
                  << " " << this->m_Timer[OBJEXEC][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[GRADEVAL];
        count = count > 0 ? count : 1;
        logwriter << "\"gradient eval\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[GRADEXEC][MIN]
                  << " " << this->m_Timer[GRADEXEC][MAX]
                  << " " << this->m_Timer[GRADEXEC][AVG]
                  << " " << this->m_Timer[GRADEXEC][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[HESSMATVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"hessian matvec\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[HMVEXEC][MIN]
                  << " " << this->m_Timer[HMVEXEC][MAX]
                  << " " << this->m_Timer[HMVEXEC][AVG]
                  << " " << this->m_Timer[HMVEXEC][MAX] / static_cast<double>(count)
                  << std::endl;


        // if time has been logged
        count = this->m_Counter[PCMATVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"precond matvec (setup)\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[PMVSETUP][MIN]
                  << " " << this->m_Timer[PMVSETUP][MAX]
                  << " " << this->m_Timer[PMVSETUP][AVG]
                  << " " << this->m_Timer[PMVSETUP][MAX] / static_cast<double>(count)
                  << std::endl;


        // if time has been logged
        count = this->m_Counter[PCMATVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"precond matvec (exec)\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[PMVEXEC][MIN]
                  << " " << this->m_Timer[PMVEXEC][MAX]
                  << " " << this->m_Timer[PMVEXEC][AVG]
                  << " " << this->m_Timer[PMVEXEC][MAX] / static_cast<double>(count)
                  << std::endl;

        count = this->m_Counter[FFT];
        count = count > 0 ? count : 1;
        logwriter << "\"fft selfexec\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[FFTSELFEXEC][MIN]
                  << " " << this->m_Timer[FFTSELFEXEC][MAX]
                  << " " << this->m_Timer[FFTSELFEXEC][AVG]
                  << " " << this->m_Timer[FFTSELFEXEC][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[FFT];
        count = count > 0 ? count : 1;
        logwriter << "\"fft accumulated\""
                  << " " << count << std::scientific
                  << " " << 0.0
                  << " " << this->m_FFTAccumTime
                  << " " << 0.0
                  << " " << this->m_FFTAccumTime / static_cast<double>(count)
                  << std::endl;

        count = 1;
        logwriter << "\"fft setup\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[FFTSETUP][MIN]
                  << " " << this->m_Timer[FFTSETUP][MAX]
                  << " " << this->m_Timer[FFTSETUP][AVG]
                  << " " << this->m_Timer[FFTSETUP][MAX] / static_cast<double>(count)
                  << std::endl;

        count = this->m_Counter[FFT];
        count = count > 0 ? count : 1;
        logwriter << "\"fft communication\""
                  << " " << count << std::scientific
                  << " " << this->m_FFTTimers[FFTCOMM][MIN]
                  << " " << this->m_FFTTimers[FFTCOMM][MAX]
                  << " " << this->m_FFTTimers[FFTCOMM][AVG]
                  << " " << this->m_FFTTimers[FFTCOMM][MAX] / static_cast<double>(count)
                  << std::endl;

        count = this->m_Counter[FFT];
        count = count > 0 ? count : 1;
        logwriter << "\"fft execution\""
                  << " " << count << std::scientific
                  << " " << this->m_FFTTimers[FFTEXECUTE][MIN]
                  << " " << this->m_FFTTimers[FFTEXECUTE][MAX]
                  << " " << this->m_FFTTimers[FFTEXECUTE][AVG]
                  << " " << this->m_FFTTimers[FFTEXECUTE][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[IP] + 3*this->m_Counter[IPVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"interp selfexec\""
                  << " " << count << std::scientific
                  << " " << this->m_Timer[IPSELFEXEC][MIN]
                  << " " << this->m_Timer[IPSELFEXEC][MAX]
                  << " " << this->m_Timer[IPSELFEXEC][AVG]
                  << " " << this->m_Timer[IPSELFEXEC][MAX] / static_cast<double>(count)
                  << std::endl;


        count = this->m_Counter[IP] + 3*this->m_Counter[IPVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"interp accumulated\""
                  << " " << count << std::scientific
                  << " " << 0.0
                  << " " << this->m_IPAccumTime
                  << " " << 0.0
                  << " " << 0.0
                  << std::endl;


        // if time has been logged
        count = this->m_Counter[IP] + 3*this->m_Counter[IPVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"interp comm\""
                  << " " << count << std::scientific
                  << " " << this->m_InterpTimers[0][MIN]
                  << " " << this->m_InterpTimers[0][MAX]
                  << " " << this->m_InterpTimers[0][AVG]
                  << " " << this->m_InterpTimers[0][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[IP] + 3*this->m_Counter[IPVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"interp exec\""
                  << " " << count << std::scientific
                  << " " << this->m_InterpTimers[1][MIN]
                  << " " << this->m_InterpTimers[1][MAX]
                  << " " << this->m_InterpTimers[1][AVG]
                  << " " << this->m_InterpTimers[1][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[IP] + 3*this->m_Counter[IPVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"interp alloc\""
                  << " " << count << std::scientific
                  << " " << this->m_InterpTimers[2][MIN]
                  << " " << this->m_InterpTimers[2][MAX]
                  << " " << this->m_InterpTimers[2][AVG]
                  << " " << this->m_InterpTimers[2][MAX] / static_cast<double>(count)
                  << std::endl;

        // if time has been logged
        count = this->m_Counter[IP] + 3*this->m_Counter[IPVEC];
        count = count > 0 ? count : 1;
        logwriter << "\"interp sort\""
                  << " " << count << std::scientific
                  << " " << this->m_InterpTimers[3][MIN]
                  << " " << this->m_InterpTimers[3][MAX]
                  << " " << this->m_InterpTimers[3][AVG]
                  << " " << this->m_InterpTimers[3][MAX] / static_cast<double>(count)
                  << std::endl;

        logwriter << "\"slowest proc tts\""
                  << " " << 0 << std::scientific
                  << " " << 0
                  << " " << this->m_TTSSlowest
                  << " " << 0
                  << " " << 0
                  << std::endl;

        logwriter << "\"slowest proc id\""
                  << " " << 0 << std::scientific
                  << " " << 0
                  << " " << this->m_IDSlowest
                  << " " << 0
                  << " " << 0
                  << std::endl;

        logwriter << "\"slowest proc fft\""
                  << " " << 0 << std::scientific
                  << " " << 0
                  << " " << this->m_FFTSlowest
                  << " " << 0
                  << " " << 0
                  << std::endl;

        logwriter << "\"slowest proc iterp\""
                  << " " << 0 << std::scientific
                  << " " << 0
                  << " " << this->m_IPSlowest
                  << " " << 0
                  << " " << 0
                  << std::endl;
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write log file for workload
 *******************************************************************/
PetscErrorCode RegOpt::WriteWorkLoadLogReadable() {
    PetscErrorCode ierr = 0;
    std::string fn, path;
    std::ofstream logwriter;
    std::stringstream ss, ssnum;
    int rank;

    PetscFunctionBegin;

    this->Enter(__func__);

    // get rank
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    path = this->m_FileNames.xfolder;

    // write out logfile
    if (rank == 0) {
        fn = path + "registration-performance" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
//        std::cout << std::endl;
//        ierr = this->WriteWorkLoadLogReadable(std::cout); CHKERRQ(ierr);
//        std::cout << std::endl;
        ierr = this->WriteWorkLoadLogReadable(logwriter); CHKERRQ(ierr);
        logwriter.close();
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write log file for workload
 *******************************************************************/
PetscErrorCode RegOpt::WriteWorkLoadLogReadable(std::ostream& logwriter) {
    PetscErrorCode ierr = 0;
    std::string fn, line, path;
    std::stringstream ss, ssnum;
    int rank, nnum, nstr, nproc;

    PetscFunctionBegin;

    this->Enter(__func__);

    // get rank
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &nproc);

    // write out logfile
    if (rank == 0) {
        line = std::string(this->m_LineLength, '-');
        nnum = 20; nstr = 20;

        logwriter << line << std::endl;
        std::time_t result = std::time(NULL);
        logwriter << "# run finished on " << std::asctime(std::localtime(&result));
#ifdef GIT_VERSION
        logwriter << "# git version " << TO_STR(GIT_VERSION) << std::endl;
#endif
        logwriter << std::scientific;
        logwriter << line << std::endl;
        logwriter << "# problem setup" << std::endl;
        logwriter << line << std::endl;
        ss  << this->m_Domain.nx[0] << " x "
            << this->m_Domain.nx[1] << " x "
            << this->m_Domain.nx[2];

        logwriter << std::left
                  << std::setw(nstr) << " nx" << std::right
                  << std::setw(nnum) << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        logwriter << std::left
                  << std::setw(nstr) << " nt" << std::right
                  << std::setw(nnum) << this->m_Domain.nt << std::endl;

        logwriter << std::left
                  << std::setw(nstr) << " n" << std::right
                  << std::setw(nnum) << this->m_Domain.ng << std::endl;

        logwriter << std::left
                  << std::setw(nstr) << " nl" << std::right
                  << std::setw(nnum) << this->m_Domain.nl << std::endl;

        logwriter << std::left
                  << std::setw(nstr) << " nmpi" << std::right
                  << std::setw(nnum) << nproc << std::endl;

        ss << this->m_CartGridDims[0] << " x " << this->m_CartGridDims[1];
        logwriter << std::left
                  << std::setw(nstr) << " proc grid" << std::right
                  << std::setw(nnum) << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        logwriter << std::left
                  << std::setw(nstr) << " num threads" << std::right
                  << omp_get_max_threads() << std::endl;

        logwriter << std::endl;
        logwriter << line << std::endl;
        logwriter << "# timers" << std::endl;
        logwriter << line << std::endl;

        // write heading
        ss  << std::scientific << std::left
            << std::setw(nstr) << " " << std::right
            << std::setw(nnum) << "min(p)"
            << std::setw(nnum) << "max(p)"
            << std::setw(nnum) << "mean(p)"
            << std::setw(nnum) << "max(p)/numeval";
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());


        // if time has been logged
        if (this->m_Timer[T2SEXEC][LOG] > 0.0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " time to solution" << std::right
                << std::setw(nnum) << this->m_Timer[T2SEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[T2SEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[T2SEXEC][AVG]
                << std::setw(nnum) << "n/a";
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }


        // if time has been logged
        if (this->m_Timer[PDEEXEC][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[PDESOLVE] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " pde solves" << std::right
                << std::setw(nnum) << this->m_Timer[PDEEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[PDEEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[PDEEXEC][AVG]
                << std::setw(nnum) << this->m_Timer[PDEEXEC][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[PDESOLVE]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_Timer[OBJEXEC][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[OBJEVAL] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " obj eval" << std::right
                << std::setw(nnum) << this->m_Timer[OBJEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[OBJEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[OBJEXEC][AVG]
                << std::setw(nnum) << this->m_Timer[PDEEXEC][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[OBJEVAL]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_Timer[GRADEXEC][LOG] > 0.0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " grad eval" << std::right
                << std::setw(nnum) << this->m_Timer[GRADEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[GRADEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[GRADEXEC][AVG]
                << std::setw(nnum) << this->m_Timer[GRADEXEC][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[GRADEVAL]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_Timer[HMVEXEC][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[HESSMATVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " hess mat vec" << std::right
                << std::setw(nnum) << this->m_Timer[HMVEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[HMVEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[HMVEXEC][AVG]
                << std::setw(nnum) << this->m_Timer[HMVEXEC][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[HESSMATVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }


        // if time has been logged
        if (this->m_Timer[PMVSETUP][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[PCMATVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " pc mat vec" << std::right
                << std::setw(nnum) << this->m_Timer[PMVSETUP][MIN]
                << std::setw(nnum) << this->m_Timer[PMVSETUP][MAX]
                << std::setw(nnum) << this->m_Timer[PMVSETUP][AVG]
                << std::setw(nnum) << this->m_Timer[PMVSETUP][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[PCMATVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }


        // if time has been logged
        if (this->m_Timer[PMVEXEC][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[PCMATVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " pc mat vec" << std::right
                << std::setw(nnum) << this->m_Timer[PMVEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[PMVEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[PMVEXEC][AVG]
                << std::setw(nnum) << this->m_Timer[PMVEXEC][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[PCMATVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_Timer[FFTSELFEXEC][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[FFT] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " fft selfexec" << std::right
                << std::setw(nnum) << this->m_Timer[FFTSELFEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[FFTSELFEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[FFTSELFEXEC][AVG]
                << std::setw(nnum) << this->m_Timer[FFTSELFEXEC][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[FFT]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_FFTAccumTime > 0.0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " FFT accumulated" << std::right
                << std::setw(nnum) << " n/a"
                << std::setw(nnum) << this->m_FFTAccumTime
                << std::setw(nnum) << "n/a"
                << std::setw(nnum) << "n/a";
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_Timer[FFTSETUP][LOG] > 0.0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " FFT setup" << std::right
                << std::setw(nnum) << this->m_Timer[FFTSETUP][MIN]
                << std::setw(nnum) << this->m_Timer[FFTSETUP][MAX]
                << std::setw(nnum) << this->m_Timer[FFTSETUP][AVG]
                << std::setw(nnum) << "n/a";
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_FFTTimers[FFTCOMM][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[FFT] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " FFT communication" << std::right
                << std::setw(nnum) << this->m_FFTTimers[FFTCOMM][MIN]
                << std::setw(nnum) << this->m_FFTTimers[FFTCOMM][MAX]
                << std::setw(nnum) << this->m_FFTTimers[FFTCOMM][AVG]
                << std::setw(nnum) << this->m_FFTTimers[FFTCOMM][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[FFT]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_FFTTimers[FFTEXECUTE][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[FFT] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " FFT execution" << std::right
                << std::setw(nnum) << this->m_FFTTimers[FFTEXECUTE][MIN]
                << std::setw(nnum) << this->m_FFTTimers[FFTEXECUTE][MAX]
                << std::setw(nnum) << this->m_FFTTimers[FFTEXECUTE][AVG]
                << std::setw(nnum) << this->m_FFTTimers[FFTEXECUTE][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[FFT]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_Timer[IPSELFEXEC][LOG] > 0.0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " interp selfexec" << std::right
                << std::setw(nnum) << this->m_Timer[IPSELFEXEC][MIN]
                << std::setw(nnum) << this->m_Timer[IPSELFEXEC][MAX]
                << std::setw(nnum) << this->m_Timer[IPSELFEXEC][AVG]
                << std::setw(nnum) << "n/a";
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_IPAccumTime > 0.0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " interp accumulated" << std::right
                << std::setw(nnum) << " n/a"
                << std::setw(nnum) << this->m_IPAccumTime
                << std::setw(nnum) << "n/a"
                << std::setw(nnum) << "n/a";
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }


        // if time has been logged
        if (this->m_InterpTimers[0][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[IP] > 0 && this->m_Counter[IPVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " interp comm" << std::right
                << std::setw(nnum) << this->m_InterpTimers[0][MIN]
                << std::setw(nnum) << this->m_InterpTimers[0][MAX]
                << std::setw(nnum) << this->m_InterpTimers[0][AVG]
                << std::setw(nnum) << this->m_InterpTimers[0][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[IP]
                                    + this->m_Counter[IPVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_InterpTimers[1][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[IP] > 0 && this->m_Counter[IPVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " interp exec" << std::right
                << std::setw(nnum) << this->m_InterpTimers[1][MIN]
                << std::setw(nnum) << this->m_InterpTimers[1][MAX]
                << std::setw(nnum) << this->m_InterpTimers[1][AVG]
                << std::setw(nnum) << this->m_InterpTimers[1][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[IP]
                                    + this->m_Counter[IPVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_InterpTimers[2][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[IP] > 0 && this->m_Counter[IPVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " interp alloc" << std::right
                << std::setw(nnum) << this->m_InterpTimers[2][MIN]
                << std::setw(nnum) << this->m_InterpTimers[2][MAX]
                << std::setw(nnum) << this->m_InterpTimers[2][AVG]
                << std::setw(nnum) << this->m_InterpTimers[2][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[IP]
                                    + this->m_Counter[IPVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        // if time has been logged
        if (this->m_InterpTimers[3][LOG] > 0.0) {
            ierr = Assert(this->m_Counter[IP] > 0 && this->m_Counter[IPVEC] > 0, "bug in counter"); CHKERRQ(ierr);
            ss  << std::scientific << std::left
                << std::setw(nstr) << " interp sort" << std::right
                << std::setw(nnum) << this->m_InterpTimers[3][MIN]
                << std::setw(nnum) << this->m_InterpTimers[3][MAX]
                << std::setw(nnum) << this->m_InterpTimers[3][AVG]
                << std::setw(nnum) << this->m_InterpTimers[3][MAX]
                                    /static_cast<ScalarType>(this->m_Counter[IP]
                                    + this->m_Counter[IPVEC]);
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        logwriter << std::endl;
        logwriter << line << std::endl;
        logwriter << "# counters" << std::endl;
        logwriter << line << std::endl;

        if (this->m_Counter[OBJEVAL] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " objective evals" << std::right
                << std::setw(nnum) << this->m_Counter[OBJEVAL];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[GRADEVAL] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " grad evals" << std::right
                << std::setw(nnum) << this->m_Counter[GRADEVAL];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[PDESOLVE] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " PDE solves" << std::right
                << std::setw(nnum) << this->m_Counter[PDESOLVE];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[HESSMATVEC] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " hess mat vecs" << std::right
                << std::setw(nnum) << this->m_Counter[HESSMATVEC];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[PCMATVEC] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " pc mat vecs" << std::right
                << std::setw(nnum) << this->m_Counter[PCMATVEC];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[IP] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " ips sca" << std::right
                << std::setw(nnum) << this->m_Counter[IP];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[IPVEC] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " ips vec" << std::right
                << std::setw(nnum) << this->m_Counter[IPVEC];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }

        if (this->m_Counter[FFT] > 0) {
            ss  << std::scientific << std::left
                << std::setw(nstr) << " ffts" << std::right
                << std::setw(nnum) << this->m_Counter[FFT];
            logwriter << ss.str() << std::endl;
            ss.clear(); ss.str(std::string());
        }
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write residual to file
 *******************************************************************/
PetscErrorCode RegOpt::WriteFinalResidualLog() {
    PetscErrorCode ierr = 0;
    int rank, nnum;
    std::ofstream logwriter;
    std::stringstream ss;
    std::string path, fn;
    PetscFunctionBegin;

    this->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    nnum = 20;
    path = this->m_FileNames.xfolder;

    if (rank == 0) {
        // create output file
        fn = path + "claire-residual" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);

        ss  << std::scientific << std::left
            << std::setw(20) << "||mR-mT||_2" << std::right
            << std::setw(nnum) << this->m_Log.finalresidual[0];
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        ss  << std::scientific << std::left
            << std::setw(20) << "||mR-mT||_infty" << std::right
            << std::setw(nnum) << this->m_Log.finalresidual[1];
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        ss  << std::scientific << std::left
            << std::setw(20) << "||mR-m1||_2" << std::right
            << std::setw(nnum) << this->m_Log.finalresidual[2];
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        ss  << std::scientific << std::left
            << std::setw(20) << "||mR-m1||_infty" << std::right
            << std::setw(nnum) << this->m_Log.finalresidual[3];
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        this->m_Log.finalresidual[0] = (this->m_Log.finalresidual[0] > 0.0) ? this->m_Log.finalresidual[0] : 1.0;
        this->m_Log.finalresidual[1] = (this->m_Log.finalresidual[1] > 0.0) ? this->m_Log.finalresidual[1] : 1.0;

        ss  << std::scientific << std::left
            << std::setw(20) << "||mR-m1||_2,rel" << std::right
            << std::setw(nnum) <<  this->m_Log.finalresidual[2]/this->m_Log.finalresidual[0];
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        ss  << std::scientific << std::left
            << std::setw(20) << "||mR-m1||_infty,rel" << std::right
            << std::setw(nnum) <<  this->m_Log.finalresidual[3]/this->m_Log.finalresidual[1];
        logwriter << ss.str() << std::endl;
        ss.clear(); ss.str(std::string());

        // close logger
        logwriter.close();
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write out logging information for krylov method
 *******************************************************************/
PetscErrorCode RegOpt::WriteConvergenceLog() {
    PetscErrorCode ierr = 0;
    int rank, n;
    std::ofstream logwriter;
    std::stringstream ss;
    std::string path, fn;
    PetscFunctionBegin;

    this->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    path = this->m_FileNames.xfolder;

    if (rank == 0) {
#ifdef WITH_DEVELOP
        // create output file
        fn = path + "convergence" + this->m_PostFix + ".csv";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open log file for writing"); CHKERRQ(ierr);
  
        logwriter << "idx,time,level,GN_step,K_iter,GN_iter,dist,reg,obj,grad" << std::endl;

        n = static_cast<int>(this->m_Log.distance.size());
        for (int i = 0; i < n; ++i) {
          ss << std::scientific << std::right
             << i << ","
             << this->m_Log.GNtime[i] << ","
             << this->m_Log.GNlevel[i] << ","
             << this->m_Log.GNstep[i] << ","
             << this->m_Log.GNKiter[i] << ","
             << this->m_Log.newtoniterations[i] << ","
             << this->m_Log.distance[i] << ","
             << this->m_Log.regularization[i] << ","
             << this->m_Log.objective[i] << ",";
          if (this->m_Log.gradnorm.size() == this->m_Log.distance.size())
            ss << this->m_Log.gradnorm[i];
          logwriter << ss.str() << std::endl;
          ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger
#endif

        // create output file
        fn = path + "claire-distance-measure-trend" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open log file for writing"); CHKERRQ(ierr);

        n = static_cast<int>(this->m_Log.distance.size());
        for (int i = 0; i < n; ++i) {
            ss << std::scientific << std::right
               << std::setw(2) << this->m_Log.newtoniterations[i]
               << std::setw(20) << this->m_Log.distance[i];
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger

        // create output file
        fn = path + "claire-regularization-trend" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open log file for writing"); CHKERRQ(ierr);

        n = static_cast<int>(this->m_Log.regularization.size());
        for (int i = 0; i < n; ++i) {
            ss << std::scientific << std::right
               << std::setw(2) << this->m_Log.newtoniterations[i]
               << std::setw(20) << this->m_Log.regularization[i];
            logwriter << ss.str().c_str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger

        // create output file
        fn = path + "claire-objective-trend" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open log file for writing"); CHKERRQ(ierr);

        n = static_cast<int>(this->m_Log.objective.size());
        for (int i = 0; i < n; ++i) {
            ss << std::scientific << std::right
               << std::setw(2) << this->m_Log.newtoniterations[i]
               << std::setw(20) << this->m_Log.objective[i];
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger

        // create output file
        fn = path + "claire-gradnorm-trend" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open log file for writing"); CHKERRQ(ierr);

        n = static_cast<int>(this->m_Log.gradnorm.size());
        for (int i = 0; i < n; ++i) {
            ss << std::scientific << std::right
               << std::setw(2) << this->m_Log.newtoniterations[i]
               << std::setw(20) << this->m_Log.gradnorm[i];
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger
    }
    
#ifdef WITH_DEVELOP
    this->m_Log.GNKiter.clear();
    this->m_Log.GNstep.clear();
    this->m_Log.GNlevel.clear();
    this->m_Log.GNtime.clear();
#endif

    if (this->m_Log.newtoniterations.size()) {
        this->m_Log.newtoniterations.clear();
        std::vector<int>().swap(this->m_Log.newtoniterations);
    }

    if (this->m_Log.distance.size()) {
        this->m_Log.distance.clear();
        std::vector<ScalarType>().swap(this->m_Log.distance);
    }

    if (this->m_Log.regularization.size()) {
        this->m_Log.regularization.clear();
        std::vector<ScalarType>().swap(this->m_Log.regularization);
    }

    if (this->m_Log.objective.size()) {
        this->m_Log.objective.clear();
        std::vector<ScalarType>().swap(this->m_Log.objective);
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write out logging information for krylov method
 *******************************************************************/
PetscErrorCode RegOpt::WriteKSPLog(bool rel) {
    PetscErrorCode ierr = 0;
    int rank, n;
    std::ofstream logwriter;
    std::stringstream ss;
    std::string path, fn;
    PetscFunctionBegin;

    this->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    path = this->m_FileNames.xfolder;

    if (rank == 0) {
#ifdef WITH_DEVELOP
        // create output file
        fn = path + "krylov-residual" + this->m_PostFix + ".csv";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
        
        logwriter << "idx,time,level,GN_iter,GN_step,K_iter,K_step,res" << std::endl;
        
        n = static_cast<int>(this->m_Log.krylovresidual.size());
        for (int i = 0; i < n; ++i) {
            ss << std::scientific << std::right
               << i << ","
               << this->m_Log.KSPtimestamp[i] << ","
               << this->m_Log.KSPlevel[i] << ","
               << this->m_Log.KSPGNiter[i] << ","
               << this->m_Log.KSPGNstep[i] << ","
               << this->m_Log.KSPKiter[i] << ","
               << this->m_Log.kryloviterations[i] << ","
               << this->m_Log.krylovresidual[i];
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger
#endif

        // create output file
        fn = path + "claire-krylov-method-residual" + this->m_PostFix + ".log";
        logwriter.open(fn.c_str());
        ierr = Assert(logwriter.is_open(), "could not open file for writing"); CHKERRQ(ierr);
        n = static_cast<int>(this->m_Log.krylovresidual.size());
        for (int i = 0; i < n; ++i) {
          if (rel) {
            if (i == 0)
              ss << std::scientific << this->m_Log.krylovresidual[i] << std::endl << std::endl;
            if (i > 0 && this->m_Log.kryloviterations[i] == 0)
              ss << std::endl;
            ss << std::scientific << static_cast<double>(this->m_Log.krylovresidual[i])/static_cast<double>(this->m_Log.krylovresidual[0]);
          } else {
            ss << std::scientific << std::right
               << std::setw(2) << this->m_Log.kryloviterations[i]
               << std::setw(20) << this->m_Log.krylovresidual[i];
          }
            logwriter << ss.str() << std::endl;
            ss.str(std::string()); ss.clear();
        }
        logwriter.close();  // close logger
    }

#ifdef WITH_DEVELOP
    this->m_Log.KSPlevel.clear();
    this->m_Log.KSPGNiter.clear();
    this->m_Log.KSPGNstep.clear();
    this->m_Log.KSPKiter.clear();
    this->m_Log.KSPtimestamp.clear();
#endif

    // clear vectors
    if (this->m_Log.krylovresidual.size()) {
        std::vector<ScalarType>().swap(this->m_Log.krylovresidual);
    }
    if (this->m_Log.kryloviterations.size()) {
        std::vector<int>().swap(this->m_Log.kryloviterations);
    }

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief returns the global exection time
 *******************************************************************/
PetscErrorCode RegOpt::GetTimeToSolution(double& time) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->Enter(__func__);

    time = this->m_Timer[T2SEXEC][MAX];

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief displays the global exection time
 *******************************************************************/
PetscErrorCode RegOpt::DisplayTimeToSolution() {
    PetscErrorCode ierr = 0;
    double hours, minutes, seconds, millisec, time;
    int rank;
    std::stringstream ss;
    std::string line;
    PetscFunctionBegin;

    this->Enter(__func__);

    time = this->m_Timer[T2SEXEC][MAX]; 

    hours    = time / 3600.0;
    minutes  = (hours   - floor(hours))   *   60.0;
    seconds  = (minutes - floor(minutes)) *   60.0;
    millisec = (seconds - floor(seconds)) * 1000.0;

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    line = std::string(this->m_LineLength, '-');

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    ierr = PetscPrintf(PETSC_COMM_WORLD, "%s\n", line.c_str()); CHKERRQ(ierr);

    // T2SEXEC times the optimization solve only (wall clock; setup and I/O excluded)
    ss  << "computation finished (solver wall-clock time "
        << floor(hours) << " h "
        << floor(minutes) << " m "
        << floor(seconds) << " s "
        << floor(millisec) << " ms; "
        << std::scientific << time << ")";

    ierr = Msg(ss.str()); CHKERRQ(ierr);
    ierr = PetscPrintf(PETSC_COMM_WORLD, "%s\n", line.c_str()); CHKERRQ(ierr);

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




}  // namespace reg




#endif  // _REGOPT_CPP_
