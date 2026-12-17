/*************************************************************************
 *  Copyright (c) 2017.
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

#ifndef _TESTINTERPOLATION_CPP_
#define _TESTINTERPOLATION_CPP_

#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <cmath>
#include <string>
#include "UnitTestOpt.hpp"
#include "CLAIRE.hpp"
#include "CLAIREDivReg.hpp"
#include "CLAIREStokes.hpp"
#include "VecField.hpp"
#include "ReadWriteReg.hpp"

namespace reg {
namespace UnitTest {

/********************************************************************
 * @brief exact departure point of the grid point X for one time step of
 * the state equation (RK2 with 16 sub-steps); reference for the
 * trajectory test
 *******************************************************************/
static PetscErrorCode ExactDeparturePoint(double X[3], double ht, int vcase) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  ScalarType x[3], xstar[3], v[3], vstar[3];
  const double subh = 0.0625;
  for (double subt = 0; subt < 1.; subt += subh) {
    x[0] = X[0]; x[1] = X[1]; x[2] = X[2];
    ierr = ComputeSyntheticVelocity(v, x, vcase); CHKERRQ(ierr);
    for (int k = 0; k < 3; ++k) xstar[k] = X[k] - subh*ht*v[k];
    ierr = ComputeSyntheticVelocity(vstar, xstar, vcase); CHKERRQ(ierr);
    for (int k = 0; k < 3; ++k) X[k] -= subh*0.5*ht*(v[k] + vstar[k]);
  }
  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief errors of a computed state trajectory for the synthetic
 * velocity vcase, compared with the exact departure points Xtrue
 * (maximum over all grid points and ranks):
 *  xerr: |X - Xtrue|, if the departure points X1, X2, X3 are given
 *  verr: |v(X) - v(Xtrue)| / max|v|, where vinterp holds v interpolated
 *        at the departure points
 *******************************************************************/
PetscErrorCode ComputeTrajectoryError(Vec X1, Vec X2, Vec X3, VecField* vinterp, reg::RegOpt* m_Opt,
                                      int vcase, double* xerr, double* verr) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  const ScalarType *p_X[3] = {nullptr, nullptr, nullptr};
  const ScalarType *p_v[3] = {nullptr, nullptr, nullptr};
  const bool havex = (X1 != nullptr && X2 != nullptr && X3 != nullptr);
  double ht = m_Opt->GetTimeStepSize();
  double local[3] = {0, 0, 0}, global[3] = {0, 0, 0};  // max |X - Xtrue|^2, |v(X) - v(Xtrue)|^2, |v|^2
  IntType* isize = m_Opt->m_Domain.isize;
  IntType* istart = m_Opt->m_Domain.istart;

  if (havex) {
    ierr = VecGetArrayRead(X1, &p_X[0]); CHKERRQ(ierr);
    ierr = VecGetArrayRead(X2, &p_X[1]); CHKERRQ(ierr);
    ierr = VecGetArrayRead(X3, &p_X[2]); CHKERRQ(ierr);
  }
  ierr = VecGetArrayRead(vinterp->m_X1, &p_v[0]); CHKERRQ(ierr);
  ierr = VecGetArrayRead(vinterp->m_X2, &p_v[1]); CHKERRQ(ierr);
  ierr = VecGetArrayRead(vinterp->m_X3, &p_v[2]); CHKERRQ(ierr);

  for (IntType i1 = 0; i1 < isize[0]; i1++) {
    for (IntType i2 = 0; i2 < isize[1]; i2++) {
      for (IntType i3 = 0; i3 < isize[2]; i3++) {
        IntType i = GetLinearIndex(i1, i2, i3, isize);
        double Xtrue[3];
        Xtrue[0] = m_Opt->m_Domain.hx[0]*static_cast<double>(i1 + istart[0]);
        Xtrue[1] = m_Opt->m_Domain.hx[1]*static_cast<double>(i2 + istart[1]);
        Xtrue[2] = m_Opt->m_Domain.hx[2]*static_cast<double>(i3 + istart[2]);
        ierr = ExactDeparturePoint(Xtrue, ht, vcase); CHKERRQ(ierr);

        ScalarType xs[3] = {static_cast<ScalarType>(Xtrue[0]), static_cast<ScalarType>(Xtrue[1]),
                            static_cast<ScalarType>(Xtrue[2])}, vtrue[3];
        ierr = ComputeSyntheticVelocity(vtrue, xs, vcase); CHKERRQ(ierr);

        double ex = 0, ev = 0, nv = 0;
        for (int k = 0; k < 3; ++k) {
          if (havex) ex += (Xtrue[k] - p_X[k][i])*(Xtrue[k] - p_X[k][i]);
          ev += (static_cast<double>(vtrue[k]) - p_v[k][i])*(static_cast<double>(vtrue[k]) - p_v[k][i]);
          nv += static_cast<double>(vtrue[k])*vtrue[k];
        }
        local[0] = std::max(local[0], ex);
        local[1] = std::max(local[1], ev);
        local[2] = std::max(local[2], nv);
      }
    }
  }

  ierr = VecRestoreArrayRead(vinterp->m_X1, &p_v[0]); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(vinterp->m_X2, &p_v[1]); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(vinterp->m_X3, &p_v[2]); CHKERRQ(ierr);
  if (havex) {
    ierr = VecRestoreArrayRead(X1, &p_X[0]); CHKERRQ(ierr);
    ierr = VecRestoreArrayRead(X2, &p_X[1]); CHKERRQ(ierr);
    ierr = VecRestoreArrayRead(X3, &p_X[2]); CHKERRQ(ierr);
  }

  MPI_Allreduce(local, global, 3, MPI_DOUBLE, MPI_MAX, PETSC_COMM_WORLD);
  if (xerr != nullptr) *xerr = sqrt(global[0]);
  if (verr != nullptr) *verr = sqrt(global[1])/(global[2] > 0 ? sqrt(global[2]) : 1.0);

  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief trajectory test: computes the departure points of the state
 * equation for a synthetic velocity and compares them with the exact
 * ones. Two checks:
 *  - the departure points themselves (single rank only: on more ranks,
 *    the solver hands the points to the ranks that own them and does
 *    not keep them in grid order)
 *  - v interpolated at the departure points against v at the exact
 *    departure points (any number of ranks; includes the
 *    interpolation error)
 *******************************************************************/
PetscErrorCode TestTrajectoryMultiGPU(reg::RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  Msg("starting trajectory test");

  reg::VecField* v = nullptr;
  reg::VecField* vwork = nullptr;
  reg::VecField* vinterp = nullptr;
  reg::SemiLagrangian* sl = nullptr;
  Vec X1 = nullptr, X2 = nullptr, X3 = nullptr;
  ScalarType *p_X1, *p_X2, *p_X3;
  double xerr = 0, verr = 0;
  int vcase = 0;
  int nprocs;
  MPI_Comm_size(PETSC_COMM_WORLD, &nprocs);

  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(vinterp, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(vwork, m_Opt); CHKERRQ(ierr);
  try { sl = new SemiLagrangian(m_Opt);}
  catch (std::bad_alloc& err) {
    ierr = reg::ThrowError(err); CHKERRQ(ierr);
  }

  ierr = ComputeSyntheticData(v, m_Opt, vcase); CHKERRQ(ierr);
  ierr = sl->SetWorkVecField(vwork); CHKERRQ(ierr);

  ierr = sl->ComputeTrajectory(v, "state"); CHKERRQ(ierr);
  ierr = sl->Interpolate(vinterp, v, "state"); CHKERRQ(ierr);

  if (nprocs == 1) {
    ierr = VecCreate(X1, m_Opt->m_Domain.nl, m_Opt->m_Domain.ng); CHKERRQ(ierr);
    ierr = VecCreate(X2, m_Opt->m_Domain.nl, m_Opt->m_Domain.ng); CHKERRQ(ierr);
    ierr = VecCreate(X3, m_Opt->m_Domain.nl, m_Opt->m_Domain.ng); CHKERRQ(ierr);
    ierr = GetRawPointer(X1, &p_X1); CHKERRQ(ierr);
    ierr = GetRawPointer(X2, &p_X2); CHKERRQ(ierr);
    ierr = GetRawPointer(X3, &p_X3); CHKERRQ(ierr);
    ierr = sl->GetQueryPoints(p_X1, p_X2, p_X3); CHKERRQ(ierr);
    ierr = RestoreRawPointer(X1, &p_X1); CHKERRQ(ierr);
    ierr = RestoreRawPointer(X2, &p_X2); CHKERRQ(ierr);
    ierr = RestoreRawPointer(X3, &p_X3); CHKERRQ(ierr);
  }

  ierr = ComputeTrajectoryError(X1, X2, X3, vinterp, m_Opt, vcase, &xerr, &verr); CHKERRQ(ierr);

  // tolerances for the default setup (nt = 4, nx = 32)
  if (nprocs == 1) {
    // baseline 1.5e-4
    ierr = Check("trajectory: departure points, max error", xerr, 1E-3); CHKERRQ(ierr);
  } else {
    Msg("trajectory: departure points not checked on more than one rank");
  }
  // baseline 1.16e-3 on any number of ranks (cubic B-spline interpolation; previously 2.3e-3 on
  // more than one rank, with cubic Lagrange; see gpuInterp3Dkernel)
  ierr = Check("trajectory: v at departure points, max rel. error", verr, 1E-2); CHKERRQ(ierr);

  ierr = Free(v);  CHKERRQ(ierr);
  ierr = Free(vinterp); CHKERRQ(ierr);
  ierr = Free(vwork); CHKERRQ(ierr);
  if (X1 != nullptr) { ierr = VecDestroy(&X1); CHKERRQ(ierr); }
  if (X2 != nullptr) { ierr = VecDestroy(&X2); CHKERRQ(ierr); }
  if (X3 != nullptr) { ierr = VecDestroy(&X3); CHKERRQ(ierr); }
  if (sl != nullptr) { delete sl; sl = nullptr; }

  PetscFunctionReturn(ierr);
}


PetscErrorCode TestTrajectory(RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  
  std::cout << "starting trajectory solver unit test" << std::endl;
  reg::VecField* v = nullptr;
  reg::VecField* t = nullptr;
//#ifdef REG_HAS_CUDA
//  reg::SemiLagrangianGPUNew *sl = nullptr;
//#else
  reg::SemiLagrangian *sl = nullptr;
//#endif
  //ScalarType *X1 = nullptr;
  //ScalarType *X2 = nullptr;
  //ScalarType *X3 = nullptr;
  //ScalarType *X = nullptr;
  Vec X = NULL;
  ScalarType* pX = nullptr;


  
  IntType nl,ng;
  nl = m_Opt->m_Domain.nl;
  ng = m_Opt->m_Domain.ng;

  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(t, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(sl, m_Opt); CHKERRQ(ierr);

  //ierr = AllocateArrayOnce(X1, m_Opt->m_Domain.nl); CHKERRQ(ierr);
  //ierr = AllocateArrayOnce(X2, m_Opt->m_Domain.nl); CHKERRQ(ierr);
  //ierr = AllocateArrayOnce(X3, m_Opt->m_Domain.nl); CHKERRQ(ierr);
  //ierr = AllocateArrayOnce(X, m_Opt->m_Domain.nl*3); CHKERRQ(ierr);
  ierr = VecCreate(X, 3*nl, 3*ng); CHKERRQ(ierr);
  
  ierr = ComputeSyntheticData(v, m_Opt, 3); CHKERRQ(ierr);
  
  ierr = sl->SetWorkVecField(t); CHKERRQ(ierr);
   
  // set X on the CPU
  ierr = VecGetArray(X, &pX); CHKERRQ(ierr);
  for (IntType i1 = 0; i1 < m_Opt->m_Domain.isize[0]; ++i1) {  // x1
    for (IntType i2 = 0; i2 < m_Opt->m_Domain.isize[1]; ++i2) {  // x2
      for (IntType i3 = 0; i3 < m_Opt->m_Domain.isize[2]; ++i3) {  // x3
        IntType l = GetLinearIndex(i1, i2, i3, m_Opt->m_Domain.isize);
        pX[l*3+0] = m_Opt->m_Domain.hx[0]*static_cast<ScalarType>(i1 + m_Opt->m_Domain.istart[0]);
        pX[l*3+1] = m_Opt->m_Domain.hx[1]*static_cast<ScalarType>(i2 + m_Opt->m_Domain.istart[1]);
        pX[l*3+2] = m_Opt->m_Domain.hx[2]*static_cast<ScalarType>(i3 + m_Opt->m_Domain.istart[2]);
      }  // i1
    }  // i2
  }  // i3
 
 ierr = VecRestoreArray(X, &pX);
 

#if defined(REG_HAS_CUDA) || defined(REG_HAS_MPICUDA)

  ierr = VecCUDAGetArray(X, &pX); CHKERRQ(ierr);
  ierr = sl->SetInitialTrajectory(pX); CHKERRQ(ierr);
  ierr = VecCUDARestoreArray(X, &pX); CHKERRQ(ierr);
  //std::cout << "Initial Trajectory Set" << std::endl;

  ierr = sl->ComputeTrajectory(v, "state"); CHKERRQ(ierr);
  //std::cout << "Trajectory Computed" << std::endl;
  
  ierr = sl->Interpolate(t, v, "state"); CHKERRQ(ierr);
  //std::cout << "Velocity interpolated" << std::endl;
  
  ierr = v->Copy(t); CHKERRQ(ierr);
  //std::cout << "copied t -> v" << std::endl;

  ierr = VecCUDAGetArray(X, &pX); CHKERRQ(ierr);
  ierr = sl->GetQueryPoints(pX);
  ierr = VecCUDARestoreArray(X, &pX); CHKERRQ(ierr);
  //std::cout << "Got query points" << std::endl;

  ierr = v->Scale(-1.); CHKERRQ(ierr);
  //std::cout << "v scaled by -1" << std::endl;

  ierr = VecCUDAGetArray(X, &pX); CHKERRQ(ierr);
  ierr = sl->SetInitialTrajectory(pX); CHKERRQ(ierr);
  ierr = VecCUDARestoreArray(X, &pX); CHKERRQ(ierr);
  //std::cout << "Initial trajectory reset" << std::endl;

  ierr = sl->ComputeTrajectory(v, "state"); CHKERRQ(ierr);
  //std::cout << "trajectory computed again with -v" << std::endl;

#else
  ierr = sl->ComputeTrajectory(v, "state", X); CHKERRQ(ierr);
  ierr = sl->Interpolate(t, v, "state"); CHKERRQ(ierr);
  ierr = v->Copy(t); CHKERRQ(ierr);
  ierr = sl->GetQueryPoints(X);
  ierr = v->Scale(-1.); CHKERRQ(ierr);
  ierr = sl->ComputeTrajectory(v, "state", X); CHKERRQ(ierr);
#endif
    
  ierr = VecCUDAGetArray(X, &pX); CHKERRQ(ierr);
  ierr = sl->GetQueryPoints(pX);
  ierr = VecCUDARestoreArray(X, &pX); CHKERRQ(ierr);

  ierr = VecGetArray(X, &pX); CHKERRQ(ierr);

  double ex = 0.0;
  double ey = 0.0;
  double ez = 0.0;
  for (IntType i1 = 0; i1 < m_Opt->m_Domain.isize[0]; ++i1) {  // x1
    for (IntType i2 = 0; i2 < m_Opt->m_Domain.isize[1]; ++i2) {  // x2
      for (IntType i3 = 0; i3 < m_Opt->m_Domain.isize[2]; ++i3) {  // x3
        // compute coordinates (nodal grid)
        ScalarType x1, x2, x3;
        x1 = m_Opt->m_Domain.hx[0]*static_cast<ScalarType>(i1 + m_Opt->m_Domain.istart[0]);
        x2 = m_Opt->m_Domain.hx[1]*static_cast<ScalarType>(i2 + m_Opt->m_Domain.istart[1]);
        x3 = m_Opt->m_Domain.hx[2]*static_cast<ScalarType>(i3 + m_Opt->m_Domain.istart[2]);

        // compute linear / flat index
        IntType l = GetLinearIndex(i1, i2, i3, m_Opt->m_Domain.isize);

        ex = std::max(ex,std::abs(static_cast<double>(pX[l*3+0] - x1)));
        ey = std::max(ey,std::abs(static_cast<double>(pX[l*3+1] - x2)));
        ez = std::max(ez,std::abs(static_cast<double>(pX[l*3+2] - x3)));

      }  // i1
    }  // i2
  }  // i3
    
  ierr = VecRestoreArray(X, &pX); CHKERRQ(ierr);
  std::cout << "Inf-norm on trajectory: " << std::max(ex,std::max(ey,ez)) << std::endl;
  
  
  ierr = Free(sl); CHKERRQ(ierr);
  ierr = Free(t); CHKERRQ(ierr);
  ierr = Free(v); CHKERRQ(ierr);
  //ierr = FreeArray(X1); CHKERRQ(ierr);
  //ierr = FreeArray(X2); CHKERRQ(ierr);
  //ierr = FreeArray(X3); CHKERRQ(ierr);
  //ierr = FreeArray(X); CHKERRQ(ierr);
  ierr = VecDestroy(&X); CHKERRQ(ierr);
  pX = nullptr;
    
  PetscFunctionReturn(ierr);
}

PetscErrorCode TestForwardSolver(UnitTestOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  
  ierr = reg::DbgMsg("starting forward solver unit test"); CHKERRQ(ierr);
  
  reg::ScaField *m0 = NULL, *m0true = NULL;
  reg::VecField* v = NULL;
  reg::VecField* t = NULL;
  reg::VecField* t2 = NULL;
  reg::TransportProblem* solver = NULL;
  ScalarType val, val0, relval;
  ScalarType global_val, global_val0, global_relval;
  Vec ifile = NULL;
  
  reg::ReadWriteReg* readwrite = new reg::ReadWriteReg(m_Opt);

  // make sure we do not store time history
  m_Opt->m_RegFlags.runinversion = false;
  
  ierr = Free(m_Opt->m_FFT_coarse.fft); CHKERRQ(ierr);
  ierr = Free(m_Opt->m_FFT.fft); CHKERRQ(ierr);
  
  ierr = AllocateOnce(v, m_Opt);
  ierr = AllocateOnce(t, m_Opt);
  ierr = AllocateOnce(t2, m_Opt);
  ierr = AllocateOnce(m0, m_Opt);
  ierr = AllocateOnce(m0true, m_Opt);

  if (m_Opt->m_FileNames.mt.empty()) {
    ierr = ComputeSyntheticData(*m0true, m_Opt); CHKERRQ(ierr);
  } else {
    ierr = readwrite->Read(&ifile, m_Opt->m_FileNames.mt); CHKERRQ(ierr);
    ierr = m0true->Copy(ifile); CHKERRQ(ierr);
    if (ifile != NULL) {ierr = VecDestroy(&ifile); CHKERRQ(ierr); ifile = NULL;}
  }
  ierr = m0->Copy(m0true); CHKERRQ(ierr);
  if (m_Opt->m_FileNames.iv1.empty() || m_Opt->m_FileNames.iv2.empty() || m_Opt->m_FileNames.iv3.empty()) {
    ierr = ComputeSyntheticData(v, m_Opt); CHKERRQ(ierr);
  } else {    
    ierr = readwrite->Read(&ifile, m_Opt->m_FileNames.iv1); CHKERRQ(ierr);
    ierr = VecCopy(ifile, v->m_X1); CHKERRQ(ierr);
    if (ifile != NULL) {ierr = VecDestroy(&ifile); CHKERRQ(ierr); ifile = NULL;}
    
    ierr = readwrite->Read(&ifile, m_Opt->m_FileNames.iv2); CHKERRQ(ierr);
    ierr = VecCopy(ifile, v->m_X2); CHKERRQ(ierr);
    if (ifile != NULL) {ierr = VecDestroy(&ifile); CHKERRQ(ierr); ifile = NULL;}
    
    ierr = readwrite->Read(&ifile, m_Opt->m_FileNames.iv3); CHKERRQ(ierr);
    ierr = VecCopy(ifile, v->m_X3); CHKERRQ(ierr);
    if (ifile != NULL) {ierr = VecDestroy(&ifile); CHKERRQ(ierr); ifile = NULL;}
  }

  ierr = AllocateOnce<TransportEquationSL>(solver, m_Opt); CHKERRQ(ierr);
  
  ierr = solver->SetControlVariable(v); CHKERRQ(ierr);
  ierr = solver->SetStateVariable(m0); CHKERRQ(ierr);
  ierr = solver->SetWorkVecField(t, 1); CHKERRQ(ierr);
  ierr = solver->SetWorkVecField(t2, 2); CHKERRQ(ierr);

  ierr = reg::DbgMsg("computing error for forward solver"); CHKERRQ(ierr);

  if (m_Opt->rep > 1) {
#ifdef ZEITGEIST
    auto zg = ZeitGeist::zgMap();
#endif
    ierr = solver->SetStateVariable(m0); CHKERRQ(ierr);
    ierr = solver->SolveForwardProblem(); CHKERRQ(ierr);
#ifdef ZEITGEIST
    ZeitGeist::zgMap() = zg;
#endif
  }
  

  ZeitGeist_define(SL_FWD);
  for (int r=0; r<m_Opt->rep; ++r) {
  ierr = solver->SetStateVariable(m0); CHKERRQ(ierr);
  ZeitGeist_tick(SL_FWD);
  ierr = solver->SolveForwardProblem(); CHKERRQ(ierr);
  ZeitGeist_tock(SL_FWD);
  ierr = v->Scale(-1.);                 CHKERRQ(ierr);
  ierr = solver->SetControlVariable(v); CHKERRQ(ierr);
  ZeitGeist_tick(SL_FWD);
  ierr = solver->SolveForwardProblem(); CHKERRQ(ierr);
  ZeitGeist_tock(SL_FWD);
  ierr = v->Scale(-1.);  
  }

  ierr = VecAXPY(*m0, -1.0, *m0true); CHKERRQ(ierr);
  ierr = VecNorm(*m0, NORM_2, &val); CHKERRQ(ierr);
  ierr = VecNorm(*m0true, NORM_2, &val0); CHKERRQ(ierr);
  
  relval = val;
  relval /= (val0 > 0.0 ? val0 : 1.0);
  
  // MPIU_REAL matches ScalarType (MPI_FLOAT was wrong in double precision)
  MPI_Reduce(&relval, &global_relval, 1, MPIU_REAL, MPI_MAX, 0, PETSC_COMM_WORLD);
  MPI_Reduce(&val, &global_val, 1, MPIU_REAL, MPI_MAX, 0, PETSC_COMM_WORLD);
  MPI_Reduce(&val0, &global_val0, 1, MPIU_REAL, MPI_MAX, 0, PETSC_COMM_WORLD);

  std::ostringstream ss;
  ss << "numerical error: "<< std::scientific << relval
         << " (absolute " << val << ",ref: " << val0 << ")" << std::endl;
  Msg(ss.str());
  // forward then backward transport should return the initial image; tolerance for the
  // default setup (nt = 4, nx = 32); baseline 7.8e-4
  ierr = Check("forward solver: relative error (forward + backward)", relval, 5E-3); CHKERRQ(ierr);

/*#ifdef ZEITGEIST
  double local_runtime, global_runtime;
  Msg("ZeitGeist:");
  for (auto zg : ZeitGeist::zgMap()) {
    char txt[120];
    local_runtime = zg.second.Total_s();
    MPI_Reduce(&local_runtime, &global_runtime, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
    sprintf(txt, "  %16s: %5lix, %0.10lf",zg.first.c_str(), zg.second.Count(), global_runtime);
    Msg(txt);
  }
  Msg("-----------------------------------------------------------------------------------------------------");
#endif*/

  ierr = Free(v); CHKERRQ(ierr);
  ierr = Free(t); CHKERRQ(ierr);
  ierr = Free(t2); CHKERRQ(ierr);
  ierr = Free(m0); CHKERRQ(ierr);
  ierr = Free(m0true); CHKERRQ(ierr);
  ierr = Free(solver); CHKERRQ(ierr);
  
  if (readwrite != NULL) {delete readwrite; readwrite = NULL;}
  
  PetscFunctionReturn(ierr);
}

/********************************************************************
 * the models of the derivative checks: distance measure, regularization
 * norm and registration model, named as on the command line
 * (--distance, --regularization), and whether the distance has a mask
 * (--mask; ComputeSyntheticMask). The first is the default of claire.
 *******************************************************************/
struct Model {
  const char* name;
  DMType distance;
  RegNormType norm;
  RegModel model;
  bool masked;
};
static const Model kModels[] = {
  {"sl2, h1-seminorm-div", SL2, H1SN, RELAXEDSTOKES, false},
  {"sl2, h1-seminorm",     SL2, H1SN, COMPRESSIBLE,  false},
  {"sl2, h1-norm",         SL2, H1,   COMPRESSIBLE,  false},
  {"sl2, h2-seminorm",     SL2, H2SN, COMPRESSIBLE,  false},
  {"sl2, h2-norm",         SL2, H2,   COMPRESSIBLE,  false},
  {"ncc, h1-seminorm-div", NCC, H1SN, RELAXEDSTOKES, false},
  {"ncc, h2-seminorm",     NCC, H2SN, COMPRESSIBLE,  false},
  {"sl2 with mask, h1-seminorm-div", SL2, H1SN, RELAXEDSTOKES, true},
  {"ncc with mask, h1-seminorm-div", NCC, H1SN, RELAXEDSTOKES, true},
  {"ncc with mask, h2-seminorm",     NCC, H2SN, COMPRESSIBLE,  true},
#ifndef REG_HAS_CUDA
  // not available in the GPU build (rejected by claire)
  {"sl2, h1-seminorm-stokes", SL2, H1SN, STOKES},
#endif
};

/********************************************************************
 * @brief sets the model in m_Opt and allocates the class that claire
 * uses for it (CLAIREInterface::SetupSolver)
 *******************************************************************/
static PetscErrorCode AllocateModel(CLAIRE*& registration, RegOpt* m_Opt, const Model& model) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  m_Opt->m_Distance.type = model.distance;
  m_Opt->m_RegNorm.type = model.norm;
  m_Opt->m_RegModel = model.model;
  switch (model.model) {
    case RELAXEDSTOKES: ierr = AllocateOnce<CLAIREDivReg>(registration, m_Opt); CHKERRQ(ierr); break;
    case STOKES:        ierr = AllocateOnce<CLAIREStokes>(registration, m_Opt); CHKERRQ(ierr); break;
    default:            ierr = AllocateOnce(registration, m_Opt); CHKERRQ(ierr); break;
  }
  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief a smooth mask in [0, 1]: w(x) = prod_i (1 - cos(x_i))/2, 1 in
 * the center of the domain [0, 2 pi)^3 and 0 on its boundary
 *******************************************************************/
static PetscErrorCode ComputeSyntheticMask(Vec mask, RegOpt* m_Opt) {
  PetscErrorCode ierr = 0;
  ScalarType* p_w = nullptr;
  PetscFunctionBegin;
  ierr = VecGetArray(mask, &p_w); CHKERRQ(ierr);
  for (IntType i1 = 0; i1 < m_Opt->m_Domain.isize[0]; ++i1) {
    for (IntType i2 = 0; i2 < m_Opt->m_Domain.isize[1]; ++i2) {
      for (IntType i3 = 0; i3 < m_Opt->m_Domain.isize[2]; ++i3) {
        const ScalarType x1 = m_Opt->m_Domain.hx[0]*static_cast<ScalarType>(i1 + m_Opt->m_Domain.istart[0]);
        const ScalarType x2 = m_Opt->m_Domain.hx[1]*static_cast<ScalarType>(i2 + m_Opt->m_Domain.istart[1]);
        const ScalarType x3 = m_Opt->m_Domain.hx[2]*static_cast<ScalarType>(i3 + m_Opt->m_Domain.istart[2]);
        const IntType i = reg::GetLinearIndex(i1, i2, i3, m_Opt->m_Domain.isize);
        p_w[i] = 0.125*(1.0 - cos(x1))*(1.0 - cos(x2))*(1.0 - cos(x3));
      }
    }
  }
  ierr = VecRestoreArray(mask, &p_w); CHKERRQ(ierr);
  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief derivative check of one model at a velocity with a non-zero
 * mismatch: the reference is the template transported by the synthetic
 * velocity. hessian = false: relerr = worst |fd/(w'g) - 1| along the
 * gradient; hessian = true: relerr = w'Hw vs a central difference of the
 * objective, relerrgrad = w'Hw vs a central difference of the gradient
 *******************************************************************/
static PetscErrorCode DerivativeCheck(RegOpt* m_Opt, const Model& model, bool hessian,
                                      ScalarType& relerr, ScalarType& relerrgrad) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  reg::ScaField* m = nullptr;
  reg::ScaField* mR = nullptr;
  reg::VecField* v = nullptr;
  reg::CLAIRE* registration = nullptr;
  Vec mask = nullptr;
  relerr = 0;
  relerrgrad = 0;

  ierr = AllocateModel(registration, m_Opt, model); CHKERRQ(ierr);
  if (model.masked) {
    // the solver keeps a reference to the mask (freed below, after the solver)
    ierr = VecCreate(mask, m_Opt->m_Domain.nl, m_Opt->m_Domain.ng); CHKERRQ(ierr);
    ierr = ComputeSyntheticMask(mask, m_Opt); CHKERRQ(ierr);
    ierr = registration->SetMask(mask); CHKERRQ(ierr);
  }
  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(m, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(mR, m_Opt); CHKERRQ(ierr);
  ierr = ComputeSyntheticData(m->m_X, m_Opt); CHKERRQ(ierr);
  ierr = ComputeSyntheticData(v, m_Opt); CHKERRQ(ierr);

  ierr = registration->SetControlVariable(v); CHKERRQ(ierr);
  ierr = registration->InitializeSolver(); CHKERRQ(ierr);
  ierr = registration->SetReferenceImage(m->m_X); CHKERRQ(ierr);
  // reference = template transported by the synthetic velocity, so that the image
  // mismatch (and the adjoint-based part of the gradient) is non-zero at the check point
  ierr = registration->SolveForwardProblem(mR->m_X, m->m_X); CHKERRQ(ierr);
  ierr = registration->SetReferenceImage(mR->m_X); CHKERRQ(ierr);
  ierr = registration->EvaluateGradient(NULL, NULL); CHKERRQ(ierr);
  if (hessian) {
    ierr = registration->HessianMatVec(NULL, NULL); CHKERRQ(ierr);
    ierr = registration->DerivativeCheckHessian(&relerr, &relerrgrad); CHKERRQ(ierr);
  } else {
    ierr = registration->DerivativeCheckGradient(&relerr); CHKERRQ(ierr);
  }

  ierr = Free(m); CHKERRQ(ierr);
  ierr = Free(mR); CHKERRQ(ierr);
  ierr = Free(v); CHKERRQ(ierr);
  ierr = Free(registration); CHKERRQ(ierr);
  if (mask != nullptr) {
    ierr = VecDestroy(&mask); CHKERRQ(ierr);
  }

  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief checks that the objective is discretized like its gradient.
 * With zero images, the distance and its gradient are zero, so that
 * J(v) = R(v), a quadratic form, and g(v) = R'(v); then R(v) = v'g(v)/2
 * for any v. relerr = |J - v'g/2| / J at
 * v = (sin(k2 x2), sin(k3 x3), sin(k1 x1)), k = nx/4 (pi/2 per grid cell).
 * div(v) = 0, also by finite differences (each component is constant
 * along its own axis), so that the penalty on div(v) of h1-seminorm-div
 * is zero. At this frequency, a regularization norm computed by finite
 * differences (8th order) is 6% too small (--pde-differentiation finite
 * did this for h1-seminorm-div)
 *******************************************************************/
static PetscErrorCode RegularizationCheck(RegOpt* m_Opt, const Model& model, ScalarType& relerr) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  reg::ScaField* m = nullptr;
  reg::VecField* v = nullptr;
  reg::CLAIRE* registration = nullptr;
  Vec x = nullptr, g = nullptr;
  ScalarType *p_v1 = nullptr, *p_v2 = nullptr, *p_v3 = nullptr;
  ScalarType J = 0, vg = 0, k[3], x1, x2, x3;
  const IntType nl = m_Opt->m_Domain.nl, ng = m_Opt->m_Domain.ng;
  relerr = 0;

  ierr = AllocateModel(registration, m_Opt, model); CHKERRQ(ierr);
  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(m, m_Opt); CHKERRQ(ierr);
  ierr = VecSet(m->m_X, 0.0); CHKERRQ(ierr);

  for (int j = 0; j < 3; ++j) k[j] = static_cast<ScalarType>(m_Opt->m_Domain.nx[j]/4);
  ierr = VecGetArray(v->m_X1, &p_v1); CHKERRQ(ierr);
  ierr = VecGetArray(v->m_X2, &p_v2); CHKERRQ(ierr);
  ierr = VecGetArray(v->m_X3, &p_v3); CHKERRQ(ierr);
  for (IntType i1 = 0; i1 < m_Opt->m_Domain.isize[0]; ++i1) {
    for (IntType i2 = 0; i2 < m_Opt->m_Domain.isize[1]; ++i2) {
      for (IntType i3 = 0; i3 < m_Opt->m_Domain.isize[2]; ++i3) {
        x1 = m_Opt->m_Domain.hx[0]*static_cast<ScalarType>(i1 + m_Opt->m_Domain.istart[0]);
        x2 = m_Opt->m_Domain.hx[1]*static_cast<ScalarType>(i2 + m_Opt->m_Domain.istart[1]);
        x3 = m_Opt->m_Domain.hx[2]*static_cast<ScalarType>(i3 + m_Opt->m_Domain.istart[2]);
        const IntType i = reg::GetLinearIndex(i1, i2, i3, m_Opt->m_Domain.isize);
        p_v1[i] = sin(k[1]*x2);
        p_v2[i] = sin(k[2]*x3);
        p_v3[i] = sin(k[0]*x1);
      }
    }
  }
  ierr = VecRestoreArray(v->m_X1, &p_v1); CHKERRQ(ierr);
  ierr = VecRestoreArray(v->m_X2, &p_v2); CHKERRQ(ierr);
  ierr = VecRestoreArray(v->m_X3, &p_v3); CHKERRQ(ierr);

  ierr = registration->SetControlVariable(v); CHKERRQ(ierr);
  ierr = registration->InitializeSolver(); CHKERRQ(ierr);
  ierr = registration->SetReferenceImage(m->m_X); CHKERRQ(ierr);
  ierr = registration->SetTemplateImage(m->m_X); CHKERRQ(ierr);

  ierr = VecCreate(x, 3*nl, 3*ng); CHKERRQ(ierr);
  ierr = VecDuplicate(x, &g); CHKERRQ(ierr);
  ierr = v->GetComponents(x); CHKERRQ(ierr);
  // the objective solves the state equation, which the gradient needs
  ierr = registration->EvaluateObjective(&J, x); CHKERRQ(ierr);
  ierr = registration->EvaluateGradient(g, x); CHKERRQ(ierr);
  ierr = VecTDot(x, g, &vg); CHKERRQ(ierr);
  relerr = std::abs(J - 0.5*vg)/std::abs(J);

  ierr = VecDestroy(&x); CHKERRQ(ierr);
  ierr = VecDestroy(&g); CHKERRQ(ierr);
  ierr = Free(m); CHKERRQ(ierr);
  ierr = Free(v); CHKERRQ(ierr);
  ierr = Free(registration); CHKERRQ(ierr);

  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief runs the regularization check for the models with the l2
 * distance (ncc is not defined for zero images), with spectral and with
 * finite differences; restores the model of m_Opt afterwards
 *******************************************************************/
static PetscErrorCode RegularizationChecks(RegOpt* m_Opt, double tol) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  const DMType distance0 = m_Opt->m_Distance.type;
  const RegNormType norm0 = m_Opt->m_RegNorm.type;
  const RegModel model0 = m_Opt->m_RegModel;
  const DifferentiationType diff0 = m_Opt->m_Diff.diffPDE;
  const struct { DifferentiationType type; const char* name; } schemes[] = {
    {SPECTRAL, "spectral"}, {FINITE, "finite"}, {FINITEGRADIENT, "finite-gradient"}};
  for (const auto& scheme : schemes) {
    m_Opt->m_Diff.diffPDE = scheme.type;
    for (const Model& model : kModels) {
      if (model.distance != SL2 || model.masked) continue;
      ScalarType relerr = 0;
      ierr = RegularizationCheck(m_Opt, model, relerr); CHKERRQ(ierr);
      const std::string name = std::string("objective (") + model.name + ", " + scheme.name + "): |R - v'g/2| / R";
      ierr = Check(name.c_str(), relerr, tol); CHKERRQ(ierr);
    }
  }
  m_Opt->m_Distance.type = distance0;
  m_Opt->m_RegNorm.type = norm0;
  m_Opt->m_RegModel = model0;
  m_Opt->m_Diff.diffPDE = diff0;
  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief runs the derivative check for all models; restores the model
 * of m_Opt afterwards
 *******************************************************************/
static PetscErrorCode DerivativeChecks(RegOpt* m_Opt, bool hessian, double tol) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  const DMType distance0 = m_Opt->m_Distance.type;
  const RegNormType norm0 = m_Opt->m_RegNorm.type;
  const RegModel model0 = m_Opt->m_RegModel;
  for (const Model& model : kModels) {
    ScalarType relerr = 0, relerrgrad = 0;
    ierr = DerivativeCheck(m_Opt, model, hessian, relerr, relerrgrad); CHKERRQ(ierr);
    const std::string name = std::string(hessian ? "hessian (" : "gradient (") + model.name;
    if (!hessian) {
      ierr = Check((name + "): |fd/(w'g) - 1| along g").c_str(), relerr, tol); CHKERRQ(ierr);
      continue;
    }
    // H is the derivative of the computed gradient (all models)
    ierr = Check((name + "): w'Hw vs central difference of g").c_str(), relerrgrad, tol); CHKERRQ(ierr);
    // H is the curvature of J. For h1-seminorm-div, CLAIREDivReg premultiplies the gradient
    // and the Hessian by an operator Q (the identity for div(v) = 0), so that the term of the
    // penalty on div(v) cancels and H = beta_v A + Q H_D; the checks use a divergence-free
    // direction w (DerivativeCheckDirection), along which w'Hw is the curvature of J (along a
    // random direction, w'Hw was about half of it: 4.5e-3 vs 8.7e-3). The Newton step is the
    // same, since Q cancels in Q H dv = -Q g.
    ierr = Check((name + "): w'Hw vs central difference of J").c_str(), relerr, tol); CHKERRQ(ierr);
  }
  m_Opt->m_Distance.type = distance0;
  m_Opt->m_RegNorm.type = norm0;
  m_Opt->m_RegModel = model0;
  PetscFunctionReturn(ierr);
}

PetscErrorCode TestGradient(RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  std::cout << "starting gradient unit test" << std::endl;
  // the objective is discretized like its gradient (exact identity, up to round-off)
  ierr = RegularizationChecks(m_Opt, RoundoffTol(1E3)); CHKERRQ(ierr);
  // worst |fd/(w'g) - 1| along the gradient direction, over several step sizes: catches
  // missing scale factors (e.g. hd, ht), sign errors and factor-2 errors. Measured worst case
  // 0.10 (sl2, h1-seminorm) on 32^3/64^3 grids with nt = 4 and 16; see
  // DerivativeCheckGradient for why it is not tighter (GPU texture interpolation).
  ierr = DerivativeChecks(m_Opt, false, 2.5E-1); CHKERRQ(ierr);
  PetscFunctionReturn(ierr);
}

PetscErrorCode TestHessian(RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  std::cout << "starting hessian unit test" << std::endl;
  // the Gauss-Newton Hessian approximates the curvature; measured <= 1e-2 (sl2, h1-seminorm;
  // 32^3/64^3 grids, nt = 4..16)
  ierr = DerivativeChecks(m_Opt, true, 5E-2); CHKERRQ(ierr);
  PetscFunctionReturn(ierr);
}


}} // namespace reg

#endif // _TESTINTERPOLATION_CPP_

