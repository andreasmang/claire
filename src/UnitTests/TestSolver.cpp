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

#ifndef _TESTSOLVER_CPP_
#define _TESTSOLVER_CPP_

#include <math.h>
#include <sstream>
#include <algorithm>
#include "UnitTestOpt.hpp"
#include "CLAIRE.hpp"
#include "CLAIREInterface.hpp"
#include "ReadWriteReg.hpp"
#include "VecField.hpp"

// tolerances; measured on 32^3 and 64^3 grids, nt = 4 and 16, 1 and 2 ranks:
// jacobian, v = (a sin(x1), 0, 0): max error 1.3e-3 to 2.0e-3, mean of the inverse-map det 1e-5 to 1e-4
#define JAC_TOL_SIN 1E-2
#define JAC_TOL_MEAN 1E-3
// registration (nt = 4): relative mismatch 0.074, 3 Gauss-Newton iterations, 6 Hessian matvecs
#define REG_TOL_MISMATCH 1E-1
#define REG_MAX_ITER 6
#define REG_MAX_HESSMATVEC 15

namespace reg {
namespace UnitTest {

// max |det - ref(x1)|, mean(det), mean(1/det), min and max of det over all grid points and ranks
static PetscErrorCode DetError(Vec detj, RegOpt* m_Opt, double (*ref)(double, double), double a,
                               double& maxerr, double& mean, double& meaninv, double& mindet, double& maxdet) {
  PetscErrorCode ierr = 0;
  const ScalarType* p = nullptr;
  IntType* isize = m_Opt->m_Domain.isize;
  IntType* istart = m_Opt->m_Domain.istart;
  double lmax[3] = {0, -1E30, -1E30}, gmax[3];  // max error, max det, -min det
  double lsum[2] = {0, 0}, gsum[2];            // sum of det, sum of 1/det
  PetscFunctionBegin;
  ierr = VecGetArrayRead(detj, &p); CHKERRQ(ierr);
  for (IntType i1 = 0; i1 < isize[0]; ++i1) {
    const double x1 = m_Opt->m_Domain.hx[0]*static_cast<double>(i1 + istart[0]);
    const double r = ref(x1, a);
    for (IntType i2 = 0; i2 < isize[1]; ++i2) {
      for (IntType i3 = 0; i3 < isize[2]; ++i3) {
        const double d = p[GetLinearIndex(i1, i2, i3, isize)];
        lmax[0] = std::max(lmax[0], std::abs(d - r));
        lmax[1] = std::max(lmax[1], d);
        lmax[2] = std::max(lmax[2], -d);
        lsum[0] += d;
        lsum[1] += 1./d;
      }
    }
  }
  ierr = VecRestoreArrayRead(detj, &p); CHKERRQ(ierr);
  MPI_Allreduce(lmax, gmax, 3, MPI_DOUBLE, MPI_MAX, PETSC_COMM_WORLD);
  MPI_Allreduce(lsum, gsum, 2, MPI_DOUBLE, MPI_SUM, PETSC_COMM_WORLD);
  maxerr = gmax[0];
  maxdet = gmax[1];
  mindet = -gmax[2];
  mean = gsum[0]/static_cast<double>(m_Opt->m_Domain.ng);
  meaninv = gsum[1]/static_cast<double>(m_Opt->m_Domain.ng);
  PetscFunctionReturn(ierr);
}

static double DetOne(double, double) { return 1.0; }

// v = (a sin(x1), 0, 0): the flow X(x, t) of dX/dt = v(X) satisfies tan(X/2) = e^{a t} tan(x/2).
// The solver integrates dJ/dt + v.grad(J) = alpha J div(v) for t in [0, 1]:
//  - alpha = +1 (default): the Jacobian of the flow, evaluated at the departure point of x,
//    i.e., the volume change of the material now at x: e^{a} cos^2(x/2) + e^{-a} sin^2(x/2)
//  - alpha = -1 (-invdefgrad): its reciprocal, the Jacobian of the inverse map X(., 1)^{-1}:
//    e^{-a}/(cos^2(x/2) + e^{-2a} sin^2(x/2)); its mean over the periodic domain is 1
static double DetFlowAtDeparture(double x1, double a) {
  const double c = cos(0.5*x1), s = sin(0.5*x1);
  return exp(a)*c*c + exp(-a)*s*s;
}
static double DetInverseMap(double x1, double a) {
  return 1./DetFlowAtDeparture(x1, a);
}

/********************************************************************
 * @brief determinant of the deformation gradient for velocities with
 * known answers:
 *  - a divergence-free velocity: det = 1 (checks that the divergence
 *    term vanishes; transporting a constant is exact)
 *  - v = (a sin(x1), 0, 0): one-dimensional flow with an analytic
 *    Jacobian, for the default and the inverse (-invdefgrad) form; the
 *    Jacobian of the inverse map must also have mean 1 over the
 *    periodic domain (conservation of volume)
 *******************************************************************/
PetscErrorCode TestJacobian(RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  Msg("starting jacobian unit test");

  reg::CLAIRE* registration = nullptr;
  reg::ReadWriteReg* readwrite = nullptr;
  reg::VecField* v = nullptr;
  Vec detj = nullptr;
  double maxerr = 0, mean = 0, meaninv = 0, mindet = 0, maxdet = 0;
  const double a = 0.5;
  const bool invdefgrad0 = m_Opt->m_RegFlags.invdefgrad;
  std::ostringstream ss;

  ierr = AllocateOnce(registration, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = VecCreate(detj, m_Opt->m_Domain.nl, m_Opt->m_Domain.ng); CHKERRQ(ierr);

  try { readwrite = new reg::ReadWriteReg(m_Opt); }
  catch (std::bad_alloc& err) { ierr = reg::ThrowError(err); CHKERRQ(ierr); }
  ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);
  ierr = registration->SetControlVariable(v); CHKERRQ(ierr);
  ierr = registration->InitializeSolver(); CHKERRQ(ierr);

  // divergence-free: v = (cos(x2) cos(x3), sin(x3) sin(x1), cos(x1) cos(x2))/2
  m_Opt->m_RegFlags.invdefgrad = false;
  ierr = ComputeSyntheticData(v, m_Opt, 2); CHKERRQ(ierr);
  ierr = v->Scale(0.5); CHKERRQ(ierr);
  ierr = registration->ComputeDetDefGrad(false, detj); CHKERRQ(ierr);
  ierr = DetError(detj, m_Opt, DetOne, 0, maxerr, mean, meaninv, mindet, maxdet); CHKERRQ(ierr);
  // baseline 7e-7
  ierr = Check("jacobian, divergence-free v: max |det - 1|", maxerr, RoundoffTol(100)); CHKERRQ(ierr);

  // v = (a sin(x1), 0, 0)
  {
    ScalarType *p1 = nullptr;
    IntType* isize = m_Opt->m_Domain.isize;
    ierr = v->SetValue(0.0); CHKERRQ(ierr);
    ierr = VecGetArray(v->m_X1, &p1); CHKERRQ(ierr);
    for (IntType i1 = 0; i1 < isize[0]; ++i1) {
      const double x1 = m_Opt->m_Domain.hx[0]*static_cast<double>(i1 + m_Opt->m_Domain.istart[0]);
      for (IntType i2 = 0; i2 < isize[1]; ++i2)
        for (IntType i3 = 0; i3 < isize[2]; ++i3)
          p1[GetLinearIndex(i1, i2, i3, isize)] = static_cast<ScalarType>(a*sin(x1));
    }
    ierr = VecRestoreArray(v->m_X1, &p1); CHKERRQ(ierr);
  }
  for (int inv = 0; inv < 2; ++inv) {
    m_Opt->m_RegFlags.invdefgrad = (inv == 1);
    ierr = registration->ComputeDetDefGrad(false, detj); CHKERRQ(ierr);
    ierr = DetError(detj, m_Opt, inv ? DetInverseMap : DetFlowAtDeparture, a,
                    maxerr, mean, meaninv, mindet, maxdet); CHKERRQ(ierr);
    const double meanmap = inv ? mean : meaninv;  // mean of the Jacobian of the inverse map
    std::string name = std::string("jacobian, v = (a sin(x1), 0, 0)") + (inv ? ", -invdefgrad" : "");
    ss << name << ": det in [" << mindet << ", " << maxdet << "], exact [" << exp(-a) << ", " << exp(a) << "]";
    Msg(ss.str()); ss.str("");
    ierr = Check((name + ": max error").c_str(), maxerr, JAC_TOL_SIN); CHKERRQ(ierr);
    ierr = Check((name + ": mean of inverse-map det - 1").c_str(), std::abs(meanmap - 1.), JAC_TOL_MEAN); CHKERRQ(ierr);
  }
  m_Opt->m_RegFlags.invdefgrad = invdefgrad0;

  ierr = VecDestroy(&detj); CHKERRQ(ierr);
  ierr = Free(registration); CHKERRQ(ierr);
  ierr = Free(v); CHKERRQ(ierr);
  delete readwrite;

  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief end-to-end registration: solves synthetic problem 0 (the
 * reference is the template transported by a known velocity) with the
 * default solver settings, and checks that the solver converges
 * (relative gradient norm below -opttol) within a bounded number of
 * Gauss-Newton iterations and Hessian matvecs, and that the mismatch
 * is reduced. Catches regressions in the line search, the Krylov
 * solver, the preconditioner and the solver logic, which the other
 * tests do not cover.
 *******************************************************************/
PetscErrorCode TestRegistration(RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  Msg("starting registration unit test");

  reg::CLAIREInterface* registration = nullptr;
  reg::ReadWriteReg* readwrite = nullptr;
  std::ostringstream ss;

  m_Opt->m_RegFlags.synprobid = 0;
  m_Opt->m_RegFlags.runsynprob = true;
  // tighter than the default relative gradient tolerance (5e-2), which this problem reaches
  // after two iterations
  m_Opt->m_OptPara.tol[2] = 1E-2;

  try { registration = new reg::CLAIREInterface(m_Opt); }
  catch (std::bad_alloc& err) { ierr = reg::ThrowError(err); CHKERRQ(ierr); }
  try { readwrite = new reg::ReadWriteReg(m_Opt); }
  catch (std::bad_alloc& err) { ierr = reg::ThrowError(err); CHKERRQ(ierr); }

  ierr = registration->SetReadWrite(readwrite); CHKERRQ(ierr);
  ierr = registration->Run(); CHKERRQ(ierr);

  const double relmismatch = m_Opt->m_Monitor.dval/m_Opt->m_Monitor.dval0;
  const double relgrad = m_Opt->m_Monitor.gradnorm/m_Opt->m_Monitor.gradnorm0;
  const double iter = m_Opt->GetCounter(ITERATIONS);
  const double hessmatvec = m_Opt->GetCounter(HESSMATVEC);
  ss << "relative mismatch " << relmismatch << ", relative gradient " << relgrad
     << ", " << iter << " Gauss-Newton iterations, " << hessmatvec << " Hessian matvecs";
  Msg(ss.str()); ss.str("");

  ierr = Check("registration: relative gradient (converged)", relgrad, m_Opt->m_OptPara.tol[2]); CHKERRQ(ierr);
  ierr = Check("registration: relative mismatch", relmismatch, REG_TOL_MISMATCH); CHKERRQ(ierr);
  ierr = Check("registration: Gauss-Newton iterations", iter, REG_MAX_ITER); CHKERRQ(ierr);
  ierr = Check("registration: Hessian matvecs", hessmatvec, REG_MAX_HESSMATVEC); CHKERRQ(ierr);

  delete registration;
  delete readwrite;

  PetscFunctionReturn(ierr);
}

}}  // namespace reg::UnitTest

#endif  // _TESTSOLVER_CPP_
