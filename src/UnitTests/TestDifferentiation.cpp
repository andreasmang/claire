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

#ifndef _TESTDIFFERENTIATION_CPP_
#define _TESTDIFFERENTIATION_CPP_

#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <sstream>
#include "UnitTestOpt.hpp"
#include "Differentiation.hpp"
#include "DifferentiationSM.hpp"
#include "DifferentiationFD.hpp"
#include "VecField.hpp"

#ifdef REG_HAS_CUDA
#define TEST_FD
#endif
//#define SPECTRAL_ANALYSIS

namespace reg {
namespace UnitTest {

PetscErrorCode TestDifferentiation(UnitTestOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  
  int rank;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  
  if (rank == 0) std::cout << "starting differentiation unit test" << std::endl;

  // tolerances for the default grid (nx = 32): the 8th-order finite differences are
  // limited by discretization (baseline 4e-4), the spectral operators by round-off
  // (baseline <= 4e-6 in single precision)
  const double tol_fd = 5E-3;
  const double tol_spectral = RoundoffTol(300);

  Free(m_Opt->m_FFT_coarse.fft);
#ifdef REG_HAS_CUDA
  printf("rank %2i uses GPU %2i\n", rank, m_Opt->m_gpu_id);
  {
    FourierTransform fft = m_Opt->m_FFT;
    //fft.fft = nullptr;
    //fft.nx[0] = m_Opt->m_Domain.nx[0];
    //fft.nx[1] = m_Opt->m_Domain.nx[1];
    //fft.nx[2] = m_Opt->m_Domain.nx[2];
    //fft.fft = m_Opt->m_FFT.fft;
    //AllocateOnce(fft.fft, m_Opt, &fft);
    ComplexType *spectral;
    ScalarType *real;
    cudaMalloc(&spectral, fft.nalloc);
    cudaMalloc(&real, fft.nalloc);
    
    MPI_Barrier(PETSC_COMM_WORLD);
    for (int r=0; r<m_Opt->rep; ++r) {
      fft.fft->FFT_R2C(real, spectral);
      fft.fft->FFT_C2R(spectral, real);
    }
    MPI_Barrier(PETSC_COMM_WORLD);
    
    for (int r=0; r<m_Opt->rep; ++r) {
      ZeitGeist_define(FFT_LIB);
      ZeitGeist_tick(FFT_LIB);
      fft.fft->FFT_R2C(real, spectral);
      fft.fft->Scale(spectral, 1./static_cast<ScalarType>(fft.nx[0]*fft.nx[1]*fft.nx[2]));
      fft.fft->FFT_C2R(spectral, real);
      ZeitGeist_tock(FFT_LIB);
    }
    
    cudaFree(spectral);
    cudaFree(real);
  }
#endif
  
  DifferentiationSM *m_dif = nullptr;
  DifferentiationFD *m_fd = nullptr;
  VecField *v = nullptr;
  VecField *dv = nullptr;
  VecField *ref = nullptr;
  VecField *t = nullptr;
  ScalarType value = 0;
  ScalarType vnorm = 0;

  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(dv, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(ref, m_Opt); CHKERRQ(ierr);
  //ierr = AllocateOnce(t, m_Opt); CHKERRQ(ierr);
    
  ierr = AllocateOnce(m_dif, m_Opt); CHKERRQ(ierr);
#ifdef TEST_FD  
  ierr = AllocateOnce(m_fd, m_Opt); CHKERRQ(ierr);
#endif
  //m_dif->SetupSpectralData();
  //m_fd->SetupData();
  
  MPI_Barrier(PETSC_COMM_WORLD);
  
  ierr = ComputeDiffFunction(v, ref, 0, m_Opt); CHKERRQ(ierr); // Grad
#ifdef TEST_FD  
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_fd->Gradient(dv, v->m_X1); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X2, -1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD grad_1 error l2", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD grad_2 error l2", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD grad_3 error l2", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD grad_1 error linf", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD grad_2 error linf", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD grad_3 error linf", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
#endif
  MPI_Barrier(PETSC_COMM_WORLD);
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_dif->Gradient(dv, v->m_X1); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X2, -1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: grad_1 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: grad_2 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: grad_3 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: grad_1 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: grad_2 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: grad_3 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);

  MPI_Barrier(PETSC_COMM_WORLD);
    
  if (rank == 0) std::cout << std::endl;
  ierr = ComputeDiffFunction(v, ref, 1, m_Opt); CHKERRQ(ierr); // Div
#ifdef TEST_FD
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_fd->Divergence(dv->m_X1, v); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD div error l2", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: FD div error linf", value/(vnorm==0.0?1.:vnorm), tol_fd); CHKERRQ(ierr);
#endif
  MPI_Barrier(PETSC_COMM_WORLD);
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_dif->Divergence(dv->m_X1, v); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: div error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: div error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  
  MPI_Barrier(PETSC_COMM_WORLD);
  if (rank == 0) std::cout << std::endl;
  ierr = ComputeDiffFunction(v, ref, 2, m_Opt); CHKERRQ(ierr); // Lap
#ifdef TEST_FD
  /*ierr = m_fd->Laplacian(dv->m_X1, v->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;*/
#endif
  MPI_Barrier(PETSC_COMM_WORLD);
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_dif->Laplacian(dv->m_X1, v->m_X1); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap scalar error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap scalar linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  
  MPI_Barrier(PETSC_COMM_WORLD);
  if (rank == 0)std::cout << std::endl;
  ierr = ComputeDiffFunction(v, ref, 2, m_Opt); CHKERRQ(ierr); // Lap
#ifdef TEST_FD
  /*ierr = m_fd->RegLapOp(dv, v, 1.); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X1, 1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X2, 1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X3, 1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap vector_1 error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap vector_2 error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap vector_3 error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap vector_1 error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap vector_2 error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD lap vector_3 error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;*/
#endif
  MPI_Barrier(PETSC_COMM_WORLD);
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_dif->RegLapOp(dv, v, 1.); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, 1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X2, 1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X3, 1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap vector_1 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap vector_2 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap vector_3 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap vector_1 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap vector_2 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap vector_3 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  
  MPI_Barrier(PETSC_COMM_WORLD);
  if (rank == 0)std::cout << std::endl;
  ierr = ComputeDiffFunction(ref, v, 2, m_Opt); CHKERRQ(ierr); // Lap
#ifdef TEST_FD
  /*ierr = m_fd->InvRegLapOp(dv, v, false, -1.); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X2, -1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD inv lap vector_1 error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD inv lap vector_2 error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD inv lap vector_3 error l2: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD inv lap vector_1 error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD inv lap vector_2 error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  if (rank == 0) std::cout << "FD inv lap vector_3 error linf: " << value/(vnorm==0.0?1.:vnorm) << std::endl;*/
#endif
  MPI_Barrier(PETSC_COMM_WORLD);
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_dif->InvRegLapOp(dv, v, false, -1.); CHKERRQ(ierr);
  }
  ierr = VecAXPY(dv->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X2, -1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(dv->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: inv lap vector_1 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: inv lap vector_2 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: inv lap vector_3 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: inv lap vector_1 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: inv lap vector_2 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(dv->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: inv lap vector_3 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  
  MPI_Barrier(PETSC_COMM_WORLD);
  if (rank == 0)std::cout << std::endl;
  ierr = ComputeDiffFunction(ref, v, 2, m_Opt); CHKERRQ(ierr); // Lap
  ref->Copy(v);
  for (int r=0; r<m_Opt->rep; ++r) {
    ierr = m_dif->InvRegLapOp(dv, v, false, -1.); CHKERRQ(ierr);
    ierr = m_dif->RegLapOp(v, dv, -1.); CHKERRQ(ierr);
  }
  ierr = VecAXPY(v->m_X1, -1., ref->m_X1); CHKERRQ(ierr);
  ierr = VecAXPY(v->m_X2, -1., ref->m_X2); CHKERRQ(ierr);
  ierr = VecAXPY(v->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(v->m_X1, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap inv lap vector_1 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(v->m_X2, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap inv lap vector_2 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(v->m_X3, NORM_2, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap inv lap vector_3 error l2", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X1, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(v->m_X1, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap inv lap vector_1 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X2, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(v->m_X2, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap inv lap vector_2 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  ierr = VecNorm(ref->m_X3, NORM_INFINITY, &vnorm); CHKERRQ(ierr);
  ierr = VecNorm(v->m_X3, NORM_INFINITY, &value); CHKERRQ(ierr);
  ierr = Check("differentiation: lap inv lap vector_3 error linf", value/(vnorm==0.0?1.:vnorm), tol_spectral); CHKERRQ(ierr);
  
  MPI_Barrier(PETSC_COMM_WORLD);
#ifdef SPECTRAL_ANALYSIS
  printf("\nSpectral Analysis 1st and 2nd derivative\n  w, FD8, FFT\n");
  for (int w=1; w<m_Opt->m_Domain.nx[2]/2; ++w) {
    printf("%3i",w);
    ierr = ComputeGradSpectral(w, v, ref, m_Opt); CHKERRQ(ierr);
#ifdef TEST_FD
    ierr = m_fd->Gradient(dv, v->m_X1); CHKERRQ(ierr);
    ierr = VecAXPY(dv->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
    ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
    printf(", %.5e", value/(vnorm==0.0?1.:vnorm));
#endif
    ierr = m_dif->Gradient(dv, v->m_X1); CHKERRQ(ierr);
    ierr = VecAXPY(dv->m_X3, -1., ref->m_X3); CHKERRQ(ierr);
    ierr = VecNorm(ref->m_X3, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
    printf(", %.5e", value/(vnorm==0.0?1.:vnorm));
#ifdef TEST_FD
    ierr = m_fd->Laplacian(dv->m_X1, v->m_X1); CHKERRQ(ierr);
    ierr = VecAXPY(dv->m_X1, -1, ref->m_X1); CHKERRQ(ierr);
    ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
    printf(", %.5e", value/(vnorm==0.0?1.:vnorm));
#endif
    ierr = m_dif->Laplacian(dv->m_X1, v->m_X1); CHKERRQ(ierr);
    ierr = VecAXPY(dv->m_X1, -1, ref->m_X1); CHKERRQ(ierr);
    ierr = VecNorm(ref->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X1, NORM_2, &value); CHKERRQ(ierr);
    printf(", %.5e\n", value/(vnorm==0.0?1.:vnorm));
  }
#endif

  ierr = Free(v); CHKERRQ(ierr);
  ierr = Free(dv); CHKERRQ(ierr);
  ierr = Free(m_dif); CHKERRQ(ierr);
  ierr = Free(t); CHKERRQ(ierr);
  
  PetscFunctionReturn(ierr);
}

PetscErrorCode TestSpectrum(UnitTestOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  
  int rank;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  
  if (rank == 0) std::cout << "starting spectral differentiation unit test" << std::endl;
  
  Free(m_Opt->m_FFT_coarse.fft);
#ifdef REG_HAS_CUDA
  printf("rank %2i uses GPU %2i\n", rank, m_Opt->m_gpu_id);
  {
    FourierTransform fft = m_Opt->m_FFT;
    ComplexType *spectral;
    ScalarType *real;
    cudaMalloc(&spectral, fft.nalloc);
    cudaMalloc(&real, fft.nalloc);
    
    MPI_Barrier(PETSC_COMM_WORLD);
    for (int r=0; r<m_Opt->rep; ++r) {
      fft.fft->FFT_R2C(real, spectral);
      fft.fft->FFT_C2R(spectral, real);
    }
    MPI_Barrier(PETSC_COMM_WORLD);
    
    for (int r=0; r<m_Opt->rep; ++r) {
      ZeitGeist_define(FFT_LIB);
      ZeitGeist_tick(FFT_LIB);
      fft.fft->FFT_R2C(real, spectral);
      fft.fft->Scale(spectral, 1./static_cast<ScalarType>(fft.nx[0]*fft.nx[1]*fft.nx[2]));
      fft.fft->FFT_C2R(spectral, real);
      ZeitGeist_tock(FFT_LIB);
    }
    
    cudaFree(spectral);
    cudaFree(real);
  }
#endif
  
  DifferentiationSM *m_dif = nullptr;
  DifferentiationFD *m_fd = nullptr;
  ScaField *x = nullptr;
  VecField *v = nullptr;
  VecField *dv = nullptr;
  ScalarType value = 0;
  ScalarType vnorm = 0;
  
  ierr = AllocateOnce(m_dif, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(m_fd, m_Opt); CHKERRQ(ierr);
  //ierr = FreeMemory(m_Opt->m_FFT.fft->m_WorkSpace);
  //ierr = AllocateMemoryOnce(m_Opt->m_FFT.fft->m_WorkSpace, m_Opt->m_FFT.nalloc);

  ierr = AllocateOnce(x, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(v, m_Opt, x->m_X,x->m_X,x->m_X); CHKERRQ(ierr);
  ierr = AllocateOnce(dv, m_Opt); CHKERRQ(ierr);
  
  MPI_Barrier(PETSC_COMM_WORLD);
  
  int wnq = m_Opt->m_Domain.nx[2]/2;
  if (m_Opt->m_Domain.nx[1]/2 < wnq) wnq = m_Opt->m_Domain.nx[1]/2;
  if (m_Opt->m_Domain.nx[0]/2 < wnq) wnq = m_Opt->m_Domain.nx[0]/2;
  
  bool print_spectrum = true;
  double div_l2 = 0;
  double div2_l2 = 0;
  double div_min_l2 = 1;
  double div_max_l2 = 0;
  double ilap_l2 = 0;
  double ilap_min_l2 = 1;
  double ilap_max_l2 = 0;
  double ilap2_l2 = 0;
  
  if (rank == 0 && print_spectrum) std::cout << "w,div_fft,div_fd,invlap\n";
  for (int w=1; w<wnq; ++w) {
    ierr = ComputeDiffFunction(v, dv, -w, m_Opt); CHKERRQ(ierr);
    
    ierr = m_dif->DivergenceX1(dv->m_X3, v->m_X1); CHKERRQ(ierr); // Div
    ierr = VecAXPY(dv->m_X3, -1., dv->m_X1); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
    value = value/(vnorm==0.0?1.:vnorm);
    div_l2 += value;
    div2_l2 += value*value;
    if (value < div_min_l2) div_min_l2 = value;
    if (value > div_max_l2) div_max_l2 = value;
    if (rank == 0 && print_spectrum) std::cout << w << "," << value << ",";
    
    ierr = m_fd->DivergenceX1(dv->m_X3, v->m_X1); CHKERRQ(ierr); // Div
    ierr = VecAXPY(dv->m_X3, -1., dv->m_X1); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
    value = value/(vnorm==0.0?1.:vnorm);
    if (rank == 0 && print_spectrum) std::cout << value << ",";
    
    ierr = m_dif->InvRegLapOp(dv->m_X3, dv->m_X2, false, -1.); CHKERRQ(ierr);
    ierr = VecAXPY(dv->m_X3, -1., v->m_X1); CHKERRQ(ierr);
    ierr = VecNorm(v->m_X1, NORM_2, &vnorm); CHKERRQ(ierr);
    ierr = VecNorm(dv->m_X3, NORM_2, &value); CHKERRQ(ierr);
    value = value/(vnorm==0.0?1.:vnorm);
    ilap_l2 += value;
    ilap2_l2 += value*value;
    if (value < ilap_min_l2) ilap_min_l2 = value;
    if (value > ilap_max_l2) ilap_max_l2 = value;
    if (rank == 0 && print_spectrum) std::cout << value << std::endl;
  }
  
  double iN = 1./double(wnq-1);
  if(rank == 0) {
    std::cout << "wnq,mean_div,sig_div,min_div,max_div,mean_ilap,sig_ilap,min_ilap,max_ilap\n";
    std::cout << wnq << "," << iN*div_l2 << ",";
    std::cout << sqrt(iN*div2_l2 - (iN*div_l2*iN*div_l2)) << "," << div_min_l2 << "," << div_max_l2 << ",";
    std::cout << iN*ilap_l2 << ",";
    std::cout << sqrt(iN*ilap2_l2 - (iN*ilap_l2*iN*ilap_l2)) << "," << ilap_min_l2 << "," << ilap_max_l2 << "\n";
  }

  // spectral operators are exact for these modes up to round-off (baseline <= 3e-6);
  // the finite-difference column (div_fd) loses accuracy with w by design and is not checked
  ierr = Check("spectral: divergence, max relative error over w", div_max_l2, RoundoffTol(300)); CHKERRQ(ierr);
  ierr = Check("spectral: inverse laplacian, max relative error over w", ilap_max_l2, RoundoffTol(300)); CHKERRQ(ierr);

  ierr = Free(v); CHKERRQ(ierr);
  ierr = Free(dv); CHKERRQ(ierr);
  ierr = Free(m_dif); CHKERRQ(ierr);
  
  PetscFunctionReturn(ierr);
}

}} // namespace reg

#endif // _TESTINTERPOLATION_CPP_

