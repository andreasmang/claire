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

#ifndef _TESTREGULARIZATION_CPP
#define _TESTREGULARIZATION_CPP

#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <sstream>
#include <algorithm>
#include "UnitTestOpt.hpp"
#include "Regularization.hpp"
#include "RegularizationL2.hpp"
#include "RegularizationH1.hpp"
#include "RegularizationH2.hpp"
#include "RegularizationH3.hpp"
#include "RegularizationH1SN.hpp"
#include "RegularizationH2SN.hpp"
#include "RegularizationH3SN.hpp"
#include "VecField.hpp"

namespace reg {
namespace UnitTest {
  
// <a, b> for vector fields
static PetscErrorCode Dot(VecField* a, VecField* b, double& value) {
  PetscErrorCode ierr = 0;
  ScalarType d1, d2, d3;
  PetscFunctionBegin;
  ierr = VecTDot(a->m_X1, b->m_X1, &d1); CHKERRQ(ierr);
  ierr = VecTDot(a->m_X2, b->m_X2, &d2); CHKERRQ(ierr);
  ierr = VecTDot(a->m_X3, b->m_X3, &d3); CHKERRQ(ierr);
  value = static_cast<double>(d1) + d2 + d3;
  PetscFunctionReturn(ierr);
}

// removes the mean (the constant Fourier mode) of each component
static PetscErrorCode RemoveMean(VecField* a, RegOpt* m_Opt) {
  PetscErrorCode ierr = 0;
  Vec x[3] = {a->m_X1, a->m_X2, a->m_X3};
  PetscFunctionBegin;
  for (int k = 0; k < 3; ++k) {
    ScalarType sum = 0;
    ierr = VecSum(x[k], &sum); CHKERRQ(ierr);
    ierr = VecShift(x[k], -sum/static_cast<ScalarType>(m_Opt->m_Domain.ng)); CHKERRQ(ierr);
  }
  PetscFunctionReturn(ierr);
}

// relative difference ||a - s*b|| / ||s*b|| of two vector fields
static PetscErrorCode RelDiff(VecField* a, VecField* b, double s, VecField* work, double& err) {
  PetscErrorCode ierr = 0;
  ScalarType nd = 0, nb = 0;
  PetscFunctionBegin;
  ierr = work->WAXPY(static_cast<ScalarType>(-s), b, a); CHKERRQ(ierr);
  ierr = work->Norm2(nd); CHKERRQ(ierr);
  ierr = b->Norm2(nb); CHKERRQ(ierr);
  err = sqrt(static_cast<double>(nd))/(std::abs(s)*sqrt(static_cast<double>(nb)));
  PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief tests all regularization norms (independent of -regnorm).
 * The test velocity v = (sin(x3) cos(x2) sin(x2), ...) only has Fourier
 * modes with |k|^2 = 5, so each regularization operator A acts on v as
 * a scalar lambda, and ||v||^2 = 3 pi^3/2. For each norm, it checks
 *  - the functional:  R(v) = beta0/2 lambda 3 pi^3/2
 *  - the gradient:    g(v) = hd beta0 lambda v (the gradient includes the
 *                     Lebesgue measure hd; the Hessian matvec is the
 *                     gradient for all these quadratic norms). Checked
 *                     through <v, g>: in single precision, the round-off of
 *                     the FFTs is spread over all modes, and A amplifies the
 *                     high modes by up to (3 (n/2)^2)^N / 5^N relative to v
 *                     (measured 2e-4 for N = 2, 1e-2 for N = 3 on 32^3)
 *  - the inverse:     ApplyInverse(g) = (beta0 A)^{-1} g = hd v (used by
 *                     the preconditioner; it does not include hd)
 *  - the square root of the inverse, applied twice: hd v (used by the
 *                     symmetric and two-level preconditioners)
 * All of these are spectral and limited by round-off. The inverse checks
 * ignore the constant mode: for the full norms beta0 (-lap + beta1)^N, its
 * eigenvalue is beta0 beta1^N, so the inverse amplifies the round-off in the
 * mean by 1/beta1^N relative to v (1e8 for H2, 1e12 for H3 with the default
 * beta1 = 1e-4).
 *******************************************************************/
PetscErrorCode TestRegularization(RegOpt *m_Opt) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  Msg("starting regularization unit test");

  Regularization *m_reg = nullptr;
  VecField *v = nullptr, *g = nullptr, *w1 = nullptr, *w2 = nullptr, *t = nullptr;
  ScaField *ts = nullptr;
  RegNormType type0 = m_Opt->m_RegNorm.type;
  const double beta0 = m_Opt->m_RegNorm.beta[0];
  const double beta1 = m_Opt->m_RegNorm.beta[1];
  // H3 is checked with a larger beta1: with the default 1e-4, its inverse amplifies the
  // constant mode by 1e12, and in single precision the rounding of that constant in the
  // inverse FFT already gives errors of 1e-2 (see above)
  const double beta1h3 = std::max(beta1, 1E-2);
  const double hd = m_Opt->GetLebesgueMeasure();
  const double l2v = 3.*M_PI*M_PI*M_PI/2.;  // ||v||^2
  const double tol = RoundoffTol(100);

  struct Norm { RegNormType type; const char* name; double beta1; double lambda; bool functional; };
  const Norm norms[] = {
    {L2,   "L2",   beta1,   1.,                      true},
    {H1,   "H1",   beta1,   5. + beta1,              true},
    {H2,   "H2",   beta1,   pow(5. + beta1, 2.),     true},
#ifdef REG_HAS_CUDA
    // the H3 functional is not implemented on the GPU (DifferentiationKernel::TrilaplacianFunctional)
    {H3,   "H3",   beta1h3, pow(5. + beta1h3, 3.),   false},
#else
    {H3,   "H3",   beta1h3, pow(5. + beta1h3, 3.),   true},
#endif
    {H1SN, "H1SN", beta1,   5.,                      true},
    {H2SN, "H2SN", beta1,   25.,                     true},
    {H3SN, "H3SN", beta1,   125.,                    true}};

  ierr = AllocateOnce(v, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(g, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(w1, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(w2, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(t, m_Opt); CHKERRQ(ierr);
  ierr = AllocateOnce(ts, m_Opt); CHKERRQ(ierr);

  // v = (sin(x3)cos(x2)sin(x2), sin(x1)cos(x3)sin(x3), sin(x2)cos(x1)sin(x1))
  ierr = ComputeSyntheticData(v, m_Opt, 1); CHKERRQ(ierr);

  for (const Norm& n : norms) {
    std::string name = std::string("regularization ") + n.name + ": ";
    double err = 0;
    m_Opt->m_RegNorm.type = n.type;
    m_Opt->m_RegNorm.beta[1] = n.beta1;
    if (n.beta1 != beta1) {
      std::ostringstream ss;
      ss << name << "checked with beta1 = " << n.beta1;
      Msg(ss.str());
    }
    switch (n.type) {
      case L2:   ierr = AllocateOnce<RegularizationL2>(m_reg, m_Opt); CHKERRQ(ierr); break;
      case H1:   ierr = AllocateOnce<RegularizationH1>(m_reg, m_Opt); CHKERRQ(ierr); break;
      case H2:   ierr = AllocateOnce<RegularizationH2>(m_reg, m_Opt); CHKERRQ(ierr); break;
      case H3:   ierr = AllocateOnce<RegularizationH3>(m_reg, m_Opt); CHKERRQ(ierr); break;
      case H1SN: ierr = AllocateOnce<RegularizationH1SN>(m_reg, m_Opt); CHKERRQ(ierr); break;
      case H2SN: ierr = AllocateOnce<RegularizationH2SN>(m_reg, m_Opt); CHKERRQ(ierr); break;
      case H3SN: ierr = AllocateOnce<RegularizationH3SN>(m_reg, m_Opt); CHKERRQ(ierr); break;
      default: ierr = reg::ThrowError("regularization model not defined"); CHKERRQ(ierr);
    }
    ierr = m_reg->SetDifferentiation(Differentiation::Type::Spectral); CHKERRQ(ierr);
    ierr = m_reg->SetSpectralData(); CHKERRQ(ierr);
    ierr = m_reg->SetWorkVecField(t); CHKERRQ(ierr);
    ierr = m_reg->SetWorkScaField(ts); CHKERRQ(ierr);

    if (n.functional) {
      ScalarType value = 0;
      const double ref = 0.5*beta0*n.lambda*l2v;
      ierr = m_reg->EvaluateFunctional(&value, v); CHKERRQ(ierr);
      ierr = Check((name + "functional").c_str(), std::abs(value - ref)/ref, tol); CHKERRQ(ierr);
    } else {
      Msg(name + "functional not implemented, not checked");
    }

    // <v, g> = hd beta0 lambda ||v||^2
    double vg = 0, vv = 0;
    ierr = m_reg->EvaluateGradient(g, v); CHKERRQ(ierr);
    ierr = Dot(v, g, vg); CHKERRQ(ierr);
    ierr = Dot(v, v, vv); CHKERRQ(ierr);
    err = std::abs(vg - hd*beta0*n.lambda*vv)/(hd*beta0*n.lambda*vv);
    ierr = Check((name + "gradient, <v, g>").c_str(), err, tol); CHKERRQ(ierr);

    // (beta0 A)^{-1} g = hd v
    ierr = m_reg->ApplyInverse(w2, g); CHKERRQ(ierr);
    ierr = RemoveMean(w2, m_Opt); CHKERRQ(ierr);
    ierr = RelDiff(w2, v, hd, w1, err); CHKERRQ(ierr);
    ierr = Check((name + "inverse").c_str(), err, tol); CHKERRQ(ierr);

    // (beta0 A)^{-1/2} (beta0 A)^{-1/2} g = hd v
    ierr = m_reg->ApplyInverse(w2, g, true); CHKERRQ(ierr);
    ierr = m_reg->ApplyInverse(g, w2, true); CHKERRQ(ierr);
    ierr = RemoveMean(g, m_Opt); CHKERRQ(ierr);
    ierr = RelDiff(g, v, hd, w1, err); CHKERRQ(ierr);
    ierr = Check((name + "square root of inverse").c_str(), err, tol); CHKERRQ(ierr);

    ierr = Free(m_reg); CHKERRQ(ierr);
  }
  m_Opt->m_RegNorm.type = type0;
  m_Opt->m_RegNorm.beta[1] = beta1;

  ierr = Free(v); CHKERRQ(ierr);
  ierr = Free(g); CHKERRQ(ierr);
  ierr = Free(w1); CHKERRQ(ierr);
  ierr = Free(w2); CHKERRQ(ierr);
  ierr = Free(t); CHKERRQ(ierr);
  ierr = Free(ts); CHKERRQ(ierr);

  PetscFunctionReturn(ierr);
}

}} // namespace reg

#endif // _TESTINTERPOLATION_CPP_

