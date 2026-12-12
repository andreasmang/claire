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

#ifndef _OPTIMIZATIONPROBLEM_CPP_
#define _OPTIMIZATIONPROBLEM_CPP_

#include <string>
#include "OptimizationProblem.hpp"




namespace reg {




/********************************************************************
 * @brief default constructor
 *******************************************************************/
OptimizationProblem::OptimizationProblem() {
    this->Initialize();
}




/********************************************************************
 * @brief default constructor
 *******************************************************************/
OptimizationProblem::OptimizationProblem(RegOpt* opt) {
    this->Initialize();

    this->m_Opt = opt;
}




/********************************************************************
 * @brief default destructor
 *******************************************************************/
OptimizationProblem::~OptimizationProblem(void) {
    this->ClearMemory();
}




/********************************************************************
 * @brief init class variables
 *******************************************************************/
PetscErrorCode OptimizationProblem::Initialize(void) {
    PetscFunctionBegin;

    this->m_Opt = NULL;
    this->m_Iterate = NULL;

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief default destructor
 *******************************************************************/
PetscErrorCode OptimizationProblem::ClearMemory(void) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    if (this->m_Iterate != NULL) {
        ierr = VecDestroy(&this->m_Iterate); CHKERRQ(ierr);
        this->m_Iterate = NULL;
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief set the registration options
 *******************************************************************/
PetscErrorCode OptimizationProblem::SetOptions(RegOpt* opt) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    // check for null pointer
    ierr = Assert(opt != NULL, "null pointer"); CHKERRQ(ierr);

    if (this->m_Opt != NULL) {
        delete this->m_Opt;
        this->m_Opt = NULL;
    }

    // overwrite
    this->m_Opt = opt;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief infinity norms of x and of the update x - x_prev (x_prev: x of the
 * previous call); stores x as x_prev
 *******************************************************************/
PetscErrorCode OptimizationProblem::ComputeUpdateNorm(Vec x, ScalarType& normdx, ScalarType& normx) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    // check for null pointer
    ierr = Assert(x != NULL, "null pointer"); CHKERRQ(ierr);

    if (this->m_Iterate == NULL) {
        ierr = VecDuplicate(x, &this->m_Iterate); CHKERRQ(ierr);
        ierr = VecSet(this->m_Iterate, 0.0); CHKERRQ(ierr);
    }

    // compute norm of new iterate
    ierr = VecNorm(x, NORM_INFINITY, &normx); CHKERRQ(ierr);

    // compute update and it's norm
    ierr = VecAXPY(this->m_Iterate, -1.0, x); CHKERRQ(ierr);
    ierr = VecNorm(this->m_Iterate, NORM_INFINITY, &normdx); CHKERRQ(ierr);

    // overwrite iterate
    ierr = VecCopy(x, this->m_Iterate); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief check gradient based on a taylor expansion
 *******************************************************************/
PetscErrorCode OptimizationProblem::DerivativeCheckGradient(ScalarType* relerr) {
    PetscErrorCode ierr = 0;
    Vec v = NULL, vtilde = NULL, w = NULL, g = NULL;
    PetscRandom rctx;
    IntType nl, ng;
    ScalarType h, htilde, Jv, dvJw, Jvtilde, e[2], normv, normw;
    char buffer[256];

    PetscFunctionBegin;

    ierr = Assert(this->m_Opt != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = DbgMsg("performing derivative check (gradient)"); CHKERRQ(ierr);
    snprintf(buffer, 256, "%-12s %-12s %-12s", "h", "e(h)", "e(h^2)");
    ierr = DbgMsg(buffer); CHKERRQ(ierr);

    nl = this->m_Opt->m_Domain.nl;
    ng = this->m_Opt->m_Domain.ng;

    // create an extra array for initial guess (has to be flat for optimizer)
    //ierr = VecCreate(PETSC_COMM_WORLD, &v); CHKERRQ(ierr);
    //ierr = VecSetSizes(v, 3*nl, 3*ng); CHKERRQ(ierr);
    //ierr = VecSetFromOptions(v); CHKERRQ(ierr);
    ierr = VecCreate(v, 3*nl, 3*ng); CHKERRQ(ierr);
    ierr = VecSet(v, 0.0); CHKERRQ(ierr);

    ierr = VecDuplicate(v, &vtilde); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &g); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &w); CHKERRQ(ierr);

    // create random vectors
    ierr = PetscRandomCreate(PETSC_COMM_WORLD, &rctx); CHKERRQ(ierr);
    ierr = PetscRandomSetFromOptions(rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(v, rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(w, rctx); CHKERRQ(ierr);

    // compute norm of random vectors
    ierr = VecNorm(v, NORM_2, &normv); CHKERRQ(ierr);
    ierr = VecNorm(w, NORM_2, &normw); CHKERRQ(ierr);

    // normalize random number
    ierr = VecScale(v, 1.0/normv); CHKERRQ(ierr);
    ierr = VecScale(w, 1.0/normw); CHKERRQ(ierr);

    // compute value of objective functional
    ierr = this->EvaluateObjective(&Jv, v); CHKERRQ(ierr);
    ierr = this->EvaluateGradient(g, v); CHKERRQ(ierr);

    // do the derivative check
    h = 1E-8;
    for (int i = 0; i < 10; ++i) {
        // compute step size
        htilde = h*pow(10.0, i);

        // perturb velocity field
        ierr = VecWAXPY(vtilde, htilde, w, v); CHKERRQ(ierr);

        // evaluate objective
        ierr = this->EvaluateObjective(&Jvtilde, vtilde); CHKERRQ(ierr);

        // inner product between perturbation and gradient
        ierr = VecTDot(w, g, &dvJw); CHKERRQ(ierr);

        e[0] = (Jvtilde - Jv);
        e[1] = (Jvtilde - Jv - htilde*dvJw);

        e[0] = std::abs(e[0]);
        e[1] = std::abs(e[1]);

        snprintf(buffer, 256, "%e %e %e", htilde, e[0], e[1]);
        ierr = DbgMsg(buffer); CHKERRQ(ierr);
    }

    // Diagnostic only: compare w'g with a central difference of J along the random
    // direction. A random w is nearly orthogonal to g, so in single precision this slope is
    // close to the round-off of J and not reliable enough for pass/fail.
    {
        const ScalarType hc[3] = {1E-2, 1E-1, 1E0};
        ScalarType Jp, Jm, dfd, scale, rel;
        ierr = DbgMsg("central difference check (gradient, random direction)"); CHKERRQ(ierr);
        snprintf(buffer, 256, "%-12s %-13s %-13s %-12s", "h", "fd", "w'g", "rel. error");
        ierr = DbgMsg(buffer); CHKERRQ(ierr);
        for (int i = 0; i < 3; ++i) {
            ierr = VecWAXPY(vtilde, hc[i], w, v); CHKERRQ(ierr);
            ierr = this->EvaluateObjective(&Jp, vtilde); CHKERRQ(ierr);
            ierr = VecWAXPY(vtilde, -hc[i], w, v); CHKERRQ(ierr);
            ierr = this->EvaluateObjective(&Jm, vtilde); CHKERRQ(ierr);
            dfd = (Jp - Jm)/(2.0*hc[i]);
            scale = std::max(std::abs(dfd), std::abs(dvJw));
            rel = (scale > 0.0) ? std::abs(dfd - dvJw)/scale : 0.0;
            snprintf(buffer, 256, "%e %+e %+e %e", hc[i], dfd, dvJw, rel);
            ierr = DbgMsg(buffer); CHKERRQ(ierr);
        }
    }

    // Pass/fail measure. Along the gradient direction w = g/||g|| the slope is largest
    // (w'g = ||g||), so the finite difference is far above round-off. The ratio fd/(w'g)
    // is 1 for a consistent gradient and inner product; a missing scale factor (e.g. the
    // Lebesgue measure hd or the time step ht) or a sign error moves it far from 1.
    // relerr = worst |fd/(w'g) - 1| over the step sizes. DerivativeCheckDirection may change
    // the direction (h1-seminorm-div: the divergence-free part of g; see CLAIREDivReg.cpp).
    // Step sizes: on the GPU, the semi-Lagrangian interpolation uses hardware texture
    // filtering (cudaFilterModeLinear), whose weights have 8 fractional bits. Steps h <= 0.1
    // move the departure points by less than 1/256 of a cell, and the measured ratio was
    // off by up to 27% (SL2); for h = 1..10 it was within 1-10%, and beyond h ~ 30 the
    // quadratic model no longer holds (measured on 32^3 and 64^3 grids, nt = 4 and 16).
    {
        const int nhc = 3;
        const ScalarType hc[nhc] = {1E0, 3E0, 1E1};
        ScalarType normg, normd, wg, Jp, Jm, dfd, relmax = 0.0;
        ierr = VecNorm(g, NORM_2, &normg); CHKERRQ(ierr);
        ierr = VecCopy(g, w); CHKERRQ(ierr);
        ierr = this->DerivativeCheckDirection(w); CHKERRQ(ierr);
        ierr = VecNorm(w, NORM_2, &normd); CHKERRQ(ierr);
        if (normg <= 0.0 || normd <= 0.0) {
            relmax = 1.0;  // a zero gradient cannot be checked; report it as a failure
        } else {
            ierr = VecScale(w, 1.0/normd); CHKERRQ(ierr);
            ierr = VecTDot(w, g, &wg); CHKERRQ(ierr);
            snprintf(buffer, 256, "central difference along w (||w|| = %.3f ||g|| before scaling; hd = %e, ht = %e)",
                     normd/normg, this->m_Opt->GetLebesgueMeasure(), this->m_Opt->GetTimeStepSize());
            ierr = DbgMsg(buffer); CHKERRQ(ierr);
            snprintf(buffer, 256, "%-12s %-13s %-13s %-12s", "h", "fd", "w'g", "fd/(w'g)");
            ierr = DbgMsg(buffer); CHKERRQ(ierr);
            for (int i = 0; i < nhc; ++i) {
                ierr = VecWAXPY(vtilde, hc[i], w, v); CHKERRQ(ierr);
                ierr = this->EvaluateObjective(&Jp, vtilde); CHKERRQ(ierr);
                ierr = VecWAXPY(vtilde, -hc[i], w, v); CHKERRQ(ierr);
                ierr = this->EvaluateObjective(&Jm, vtilde); CHKERRQ(ierr);
                dfd = (Jp - Jm)/(2.0*hc[i]);
                snprintf(buffer, 256, "%e %+e %+e %+e", hc[i], dfd, wg, dfd/wg);
                ierr = DbgMsg(buffer); CHKERRQ(ierr);
                relmax = std::max(relmax, static_cast<ScalarType>(std::abs(dfd/wg - 1.0)));
            }
        }
        if (relerr != NULL) *relerr = relmax;
    }

    // clean up
    if (v != NULL) {ierr = VecDestroy(&v); CHKERRQ(ierr); v = NULL;}
    if (w != NULL) {ierr = VecDestroy(&w); CHKERRQ(ierr); w = NULL;}
    if (g != NULL) {ierr = VecDestroy(&g); CHKERRQ(ierr); g = NULL;}
    if (vtilde != NULL) {ierr = VecDestroy(&vtilde); CHKERRQ(ierr); vtilde = NULL;}
    if (rctx != NULL) {ierr = PetscRandomDestroy(&rctx); CHKERRQ(ierr); rctx = NULL;}

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief check the Hessian with a Taylor expansion (random direction)
 *******************************************************************/
PetscErrorCode OptimizationProblem::DerivativeCheckHessian(ScalarType* relerr, ScalarType* relerrgrad) {
    PetscErrorCode ierr = 0;
    Vec v = NULL, vtilde = NULL, w = NULL, g = NULL, hvtilde = NULL;
    PetscRandom rctx;
    IntType nl, ng;
    ScalarType h, htilde, Jv, wTdvJ, Jvtilde, wTdvvJw, e[3], normv, normw;
    char buffer[256];

    PetscFunctionBegin;

    ierr = Assert(this->m_Opt != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = DbgMsg("performing derivative check (hessian)"); CHKERRQ(ierr);
    snprintf(buffer, 256, "%-12s %-12s %-12s %-12s", "h", "e(h)", "e(h^2)", "e(h^3)");
    ierr = DbgMsg(buffer); CHKERRQ(ierr);

    nl = this->m_Opt->m_Domain.nl;
    ng = this->m_Opt->m_Domain.ng;

    // create an extra array for initial guess (has to be flat for optimizer)
    //ierr = VecCreate(PETSC_COMM_WORLD, &v); CHKERRQ(ierr);
    //ierr = VecSetSizes(v, 3*nl, 3*ng); CHKERRQ(ierr);
    //ierr = VecSetFromOptions(v); CHKERRQ(ierr);
    ierr = VecCreate(v, 3*nl, 3*ng); CHKERRQ(ierr);
    ierr = VecSet(v, 0.0); CHKERRQ(ierr);

    ierr = VecDuplicate(v, &vtilde); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &g); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &w); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &hvtilde); CHKERRQ(ierr);

    // create random vectors
    ierr = PetscRandomCreate(PETSC_COMM_WORLD, &rctx); CHKERRQ(ierr);
    ierr = PetscRandomSetFromOptions(rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(v, rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(w, rctx); CHKERRQ(ierr);

    // compute norm of random vectors
    ierr = VecNorm(v, NORM_2, &normv); CHKERRQ(ierr);
    ierr = VecNorm(w, NORM_2, &normw); CHKERRQ(ierr);

    // normalize random number
    ierr = VecScale(v, 1.0/normv); CHKERRQ(ierr);
    ierr = VecScale(w, 1.0/normw); CHKERRQ(ierr);
    // the direction of the check (h1-seminorm-div: divergence free, so that w'Hw is the
    // curvature of the objective; see CLAIREDivReg.cpp)
    ierr = this->DerivativeCheckDirection(w); CHKERRQ(ierr);
    ierr = VecNorm(w, NORM_2, &normw); CHKERRQ(ierr);
    ierr = VecScale(w, 1.0/normw); CHKERRQ(ierr);

    // compute value of objective functional
    ierr = this->EvaluateObjective(&Jv, v); CHKERRQ(ierr);
    ierr = this->EvaluateGradient(g, v); CHKERRQ(ierr);
    ierr = this->HessianMatVec(hvtilde, w); CHKERRQ(ierr);
    ierr = VecTDot(w, hvtilde, &wTdvvJw); CHKERRQ(ierr);

    // inner product between perturbation and gradient
    ierr = VecTDot(w, g, &wTdvJ); CHKERRQ(ierr);

    // do the derivative check
    h = 1E-4;
    for (int i = 0; i < 10; ++i) {
        // compute step size
        htilde = h*pow(10.0, i);

        // perturb velocity field
        ierr = VecWAXPY(vtilde, htilde, w, v); CHKERRQ(ierr);

        // evaluate objective
        ierr = this->EvaluateObjective(&Jvtilde, vtilde); CHKERRQ(ierr);

        e[0] = (Jvtilde - Jv);
        e[1] = (Jvtilde - (Jv + htilde*wTdvJ));
        e[2] = (Jvtilde - (Jv + htilde*wTdvJ + 0.5*htilde*htilde*wTdvvJw));

        e[0] = std::abs(e[0]);
        e[1] = std::abs(e[1]);
        e[2] = std::abs(e[2]);

        snprintf(buffer, 256, "%e %e %e %e", htilde, e[0], e[1], e[2]);
        ierr = DbgMsg(buffer); CHKERRQ(ierr);
    }

    // One number for pass/fail: compare w'Hw with a second-order central difference of J
    // (error O(h^2) plus round-off of order eps*|J|/h^2); best agreement over a few step
    // sizes. With the Gauss-Newton Hessian, w'Hw is an approximation of the curvature.
    {
        const ScalarType hc[3] = {1E-1, 1E0, 1E1};
        ScalarType Jp, Jm, d2fd, scale, rel, relmin = -1.0;
        ierr = DbgMsg("central difference check (hessian)"); CHKERRQ(ierr);
        snprintf(buffer, 256, "%-12s %-13s %-13s %-12s", "h", "fd", "w'Hw", "rel. error");
        ierr = DbgMsg(buffer); CHKERRQ(ierr);
        for (int i = 0; i < 3; ++i) {
            ierr = VecWAXPY(vtilde, hc[i], w, v); CHKERRQ(ierr);
            ierr = this->EvaluateObjective(&Jp, vtilde); CHKERRQ(ierr);
            ierr = VecWAXPY(vtilde, -hc[i], w, v); CHKERRQ(ierr);
            ierr = this->EvaluateObjective(&Jm, vtilde); CHKERRQ(ierr);
            d2fd = (Jp - 2.0*Jv + Jm)/(hc[i]*hc[i]);
            scale = std::max(std::abs(d2fd), std::abs(wTdvvJw));
            rel = (scale > 0.0) ? std::abs(d2fd - wTdvvJw)/scale : 0.0;
            snprintf(buffer, 256, "%e %+e %+e %e", hc[i], d2fd, wTdvvJw, rel);
            ierr = DbgMsg(buffer); CHKERRQ(ierr);
            if (relmin < 0.0 || rel < relmin) relmin = rel;
        }
        if (relerr != NULL) *relerr = relmin;
    }

    // Second measure: w'Hw vs a central difference of the gradient along w,
    // w'(g(v + h w) - g(v - h w))/(2h): H is the derivative of the computed gradient.
    // Unlike the curvature of J, this also holds if the gradient and the Hessian are
    // premultiplied by the same operator (h1-seminorm-div; see CLAIREDivReg.cpp).
    if (relerrgrad != NULL) {
        const ScalarType hc[3] = {1E-1, 1E0, 1E1};
        ScalarType Jp, wTgp, wTgm, d2fd, scale, rel, relmin = -1.0;
        ierr = DbgMsg("central difference check (hessian vs gradient)"); CHKERRQ(ierr);
        snprintf(buffer, 256, "%-12s %-13s %-13s %-12s", "h", "fd", "w'Hw", "rel. error");
        ierr = DbgMsg(buffer); CHKERRQ(ierr);
        for (int i = 0; i < 3; ++i) {
            // the objective solves the state equation that the gradient needs
            ierr = VecWAXPY(vtilde, hc[i], w, v); CHKERRQ(ierr);
            ierr = this->EvaluateObjective(&Jp, vtilde); CHKERRQ(ierr);
            ierr = this->EvaluateGradient(g, vtilde); CHKERRQ(ierr);
            ierr = VecTDot(w, g, &wTgp); CHKERRQ(ierr);
            ierr = VecWAXPY(vtilde, -hc[i], w, v); CHKERRQ(ierr);
            ierr = this->EvaluateObjective(&Jp, vtilde); CHKERRQ(ierr);
            ierr = this->EvaluateGradient(g, vtilde); CHKERRQ(ierr);
            ierr = VecTDot(w, g, &wTgm); CHKERRQ(ierr);
            d2fd = (wTgp - wTgm)/(2.0*hc[i]);
            scale = std::max(std::abs(d2fd), std::abs(wTdvvJw));
            rel = (scale > 0.0) ? std::abs(d2fd - wTdvvJw)/scale : 0.0;
            snprintf(buffer, 256, "%e %+e %+e %e", hc[i], d2fd, wTdvvJw, rel);
            ierr = DbgMsg(buffer); CHKERRQ(ierr);
            if (relmin < 0.0 || rel < relmin) relmin = rel;
        }
        *relerrgrad = relmin;
    }

    // clean up
    if (v != NULL) {ierr = VecDestroy(&v); CHKERRQ(ierr); v = NULL;}
    if (w != NULL) {ierr = VecDestroy(&w); CHKERRQ(ierr); w = NULL;}
    if (g != NULL) {ierr = VecDestroy(&g); CHKERRQ(ierr); g = NULL;}
    if (vtilde != NULL) {ierr = VecDestroy(&vtilde); CHKERRQ(ierr); vtilde = NULL;}
    if (hvtilde != NULL) {ierr = VecDestroy(&hvtilde); CHKERRQ(ierr); hvtilde = NULL;}
    if (rctx != NULL) {ierr = PetscRandomDestroy(&rctx); CHKERRQ(ierr); rctx = NULL;}

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief check the Hessian against a difference of gradients:
 * g(x_k) - g(x_k+1) = H (x_k - x_k+1)
 *******************************************************************/
PetscErrorCode OptimizationProblem::DerivativeCheckHessianFD() {
    PetscErrorCode ierr = 0;
    Vec v = NULL, vtilde = NULL, w = NULL, gv = NULL, gvtilde = NULL, hess = NULL, delta = NULL;
    PetscRandom rctx;
    IntType nl, ng;
    ScalarType h, htilde, temp, epsilon, normv, normw;
    char buffer[256];

    PetscFunctionBegin;

    ierr = Assert(this->m_Opt != NULL, "null pointer"); CHKERRQ(ierr);

    ierr = DbgMsg("performing derivative check (hessian gk - gk+1 = H(xk - xk+1))"); CHKERRQ(ierr);
    snprintf(buffer, 256, "%-12s %-12s", "h", "err");
    ierr = DbgMsg(buffer); CHKERRQ(ierr);

    nl = this->m_Opt->m_Domain.nl;
    ng = this->m_Opt->m_Domain.ng;

    // create an extra array for initial guess (has to be flat for optimizer)
    ierr = VecCreate(PETSC_COMM_WORLD, &v); CHKERRQ(ierr);
    ierr = VecSetSizes(v, 3*nl, 3*ng); CHKERRQ(ierr);
    ierr = VecSetFromOptions(v); CHKERRQ(ierr);
    ierr = VecSet(v, 0.0); CHKERRQ(ierr);

    ierr = VecDuplicate(v, &vtilde); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &gv); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &gvtilde); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &w); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &hess); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &delta); CHKERRQ(ierr);

    // create random vectors
    ierr = PetscRandomCreate(PETSC_COMM_WORLD, &rctx); CHKERRQ(ierr);
    ierr = PetscRandomSetFromOptions(rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(v, rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(w, rctx); CHKERRQ(ierr);

    // compute norm of random vectors
    ierr = VecNorm(v, NORM_2, &normv); CHKERRQ(ierr);
    ierr = VecNorm(w, NORM_2, &normw); CHKERRQ(ierr);

    // normalize random number
    ierr = VecScale(v, 1.0/normv); CHKERRQ(ierr);
    ierr = VecScale(w, 1.0/normw); CHKERRQ(ierr);

    // compute value of objective functional
    ierr = this->EvaluateObjective(&temp, v); CHKERRQ(ierr);
    ierr = this->EvaluateGradient(gv, v); CHKERRQ(ierr);

    // do the derivative check
    h = 1E-4;
    for (int i = 0; i < 10; ++i) {
        // compute step size
        htilde = h*pow(10.0,i);

        // perturb velocity field
        ierr = VecWAXPY(vtilde, htilde, w, v); CHKERRQ(ierr);

        // evaluate objective
        ierr = this->EvaluateObjective(&temp, vtilde); CHKERRQ(ierr);
        ierr = this->EvaluateGradient(gvtilde, vtilde); CHKERRQ(ierr);

        ierr = VecCopy(w, delta); CHKERRQ(ierr);
        ierr = VecScale(delta, htilde); CHKERRQ(ierr);
        ierr = this->HessianMatVec(hess, delta); CHKERRQ(ierr);

        // compute finite difference approximation of hessian
        ierr = VecAXPY(gvtilde, -1.0, gv); CHKERRQ(ierr);
        ierr = VecAXPY(gvtilde, -htilde, hess); CHKERRQ(ierr);

        ierr = VecNorm(gvtilde, NORM_2, &epsilon); CHKERRQ(ierr);

        snprintf(buffer, 256, "%e %e", htilde, epsilon);
        ierr = DbgMsg(buffer); CHKERRQ(ierr);
    }

    // clean up
    if (v != NULL) {ierr = VecDestroy(&v); CHKERRQ(ierr); v = NULL;}
    if (w != NULL) {ierr = VecDestroy(&w); CHKERRQ(ierr); w = NULL;}
    if (gv != NULL) {ierr = VecDestroy(&gv); CHKERRQ(ierr); gv = NULL;}
    if (delta != NULL) {ierr = VecDestroy(&delta); CHKERRQ(ierr); delta = NULL;}
    if (gvtilde != NULL) {ierr = VecDestroy(&gvtilde); CHKERRQ(ierr); gvtilde = NULL;}
    if (vtilde != NULL) {ierr = VecDestroy(&vtilde); CHKERRQ(ierr); vtilde = NULL;}
    if (hess != NULL) {ierr = VecDestroy(&hess); CHKERRQ(ierr); hess = NULL;}
    if (rctx != NULL) {ierr = PetscRandomDestroy(&rctx); CHKERRQ(ierr); rctx = NULL;}

    PetscFunctionReturn(ierr);
}





/********************************************************************
 * @brief check symmetry of hessian
 * the idea is to use the identity
 *   \langle A x, A x \rangle = \langle A^T*Ax, x \rangle
 * for the inner product
 *******************************************************************/
PetscErrorCode OptimizationProblem::HessianSymmetryCheck() {
    PetscErrorCode ierr = 0;
    IntType nl, ng;
    Vec v = NULL, Hv = NULL, HHv = NULL;
    ScalarType HvHv, HHvv, symerr, relsymerr, normHv;
    std::string msg;
    std::stringstream sserr, ssrelerr;
    PetscRandom rctx;

    PetscFunctionBegin;

    nl = this->m_Opt->m_Domain.nl;
    ng = this->m_Opt->m_Domain.ng;

    // create arrays
    ierr = VecCreate(v, 3*nl, 3*ng); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &Hv); CHKERRQ(ierr);
    ierr = VecDuplicate(v, &HHv); CHKERRQ(ierr);

    // create random vectors
    ierr = PetscRandomCreate(PETSC_COMM_WORLD, &rctx); CHKERRQ(ierr);
    ierr = PetscRandomSetFromOptions(rctx); CHKERRQ(ierr);
    ierr = VecSetRandom(v, rctx); CHKERRQ(ierr);

    // apply hessian to vector field
    ierr = this->HessianMatVec(Hv, v); CHKERRQ(ierr);
    ierr = this->HessianMatVec(HHv, Hv); CHKERRQ(ierr);

    ierr = VecTDot(Hv, Hv, &HvHv); CHKERRQ(ierr);
    ierr = VecTDot(HHv, v, &HHvv); CHKERRQ(ierr);
    ierr = VecNorm(Hv, NORM_2, &normHv); CHKERRQ(ierr);

    symerr = std::abs(HvHv-HHvv);
    relsymerr = symerr/normHv;

    sserr << symerr;
    ssrelerr << relsymerr;
    msg = "symmetry error of hessian: " + sserr.str()
        + " (relative " + ssrelerr.str() + ")";

    ierr = DbgMsg(msg); CHKERRQ(ierr);

    if (v != NULL) {ierr = VecDestroy(&v); CHKERRQ(ierr);v = NULL;}
    if (Hv != NULL) {ierr = VecDestroy(&Hv); CHKERRQ(ierr); Hv = NULL;}
    if (HHv != NULL) {ierr = VecDestroy(&HHv); CHKERRQ(ierr); HHv = NULL;}
    PetscFunctionReturn(ierr);
}




}  // namespace reg




#endif  // _OPTIMIZATIONPROBLEM_CPP_

