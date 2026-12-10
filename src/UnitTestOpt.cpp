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

#ifndef _UNITTESTOPT_CPP_
#define _UNITTESTOPT_CPP_

#include "UnitTestOpt.hpp"




namespace reg {




/********************************************************************
 * @brief default constructor
 *******************************************************************/
UnitTestOpt::UnitTestOpt() {
    this->Initialize();
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
UnitTestOpt::UnitTestOpt(int argc, char** argv) {
    this->Initialize();
    // an error while applying the options (printed by the PETSc error handler): exit code 1
    if (this->ParseArguments(argc, argv) != 0) throw OptionExit(kExitRuntimeError);
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
UnitTestOpt::UnitTestOpt(const UnitTestOpt& opt) {
    this->Initialize();
    this->Copy(opt);
}




/********************************************************************
 * @brief command line options of the test binary (see OptionTable.hpp)
 *******************************************************************/
void UnitTestOpt::RegisterOptions(OptionTable& t) {
    struct Test { const char* name; TestType type; const char* help; std::vector<std::string> aliases; const char* legacy; };
    const Test tests[] = {
        {"interpolation",   TestType::Interpolate,   "interpolation",                                      {"interp"}, "-interp"},
        {"forward",         TestType::ForwardSolver, "forward solver (transport with v and back with -v)", {},         "-forward"},
        {"trajectory",      TestType::Trajectory,    "trajectory (semi-Lagrangian departure points)",      {},         "-trajectory"},
        {"gradient",        TestType::Gradient,      "gradient (derivative check)",                        {},         "-gradient"},
        {"hessian",         TestType::Hessian,       "hessian (derivative check)",                         {},         "-hessian"},
        {"regularization",  TestType::Reg,           "regularization operators (all norms)",               {"reg"},    "-reg"},
        {"differentiation", TestType::Diff,          "differentiation",                                    {"diff"},   "-diff"},
        {"spectral",        TestType::Spec,          "spectral differentiation",                           {"spec"},   "-spec"},
        {"jacobian",        TestType::Jacobian,      "determinant of the deformation gradient",            {},         "-jacobian"},
        {"registration",    TestType::Registration,  "end-to-end registration (synthetic problem)",        {},         "-registration"},
    };
    t.About("unit tests of CLAIRE (make test runs all of them)");
    t.Example("claire-test gradient --distance ncc", "derivative check of the gradient, for the NCC distance measure");
    t.Example("mpirun -n 2 claire-test registration --grid-size 64",
              "a registration of a synthetic problem with 2 MPI ranks, on a 64^3 grid");
    t.CommandTitle("<test>", "unit tests", true);
    for (const Test& test : tests) {
        const TestType type = test.type;
        t.Command({test.name, test.help, [this, type]() { this->m_TestType = type; }, test.aliases, {test.legacy}});
    }
    t.Section("problem setup");
    this->RegisterGridOptions(t);
    this->RegisterPDESolverOptions(t);
    this->RegisterRegularizationOptions(t);
    this->RegisterDistanceOptions(t);
    this->RegisterOptMethodOptions(t);
    t.Section("input and output");
    this->RegisterOutputOptions(t);
    this->RegisterInputOptions(t);
    t.Int("--repeats", &this->rep, "number of repetitions for the forward test (timing)").AtLeast(1).Deprecated("-rep");
    t.Section("parallelism");
    this->RegisterParallelOptions(t);
    t.Section("other");
    this->RegisterVerbosityOptions(t);
}

/********************************************************************
 * @brief parse user arguments
 *******************************************************************/
PetscErrorCode UnitTestOpt::ParseArguments(int argc, char** argv) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    OptionTable table;
    this->RegisterOptions(table);
    std::vector<std::string> args(argv + 1, argv + argc);
    if (args.empty()) args.push_back("--help");
    ierr = this->ParseOptions(table, args, "claire-test"); CHKERRQ(ierr);

    // check the arguments/parameters set by the user
    ierr = this->CheckArguments(); CHKERRQ(ierr);

    // set number of threads
    ierr = InitializeDataDistribution(this->m_NumThreads, this->m_CartGridDims,
                                      this->m_Domain.mpicomm, (this->m_Domain.mpicomm != MPI_COMM_NULL)); CHKERRQ(ierr);

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief default constructor
 *******************************************************************/
UnitTestOpt::~UnitTestOpt() {
    this->ClearMemory();
}




/********************************************************************
 * @brief clean up
 *******************************************************************/
PetscErrorCode UnitTestOpt::ClearMemory() {
    PetscFunctionBegin;

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief initialize class variables
 *******************************************************************/
PetscErrorCode UnitTestOpt::Initialize() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = this->SuperClass::Initialize(); CHKERRQ(ierr);

    this->m_TestType = TestType::None;
    this->rep = 1;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief display usage message for binary
 *******************************************************************/
PetscErrorCode UnitTestOpt::Usage(bool advanced) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;
    OptionTable table;
    this->RegisterOptions(table);
    ierr = this->ParseOptions(table, {advanced ? "--help-all" : "--help"}, "claire-test"); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief check the arguments set by user
 *******************************************************************/
PetscErrorCode UnitTestOpt::CheckArguments() {
    PetscFunctionBegin;
    if (this->m_TestType == TestType::None) {
        throw OptionError("no unit test given (e.g., claire-test regularization)");
    }
    PetscFunctionReturn(0);
}




PetscErrorCode UnitTestOpt::Run() {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;
  
  int nprocs;
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

  switch(this->m_TestType) {
  case TestType::All:
    ierr = UnitTest::TestInterpolation(this); CHKERRQ(ierr);
    ierr = UnitTest::TestInterpolationMultiGPU(this); CHKERRQ(ierr);
    ierr = UnitTest::TestForwardSolver(this); CHKERRQ(ierr);
    ierr = UnitTest::TestTrajectory(this); CHKERRQ(ierr);
    ierr = UnitTest::TestGradient(this); CHKERRQ(ierr);
    ierr = UnitTest::TestHessian(this); CHKERRQ(ierr);
    ierr = UnitTest::TestRegularization(this); CHKERRQ(ierr);
    break;
  case TestType::Interpolate:
    ierr = UnitTest::TestPeriodicWrap(this); CHKERRQ(ierr);
    if (nprocs == 1) {
      ierr = UnitTest::TestInterpolation(this); CHKERRQ(ierr);
    } else {
      ierr = UnitTest::TestGhostExchange(this); CHKERRQ(ierr);
      ierr = UnitTest::TestInterpolationMultiGPU(this); CHKERRQ(ierr);
    }
    break;
  case TestType::ForwardSolver:
    ierr = UnitTest::TestForwardSolver(this); CHKERRQ(ierr);
    break;
  case TestType::Trajectory:
//    ierr = UnitTest::TestTrajectory(this); CHKERRQ(ierr);
    ierr = UnitTest::TestTrajectoryMultiGPU(this); CHKERRQ(ierr);
    break;
  case TestType::Gradient:
    ierr = UnitTest::TestGradient(this); CHKERRQ(ierr);
    break;
  case TestType::Hessian:
    ierr = UnitTest::TestHessian(this); CHKERRQ(ierr);
    break;
  case TestType::Reg:
    ierr = UnitTest::TestRegularization(this); CHKERRQ(ierr);
    break;
  case TestType::Diff:
    ierr = UnitTest::TestDifferentiation(this); CHKERRQ(ierr);
    //ierr = UnitTest::TestDifferentiationMultiGPU(this); CHKERRQ(ierr);
    break;
  case TestType::Spec:
    ierr = UnitTest::TestSpectrum(this); CHKERRQ(ierr);
    break;
  case TestType::Jacobian:
    ierr = UnitTest::TestJacobian(this); CHKERRQ(ierr);
    break;
  case TestType::Registration:
    ierr = UnitTest::TestRegistration(this); CHKERRQ(ierr);
    break;
  default:
    break;
  };
  
#ifdef ZEITGEIST
    if (this->m_Domain.level == 0) {
      Msg("-----------------------------------------------------------------------------------------------------");
      Msg("ZeitGeist:");
      for (auto zg : ZeitGeist::zgMap()) {
        char txt[120];
        double global_runtime;
        double local_runtime = zg.second.Total_s();
        MPI_Reduce(&local_runtime, &global_runtime, 1, MPI_DOUBLE, MPI_MAX, 0, PETSC_COMM_WORLD);
        sprintf(txt, "  %-64s: %5lix, %0.10lf",zg.first.c_str(), zg.second.Count(), global_runtime);
        Msg(txt);
      }
      Msg("-----------------------------------------------------------------------------------------------------");
    }
#endif
  
  PetscFunctionReturn(ierr);
}


namespace UnitTest {

static int s_NumChecks = 0;
static int s_NumFailures = 0;

/********************************************************************
 * @brief record one pass/fail check of a unit test
 * @param name  what is checked
 * @param value measured error; rank 0's value is used on all ranks
 * @param tol   largest acceptable value
 *******************************************************************/
PetscErrorCode Check(const char* name, double value, double tol) {
  PetscErrorCode ierr = 0;
  PetscFunctionBegin;

  MPI_Bcast(&value, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);

  // written so that NaN fails
  const bool pass = (value <= tol);
  ++s_NumChecks;
  if (!pass) ++s_NumFailures;

  ierr = PetscPrintf(PETSC_COMM_WORLD, "  [%s] %-56s %12.6e  (tolerance %.1e)\n",
                     pass ? "PASS" : "FAIL", name, value, tol); CHKERRQ(ierr);

  PetscFunctionReturn(ierr);
}

int NumChecks() { return s_NumChecks; }
int NumFailures() { return s_NumFailures; }

double RoundoffTol(double factor) {
  return std::max(factor*static_cast<double>(PETSC_MACHINE_EPSILON), 1E-12);
}

}  // namespace UnitTest


}  // namespace reg




#endif  // _REGBENCHMARKOPT_CPP_
