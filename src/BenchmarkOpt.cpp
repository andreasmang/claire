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

#ifndef _CLPBENCHMARK_CPP_
#define _CLPBENCHMARK_CPP_

#include "BenchmarkOpt.hpp"

#define _TO_STR(s) #s
#define TO_STR(s) _TO_STR(s)


namespace reg {




/********************************************************************
 * @brief default constructor
 *******************************************************************/
BenchmarkOpt::BenchmarkOpt() {
    this->Initialize();
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
BenchmarkOpt::BenchmarkOpt(int argc, char** argv) {
    this->Initialize();
    // an error while applying the options (printed by the PETSc error handler): exit code 1
    if (this->ParseArguments(argc, argv) != 0) throw OptionExit(kExitRuntimeError);
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
BenchmarkOpt::BenchmarkOpt(const BenchmarkOpt& opt) {
    this->Initialize();
    this->Copy(opt);
}




/********************************************************************
 * @brief command line options of the benchmark binary (see OptionTable.hpp)
 *******************************************************************/
void BenchmarkOpt::RegisterOptions(OptionTable& t) {
    t.About("benchmarks of CLAIRE (run times, transport error)");
    t.Example("claire-benchmark gradient --grid-size 128 --repeats 10",
              "run time of the gradient evaluation on a 128^3 grid, 10 repetitions");
    t.CommandTitle("<benchmark>", "benchmarks", true);
    t.Command({"forward", "runtime of the forward solver", [this]() { this->m_BenchmarkID = 0; }, {}, {"-forward"}});
    t.Command({"gradient", "runtime of the gradient evaluation", [this]() { this->m_BenchmarkID = 1; }, {}, {"-gradient"}});
    t.Command({"hessian-matvec", "runtime of the hessian matvec", [this]() { this->m_BenchmarkID = 2; },
               {"hessmatvec"}, {"-hessmatvec"}});
    t.Command({"transport-error", "numerical error of the transport solver (forward with v and back with -v)",
               [this]() { this->m_BenchmarkID = 3; }, {"terror"}, {"-terror"}});
    t.Command({"fft", "runtime of the forward and inverse FFT; on several ranks also of the exchange\n"
               "between the ranks, and its bandwidth", [this]() { this->m_BenchmarkID = 4; }, {}, {}});
    t.Section("benchmark settings");
    t.Int("--repeats", &this->m_NumRepeats, "number of repetitions").AtLeast(1).Deprecated("-repeats").Common();
    t.ChoiceList("--log", "what to log to the output folder (--output)", {
        {"workload", "run times and counters", [this]() { this->m_Log.enabled[LOGLOAD] = true; }, {}},
    }, [this]() { this->m_Log.enabled[LOGLOAD] = false; });
    t.Legacy("-logwork", [](const OptionTable::LegacyReader&) {
        return OptionTable::LegacyForm{{"--log", "workload"}, "", ""};
    });
    t.Section("problem setup");
    this->RegisterGridOptions(t);
    this->RegisterPDESolverOptions(t);
    t.Section("output");
    this->RegisterOutputOptions(t);
    t.Section("parallelism");
    this->RegisterParallelOptions(t);
    t.Section("other");
    this->RegisterVerbosityOptions(t);
}

/********************************************************************
 * @brief parse user arguments
 *******************************************************************/
PetscErrorCode BenchmarkOpt::ParseArguments(int argc, char** argv) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    OptionTable table;
    this->RegisterOptions(table);
    std::vector<std::string> args(argv + 1, argv + argc);
    if (args.empty()) args.push_back("--help");
    ierr = this->ParseOptions(table, args, "claire-benchmark"); CHKERRQ(ierr);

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
BenchmarkOpt::~BenchmarkOpt() {
    this->ClearMemory();
}




/********************************************************************
 * @brief clean up
 *******************************************************************/
PetscErrorCode BenchmarkOpt::ClearMemory() {
    PetscFunctionBegin;

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief initialize class variables
 *******************************************************************/
PetscErrorCode BenchmarkOpt::Initialize() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = this->SuperClass::Initialize(); CHKERRQ(ierr);

    this->m_BenchmarkID = -1;
    this->m_NumRepeats = 1;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief display usage message for binary
 *******************************************************************/
PetscErrorCode BenchmarkOpt::Usage(bool advanced) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;
    OptionTable table;
    this->RegisterOptions(table);
    ierr = this->ParseOptions(table, {advanced ? "--help-all" : "--help"}, "claire-benchmark"); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief display options
 *******************************************************************/
PetscErrorCode BenchmarkOpt::DisplayOptions() {
    PetscErrorCode ierr = 0;
    int rank, indent;
    std::string msg, line;

    PetscFunctionBegin;

    this->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    indent = 40;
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
        std::cout << line << std::endl;
        std::cout << " problem setup" << std::endl;
        std::cout << line << std::endl;
        std::cout << std::left << std::setw(indent) << " problem dimensions"
                  << "(nx1,nx2,nx3,nt)=("
                  << this->m_Domain.nx[0] << ", "
                  << this->m_Domain.nx[1] << ", "
                  << this->m_Domain.nx[2] << ", "
                  << this->m_Domain.nt << ")" << std::endl;
        std::cout << std::left << std::setw(indent) << " network dimensions"
                  << this->m_CartGridDims[0] << "x"
                  << this->m_CartGridDims[1] << std::endl;
        std::cout << std::left << std::setw(indent) << " threads"
                  //<< this->m_NumThreads << std::endl;
                  << omp_get_max_threads() << std::endl;
        std::cout << std::left << std::setw(indent) << " (ng,nl)"
                  << "(" << this->m_Domain.ng << ", "
                  << this->m_Domain.nl << ")" << std::endl;
        std::cout << line << std::endl;
    }  // rank

    this->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief check the arguments set by user
 *******************************************************************/
PetscErrorCode BenchmarkOpt::CheckArguments() {
    bool log = false;
    PetscFunctionBegin;
    if (this->m_BenchmarkID == -1) {
        throw OptionError("no benchmark given (e.g., claire-benchmark forward)");
    }
    for (int i = 0; i < NLOGFLAGS; ++i) {
        if (this->m_Log.enabled[i]) log = true;
    }
    if (log && this->m_FileNames.xfolder.empty()) {
        throw OptionError("--log needs an output folder (--output)");
    }
    PetscFunctionReturn(0);
}




}  // namespace reg




#endif  // _REGBENCHMARKOPT_CPP_
