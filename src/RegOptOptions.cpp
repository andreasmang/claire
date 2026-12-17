/*************************************************************************
 *  Copyright (c) 2026.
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

// Command line of the CLAIRE programs (see OptionTable.hpp and doc/README-OPTIONS.md):
//  - helpers shared by all programs: usage errors (exit code 2), --version, warnings
//  - option groups shared by the programs (RegOpt::Register*Options)
//  - the options of claire (RegOpt::RegisterClaireOptions, RegOpt::SetParameter)

#include "RegOpt.hpp"

#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "cuda_helper.hpp"

#define _TO_STR(s) #s
#define TO_STR(s) _TO_STR(s)

namespace reg {

/********************************************************************
 * @brief colors only on a terminal, and not if NO_COLOR is set
 * (https://no-color.org)
 *******************************************************************/
static bool UseColor(FILE* stream) {
    return isatty(fileno(stream)) && std::getenv("NO_COLOR") == nullptr;
}

/********************************************************************
 * @brief prints an error about the command line (rank 0, stderr)
 *******************************************************************/
static void PrintUsageError(const std::string& msg, const std::string& valid) {
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank != 0) return;
    const bool color = UseColor(stderr);
    if (!msg.empty()) {
        fprintf(stderr, "%serror: %s%s\n", color ? "\x1b[31m" : "", msg.c_str(), color ? "\x1b[0m" : "");
    }
    if (!valid.empty()) fprintf(stderr, "valid values: %s\n", valid.c_str());
    fprintf(stderr, "run with --help (common options) or --help-all (all options)\n");
    fflush(stderr);
}

/********************************************************************
 * @brief command line error: prints msg (if not empty) and the valid
 * values (if given) and exits with code 2 on all ranks (all ranks parse
 * the same arguments)
 *******************************************************************/
PetscErrorCode CommandLineError(const std::string& msg, const std::string& valid) {
    PrintUsageError(msg, valid);
    PetscFinalize();
    exit(kExitUsage);
    return kExitUsage;
}

/********************************************************************
 * @brief value of a numeric option; errors out if value is not a number
 *******************************************************************/
double ArgReal(const char* option, const char* value) {
    char* end = nullptr;
    errno = 0;
    double v = strtod(value, &end);
    if (end == value || *end != '\0' || errno == ERANGE) {
        CommandLineError(std::string("option ") + option + " expects a number, got '" + value + "'");
    }
    return v;
}

int ArgInt(const char* option, const char* value) {
    char* end = nullptr;
    errno = 0;
    long v = strtol(value, &end, 10);
    if (end == value || *end != '\0' || errno == ERANGE || v > INT_MAX || v < INT_MIN) {
        CommandLineError(std::string("option ") + option + " expects an integer, got '" + value + "'");
    }
    return static_cast<int>(v);
}

/********************************************************************
 * @brief prints an OptionError (message, valid values, hint) on rank 0
 *******************************************************************/
void PrintOptionError(const OptionError& e) {
    PrintUsageError(e.what(), e.Valid());
}

/********************************************************************
 * @brief prints the version and the build configuration (rank 0)
 *******************************************************************/
void PrintVersion(const std::string& program) {
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank != 0) return;
    std::ostringstream os;
#ifdef GIT_VERSION
    os << program << " (CLAIRE) " << TO_STR(GIT_VERSION) << "\n";
#else
    os << program << " (CLAIRE)\n";
#endif
#ifdef REG_HAS_CUDA
    os << "build: GPU";
#ifdef REG_GPU_VERSION
    {   // GPU_VERSION, e.g. 80 -> (sm_80); a list (70,80 -> 70_80) -> (sm_70, sm_80)
        std::string gv = TO_STR(REG_GPU_VERSION), list;
        size_t start = 0, end;
        do {
            end = gv.find('_', start);
            list += (start ? ", sm_" : "sm_") + gv.substr(start, end == std::string::npos ? end : end - start);
            start = end + 1;
        } while (end != std::string::npos);
        os << " (" << list << ")";
    }
#endif
#ifdef CUDART_VERSION
    os << ", CUDA " << CUDART_VERSION/1000 << "." << (CUDART_VERSION%1000)/10;
#endif
#ifdef REG_HAS_MPICUDA
    os << ", CUDA-aware MPI";
#endif
#else
    os << "build: CPU";
#endif
#if defined(PETSC_USE_REAL_DOUBLE)
    os << ", double precision";
#else
    os << ", single precision";
#endif
    os << ", PETSc " << PETSC_VERSION_MAJOR << "." << PETSC_VERSION_MINOR << "." << PETSC_VERSION_SUBMINOR;
#ifdef REG_HAS_NIFTI
    os << ", NIfTI";
#endif
#ifdef REG_HAS_PNETCDF
    os << ", PnetCDF";
#endif
    os << "\n";
    std::cout << os.str() << std::flush;
}

/********************************************************************
 * @brief warns (rank 0, stderr) about old option names and forms, and
 * about options that the selected command does not use
 *******************************************************************/
static void PrintOptionWarnings(const OptionTable& table, const std::string& program) {
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank != 0) return;
    for (const auto& d : table.DeprecatedUsed()) {
        std::string msg;
        if (d.use.empty()) {
            msg = d.name + " has no effect (ignored)";
        } else if (d.use[0] != '-') {
            // an old flag that selects a command (e.g., -reg)
            msg = d.name + " is an old name; give the command instead: " + program + " " + d.use;
        } else {
            msg = d.name + " is an old name; use " + d.use;
        }
        if (!d.note.empty()) msg += " (" + d.note + ")";
        fprintf(stderr, "warning: %s\n", msg.c_str());
    }
    for (const std::string& name : table.Unused()) {
        fprintf(stderr, "warning: %s has no effect for %s\n", name.c_str(), table.SelectedCommand().c_str());
    }
    fflush(stderr);
}

/********************************************************************
 * @brief the value of --preconditioner for a preconditioner type and a
 * Hessian matvec (e.g., none after --hessian identity)
 *******************************************************************/
static std::string PreconditionerName(PrecondMeth pct, HessianMatVecType mvt) {
    if (pct == INVREG && mvt == H0MATVEC) return "h0invreg";
    if (pct == TWOLEVEL) return "two-level";
    if (pct == H0) return "h0";
    if (pct == H0MG) return "h0mg";
    if (pct == SYMMG) return "symmg";
    if (pct == NOPC && mvt == PRECONDMATVECSYM) return "syminv";
    if (pct == NOPC && mvt == H0MATVEC) return "symh0mg";
    if (pct == NOPC) return "none";
    return "invreg";
}

/********************************************************************
 * @brief warns (rank 0, stderr) about options of the preconditioners
 * that the selected preconditioner does not read (previously ignored
 * silently: e.g., --pc-beta-min with the default invreg, or
 * --pc-two-level-rtol-factor, which only the H0 preconditioners read,
 * with two-level)
 *******************************************************************/
static void PrintPreconditionerWarnings(const OptionTable& table, const std::string& pc) {
    struct PcOption { const char* name; std::vector<std::string> readers; };
    const PcOption options[] = {
        {"--pc-max-iter",               {"h0", "h0mg", "symmg", "two-level"}},
        {"--pc-two-level-rtol-factor",  {"h0", "h0mg", "symmg"}},
        {"--pc-two-level-rtol-post",    {"h0mg"}},
        {"--pc-beta-min",               {"h0", "h0mg"}},
        {"--pc-h0-init",                {"h0", "h0mg"}},
        {"--pc-solver",                 {"two-level"}},
        {"--pc-rtol-factor",            {"two-level"}},
        {"--pc-reestimate-eigenvalues", {"two-level"}},
        {"--monitor-pc-solver",         {"two-level"}},
    };
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank != 0) return;
    for (const PcOption& o : options) {
        if (!table.Given(o.name)) continue;
        if (std::find(o.readers.begin(), o.readers.end(), pc) != o.readers.end()) continue;
        std::string readers;
        for (const std::string& r : o.readers) {
#ifdef REG_HAS_CUDA
            if (r == "two-level") continue;  // not available in the GPU build
#endif
            readers += (readers.empty() ? "" : ", ") + r;
        }
        if (readers.empty()) {
            fprintf(stderr, "warning: %s has no effect in the GPU build (only --preconditioner two-level "
                            "reads it)\n", o.name);
        } else {
            fprintf(stderr, "warning: %s has no effect with --preconditioner %s (read by %s)\n",
                    o.name, pc.c_str(), readers.c_str());
        }
    }
    fflush(stderr);
}

/********************************************************************
 * @brief prints a warning (rank 0, stderr)
 *******************************************************************/
static void Warn(const std::string& msg) {
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank != 0) return;
    fprintf(stderr, "warning: %s\n", msg.c_str());
    fflush(stderr);
}

static bool IsDirectory(const std::string& path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

/********************************************************************
 * @brief checks the folder of an output path or prefix (out/ for
 * out/run1_ or out/image.nii.gz; the current folder for run1_): empty
 * if it exists and is writable, else the error message. The programs
 * do not create folders (a typo would create a folder silently), and
 * check before they run (previously, a missing folder stopped claire
 * when it wrote the results, after the solve)
 *******************************************************************/
std::string OutputFolderError(const std::string& path) {
    if (path.empty()) return "";
    const std::string::size_type sep = path.find_last_of('/');
    const std::string folder = sep == std::string::npos ? "." : sep == 0 ? "/" : path.substr(0, sep);
    if (!IsDirectory(folder)) {
        return "the output folder '" + folder + "/' does not exist (create it first)";
    }
    if (access(folder.c_str(), W_OK) != 0) {
        return "cannot write to the output folder '" + folder + "/'";
    }
    return "";
}

/********************************************************************
 * @brief shared command line options (OptionTable); each program
 * registers the groups it uses; the old names are accepted
 *******************************************************************/
void RegOpt::RegisterGridOptions(OptionTable& t) {
    t.Grid("--grid-size", "<int>x<int>x<int>", "grid size (e.g., 32x64x32; one value for a uniform grid)", {1, 3},
           [this](const std::vector<long>& v) {
               for (int i = 0; i < 3; ++i) this->m_Domain.nx[i] = static_cast<IntType>(v.size() == 1 ? v[0] : v[i]);
           },
           [this]() {
               return std::to_string(static_cast<long>(this->m_Domain.nx[0])) + "x"
                    + std::to_string(static_cast<long>(this->m_Domain.nx[1])) + "x"
                    + std::to_string(static_cast<long>(this->m_Domain.nx[2]));
           }).Deprecated("-nx").Common();
    t.Int("--time-steps", &this->m_Domain.nt, "number of time steps").AtLeast(1).Deprecated("-nt").Common();
}

void RegOpt::RegisterParallelOptions(OptionTable& t) {
    t.Grid("--mpi-grid", "<int>x<int>", "distribution of the MPI tasks (cartesian grid); 2x4 gives\n"
           "blocks of size (nx1/2, nx2/4, nx3); no effect on the GPU (slabs along x1)", {1, 2},
           [this](const std::vector<long>& v) {
               for (int i = 0; i < 2; ++i) this->m_CartGridDims[i] = static_cast<int>(v.size() == 1 ? v[0] : v[i]);
           },
           [this]() {
               return std::to_string(this->m_CartGridDims[0]) + "x" + std::to_string(this->m_CartGridDims[1]);
           }).Deprecated("-np").SettingIfGiven();   // depends on the number of tasks of the run
    t.Int("--threads", &this->m_NumThreads, "number of threads").AtLeast(1).Deprecated("-nthreads").SettingIfGiven();
}

void RegOpt::RegisterPDESolverOptions(OptionTable& t, bool rk2a) {
    std::vector<OptionTable::ChoiceValue> solvers = {
        {"semi-lagrangian", "semi-Lagrangian method (unconditionally stable)",
                                                           [this]() { this->m_PDESolver.type = SL; }, {"sl"}},
        {"rk2",             "rk2 time integrator (conditionally stable; claire: not available on the GPU)",
                                                           [this]() { this->m_PDESolver.type = RK2; }, {}},
    };
    if (rk2a) {
        solvers.push_back({"rk2a", "rk2 variant for the deformation fields",
                           [this]() { this->m_PDESolver.type = RK2A; }, {}});
    }
    const PDESolverType type = this->m_PDESolver.type;
    t.Choice("--pde-solver", "numerical time integrator for the transport equations", solvers)
        .Default(type == RK2 ? "rk2" : type == RK2A ? "rk2a" : "semi-lagrangian").Deprecated("-pdesolver");
    t.Int("--interp-order", &this->m_PDESolver.iporder, "order of the interpolation: 1 (linear) or 3 (cubic)")
        .OneOf({1, 3}).Deprecated("-iporder");
    t.Flag("--adapt-time-steps", &this->m_PDESolver.adapttimestep, "adapt the number of time steps to the CFL condition")
        .Deprecated("-adapttimestep");
    t.Real("--cfl", &this->m_PDESolver.cflnumber, "CFL number for --adapt-time-steps").AtLeast(0).Deprecated("-cflnumber");
    t.Flag("--monitor-cfl", &this->m_PDESolver.monitorcflnumber, "print the CFL number").Deprecated("-monitorcflnumber");
}

void RegOpt::RegisterRegularizationOptions(OptionTable& t) {
    auto norm = [this](RegNormType type, RegModel model) {
        return [this, type, model]() { this->m_RegNorm.type = type; this->m_RegModel = model; };
    };
    std::string current = "h1-seminorm";
    switch (this->m_RegNorm.type) {
        case H2SN: current = "h2-seminorm"; break;
        case H3SN: current = "h3-seminorm"; break;
        case H1:   current = "h1-norm"; break;
        case H2:   current = "h2-norm"; break;
        case H3:   current = "h3-norm"; break;
        case L2:   current = "l2-norm"; break;
        default:   current = this->m_RegModel == STOKES ? "h1-seminorm-stokes"
                           : this->m_RegModel == RELAXEDSTOKES ? "h1-seminorm-div" : "h1-seminorm"; break;
    }
    t.Choice("--regularization", "regularization norm for the velocity field", {
        {"h1-seminorm",        "H1-seminorm",                     norm(H1SN, COMPRESSIBLE), {"h1s", "h1sn"}},
        {"h2-seminorm",        "H2-seminorm",                     norm(H2SN, COMPRESSIBLE), {"h2s", "h2sn"}},
        {"h3-seminorm",        "H3-seminorm",                     norm(H3SN, COMPRESSIBLE), {"h3s", "h3sn"}},
        {"h1-norm",            "H1-norm",                         norm(H1, COMPRESSIBLE), {"h1"}},
        {"h2-norm",            "H2-norm",                         norm(H2, COMPRESSIBLE), {"h2"}},
        {"h3-norm",            "H3-norm (not available on the GPU)", norm(H3, COMPRESSIBLE), {"h3"}},
        {"h1-seminorm-div",    "H1-seminorm with a penalty on div(v)\n(weight --beta-div)",
                                                                  norm(H1SN, RELAXEDSTOKES), {"h1s-div"}},
        {"h1-seminorm-stokes", "H1-seminorm with incompressibility constraint\n"
                               "(the jacobian is 1; not available on the GPU)",
                                                                  norm(H1SN, STOKES), {"h1s-stokes"}},
        {"l2-norm",            "l2-norm (discouraged)",           norm(L2, COMPRESSIBLE), {"l2"}},
    }).Default(current).Deprecated("-regnorm").Common();
    t.Real("--beta", &this->m_RegNorm.beta[0], "regularization parameter for the velocity field")
        .AtLeast(0).Deprecated("-beta").Common();
    t.Real("--beta-div", &this->m_RegNorm.beta[2], "regularization parameter for the penalty on div(v)\n"
           "(--regularization h1-seminorm-div)").AtLeast(0).Deprecated("-beta-div");
}

void RegOpt::RegisterDistanceOptions(OptionTable& t) {
    t.Choice("--distance", "distance measure", {
        {"sl2",       "squared l2-distance",           [this]() { this->m_Distance.type = SL2; }, {}},
        {"ncc",       "normalized cross correlation",  [this]() { this->m_Distance.type = NCC; }, {}},
    }).Default(this->m_Distance.type == NCC ? "ncc" : "sl2")
      .Deprecated("-distance");
}

void RegOpt::RegisterOptMethodOptions(OptionTable& t) {
    // gauss-newton and full undo identity (e.g., set in a config file)
    auto newton = [this](OptMeth method) {
        return [this, method]() {
            this->m_OptPara.method = method;
            if (this->m_KrylovMethod.matvectype == IDENTITY) {
                this->m_KrylovMethod.matvectype = DEFAULTMATVEC;
                this->m_KrylovMethod.pctype = INVREG;
            }
        };
    };
    const std::string current = this->m_KrylovMethod.matvectype == IDENTITY ? "identity"
                              : this->m_OptPara.method == FULLNEWTON ? "full" : "gauss-newton";
    t.Choice("--hessian", "Hessian of the Newton method", {
        {"gauss-newton", "Gauss-Newton approximation",  newton(GAUSSNEWTON), {"gn"}},
        {"full",         "full Hessian (not available on the GPU)", newton(FULLNEWTON), {"fn", "full-newton"}},
        {"identity",     "identity, i.e., steepest descent (no preconditioner;\nthe old -precond none)",
         [this]() {
             this->m_KrylovMethod.matvectype = IDENTITY;
             this->m_KrylovMethod.pctype = NOPC;
         }, {}},
    }).Default(current).Deprecated("-optmeth");
}

void RegOpt::RegisterImageOptions(OptionTable& t, bool reference) {
    if (reference) {
        t.Value("--reference", "<file>", "reference image (*.nii, *.nii.gz, *.hdr, *.nc); repeat for several\n"
                "components (vector-valued images)",
                [this](const std::string& v) { this->m_FileNames.mr.push_back(v); })
            .Short("-r").Deprecated("-mr").Common();
    }
    auto& tmpl = t.Value("--template", "<file>", reference ? "template image; repeat for several components"
                                                           : "template image (*.nii, *.nii.gz, *.hdr)",
                         [this](const std::string& v) { this->m_FileNames.mt.push_back(v); })
        .Short("-t").Deprecated("-mt");
    if (!reference) return;
    tmpl.Common();
    // old forms: -mrc <n> <file1> ... <filen>
    auto list = [](const std::string& old, const std::string& option) {
        return [old, option](const OptionTable::LegacyReader& next) {
            const std::string count = next();
            const long n = OptionTable::ParseLong(old, count);
            if (n < 1) throw OptionError(old + " needs at least one image, got " + count);
            OptionTable::LegacyForm f;
            for (long k = 0; k < n; ++k) { f.tokens.push_back(option); f.tokens.push_back(next()); }
            f.use = option + " <file> for each image";
            return f;
        };
    };
    t.Legacy("-mrc", list("-mrc", "--reference"));
    t.Legacy("-mtc", list("-mtc", "--template"));
}

void RegOpt::RegisterVelocityOptions(OptionTable& t) {
    t.String("--velocity-x1", &this->m_FileNames.iv1, "x1 component of the velocity field (*.nii, *.nii.gz, *.hdr, *.nc)")
        .Deprecated("-v1");
    t.String("--velocity-x2", &this->m_FileNames.iv2, "x2 component of the velocity field").Deprecated("-v2");
    t.String("--velocity-x3", &this->m_FileNames.iv3, "x3 component of the velocity field").Deprecated("-v3");
}

void RegOpt::RegisterInputOptions(OptionTable& t) {
    this->RegisterImageOptions(t, false);
    this->RegisterVelocityOptions(t);
}

void RegOpt::RegisterOutputOptions(OptionTable& t) {
    t.Value("--output", "<path>", "output folder (if the value ends with '/' or is a folder), or prefix\n"
            "of the output files (e.g., '-o out/run1_')",
            [this](const std::string& v) {
                std::string path = v;
                if (!path.empty() && path.back() != '/' && IsDirectory(path)) path += "/";
                this->m_FileNames.xfolder = path;
            },
            [this]() { return this->m_FileNames.xfolder; }).Short("-o").Deprecated("-x").Common();
}

void RegOpt::RegisterSmoothingOptions(OptionTable& t) {
    t.Value("--sigma", "<dbl>[x<dbl>x<dbl>]", "width of the Gaussian smoothing of the input images (in voxels;\n"
            "one value for all directions; images from files, not with\n--scale-continuation)",
            [this](const std::string& v) {
                const std::vector<double> s = OptionTable::ParseRealGrid("--sigma", v);
                if (s.size() != 1 && s.size() != 3) throw OptionError("--sigma expects one or three values, got " + v);
                for (int i = 0; i < 3; ++i) {
                    const double si = s.size() == 1 ? s[0] : s[i];
                    if (si < 0) throw OptionError("--sigma must not be negative, got " + v);
                    this->m_Sigma[i] = static_cast<ScalarType>(si);
                }
            },
            [this]() {
                std::string s = OptionTable::FormatReal(this->m_Sigma[0], 6);
                for (int i = 1; i < 3; ++i) s += "x" + OptionTable::FormatReal(this->m_Sigma[i], 6);
                return s;
            }).Deprecated("-sigma").SettingIfGiven();   // claire warns if it has no effect (e.g., --synthetic)
    t.Flag("--no-smoothing", [this]() { this->m_RegFlags.applysmoothing = false; }, "do not smooth the input images")
        .Negatable([this]() { this->m_RegFlags.applysmoothing = true; }).Deprecated("-disablesmoothing");
}

void RegOpt::RegisterJacobianOptions(OptionTable& t) {
    t.Flag("--jacobian-of-inverse", &this->m_RegFlags.invdefgrad, "det(grad(y)) of the inverse map (mean 1; see\n"
           "doc/README-RUNME.md)").Deprecated("-invdefgrad");
    t.Flag("--jacobian-from-displacement", &this->m_RegFlags.detdefgradfromdeffield,
           "compute det(grad(y)) from the displacement field (not available\non the GPU)").Deprecated("-detdefgradfromdeffield");
}

void RegOpt::RegisterVerbosityOptions(OptionTable& t) {
    t.Counter("--verbose", &this->m_Verbosity, 2, "more output (repeat for more: -v -v)").Short("-v").Common();
    t.Value("--verbosity", "<int>", "verbosity level 0, 1, 2 (larger values are treated as 2)",
            [this](const std::string& v) {
                long x = OptionTable::ParseLong("--verbosity", v);
                if (x < 0) throw OptionError("--verbosity must be at least 0, got " + v);
                this->m_Verbosity = static_cast<int>(std::min(x, 2L));
            },
            [this]() { return std::to_string(std::min(this->m_Verbosity, 2)); }).Deprecated("-verbosity");
    t.Flag("--debug", [this]() { this->m_Verbosity = 3; }, "verbosity level 3 (debugging output)").Deprecated("-debug");
}

/********************************************************************
 * @brief images: the number of components is the number of files
 * (--reference and --template given the same number of times)
 *******************************************************************/
void RegOpt::ResolveImageComponents(bool componentsgiven) {
    const size_t nr = this->m_FileNames.mr.size(), nt = this->m_FileNames.mt.size();
    if (nr == 0 && nt == 0) return;
    if (nr != 0 && nt != 0 && nr != nt) {
        throw OptionError("the numbers of reference and template images differ (" + std::to_string(nr)
                          + " and " + std::to_string(nt) + ")");
    }
    const IntType n = static_cast<IntType>(std::max(nr, nt));
    if (componentsgiven && this->m_Domain.nc != n) {
        throw OptionError("--components " + std::to_string(static_cast<long>(this->m_Domain.nc))
                          + " does not match the number of images (" + std::to_string(static_cast<long>(n)) + ")");
    }
    this->m_Domain.nc = n;
}

/********************************************************************
 * @brief parses args with the table; prints the help, the version or
 * the settings (rank 0) and throws OptionExit(0) if requested; warns
 * about old option names
 *******************************************************************/
PetscErrorCode RegOpt::ParseOptions(OptionTable& table, const std::vector<std::string>& args,
                                    const std::string& program) {
    PetscFunctionBegin;
    OptionTable::Status status = table.Parse(args);
    if (status == OptionTable::Status::Run || status == OptionTable::Status::PrintConfig) {
        PrintOptionWarnings(table, program);
    }
    if (status != OptionTable::Status::Run) {
        int rank = 0;
        MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
        if (status == OptionTable::Status::Version) {
            PrintVersion(program);
        } else if (rank == 0) {
            std::ostringstream os;
            if (status == OptionTable::Status::PrintConfig) {
                table.PrintSettings(os);
            } else {
                table.Epilog("Documentation: https://github.com/scopagroup/claire#readme\n"
                             "Bugs and questions: https://github.com/scopagroup/claire/issues");
                table.PrintHelp(os, program, status == OptionTable::Status::HelpAll, OptionTable::HelpWidth(), UseColor(stdout));
            }
            std::cout << os.str() << std::flush;
        }
        throw OptionExit(kExitOk);
    }
    PetscFunctionReturn(0);
}

/********************************************************************
 * @brief images in a text file, one per line
 *******************************************************************/
static void ReadImageList(const std::string& option, const std::string& file, std::vector<std::string>& images) {
    std::ifstream in(file);
    if (!in) throw OptionError("cannot read the list of images '" + file + "' (" + option + ")");
    std::string line;
    size_t n = 0;
    while (std::getline(in, line)) {
        while (!line.empty() && isspace(static_cast<unsigned char>(line.back()))) line.pop_back();
        if (line.empty()) continue;
        images.push_back(line);
        ++n;
    }
    if (n == 0) throw OptionError("no images in '" + file + "' (" + option + ")");
}

/********************************************************************
 * @brief the options of claire
 *******************************************************************/
void RegOpt::RegisterClaireOptions(OptionTable& t) {
    t.About("diffeomorphic registration of 3D images, on one or several GPUs");
    t.UsageLine("-r <reference> -t <template> [options]");
    t.UsageLine("--synthetic <int> [options]");
    t.Example("claire -r reference.nii.gz -t template.nii.gz -o out/ --save velocity,deformed-template",
              "register two images; write the velocity and the deformed template to out/");
    t.Example("claire -r reference.nii.gz -t template.nii.gz --beta-search binary",
              "find beta: the smallest one for which det(grad(y)) stays in [0.1, 10]");
    t.Example("mpirun -n 4 claire --synthetic 0 --grid-size 128",
              "a synthetic test problem (no input images) on a 128^3 grid, with 4 MPI ranks");

    // ------------------------------------------------------------------ input
    t.Section("input");
    this->RegisterImageOptions(t, true);
    t.Value("--reference-list", "<file>", "text file with the reference images, one per line",
            [this](const std::string& v) { ReadImageList("--reference-list", v, this->m_FileNames.mr); })
        .Deprecated("-mrf");
    t.Value("--template-list", "<file>", "text file with the template images, one per line",
            [this](const std::string& v) { ReadImageList("--template-list", v, this->m_FileNames.mt); })
        .Deprecated("-mtf");
    t.String("--mask", &this->m_FileNames.mask, "mask for the distance measure: a weight in [0, 1], e.g. a smooth\n"
             "indicator function of the region to match (sl2: the squared\n"
             "difference weighted by the mask; ncc: the correlation of the\n"
             "inner product weighted by the mask)").Deprecated("-mask");
    t.Value("--component-weights", "<w1,w2,...>", "weights of the image components in the distance measure\n"
            "(should sum to one)",
            [this](const std::string& v) {
                this->m_ObjWts.clear();
                std::istringstream ss(v);
                std::string w;
                while (std::getline(ss, w, ',')) {
                    this->m_ObjWts.push_back(static_cast<ScalarType>(OptionTable::ParseDouble("--component-weights", w)));
                }
            },
            [this]() {
                std::string s;
                for (size_t i = 0; i < this->m_ObjWts.size(); ++i) {
                    s += (i ? "," : "") + OptionTable::FormatReal(this->m_ObjWts[i], 6);
                }
                return s;
            }).Deprecated("-objwts");
    t.Int("--components", &this->m_Domain.nc, "number of image components (synthetic problems; with images,\n"
          "the number of --reference and --template files)").AtLeast(1).Deprecated("-nc").SettingIfGiven();
    this->RegisterVelocityOptions(t);
    this->RegisterSmoothingOptions(t);
    t.Flag("--no-rescaling", [this]() { this->m_RegFlags.applyrescaling = false; },
           "do not rescale the image intensities to [0,1] (images from\nfiles)")
        .Negatable([this]() { this->m_RegFlags.applyrescaling = true; }).Deprecated("-disablerescaling");
    t.Flag("--probability-maps", &this->m_RegFlags.registerprobmaps,
           "the images are probability maps (the components sum to one)").Deprecated("-probmaps");

    // ------------------------------------------------------------------ output
    t.Section("output");
    this->RegisterOutputOptions(t);
    const std::string& ext = this->m_FileNames.extension;
    t.Choice("--format", "file format of the output", {
        {"nifti",  "NIfTI (*.nii.gz)",                [this]() { this->m_FileNames.extension = ".nii.gz"; }, {}},
        {"netcdf", "NetCDF (*.nc; parallel IO)",       [this]() { this->m_FileNames.extension = ".nc"; }, {}},
        {"binary", "binary (*.bin)",                  [this]() { this->m_FileNames.extension = ".bin"; }, {}},
    }).Default(ext == ".nc" ? "netcdf" : ext == ".bin" ? "binary" : "nifti").Deprecated("-format");

    ReadWriteFlags* w = &this->m_ReadWriteFlags;
    struct SaveItem {
        const char* value; const char* help; std::function<void()> set; std::vector<std::string> aliases;
        const char* old; const char* note;
    };
    const std::vector<SaveItem> save = {
        {"velocity",             "velocity field (velocity-field-x1.nii.gz, ...)", [w]() { w->velocity = true; },
                                                                                   {}, "-velocity", ""},
        {"deformed-template",    "deformed (transported) template image",  [w]() { w->deftemplate = true; },
                                                                                   {}, "-deftemplate", ""},
        {"jacobian",             "det(grad(y)) (see --jacobian-of-inverse)", [w]() { w->detdefgrad = true; },
                                                                                   {"detdefgrad"}, "-detdefgrad", ""},
        {"deformation-gradient", "deformation gradient (one file per component; not\navailable on the GPU)", [w]() { w->defgrad = true; },
                                                                                   {"defgrad"}, "-defgrad", ""},
        {"deformation-map",      "deformation map y",                      [w]() { w->defmap = true; },
                                                                                   {"defmap"}, "-defmap", ""},
        {"displacement",         "displacement field u and its norm",      [w]() { w->deffield = true; },
                                                                                   {"deffield"}, "-deffield", ""},
        {"inverse-displacement", "displacement field in the template image space\n(implies displacement)",
                                 [w]() { w->invdeffield = true; w->deffield = true; }, {}, "-invdeffield", ""},
        {"displacement-divergence-norm", "div(u)*||u|| (implies displacement)",
                                 [w]() { w->divdeffield = true; w->deffield = true; }, {}, "-divdeffield", ""},
        {"velocity-norm",        "norm of the velocity field",             [w]() { w->velnorm = true; },
                                                                                   {}, "-velnorm", ""},
        {"residual",             "residual |m1 - mR| before and after the registration",
                                 [w]() { w->residual = true; },                    {}, "-residual", ""},
        {"inverse-residual",     "1 - |m1 - mR| before and after the registration",
                                 [w]() { w->invresidual = true; },                 {}, "-invresidual", ""},
        {"reference-image",      "reference image",                        [w]() { w->referenceim = true; }, {},
                                 "-reference", "to give the reference image, use --reference <file>"},
        {"template-image",       "template image",                         [w]() { w->templateim = true; }, {},
                                 "-template", "to give the template image, use --template <file>"},
        {"iterates",             "the iterates (deformed template and velocity) of\nevery iteration",
                                 [w]() { w->iterates = true; },                    {}, "-iterates", ""},
        {"checkpoints",          "the iterates after every iteration, overwritten\neach time (to restart after a crash)",
                                 [this]() { this->m_StoreCheckPoints = true; },    {}, "-checkpoints", ""},
        {"time-series",          "time series (large)",                    [w]() { w->timeseries = true; },
                                                                                   {}, "-timeseries", ""},
    };
    std::vector<OptionTable::ChoiceValue> savevalues;
    for (const SaveItem& s : save) savevalues.push_back({s.value, s.help, s.set, s.aliases});
    t.ChoiceList("--save", "what to write to the output folder (--output); e.g.\n"
                 "--save velocity,deformed-template", savevalues,
                 [this, w]() {
                     w->velocity = w->deftemplate = w->detdefgrad = w->defgrad = w->defmap = w->deffield = false;
                     w->invdeffield = w->divdeffield = w->velnorm = w->residual = w->invresidual = false;
                     w->referenceim = w->templateim = w->iterates = w->timeseries = false;
                     this->m_StoreCheckPoints = false;
                 }).Common();
    for (const SaveItem& s : save) {
        const std::string value = s.value, note = s.note;
        t.Legacy(s.old, [value, note](const OptionTable::LegacyReader&) {
            return OptionTable::LegacyForm{{"--save", value}, "", note};
        });
    }

    struct LogItem { const char* value; const char* help; LogType type; const char* old; };
    const LogItem logs[] = {
        {"distance",                 "distance measure",                          LOGDIST,      "-logdistance"},
        {"convergence",              "convergence (residual)",                    LOGCONV,      "-logconvergence"},
        {"gradient",                 "norm of the gradient",                      LOGGRAD,      "-loggradient"},
        {"jacobian",                 "det(grad(y))",                              LOGJAC,       "-logjacobian"},
        {"krylov-residual",          "residual of the Krylov method",             LOGKSPRES,    "-logkrylovres"},
        {"relative-krylov-residual", "relative residual of the Krylov method",    LOGRELKSPRES, "-logrelkrylovres"},
        {"workload",                 "run times and counters",                    LOGLOAD,      "-logworkload"},
    };
    std::vector<OptionTable::ChoiceValue> logvalues;
    for (const LogItem& l : logs) {
        const LogType type = l.type;
        logvalues.push_back({l.value, l.help, [this, type]() { this->m_Log.enabled[type] = true; }, {}});
    }
    t.ChoiceList("--log", "what to log to the output folder (--output)", logvalues,
                 [this]() { for (int i = 0; i < NLOGFLAGS; ++i) this->m_Log.enabled[i] = false; });
    for (const LogItem& l : logs) {
        const std::string value = l.value;
        t.Legacy(l.old, [value](const OptionTable::LegacyReader&) {
            return OptionTable::LegacyForm{{"--log", value}, "", ""};
        });
    }

    // ------------------------------------------------------------------ regularization and distance
    t.Section("regularization and distance measure");
    this->RegisterRegularizationOptions(t);
    this->RegisterDistanceOptions(t);
    // removed: the regularization operators and their inverses are always spectral; finite
    // differences only for the first-order operators (--pde-differentiation finite)
    const std::string spectralreg = "the regularization operators are spectral; finite differences for "
                                    "the first-order operators: --pde-differentiation finite";
    t.Removed("--regularization-differentiation", 1, spectralreg);
    t.NoEffect("-diffreg", 1, spectralreg);

    // ------------------------------------------------------------------ regularization parameter
    t.Section("choice of the regularization parameter");
    auto search = [this](ParaContType strategy) {
        return [this, strategy]() {
            this->m_ParaCont.strategy = strategy;
            this->m_ParaCont.enabled = true;
            this->m_OptPara.miniter = 1;   // at least one iteration
        };
    };
    t.Choice("--beta-search", "search for beta: the smallest beta for which det(grad(y))\n"
             "stays within [b, 1/b] (b: --jacobian-bound)", {
        {"binary",          "binary search (recommended)",         search(PCONTBINSEARCH), {}},
        {"binary-beta-div", "binary search, also for --beta-div",   search(PCONTBINSEARCH2D), {"binary2D"}},
        {"reduce",          "reduce beta by one order of magnitude until the\n"
                            "bound is reached (faster, less accurate)", search(PCONTREDUCESEARCH), {}},
    }).Deprecated("-train").Common();
    t.Real("--jacobian-bound", &this->m_Monitor.detdgradbound, "lower bound b on det(grad(y)) for --beta-search; the\n"
           "upper bound is 1/b, so that the inverse map has det >= b, too").Deprecated("-jbound").Common();
    t.Value("--beta-target", "<dbl>", "continuation in beta (from --beta-init) down to this value,\n"
            "in (0, 1]; e.g., a beta found with --beta-search",
            [this](const std::string& v) {
                this->m_ParaCont.targetbeta = static_cast<ScalarType>(OptionTable::ParseDouble("--beta-target", v));
                if (this->m_ParaCont.strategy != PCONTINUATION2D) this->m_ParaCont.strategy = PCONTINUATION;
                this->m_ParaCont.enabled = true;
                this->m_OptPara.miniter = 1;
            },
            [this]() {
                const bool on = this->m_ParaCont.enabled && (this->m_ParaCont.strategy == PCONTINUATION
                                                          || this->m_ParaCont.strategy == PCONTINUATION2D);
                return on ? OptionTable::FormatReal(this->m_ParaCont.targetbeta, 6) : std::string();
            }).Deprecated("-betacont").Common();
    t.Value("--beta-div-target", "<dbl>", "continuation also in beta-div down to this value (with\n--beta-target)",
            [this](const std::string& v) {
                this->m_ParaCont.targetbetaw = static_cast<ScalarType>(OptionTable::ParseDouble("--beta-div-target", v));
                this->m_ParaCont.strategy = PCONTINUATION2D;
                this->m_ParaCont.enabled = true;
                this->m_OptPara.miniter = 1;
            },
            [this]() {
                const bool on = this->m_ParaCont.enabled && this->m_ParaCont.strategy == PCONTINUATION2D;
                return on ? OptionTable::FormatReal(this->m_ParaCont.targetbetaw, 6) : std::string();
            });
    t.Legacy("-betacont2D", [](const OptionTable::LegacyReader& next) {
        const std::string beta = next(), betadiv = next();
        return OptionTable::LegacyForm{{"--beta-target", beta, "--beta-div-target", betadiv}, "", ""};
    });
    t.Real("--beta-init", &this->m_ParaCont.beta0, "initial beta for --beta-search and --beta-target")
        .Deprecated("-betainit");
    t.Real("--beta-div-init", &this->m_ParaCont.betaw0, "initial beta-div for --beta-search and --beta-target")
        .Deprecated("-beta-div-init");
    t.Real("--beta-div-min", &this->m_ParaCont.betawmin, "smallest beta-div for --beta-search binary-beta-div")
        .Deprecated("-beta-div-min");
    t.Flag("--scale-continuation", &this->m_ScaleCont.enabled, "continuation in the smoothness of the images\n"
           "(multi-scale)").Deprecated("-scalecont");
    t.Flag("--grid-continuation", &this->m_GridCont.enabled, "continuation in the resolution of the images\n"
           "(multi-resolution; not available on the GPU)").Deprecated("-gridcont");

    // ------------------------------------------------------------------ optimization
    t.Section("optimization");
    this->RegisterOptMethodOptions(t);
    t.Real("--newton-rtol", &this->m_OptPara.tol[2], "relative gradient tolerance ||g||/||g0||")
        .AtLeast(0).Deprecated("-opttol").Common();
    t.Real("--newton-atol", &this->m_OptPara.tol[0], "absolute gradient tolerance (stop if ||g|| is smaller)")
        .AtLeast(0).Deprecated("-gabs");
    t.Value("--newton-max-iter", "<int>[x<int>...]", "maximum number of Newton iterations (one value per level\n"
            "with --grid-continuation, which is not available on the GPU)",
            [this](const std::string& v) {
                const std::vector<long> n = OptionTable::ParseGrid("--newton-max-iter", v);
                this->m_GridCont.maxit.clear();
                if (n.size() > 1) for (long ni : n) this->m_GridCont.maxit.push_back(static_cast<int>(ni));
                this->m_OptPara.maxiter = static_cast<int>(n[0]);
                this->m_OptPara.maxiterset = true;   // reaching it counts as converged
            },
            [this]() {
                if (this->m_GridCont.maxit.empty()) return std::to_string(this->m_OptPara.maxiter);
                std::string s;
                for (size_t i = 0; i < this->m_GridCont.maxit.size(); ++i) {
                    s += (i ? "x" : "") + std::to_string(this->m_GridCont.maxit[i]);
                }
                return s;
            }).Deprecated("-maxit").Common().SettingIfGiven();   // a config file must not set the limit
    t.Choice("--stopping-criterion", "stopping criterion of the Newton method", {
        {"gradient",                  "relative gradient (--newton-rtol)",
                                      [this]() { this->m_OptPara.stopcond = GRAD; }, {"0"}},
        {"gradient-update-objective", "gradient, update and objective",
                                      [this]() { this->m_OptPara.stopcond = GRADOBJ; }, {"1"}},
    }).Default(this->m_OptPara.stopcond == GRADOBJ ? "gradient-update-objective" : "gradient").Deprecated("-stopcond");
    // owarmijo (the orthant-wise Armijo line search of TAO, for L1 problems) was removed in 12/2026:
    // on the synthetic problem, every step was 0.1, and the line search stalled after 43 iterations
    struct GlItem { const char* value; const char* help; GlobalMethType method; };
    const GlItem gls[] = {
        {"none",        "no globalization",                              NOGM},
        {"armijo",      "Armijo line search",                            ARMIJOLS},
        {"morethuente", "More-Thuente line search",                      MTLS},
        {"gpcg",        "gradient projection, conjugate gradient method", GPCGLS},
        {"ipm",         "interior point method (not available)",         IPMLS},
    };
    std::vector<OptionTable::ChoiceValue> glvalues;
    std::string glcurrent;
    for (const GlItem& g : gls) {
        const GlobalMethType m = g.method;
        glvalues.push_back({g.value, g.help, [this, m]() { this->m_OptPara.glmethod = m; }, {}});
        if (this->m_OptPara.glmethod == m) glcurrent = g.value;
    }
    t.Choice("--globalization", "globalization of the Newton method", glvalues).Default(glcurrent)
        .Deprecated("-globalization");
    t.Choice("--gradient-type", "gradient", {
        {"l2",      "L2 gradient",                                  [this]() { this->m_OptPara.gradtype = L2GRAD; }, {"default"}},
        {"sobolev", "Sobolev gradient (not available until it is fixed)",
                                                                    [this]() { this->m_OptPara.gradtype = SGRAD; }, {}},
    }).Default(this->m_OptPara.gradtype == SGRAD ? "sobolev" : "l2").Deprecated("-grad");
    auto preset = [this](SolveType type) {
        return [this, type]() { this->m_SolveType = type; this->m_OptPara.fastsolve = false; };
    };
    t.Choice("--preset", "preset solver parameters (iterations and tolerances); options\n"
             "given explicitly (e.g., --newton-rtol) take precedence", {
        {"fast-aggressive",     "fast; H1-type regularization (the default norm)",   preset(FAST_AGG), {}},
        {"fast-smooth",         "fast; h2-norm unless --regularization is given",   preset(FAST_SMOOTH), {}},
        {"accurate-aggressive", "accurate; H1-type regularization (the default norm)", preset(ACC_AGG), {}},
        {"accurate-smooth",     "accurate; h2-norm unless --regularization is given", preset(ACC_SMOOTH), {}},
        {"fast",                "fast, for any norm (inaccurate)",
         [this]() { this->m_SolveType = NOTSET; this->m_OptPara.fastsolve = true; }, {}},
    }).Deprecated("-preset").Common();
    t.Legacy("-fastsolve", [](const OptionTable::LegacyReader&) {
        return OptionTable::LegacyForm{{"--preset", "fast"}, "", ""};
    });
    t.Real("--presolve-rtol", &this->m_OptPara.presolvetol[2], "relative gradient tolerance of the presolve\n"
           "(continuation)").AtLeast(0).Deprecated("-presolvetol");
    t.Value("--presolve-max-iter", "<int>", "maximum number of Newton iterations of the presolve",
            [this](const std::string& v) {
                this->m_OptPara.presolvemaxit = static_cast<int>(OptionTable::ParseLong("--presolve-max-iter", v));
                this->m_OptPara.maxiterset = true;   // reaching it counts as converged
            },
            [this]() { return std::to_string(this->m_OptPara.presolvemaxit); }).Deprecated("-presolvemaxit")
        .SettingIfGiven();   // a config file must not set the limit
    t.Int("--presolve-krylov-max-iter", &this->m_KrylovMethod.premaxiter,
          "maximum number of Krylov iterations of the presolve").Deprecated("-prekrylovmaxit");
    t.Flag("--initial-gradient-step", [this]() { this->m_OptPara.usezeroinitialguess = false; },
           "start from one steepest-descent step instead of zero (e.g.,\nafter a warm start)")
        .Negatable([this]() { this->m_OptPara.usezeroinitialguess = true; }).Deprecated("-nonzeroinitialguess");
    t.Flag("--check-derivatives", &this->m_OptPara.derivativecheckenabled,
           "check the gradient and the Hessian (Taylor expansion)").Deprecated("-derivativecheck");
    t.Flag("--check-hessian-symmetry", &this->m_KrylovMethod.checkhesssymmetry, "check the symmetry of the Hessian")
        .Deprecated("-checksymmetry");
    t.NoEffect("-ffttol", 1);

    // ------------------------------------------------------------------ Krylov method and preconditioner
    t.Section("Krylov method and preconditioner");
    struct KrylovItem { const char* value; const char* help; KrylovMethodType type; const char* name; };
    const KrylovItem krylov[] = {
        {"pcg",    "preconditioned conjugate gradient method",          PCG,    "PCG"},
        {"fpcg",   "flexible preconditioned conjugate gradient method", FCG,    "FCG"},
        {"gmres",  "generalized minimal residual method",               GMRES,  "GMRES"},
        {"fgmres", "flexible generalized minimal residual method",      FGMRES, "FGMRES"},
    };
    std::vector<OptionTable::ChoiceValue> krylovvalues, pcsolvervalues;
    std::string kcurrent, pccurrent = this->m_KrylovMethod.pcsolver == CHEB ? "chebyshev" : "";
    pcsolvervalues.push_back({"chebyshev", "Chebyshev method",
                              [this]() { this->m_KrylovMethod.pcsolver = CHEB; }, {"cheb"}});
    for (const KrylovItem& k : krylov) {
        const KrylovMethodType type = k.type;
        const std::string name = k.name;
        krylovvalues.push_back({k.value, k.help, [this, type, name]() {
            this->m_KrylovMethod.solver = type;
            this->m_KrylovMethod.name = name;
        }, {}});
        pcsolvervalues.push_back({k.value, k.help, [this, type]() { this->m_KrylovMethod.pcsolver = type; }, {}});
        if (this->m_KrylovMethod.solver == type) kcurrent = k.value;
        if (this->m_KrylovMethod.pcsolver == type) pccurrent = k.value;
    }
    t.Choice("--krylov-method", "Krylov method for the Newton step H v = -g", krylovvalues).Default(kcurrent)
        .Deprecated("-krylovmethod");
    t.Int("--krylov-max-iter", &this->m_KrylovMethod.maxiter, "maximum number of Krylov iterations").AtLeast(1)
        .Deprecated("-krylovmaxit");
    t.Real("--krylov-rtol", &this->m_KrylovMethod.tol[0], "relative tolerance of the Krylov method (with\n"
           "--krylov-forcing none)").AtLeast(0).Deprecated("-krylovtol");
    const FSeqType fseq = this->m_KrylovMethod.fseqtype;
    t.Choice("--krylov-forcing", "forcing sequence (tolerance of the Krylov method)", {
        {"superlinear", "super-linear",                   [this]() { this->m_KrylovMethod.fseqtype = SLFS; }, {"suplinear"}},
        {"quadratic",   "quadratic",                      [this]() { this->m_KrylovMethod.fseqtype = QDFS; }, {}},
        {"none",        "fixed tolerance (--krylov-rtol)", [this]() { this->m_KrylovMethod.fseqtype = NOFS; }, {}},
    }).Default(fseq == QDFS ? "quadratic" : fseq == NOFS ? "none" : "superlinear").Deprecated("-krylovfseq");

    auto pc = [this](PrecondMeth type, HessianMatVecType matvec) {
        return [this, type, matvec]() {
            this->m_KrylovMethod.pctype = type;
            this->m_KrylovMethod.matvectype = matvec;
        };
    };
    const std::string pccur = PreconditionerName(this->m_KrylovMethod.pctype, this->m_KrylovMethod.matvectype);
    t.Choice("--preconditioner", "preconditioner of the Krylov method", {
        {"invreg",    "inverse of the regularization operator",            pc(INVREG, DEFAULTMATVEC), {}},
        {"h0invreg",  "inverse of the regularization operator (H0 matvec)", pc(INVREG, H0MATVEC), {}},
        {"two-level", "two-level preconditioner (experimental; not available\nin the GPU build)",
         [this]() {
             this->m_KrylovMethod.pctype = TWOLEVEL;
             this->m_KrylovMethod.matvectype = PRECONDMATVECSYM;
             this->m_GridCont.nxmin = 64;
         }, {"2level"}},
        {"h0",        "H(v=0)^-1",                                         pc(H0, DEFAULTMATVEC), {}},
        {"h0mg",      "H(v=0)^-1 with multigrid",                          pc(H0MG, DEFAULTMATVEC), {}},
        {"symmg",     "symmetric multigrid",                               pc(SYMMG, DEFAULTMATVEC), {}},
        {"syminv",    "symmetric inverse regularization operator\n(preconditioned matvec)",
                                                                           pc(NOPC, PRECONDMATVECSYM), {}},
        {"symh0mg",   "symmetric H(v=0) with multigrid (H0 matvec)",      pc(NOPC, H0MATVEC), {}},
        {"none",      "no preconditioner",                                 pc(NOPC, DEFAULTMATVEC), {"nopc"}},
    }).Default(pccur);
    // the old -precond none also replaced the Hessian by the identity
    t.Legacy("-precond", [](const OptionTable::LegacyReader& next) {
        const std::string v = next();
        if (v == "none") {
            return OptionTable::LegacyForm{{"--hessian", "identity"}, "",
                                           "-precond none also replaced the Hessian by the identity"};
        }
        return OptionTable::LegacyForm{{"--preconditioner", v}, "--preconditioner", ""};
    });
    // the options of the preconditioners: each is read only by some of them (claire warns otherwise,
    // see PrintPreconditionerWarnings), so --print-config writes them only if given (a config file
    // written for the default preconditioner would otherwise give these warnings)
    t.Choice("--pc-solver", "solver of the two-level preconditioner", pcsolvervalues).Default(pccurrent)
        .Deprecated("-pcsolver").SettingIfGiven();
    t.Int("--pc-max-iter", &this->m_KrylovMethod.pcmaxit, "maximum number of iterations of the preconditioner solve\n"
          "(h0, h0mg, symmg, two-level)").AtLeast(1).Deprecated("-pcsolvermaxit").SettingIfGiven();
    t.Real("--pc-rtol-factor", &this->m_KrylovMethod.pctolscale, "tolerance of the two-level solve = factor x Krylov\n"
           "tolerance (with --krylov-method pcg or gmres); in [0, 1)").AtLeast(0).Deprecated("-pctolscale")
        .SettingIfGiven();
    t.Real("--pc-two-level-rtol-factor", &this->m_KrylovMethod.pctolint[0], "tolerance of the H0 solve = factor x Krylov\n"
           "tolerance (h0, h0mg, symmg; not two-level)").AtLeast(0).Deprecated("-pctolint").SettingIfGiven();
    t.Real("--pc-two-level-rtol-post", &this->m_KrylovMethod.pctolint[2],
           "relative tolerance of the fine-grid solve after the\ncoarse-grid correction (h0mg)").AtLeast(0)
        .Deprecated("-pctolintpost").SettingIfGiven();
    t.NoEffect("-pctolintpre", 1);
    t.Real("--pc-beta-min", &this->m_RegNorm.beta[3], "smallest beta of the H0 preconditioners (h0, h0mg):\n"
           "they use max(--beta, this)").AtLeast(0).Deprecated("-pcbeta").SettingIfGiven();
    t.Choice("--pc-h0-init", "initialization of the H0 preconditioners (h0, h0mg)", {
        {"m0", "template image", [this]() { this->m_KrylovMethod.h0init = INITM0; }, {}},
        {"m1", "deformed template image", [this]() { this->m_KrylovMethod.h0init = INITM1; }, {}},
    }).Default(this->m_KrylovMethod.h0init == INITM1 ? "m1" : "m0").Deprecated("-pch0init").SettingIfGiven();
    t.Choice("--pc-reestimate-eigenvalues", "re-estimate the eigenvalues of the Hessian (two-level\nwith chebyshev)", {
        {"newton", "every Newton iteration", [this]() { this->m_KrylovMethod.reesteigvals = 2; }, {}},
        {"krylov", "every Krylov iteration", [this]() { this->m_KrylovMethod.reesteigvals = 1; }, {}},
    }).Default(this->m_KrylovMethod.reesteigvals == 2 ? "newton" : this->m_KrylovMethod.reesteigvals == 1 ? "krylov" : "")
      .Deprecated("-reesteigvals").SettingIfGiven();
    t.Flag("--monitor-pc-solver", &this->m_KrylovMethod.monitorpcsolver, "print the convergence of the two-level\n"
           "solve").Deprecated("-monitorpcsolver");
    t.NoEffect("-hessshift", 1);
    t.NoEffect("-gridscale", 1);

    // ------------------------------------------------------------------ transport equations
    t.Section("transport equations and det(grad(y))");
    this->RegisterGridOptions(t);
    this->RegisterPDESolverOptions(t);
    t.Int("--rk-order", &this->m_PDESolver.rkorder, "order of the Runge-Kutta method for the characteristics\n"
          "(semi-Lagrangian method; 4 is not available on the GPU)").OneOf({2, 4}).Deprecated("-rkorder");
    t.Choice("--pde-differentiation", "differentiation of the first-order operators of the transport\n"
             "equations (the gradients of the images, div(v)); the regularization operators, their\n"
             "inverses and det(grad(y)) are spectral", {
        {"spectral",        "spectral",                                   [this]() { this->m_Diff.diffPDE = SPECTRAL; }, {}},
        {"finite",          "finite differences (gradients, divergence)", [this]() { this->m_Diff.diffPDE = FINITE; }, {}},
        {"finite-gradient", "finite differences for the gradients; div(v) spectral (consistent\n"
                            "with the spectral penalty on div(v) of h1-seminorm-div)",
                            [this]() { this->m_Diff.diffPDE = FINITEGRADIENT; }, {}},
    }).Default(this->m_Diff.diffPDE == FINITE ? "finite"
               : this->m_Diff.diffPDE == FINITEGRADIENT ? "finite-gradient" : "spectral").Deprecated("-diffpde");
    t.Flag("--fast-pde", &this->m_PDESolver.fastpde, "approximate incremental state equation (cheaper Hessian\n"
           "matvec)").Deprecated("-fastpde");
    t.Flag("--fast-leray", &this->m_Diff.fastLeray, "Leray projection with finite differences (with\n"
           "--pde-differentiation finite and h1-seminorm-div)")
        .Deprecated("-fastleray");
    t.Flag("--precompute-state-gradient", &this->m_Mem.savestategrad, "keep the gradient of the state in memory\n"
           "(memory: nc*nx*nt*3)").Deprecated("-savestategrad");
    t.Flag("--precompute-interpolated-state-gradient", &this->m_Mem.savestategradx,
           "the same for the interpolated gradient of the state").Deprecated("-savestategradx");
    t.Flag("--monitor-jacobian", &this->m_Monitor.detdgradenabled, "monitor det(grad(y)) during the solve")
        .Deprecated("-monitordefgrad");
    this->RegisterJacobianOptions(t);

    // ------------------------------------------------------------------ parallelism, synthetic problems, other
    t.Section("parallelism");
    this->RegisterParallelOptions(t);
    t.NoEffect("-lowmem");

    t.Section("synthetic problems");
    t.Value("--synthetic", "<int>", "solve synthetic test problem 0, 1, ..., 5 (no input images;\n"
            "3: incompressible velocity)",
            [this](const std::string& v) {
                const long id = OptionTable::ParseLong("--synthetic", v);
                if (id < 0 || id > 5) throw OptionError("--synthetic must be 0, 1, ..., 5, got " + v);
                this->m_RegFlags.synprobid = static_cast<int>(id);
                this->m_RegFlags.runsynprob = true;
            },
            [this]() {
                return this->m_RegFlags.runsynprob ? std::to_string(this->m_RegFlags.synprobid) : std::string();
            }).Deprecated("-synthetic").Common();
    t.Flag("--synthetic-exact-init", [this]() { this->m_RegFlags.zeroinit = false; },
           "start from the velocity of the synthetic problem instead of zero")
        .Negatable([this]() { this->m_RegFlags.zeroinit = true; }).Deprecated("-nozeroinit");

    t.Section("other");
    this->RegisterVerbosityOptions(t);
    t.Flag("--develop", [this]() { this->m_Verbosity = 4; }, "verbosity level 4 (developer output)")
        .Deprecated("-develop");
    t.NoEffect("-i", 1);
}

/********************************************************************
 * @brief settings that depend on several options (resolved after
 * parsing, so that the order of the options does not matter)
 *******************************************************************/
PetscErrorCode RegOpt::ApplyClaireOptions(const OptionTable& table) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->ResolveImageComponents(table.Given("--components"));

    // regularization parameter: search or continuation
    if (table.Given("--beta-search") && (table.Given("--beta-target") || table.Given("--beta-div-target"))) {
        throw OptionError("--beta-search and --beta-target cannot be combined");
    }
    if (table.Given("--beta-div-target") && !table.Given("--beta-target")) {
        throw OptionError("--beta-div-target needs --beta-target");
    }

#ifdef REG_HAS_CUDA
    // implemented only in the CPU version (the cpu branch); in the GPU build they failed with an
    // internal error (the incompressible model and the H3-norm) or after a note (grid continuation)
    if (this->m_RegModel == STOKES) {
        throw OptionError("--regularization h1-seminorm-stokes (incompressible) is not available in the "
                          "GPU build; h1-seminorm-div (the default) penalizes div(v) instead");
    }
    if (this->m_RegNorm.type == H3) {
        throw OptionError("--regularization h3-norm is not available in the GPU build");
    }
    if (this->m_GridCont.enabled) {
        throw OptionError("--grid-continuation is not available in the GPU build");
    }
    // the semi-Lagrangian solver has no incremental adjoint equation of the full Newton Hessian
    // (previously an internal error in the first Hessian matvec: "PDE solver not implemented")
    if (this->m_OptPara.method == FULLNEWTON) {
        throw OptionError("--hessian full is not available in the GPU build; use gauss-newton (the default)");
    }
    // the GPU build computes the characteristics with RK2 only (previously --rk-order 4 computed no
    // trajectory at all); the deformation gradient and det(grad(y)) from the displacement are
    // computed on the CPU only (previously a CUDA error or a segmentation fault)
    if (this->m_PDESolver.rkorder == 4) {
        throw OptionError("--rk-order 4 is not available in the GPU build");
    }
    // the RK2 transport runs, but the solver does not converge (the line search stalls at the
    // same point with 4 to 64 time steps; on the brains in doc/data, the gradient grows by a
    // factor of 11 in the first step); previously it stopped with a CUDA error
    if (this->m_PDESolver.type == RK2) {
        throw OptionError("--pde-solver rk2 is not available in the GPU build; use semi-lagrangian (the default)");
    }
    if (this->m_ReadWriteFlags.defgrad) {
        throw OptionError("--save deformation-gradient is not available in the GPU build");
    }
    if (this->m_RegFlags.detdefgradfromdeffield) {
        throw OptionError("--jacobian-from-displacement is not available in the GPU build");
    }
    // the two-level preconditioner (experimental) does not work in the GPU build: with
    // --pc-solver chebyshev, claire stopped with a segmentation fault; with the other solvers,
    // the Krylov method stopped at its iteration limit (about 50 iterations per Newton step) and the
    // line search stalled (synthetic problem, 32^3: not converged); the code is kept until it is fixed
    if (this->m_KrylovMethod.pctype == TWOLEVEL) {
        throw OptionError("--preconditioner two-level is not available in the GPU build");
    }
    // the GPU build splits the grid along x1 into slabs (one per rank); previously ignored silently
    if (table.Given("--mpi-grid")) {
        Warn("--mpi-grid has no effect in the GPU build (the ranks split the grid along x1)");
    }
#endif
    // TAO has no line search 'ipm' (previously an error of PETSc: "Unable to find requested
    // TaoLineSearch type ipm")
    if (this->m_OptPara.glmethod == IPMLS) {
        throw OptionError("--globalization ipm is not available (PETSc has no such line search)");
    }
    // the Sobolev gradient (with the identity Hessian, see below) does not register the images: with
    // h1-seminorm(-div) or h1-norm, the line search stalls after 2 iterations (relative mismatch 0.96,
    // synthetic problem); with h2-seminorm, and on NIREP na02, the relative gradient drops below the
    // tolerance at once, and the solver stops as converged (relative mismatch 0.99 and 0.9997).
    // Probably, the line search and the stopping test of TAO treat it as an L2 gradient (not verified).
    // The code is kept until it is fixed.
    if (this->m_OptPara.gradtype == SGRAD) {
        throw OptionError("--gradient-type sobolev is not available until it is fixed (it does not "
                          "register the images)");
    }

    // the identity Hessian and the Sobolev gradient use no preconditioner
    if (table.Current("--hessian") == "identity" || this->m_OptPara.gradtype == SGRAD) {
        this->m_KrylovMethod.pctype = NOPC;
        this->m_KrylovMethod.matvectype = IDENTITY;
    }

    // presets: iterations and tolerances; options given explicitly take precedence (see
    // SetPresetParameters)
    if (this->m_SolveType != NOTSET || this->m_OptPara.fastsolve) {
        ierr = this->SetPresetParameters(table); CHKERRQ(ierr);
    }

    PrintPreconditionerWarnings(table, PreconditionerName(this->m_KrylovMethod.pctype,
                                                          this->m_KrylovMethod.matvectype));

    // options without effect with the other options (previously ignored silently)
    if (this->m_RegFlags.runsynprob) {
        // only images from files are smoothed and rescaled (CLAIREInterface::SetupSolver)
        if (table.Given("--sigma")) {
            Warn("--sigma has no effect with --synthetic (the synthetic images are not smoothed)");
        }
        if (!this->m_RegFlags.applysmoothing) {
            Warn("--no-smoothing has no effect with --synthetic (the synthetic images are not smoothed)");
        }
        if (!this->m_RegFlags.applyrescaling) {
            Warn("--no-rescaling has no effect with --synthetic (the synthetic images are not rescaled)");
        }
    } else if (this->m_ScaleCont.enabled) {
        // the scale continuation smooths the images with its own widths at every level
        // (CLAIREInterface::RunSolverScaleCont)
        if (table.Given("--sigma")) {
            Warn("--sigma has no effect with --scale-continuation (it smooths with sigma 32, 16, 8, 4, 2, 1)");
        }
        if (!this->m_RegFlags.applysmoothing) {
            Warn("--no-smoothing has no effect with --scale-continuation (it always smooths the images)");
        }
    }
    // only the projection of h1-seminorm-div reads --fast-leray, with finite differences
    // (CLAIREDivReg::ApplyProjection)
    if (this->m_Diff.fastLeray && !(this->m_Diff.diffPDE == FINITE && this->m_RegModel == RELAXEDSTOKES)) {
        Warn("--fast-leray has no effect (it needs --pde-differentiation finite and --regularization "
             "h1-seminorm-div, the default)");
    }

    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief parses the options of claire; throws OptionError for invalid
 * options and OptionExit after --help, --version, --print-config (used
 * by claire and the Python interface)
 *******************************************************************/
PetscErrorCode RegOpt::SetParameter(const std::vector<std::string>& args) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;
    OptionTable table;
    this->RegisterClaireOptions(table);
    ierr = this->ParseOptions(table, args, "claire"); CHKERRQ(ierr);
    ierr = this->ApplyClaireOptions(table); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}

/********************************************************************
 * @brief parse user arguments
 *******************************************************************/
PetscErrorCode RegOpt::ParseArguments(const std::vector<std::string>& args) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    ierr = this->SetParameter(args); CHKERRQ(ierr);

    ierr = this->CheckArguments(); CHKERRQ(ierr);

    this->m_Timer[FFTSETUP][LOG] = 0.0;

    // set number of threads
    ierr = InitializeDataDistribution(this->m_NumThreads, this->m_CartGridDims,
                                      this->m_Domain.mpicomm, (this->m_Domain.mpicomm != MPI_COMM_NULL)); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}

PetscErrorCode RegOpt::ParseArguments(int argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    if (args.empty()) args.push_back("--help");
    return this->ParseArguments(args);
}

/********************************************************************
 * @brief display usage message for binary
 *******************************************************************/
PetscErrorCode RegOpt::Usage(bool advanced) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;
    OptionTable table;
    this->RegisterClaireOptions(table);
    ierr = this->ParseOptions(table, {advanced ? "--help-all" : "--help"}, "claire"); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}

}  // namespace reg
