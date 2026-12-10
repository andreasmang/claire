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

#ifndef _REGTOOLSOPT_CPP_
#define _REGTOOLSOPT_CPP_

#include "RegToolsOpt.hpp"
#include <algorithm>
#include <sstream>
#include <string>
#include <vector>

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
RegToolsOpt::RegToolsOpt() {
    this->Initialize();
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
RegToolsOpt::RegToolsOpt(int argc, char** argv) {
    this->Initialize();
    // an error while applying the options (printed by the PETSc error handler): exit code 1
    if (this->ParseArguments(argc, argv) != 0) throw OptionExit(kExitRuntimeError);
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
RegToolsOpt::RegToolsOpt(const RegToolsOpt& opt) {
    this->Initialize();
    this->Copy(opt);
}




/********************************************************************
 * @brief parse user arguments
 *******************************************************************/
PetscErrorCode RegToolsOpt::ParseArguments(int argc, char** av) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    OptionTable table;
    this->RegisterOptions(table);
    std::vector<std::string> args(av + 1, av + argc);
    if (args.empty()) args.push_back("--help");
    ierr = this->ParseOptions(table, args, "claire-tools"); CHKERRQ(ierr);

    // --input once: one image; several times: the components of a vector-valued image
    if (this->m_FileNames.ivec.size() == 1) {
        this->m_FileNames.isc = this->m_FileNames.ivec[0];
        this->m_FileNames.ivec.clear();
    } else if (this->m_FileNames.ivec.size() > 1) {
        this->m_Domain.nc = static_cast<IntType>(this->m_FileNames.ivec.size());
    }

    // check the arguments/parameters set by the user
    ierr = this->CheckArguments(); CHKERRQ(ierr);

    // set number of threads
    ierr = InitializeDataDistribution(this->m_NumThreads, this->m_CartGridDims,
                                      this->m_Domain.mpicomm, (this->m_Domain.mpicomm != MPI_COMM_NULL)); CHKERRQ(ierr);

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief the options of claire-tools (see doc/README-OPTIONS.md)
 *******************************************************************/
void RegToolsOpt::RegisterOptions(OptionTable& t) {
    RegToolFlags& f = this->m_RegToolFlags;
    // ------------------------------------------------------------------ commands
    struct Cmd { const char* name; const char* help; bool* flag; std::vector<std::string> legacy; };
    const Cmd commands[] = {
        {"deformation-fields",         "compute deformation fields from a velocity (--save <list>)",
                                                                 &f.computedeffields, {}},
        {"transport-image",            "transport an image (--input) with a velocity",  &f.deformimage, {"-deformimage"}},
        {"transport-label-map",        "transport a label map (--input, --labels); optionally the\n"
                                       "Dice score (--dice)",    &f.tlabelmap, {"-tlabelmap"}},
        {"transport-probability-maps", "transport multi-component probability maps",  &f.tprobmaps, {"-tprobmap"}},
        {"ravens-map",                 "Ravens map of a label map (--input, --labels)", &f.computeravensmap,
                                                                                         {"-computeravensmap"}},
        {"residual",                   "residual between --reference and --template", &f.computeresidual, {"-residual"}},
        {"error",                      "error between --reference and --template",    &f.computeerror, {"-error"}},
        {"resample",                   "resample an image or a velocity (--grid-scale or\n--new-grid-size)",
                                                                 &f.resample, {"-resample"}},
        {"smooth",                     "smooth an image (--input) with a Gaussian (--sigma)", &f.applysmoothing, {}},
        {"convert",                    "convert an image (--input) to another format (--format)", &f.convert, {}},
        {"synthetic-velocity",         "compute a synthetic velocity (--grid-size)",   &f.computesynvel, {"-csynvel"}},
        {"analyze",                    "statistics of an image (--input)",             &f.computeanalytics, {"-analyze"}},
    };
    t.CommandTitle("<command>", "commands", true);
    for (const Cmd& c : commands) {
        bool* flag = c.flag;
        t.Command({c.name, c.help, [flag]() { *flag = true; }, {}, c.legacy});
    }
    // ------------------------------------------------------------------ text of the help
    t.About("pre- and post-processing for claire (one command per task)");
    t.UsageLine("<command> [options]");
    t.UsageLine("<command> --help");
    const std::string vel = " --velocity-x1 velocity-field-x1.nii.gz --velocity-x2 velocity-field-x2.nii.gz"
                            " --velocity-x3 velocity-field-x3.nii.gz";
    t.Example("claire-tools deformation-fields" + vel + " -o out/ --save jacobian",
              "det(grad(y)) of a velocity from claire (out/det-deformation-grad.nii.gz)");
    t.Example("claire-tools transport-image --help", "the options of a command");
    struct CmdExample { const char* command; std::string args; const char* comment; };
    const CmdExample examples[] = {
        {"deformation-fields", vel + " -o out/ --save jacobian,displacement",
         "det(grad(y)) and the displacement field, in the folder out/"},
        {"transport-image", "--input template.nii.gz" + vel + " --output-file transported.nii.gz",
         "transport the template image with a velocity computed by claire"},
        {"transport-label-map", "--input template-labels.nii.gz --labels 1,2,3" + vel
         + " --output-file transported-labels.nii.gz --dice reference-labels.nii.gz",
         "transport labels 1, 2, 3; Dice scores in dice_pre.csv and dice_post.csv"},
        {"transport-probability-maps", "--input label1.nii.gz --input label2.nii.gz" + vel
         + " -o out/ --output-file prob.nii.gz",
         "transport two probability maps (out/prob-000.nii.gz, out/prob-001.nii.gz)"},
        {"ravens-map", "--input template-labels.nii.gz --labels 1,2" + vel + " -o out/ --output-file ravens.nii.gz",
         "Ravens maps of labels 1, 2 (out/ravens-000.nii.gz, out/ravens-001.nii.gz)"},
        {"residual", "-r reference.nii.gz -t deformed-template-image.nii.gz -o out/",
         "residual after a registration (out/residual.nii.gz)"},
        {"error", "-r reference.nii.gz -t deformed-template-image.nii.gz", ""},
        {"resample", "--input image.nii.gz --grid-scale 0.5 -o out/",
         "resample to a coarser grid (out/resampled_image.nii.gz)"},
        {"smooth", "--input image.nii.gz --sigma 2 -o out/",
         "Gaussian with a width of 2 voxels (out/image_smooth.nii.gz)"},
        {"convert", "--input image.nii.gz --format netcdf -o out/",
         "NIfTI to NetCDF (out/image.nc; needs a build with PnetCDF)"},
        {"synthetic-velocity", "--grid-size 64 -o out/", "out/velocity-field-x1.nii.gz, ..."},
        {"analyze", "--input image.nii.gz", ""},
    };
    for (const CmdExample& e : examples) {
        t.Example("claire-tools " + std::string(e.command) + " " + e.args, e.comment, e.command);
    }
    const std::vector<std::string> transport = {"transport-image", "transport-label-map", "transport-probability-maps",
                                                "ravens-map"};
    auto with = [](std::vector<std::string> v, const std::vector<std::string>& more) {
        v.insert(v.end(), more.begin(), more.end());
        return v;
    };
    // old forms of commands with a value
    t.Legacy("-smooth", [](const OptionTable::LegacyReader& next) {
        const std::string sigma = next();
        return OptionTable::LegacyForm{{"smooth", "--sigma", sigma}, "", ""};
    });
    t.Legacy("-convert", [](const OptionTable::LegacyReader& next) {
        const std::string v = next();
        const std::string format = v == "2nii" ? "nifti" : v == "2nc" ? "netcdf" : v;
        return OptionTable::LegacyForm{{"convert", "--format", format}, "", ""};
    });

    // ------------------------------------------------------------------ input
    t.Section("input");
    t.Value("--input", "<file>", "input image (*.nii, *.nii.gz, *.hdr, *.nc); repeat for several\n"
            "components (vector-valued images)",
            [this](const std::string& v) { this->m_FileNames.ivec.push_back(v); })
        .Deprecated("-ifile").Common()
        .UsedBy(with(transport, {"resample", "smooth", "convert", "analyze"}));
    t.Legacy("-ifilevec", [](const OptionTable::LegacyReader& next) {
        const std::string count = next();
        const long n = OptionTable::ParseLong("-ifilevec", count);
        if (n < 1) throw OptionError("-ifilevec needs at least one image, got " + count);
        OptionTable::LegacyForm form;
        for (long k = 0; k < n; ++k) { form.tokens.push_back("--input"); form.tokens.push_back(next()); }
        form.use = "--input <file> for each image";
        return form;
    });
    this->RegisterVelocityOptions(t);
    for (const char* v : {"--velocity-x1", "--velocity-x2", "--velocity-x3"}) {
        t.Find(v).UsedBy(with(transport, {"deformation-fields", "resample"})).Common();
    }
    t.Value("--reference", "<file>", "reference image",
            [this](const std::string& v) { this->m_FileNames.mr.push_back(v); })
        .Short("-r").Deprecated("-mr").UsedBy({"residual", "error"});
    t.Value("--template", "<file>", "template image",
            [this](const std::string& v) { this->m_FileNames.mt.push_back(v); })
        .Short("-t").Deprecated("-mt").UsedBy({"residual", "error"});
    t.Value("--dice", "<file>", "Dice score of the transported label map and this reference\nlabel map",
            [this](const std::string& v) { this->m_FileNames.iref = v; this->m_RegToolFlags.computedice = true; },
            [this]() { return this->m_RegToolFlags.computedice ? this->m_FileNames.iref : std::string(); })
        .UsedBy({"transport-label-map"});
    t.Legacy("-dice", [this](const OptionTable::LegacyReader&) {
        this->m_RegToolFlags.computedice = true;
        return OptionTable::LegacyForm{{}, "--dice <file>", ""};
    });
    t.Legacy("-iref", [this](const OptionTable::LegacyReader& next) {
        this->m_FileNames.iref = next();
        return OptionTable::LegacyForm{{}, "--dice <file>", ""};
    });
    t.Value("--labels", "<l1,l2,...>", "ids of the labels (default: all labels in the label map,\n"
            "except --background-label)",
            [this](const std::string& v) {
                this->m_LabelIDs.clear();
                std::istringstream ss(v);
                std::string id;
                while (std::getline(ss, id, ',')) {
                    this->m_LabelIDs.push_back(static_cast<int>(OptionTable::ParseLong("--labels", id)));
                }
            },
            [this]() {
                std::string s;
                for (size_t i = 0; i < this->m_LabelIDs.size(); ++i) {
                    s += (i ? "," : "") + std::to_string(this->m_LabelIDs[i]);
                }
                return s;
            }).Deprecated("-labels").UsedBy({"transport-label-map", "transport-probability-maps", "ravens-map"});
    t.Int("--background-label", &this->m_BckgLabelID, "id of the background label (not transported if the labels\n"
          "are found automatically)").Deprecated("-bckglabel")
        .UsedBy({"transport-label-map", "transport-probability-maps", "ravens-map"});
    t.Flag("--reference-to-template", &this->m_RegToolFlags.reference2template,
           "transport from the reference to the template space").Deprecated("-r2t").UsedBy(transport);
    this->RegisterSmoothingOptions(t);
    t.Find("--sigma").UsedBy({"smooth"});

    // ------------------------------------------------------------------ output
    t.Section("output");
    t.String("--output-file", &this->m_FileNames.xsc, "output file").Deprecated("-xfile").Common()
        .UsedBy(with(transport, {"resample"}));
    this->RegisterOutputOptions(t);
    t.Choice("--format", "file format of the output", {
        {"nifti",  "NIfTI (*.nii.gz)",          [this]() { this->m_FileNames.extension = ".nii.gz"; }, {}},
        {"netcdf", "NetCDF (*.nc; parallel IO)", [this]() { this->m_FileNames.extension = ".nc"; }, {}},
    }).Default(this->m_FileNames.extension == ".nc" ? "netcdf" : "nifti").Common();
    t.Legacy("-usenc", [](const OptionTable::LegacyReader&) {
        return OptionTable::LegacyForm{{"--format", "netcdf"}, "", ""};
    });
    ReadWriteFlags* w = &this->m_ReadWriteFlags;
    struct SaveItem { const char* value; const char* help; std::function<void()> set; const char* old; };
    const std::vector<SaveItem> save = {
        {"deformation-gradient",         "deformation gradient F = grad(inv(y))",   [w]() { w->defgrad = true; }, "-defgrad"},
        {"jacobian",                     "det(grad(y)) (see --jacobian-of-inverse)", [w]() { w->detdefgrad = true; },
                                                                                                         "-detdefgrad"},
        {"displacement",                 "displacement field u",                    [w]() { w->deffield = true; }, "-deffield"},
        {"inverse-displacement",         "displacement field in the template image space\n(implies displacement)",
                                         [w]() { w->invdeffield = true; w->deffield = true; },           "-invdeffield"},
        {"displacement-divergence-norm", "div(u)*||u|| (implies displacement)",
                                         [w]() { w->divdeffield = true; w->deffield = true; },           "-divdeffield"},
        {"deformation-map",              "deformation map y",                       [w]() { w->defmap = true; }, "-defmap"},
        {"time-series",                  "time series of the fields (large)",       [w]() { w->timeseries = true; }, ""},
    };
    std::vector<OptionTable::ChoiceValue> savevalues;
    for (const SaveItem& item : save) savevalues.push_back({item.value, item.help, item.set, {}});
    t.ChoiceList("--save", "deformation fields to compute (deformation-fields)", savevalues,
                 [w]() {
                     w->defgrad = w->detdefgrad = w->deffield = w->invdeffield = w->divdeffield = w->defmap = false;
                     w->timeseries = false;
                 })
        .Common().UsedBy({"deformation-fields"});
    for (const SaveItem& item : save) {
        if (*item.old == '\0') continue;
        const std::string value = item.value;
        t.Legacy(item.old, [value](const OptionTable::LegacyReader&) {
            return OptionTable::LegacyForm{{"deformation-fields", "--save", value}, "", ""};
        });
    }
    t.Legacy("-invdetdefgrad", [](const OptionTable::LegacyReader&) {
        return OptionTable::LegacyForm{{"deformation-fields", "--save", "jacobian", "--jacobian-of-inverse"}, "", ""};
    });
    this->RegisterJacobianOptions(t);
    t.Find("--jacobian-of-inverse").UsedBy({"deformation-fields"});
    t.Find("--jacobian-from-displacement").UsedBy({"deformation-fields"});
    t.Legacy("-timeseries", [](const OptionTable::LegacyReader&) {
        return OptionTable::LegacyForm{{"--save", "time-series"}, "", ""};
    });

    // ------------------------------------------------------------------ resampling
    t.Section("resampling (resample)");
    const std::vector<std::string> resample = {"resample"};
    t.Real("--grid-scale", &this->m_ResamplingPara.gridscale, "factor for the number of grid points")
        .Default("").Deprecated("-scale").UsedBy(resample);
    t.Grid("--new-grid-size", "<int>x<int>x<int>", "number of grid points of the output", {1, 3},
           [this](const std::vector<long>& v) {
               for (int i = 0; i < 3; ++i) this->m_ResamplingPara.nx[i] = static_cast<IntType>(v.size() == 1 ? v[0] : v[i]);
           },
           [this]() {
               const IntType* nx = this->m_ResamplingPara.nx;
               if (nx[0] < 1) return std::string();
               return std::to_string(static_cast<long>(nx[0])) + "x" + std::to_string(static_cast<long>(nx[1])) + "x"
                    + std::to_string(static_cast<long>(nx[2]));
           }).Deprecated("-nxnew").UsedBy(resample);
    t.Real("--value-shift", &this->m_ResamplingPara.shift, "add this value (before rescaling or clipping)")
        .Deprecated("-shift").UsedBy(resample);
    t.Real("--value-scale", &this->m_ResamplingPara.scale, "multiply by this value (after shifting, before rescaling\n"
           "or clipping)").Deprecated("-valuescale").UsedBy(resample);
    t.Flag("--rescaling", &this->m_ResamplingPara.normalize, "rescale the intensities to [0,1]").Deprecated("-norm")
        .UsedBy(resample);
    t.Flag("--fit-to-input", &this->m_ResamplingPara.fit, "rescale the intensities to those of the input")
        .Deprecated("-fit").UsedBy(resample);
    t.Flag("--clip-negative", &this->m_ResamplingPara.clip, "set negative values to 0").Deprecated("-clip")
        .UsedBy(resample);

    // ------------------------------------------------------------------ numerics, parallelism, other
    t.Section("transport equations");
    this->RegisterGridOptions(t);
    this->RegisterPDESolverOptions(t, true);
    t.Section("parallelism");
    this->RegisterParallelOptions(t);
    t.Section("other");
    this->RegisterVerbosityOptions(t);
    t.NoEffect("-i", 1, "the input image is given with --input");
    t.NoEffect("-saveprob");
    t.NoEffect("-velocity");
}




/********************************************************************
 * @brief default constructor
 *******************************************************************/
RegToolsOpt::~RegToolsOpt() {
    this->ClearMemory();
}




/********************************************************************
 * @brief clean up
 *******************************************************************/
PetscErrorCode RegToolsOpt::ClearMemory() {
    PetscFunctionBegin;

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief initialize class variables
 *******************************************************************/
PetscErrorCode RegToolsOpt::Initialize() {
    PetscErrorCode ierr;
    PetscFunctionBegin;

    ierr = this->SuperClass::Initialize(); CHKERRQ(ierr);

    this->m_RegToolFlags.readvecfield = false;
    this->m_RegToolFlags.readscafield = false;
    this->m_RegToolFlags.computedeffields = false;
    this->m_RegToolFlags.tlabelmap = false;
    this->m_RegToolFlags.deformimage = false;
    this->m_RegToolFlags.computesynvel = false;
    this->m_RegToolFlags.resample = false;
    this->m_RegToolFlags.convert = false;
    this->m_RegToolFlags.computeerror = false;
    this->m_RegToolFlags.computeanalytics = false;
    this->m_RegToolFlags.computeresidual = false;
    this->m_RegToolFlags.reference2template = false;
    this->m_RegToolFlags.saveprob = false;
    this->m_RegToolFlags.computedice = false;
    this->m_RegToolFlags.tprobmaps = false;
    this->m_RegToolFlags.computeravensmap = false;
    this->m_RegToolFlags.applysmoothing = false;
    this->m_RegToolFlags.computesynprob = false;


    this->m_ResamplingPara.normalize = false;
    this->m_ResamplingPara.fit = false;
    this->m_ResamplingPara.clip = false;
    this->m_ResamplingPara.gridscale = -1.0;
    this->m_ResamplingPara.shift = 0.0;
    this->m_ResamplingPara.scale = 1.0;
    this->m_ResamplingPara.nx[0] = -1.0;
    this->m_ResamplingPara.nx[1] = -1.0;
    this->m_ResamplingPara.nx[2] = -1.0;


    this->m_BckgLabelID = 0;
//    this->m_NumLabels = -1;

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief display usage message for binary
 *******************************************************************/
PetscErrorCode RegToolsOpt::Usage(bool advanced) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;
    OptionTable table;
    this->RegisterOptions(table);
    ierr = this->ParseOptions(table, {advanced ? "--help-all" : "--help"}, "claire-tools"); CHKERRQ(ierr);
    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief display options
 *******************************************************************/
PetscErrorCode RegToolsOpt::DisplayOptions() {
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
 * @brief name of an output file derived from the file 'input': next to 'input' (in the current
 * folder if 'input' has no folder), or in the output folder (--output), which
 * ReadWriteReg::Write puts in front of the name
 *******************************************************************/
std::string RegToolsOpt::OutputFileName(const std::string& input, const std::string& name) const {
    if (!this->m_FileNames.xfolder.empty()) return name;
    const std::string::size_type sep = input.find_last_of("\\/");
    return sep == std::string::npos ? name : input.substr(0, sep + 1) + name;
}




/********************************************************************
 * @brief file name of velocity component i (flag 0: input, 1: output)
 *******************************************************************/
std::string RegToolsOpt::GetVecFieldFN(int i, int flag) {
    if (flag == 0) {
        if (i == 0) {
            return this->m_FileNames.iv1;
        } else if (i == 1) {
            return this->m_FileNames.iv2;
        } else if (i == 2) {
            return this->m_FileNames.iv3;
        } else return "";
    } else if (flag == 1) {
        if (i == 0) {
            return this->m_FileNames.xv1;
        } else if (i == 1) {
            return this->m_FileNames.xv2;
        } else if (i == 2) {
            return this->m_FileNames.xv3;
        } else return "";
    }
    return "";
}




/********************************************************************
 * @brief file name of a scalar field (flag 0: input, 1: output, 2: reference
 * image, 3: template image)
 *******************************************************************/
std::string RegToolsOpt::GetScaFieldFN(int flag) {
    if (flag == 0) {
        return this->m_FileNames.isc;
    } else if (flag == 1) {
        return this->m_FileNames.xsc;
    } else if (flag == 2) {
        return this->m_FileNames.mr[0];
    } else if (flag == 3) {
        return this->m_FileNames.mt[0];
    }
    return "";
}




/********************************************************************
 * @brief check the arguments set by user
 *******************************************************************/
PetscErrorCode RegToolsOpt::CheckArguments() {
    PetscErrorCode ierr;
    std::string path, filename, extension;
    PetscFunctionBegin;

    RegToolFlags& f = this->m_RegToolFlags;
    const ReadWriteFlags& w = this->m_ReadWriteFlags;
    f.readvecfield = !this->m_FileNames.iv1.empty() && !this->m_FileNames.iv2.empty() && !this->m_FileNames.iv3.empty();
    f.readscafield = !this->m_FileNames.isc.empty() || !this->m_FileNames.ivec.empty();
    const std::string velocity = "a velocity is needed (--velocity-x1, --velocity-x2, --velocity-x3)";

    if (f.computedeffields) {
        if (!(w.defgrad || w.detdefgrad || w.defmap || w.deffield)) {
            ierr = CommandLineError("deformation-fields needs --save <list> (e.g., --save jacobian)"); CHKERRQ(ierr);
        }
        if (!f.readvecfield) {ierr = CommandLineError("deformation-fields: " + velocity); CHKERRQ(ierr);}
        if (this->m_FileNames.xfolder.empty()) {
            ierr = CommandLineError("deformation-fields needs an output folder (--output)"); CHKERRQ(ierr);
        }
#ifdef REG_HAS_CUDA
        // computed on the CPU only (loops over the arrays on the host); in the GPU build they
        // stopped with a CUDA error or a segmentation fault
        if (w.defgrad) {
            ierr = CommandLineError("--save deformation-gradient is not available in the GPU build"); CHKERRQ(ierr);
        }
        if (this->m_RegFlags.detdefgradfromdeffield) {
            ierr = CommandLineError("--jacobian-from-displacement is not available in the GPU build"); CHKERRQ(ierr);
        }
#endif
        // the containers for the reference and template image are not deleted in the registration class
        this->m_ReadWriteFlags.readfiles = true;
    }

    if (f.resample) {
        const IntType* nx = this->m_ResamplingPara.nx;
        if (this->m_ResamplingPara.gridscale == -1.0 && (nx[0] == -1 || nx[1] == -1 || nx[2] == -1)) {
            ierr = CommandLineError("resample needs --grid-scale or --new-grid-size"); CHKERRQ(ierr);
        }
        auto output = [this](const std::string& input) -> std::string {
            std::string path, filename, extension;
            GetFileName(path, filename, extension, input);
            if (this->m_FileNames.extension != ".nii.gz") extension = this->m_FileNames.extension;
            return this->OutputFileName(input, "resampled_" + filename + extension);
        };
        if (!this->m_FileNames.isc.empty()) {
            if (this->m_FileNames.xsc.empty()) this->m_FileNames.xsc = output(this->m_FileNames.isc);
        } else if (f.readvecfield) {
            this->m_FileNames.xv1 = output(this->m_FileNames.iv1);
            this->m_FileNames.xv2 = output(this->m_FileNames.iv2);
            this->m_FileNames.xv3 = output(this->m_FileNames.iv3);
        } else {
            ierr = CommandLineError("resample needs an image (--input) or a velocity (--velocity-x1, ...)"); CHKERRQ(ierr);
        }
    }

    if (f.deformimage || f.tlabelmap || f.computeravensmap || f.tprobmaps) {
        if (!f.readvecfield) {ierr = CommandLineError(velocity); CHKERRQ(ierr);}
        if (!f.readscafield) {ierr = CommandLineError("an image to transport is needed (--input)"); CHKERRQ(ierr);}
        if (this->m_FileNames.xsc.empty() && !f.computedice) {
            ierr = CommandLineError("an output file is needed (--output-file)"); CHKERRQ(ierr);
        }
    }
    if (f.computedice && this->m_FileNames.iref.empty()) {
        ierr = CommandLineError("the Dice score needs the reference label map (--dice <file>)"); CHKERRQ(ierr);
    }

    if (f.computeerror || f.computeresidual) {
        if (this->m_FileNames.mt.empty() || this->m_FileNames.mr.empty()) {
            ierr = CommandLineError("reference and template images are needed (--reference, --template)"); CHKERRQ(ierr);
        }
    }
    if (f.computeresidual) {
        ierr = GetFileName(path, filename, extension, this->m_FileNames.mr[0]); CHKERRQ(ierr);
        if (this->m_FileNames.extension != ".nii.gz") {
            extension = this->m_FileNames.extension;
        }
        this->m_FileNames.xsc = this->OutputFileName(this->m_FileNames.mr[0], "residual" + extension);
    }

    if ((f.computeanalytics || f.convert || f.applysmoothing) && this->m_FileNames.isc.empty()) {
        ierr = CommandLineError("an input image is needed (--input)"); CHKERRQ(ierr);
    }
    if (f.convert) {
        ierr = GetFileName(path, filename, extension, this->m_FileNames.isc); CHKERRQ(ierr);
        this->m_FileNames.xsc = this->OutputFileName(this->m_FileNames.isc, filename + this->m_FileNames.extension);
        if (this->m_FileNames.xfolder + this->m_FileNames.xsc == this->m_FileNames.isc) {
            ierr = CommandLineError("convert would overwrite its input " + this->m_FileNames.isc
                                    + "; give another --format or an output folder (--output)"); CHKERRQ(ierr);
        }
    }

#ifndef REG_HAS_PNETCDF
    if (this->m_FileNames.extension == ".nc") {
        ierr = CommandLineError("--format netcdf needs a build with PnetCDF (WITH_PNETCDF=yes)"); CHKERRQ(ierr);
    }
#endif

    // the folders of the outputs must exist before the command runs (see OutputFolderError); the
    // output file is written in the output folder (ReadWriteReg::Write puts it in front)
    if (!this->m_FileNames.xfolder.empty()) {
        const std::string msg = OutputFolderError(this->m_FileNames.xfolder);
        if (!msg.empty()) {ierr = CommandLineError(msg + " (--output " + this->m_FileNames.xfolder + ")"); CHKERRQ(ierr);}
    }
    if (!this->m_FileNames.xsc.empty()) {
        const std::string msg = OutputFolderError(this->m_FileNames.xfolder + this->m_FileNames.xsc);
        if (!msg.empty()) {ierr = CommandLineError(msg + " (output file " + this->m_FileNames.xfolder + this->m_FileNames.xsc + ")"); CHKERRQ(ierr);}
    }

    PetscFunctionReturn(0);
}




}  // namespace reg




#endif  // _REGTOOLSOPT_CPP_
