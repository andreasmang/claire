#include "PythonInterface.hpp"
#include <algorithm>
#include <stdexcept>
#include <string>
#include "RegOpt.hpp"
#include "CLAIREUtils.hpp"
#include "CLAIREInterface.hpp"
#include "ReadWriteReg.hpp"

struct data_container {
  data_container() : mR(nullptr), mT(nullptr), v1(nullptr), v2(nullptr), v3(nullptr), v(nullptr),
                     aux(nullptr), aux2(nullptr), y(nullptr), referenceset(false), templateset(false) {}
  ~data_container() {
    if (y) delete y;
    if (v) delete v;
    if (mR) VecDestroy(&mR);
    if (mT) VecDestroy(&mT);
    if (v1) VecDestroy(&v1);
    if (v2) VecDestroy(&v2);
    if (v3) VecDestroy(&v3);
    if (aux) VecDestroy(&aux);
    if (aux2) VecDestroy(&aux2);
  }
  Vec mR;
  Vec mT;
  Vec v1;
  Vec v2;
  Vec v3;
  reg::VecField* v;
  Vec aux;
  Vec aux2;
  reg::VecField* y;
  bool referenceset;
  bool templateset;
  IntType nx[3];
};

namespace {

bool finalized = false;

// an error of CLAIRE or PETSc (PETSc has printed the message) as a Python RuntimeError
void Check(PetscErrorCode ierr, const char* what) {
  if (ierr != 0) {
    throw std::runtime_error(std::string(what) + " failed (error " + std::to_string(ierr)
                             + "; see the message above)");
  }
}

// PETSc (and MPI, unless it runs already, e.g., with mpi4py), once per Python process, as claire
// does: the GPU of each rank and the handler that stops with a message if the GPU memory is full
void Initialize() {
  PetscBool initialized = PETSC_FALSE;
  PetscInitialized(&initialized);
  if (initialized) return;
  if (finalized) {
    throw std::runtime_error("pyclaire was finalized (claire.finalize()); start a new Python process");
  }
  Check(PetscInitialize(0, reinterpret_cast<char***>(NULL), reinterpret_cast<char*>(NULL),
                        reinterpret_cast<char*>(NULL)), "PetscInitialize");
#ifdef REG_HAS_CUDA
#if (PETSC_VERSION_MAJOR >= 3) && (PETSC_VERSION_MINOR >= 14) && (PETSC_VERSION_MINOR < 17)
  PetscCUDAInitialize(PETSC_COMM_WORLD, PETSC_DECIDE);
#elif (PETSC_VERSION_MAJOR >= 3) && (PETSC_VERSION_MINOR >= 17)
  PetscDeviceInitialize(PETSC_DEVICE_CUDA);
#endif
#endif
  Check(reg::SetErrorHandler(), "SetErrorHandler");
}

// the part of the grid of this rank (istart, isize) in an array of the whole grid
struct Grid {
  explicit Grid(const reg::RegOpt* opt) {
    nl = opt->m_Domain.nl;
    ng = opt->m_Domain.ng;
    for (int i = 0; i < 3; ++i) {
      nx[i] = opt->m_Domain.nx[i];
      istart[i] = opt->m_Domain.istart[i];
      isize[i] = opt->m_Domain.isize[i];
    }
  }
  // index in the whole grid of the l-th value of this rank
  size_t Global(IntType i1, IntType i2, IntType i3) const {
    return (static_cast<size_t>(istart[0] + i1)*nx[1] + (istart[1] + i2))*nx[2] + (istart[2] + i3);
  }
  // nc components of the whole grid (true) or of the part of this rank (false); else ValueError
  bool Whole(const char* what, size_t size, int nc) const {
    if (size == static_cast<size_t>(nc*ng)) return true;
    if (size == static_cast<size_t>(nc*nl)) return false;
    throw std::invalid_argument(std::string(what) + ": expected " + std::to_string(nc*ng)
                                + " values (" + (nc > 1 ? std::to_string(nc) + " x " : "")
                                + std::to_string(nx[0]) + " x " + std::to_string(nx[1]) + " x "
                                + std::to_string(nx[2]) + ", the grid of --grid-size), or "
                                + std::to_string(nc*nl) + " (the part of the grid of this rank), got "
                                + std::to_string(size));
  }
  IntType nl, ng, nx[3], istart[3], isize[3];
};

// x (nl values of this rank) <- src (one component: ng values of the whole grid, or nl)
void CopyTo(Vec x, const double* src, bool whole, const Grid& g) {
  ScalarType* p = NULL;
  Check(VecGetArrayWrite(x, &p), "VecGetArrayWrite");
  if (whole) {
    IntType l = 0;
    for (IntType i1 = 0; i1 < g.isize[0]; ++i1)
      for (IntType i2 = 0; i2 < g.isize[1]; ++i2)
        for (IntType i3 = 0; i3 < g.isize[2]; ++i3)
          p[l++] = static_cast<ScalarType>(src[g.Global(i1, i2, i3)]);
  } else {
    for (IntType l = 0; l < g.nl; ++l) p[l] = static_cast<ScalarType>(src[l]);
  }
  Check(VecRestoreArrayWrite(x, &p), "VecRestoreArrayWrite");
}

// dst (one component: the whole grid, on every rank, or the nl values of this rank) <- x
void CopyFrom(double* dst, Vec x, bool whole, const Grid& g) {
  const ScalarType* p = NULL;
  Check(VecGetArrayRead(x, &p), "VecGetArrayRead");
  if (whole) {
    std::fill(dst, dst + g.ng, 0.0);
    IntType l = 0;
    for (IntType i1 = 0; i1 < g.isize[0]; ++i1)
      for (IntType i2 = 0; i2 < g.isize[1]; ++i2)
        for (IntType i3 = 0; i3 < g.isize[2]; ++i3)
          dst[g.Global(i1, i2, i3)] = static_cast<double>(p[l++]);
  } else {
    for (IntType l = 0; l < g.nl; ++l) dst[l] = static_cast<double>(p[l]);
  }
  Check(VecRestoreArrayRead(x, &p), "VecRestoreArrayRead");
  if (whole) {
    // the parts of the other ranks (zero here): a sum, in pieces of at most 2^30 values
    int nranks = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &nranks);
    if (nranks > 1) {
      const IntType chunk = IntType(1) << 30;
      for (IntType k = 0; k < g.ng; k += chunk) {
        const int n = static_cast<int>(std::min(chunk, g.ng - k));
        if (MPI_Allreduce(MPI_IN_PLACE, dst + k, n, MPI_DOUBLE, MPI_SUM, PETSC_COMM_WORLD) != MPI_SUCCESS) {
          throw std::runtime_error("MPI_Allreduce failed");
        }
      }
    }
  }
}

}  // namespace

claire::claire() {
  Initialize();
  regopt = new reg::RegOpt();
  readwrite = new reg::ReadWriteReg(regopt);
  registration = new reg::CLAIREInterface(regopt);
  Check(registration->SetReadWrite(readwrite), "SetReadWrite");
  fields = new data_container();
}

claire::~claire() {
  // after finalize() (at the exit of Python) the PETSc objects are gone: nothing to free
  PetscBool done = PETSC_FALSE;
  PetscFinalized(&done);
  if (done) return;
  // the registration first: it uses the options (previously deleted before it)
  delete registration;
  delete fields;
  delete readwrite;
  delete regopt;
}

void claire::finalize() {
  PetscBool initialized = PETSC_FALSE, done = PETSC_FALSE;
  PetscInitialized(&initialized);
  PetscFinalized(&done);
  if (initialized && !done) reg::Finalize();
  finalized = true;
}

void claire::setParameters(const std::vector<std::string>& args) {
  // invalid options raise a Python exception (ValueError; see pyclaire.i); --help and
  // --version print and return
  try {
    if (regopt->SetParameter(args) != 0) {
      throw std::runtime_error("setParameters: the options could not be applied (see the error above)");
    }
  } catch (const reg::OptionExit&) {
    return;
  } catch (const reg::OptionError& e) {
    throw std::invalid_argument(std::string(e.what())
                                + (e.Valid().empty() ? "" : " (valid values: " + e.Valid() + ")"));
  }
  if (!regopt->m_SetupDone) {
    Check(regopt->DoSetup(), "setParameters (setup of the grid)");
  }
  if (!fields->v) {
    for (int i = 0; i < 3; ++i) fields->nx[i] = regopt->m_Domain.nx[i];
    const IntType nl = regopt->m_Domain.nl, ng = regopt->m_Domain.ng;
    Check(reg::VecCreate(fields->v1, nl, ng), "VecCreate");
    Check(reg::VecCreate(fields->v2, nl, ng), "VecCreate");
    Check(reg::VecCreate(fields->v3, nl, ng), "VecCreate");
    fields->v = new reg::VecField(regopt, fields->v1, fields->v2, fields->v3);
    Check(fields->v->SetValue(0.), "SetValue");
    Check(reg::VecCreate(fields->mT, nl, ng), "VecCreate");
    Check(reg::VecCreate(fields->mR, nl, ng), "VecCreate");
    Check(registration->SetInitialGuess(fields->v, false), "SetInitialGuess");
  } else {
    // the grid of the arrays stays (the options are applied to the grid of the first call)
    bool changed = false;
    for (int i = 0; i < 3; ++i) {
      changed = changed || regopt->m_Domain.nx[i] != fields->nx[i];
      regopt->m_Domain.nx[i] = fields->nx[i];
    }
    if (changed) {
      throw std::invalid_argument("setParameters: the grid size cannot change; create a new claire object");
    }
  }
}

std::vector<int> claire::getGridSize() {
  return {static_cast<int>(regopt->m_Domain.nx[0]), static_cast<int>(regopt->m_Domain.nx[1]),
          static_cast<int>(regopt->m_Domain.nx[2])};
}
int claire::getRank() {
  int rank = 0;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  return rank;
}
int claire::getNumberOfRanks() {
  int n = 1;
  MPI_Comm_size(PETSC_COMM_WORLD, &n);
  return n;
}

static void CheckSetup(const data_container* fields, const char* what) {
  if (!fields->v) {
    throw std::invalid_argument(std::string(what) + ": call setParameters (with --grid-size) first");
  }
}

void claire::setReferenceImage(const double* data, size_t size) {
  CheckSetup(fields, "setReferenceImage");
  const Grid g(regopt);
  CopyTo(fields->mR, data, g.Whole("setReferenceImage", size, 1), g);
  Check(registration->SetReferenceImage(fields->mR), "setReferenceImage");
  fields->referenceset = true;
}
void claire::setTemplateImage(const double* data, size_t size) {
  CheckSetup(fields, "setTemplateImage");
  const Grid g(regopt);
  CopyTo(fields->mT, data, g.Whole("setTemplateImage", size, 1), g);
  Check(registration->SetTemplateImage(fields->mT), "setTemplateImage");
  fields->templateset = true;
}
void claire::setVelocityField(const double* data, size_t size) {
  CheckSetup(fields, "setVelocityField");
  const Grid g(regopt);
  const bool whole = g.Whole("setVelocityField", size, 3);
  const size_t n = static_cast<size_t>(whole ? g.ng : g.nl);
  CopyTo(fields->v1, data, whole, g);
  CopyTo(fields->v2, data + n, whole, g);
  CopyTo(fields->v3, data + 2*n, whole, g);
  Check(registration->SetInitialGuess(fields->v, false), "setVelocityField");
}

bool claire::runRegistration() {
  CheckSetup(fields, "runRegistration");
  if (!fields->referenceset || !fields->templateset) {
    throw std::invalid_argument("runRegistration: set the reference and the template image first");
  }
  Check(registration->Run(), "runRegistration");
  return regopt->m_SolverConverged;
}
void claire::runForwardSolver() {
  CheckSetup(fields, "runForwardSolver");
  if (!fields->templateset) {
    throw std::invalid_argument("runForwardSolver: set the template image first");
  }
  Check(registration->SolveForwardProblem(), "runForwardSolver");
}

void claire::getVelocityField(double* data, size_t size) {
  CheckSetup(fields, "getVelocityField");
  const Grid g(regopt);
  const bool whole = g.Whole("getVelocityField", size, 3);
  const size_t n = static_cast<size_t>(whole ? g.ng : g.nl);
  CopyFrom(data, fields->v1, whole, g);
  CopyFrom(data + n, fields->v2, whole, g);
  CopyFrom(data + 2*n, fields->v3, whole, g);
}
void claire::getFinalState(double* data, size_t size) {
  CheckSetup(fields, "getFinalState");
  const Grid g(regopt);
  const bool whole = g.Whole("getFinalState", size, 1);
  if (!fields->aux) Check(reg::VecCreate(fields->aux, g.nl, g.ng), "VecCreate");
  Check(registration->GetFinalState(fields->aux), "getFinalState");
  CopyFrom(data, fields->aux, whole, g);
  // in the units of the template image: the inverse of the normalization in the solver
  std::vector<ScalarType> shift, scale;
  registration->GetNormalizationT(shift, scale);
  if (shift.size() == 1 && scale.size() == 1) {
    const double a = scale[0], b = shift[0];
    for (size_t i = 0; i < size; ++i) data[i] = data[i]*a + b;
  }
}
void claire::getDetDeformationGradient(double* data, size_t size) {
  CheckSetup(fields, "getDetDeformationGradient");
  const Grid g(regopt);
  const bool whole = g.Whole("getDetDeformationGradient", size, 1);
  if (!fields->aux) Check(reg::VecCreate(fields->aux, g.nl, g.ng), "VecCreate");
  Check(registration->ComputeDetDefGrad(fields->aux), "getDetDeformationGradient");
  CopyFrom(data, fields->aux, whole, g);
}
void claire::getDeformationMap(double* data, size_t size) {
  CheckSetup(fields, "getDeformationMap");
  const Grid g(regopt);
  const bool whole = g.Whole("getDeformationMap", size, 3);
  const size_t n = static_cast<size_t>(whole ? g.ng : g.nl);
  if (!fields->y) fields->y = new reg::VecField(regopt);
  Check(registration->ComputeDeformationMap(fields->y), "getDeformationMap");
  CopyFrom(data, fields->y->m_X1, whole, g);
  CopyFrom(data + n, fields->y->m_X2, whole, g);
  CopyFrom(data + 2*n, fields->y->m_X3, whole, g);
}
void claire::transportImage(const double* data, size_t size, double* out, size_t outsize, bool smooth) {
  CheckSetup(fields, "transportImage");
  const Grid g(regopt);
  const bool whole = g.Whole("transportImage", size, 1);
  if (g.Whole("transportImage (output)", outsize, 1) != whole) {
    throw std::invalid_argument("transportImage: the input and the output must have the same size");
  }
  if (!fields->aux) Check(reg::VecCreate(fields->aux, g.nl, g.ng), "VecCreate");
  if (!fields->aux2) Check(reg::VecCreate(fields->aux2, g.nl, g.ng), "VecCreate");
  CopyTo(fields->aux2, data, whole, g);
  // the values as they are (no rescaling); smoothing only if asked for (SolveForwardProblem
  // smooths with --sigma if applysmoothing is set, which is the default for the registration)
  const bool smoothing = regopt->m_RegFlags.applysmoothing;
  regopt->m_RegFlags.applysmoothing = smooth;
  const PetscErrorCode ierr = registration->SolveForwardProblem(fields->aux, fields->aux2);
  regopt->m_RegFlags.applysmoothing = smoothing;
  Check(ierr, "transportImage");
  CopyFrom(out, fields->aux, whole, g);
}
