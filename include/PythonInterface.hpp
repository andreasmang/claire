#include <vector>
#include <string>

namespace reg {
  class RegOpt;
  class CLAIREInterface;
  class ReadWriteReg;
}

struct data_container;

// The low-level interface of pyclaire (SWIG; src/Interface/pyclaire.i, which also defines the
// Python functions register() and Registration on top of it).
//
// Arrays are flat float64 NumPy arrays in C order of the grid n1 x n2 x n3 (--grid-size
// n1xn2xn3; x1 varies slowest). They hold either the whole grid, on every MPI rank (e.g.,
// srun -n 4 python3 script.py), or the part of the grid of the calling rank. A velocity or a
// deformation map holds its three components one after the other. Errors raise Python
// exceptions: ValueError for invalid options or array sizes, RuntimeError for errors of the solver.
class claire {
public:
  claire();
  ~claire();

  // command line options of claire (e.g., ["--grid-size", "64x64x64", "--beta", "1e-2"])
  void setParameters(const std::vector<std::string>& args);
  // the grid size n1, n2, n3
  std::vector<int> getGridSize();
  // the MPI rank of the process and the number of ranks
  int getRank();
  int getNumberOfRanks();

  void setReferenceImage(const double* data, size_t size);
  void setTemplateImage(const double* data, size_t size);
  void setVelocityField(const double* data, size_t size);

  // solves the registration problem; returns true if the solver converged (claire's exit code 0;
  // false: exit code 3). The velocity is the solution afterwards
  bool runRegistration();
  // transports the template image with the velocity (getFinalState)
  void runForwardSolver();

  void getVelocityField(double* data, size_t size);
  // the transported template image (runForwardSolver), in the units of the template image
  // (previously in the units of the solver, the intensities rescaled to [0, 1])
  void getFinalState(double* data, size_t size);
  // det(grad y) and the deformation map y (in [0, 2pi)^3, as deformation-map.nii.gz)
  void getDetDeformationGradient(double* data, size_t size);
  void getDeformationMap(double* data, size_t size);
  // transports an image (out: the same size as data) with the velocity, without changing its
  // values; with smooth, the image is smoothed first (--sigma), as for label maps
  void transportImage(const double* data, size_t size, double* out, size_t outsize, bool smooth);

  // ends PETSc and MPI (at the exit of Python; pyclaire.py registers it with atexit). The
  // claire objects cannot be used afterwards
  static void finalize();

private:
  reg::RegOpt* regopt;
  reg::CLAIREInterface* registration;
  reg::ReadWriteReg* readwrite;
  data_container* fields;
};
