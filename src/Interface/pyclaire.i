%module pyclaire
%{
#define SWIG_FILE_WITH_INIT
#include "PythonInterface.hpp"
%}

%include "std_string.i"
%include "std_vector.i"
%include "exception.i"

// C++ exceptions become Python exceptions: invalid options and array sizes a ValueError, errors
// of the solver a RuntimeError (previously, errors of the solver were ignored)
%exception {
  try {
    $action
  } catch (const std::invalid_argument& e) {
    SWIG_exception(SWIG_ValueError, e.what());
  } catch (const std::exception& e) {
    SWIG_exception(SWIG_RuntimeError, e.what());
  }
}

namespace std {
  %template(StringStringMap) vector<string>;
  %template(IntVector) vector<int>;
}

%include "numpy.i"

%init %{
import_array();
%}

%numpy_typemaps(double, NPY_DOUBLE, size_t)

%apply (double* INPLACE_ARRAY_FLAT, size_t DIM_FLAT) {(const double *data, size_t size)};
%apply (double* INPLACE_ARRAY_FLAT, size_t DIM_FLAT) {(double *data, size_t size)};
%apply (double* INPLACE_ARRAY_FLAT, size_t DIM_FLAT) {(double *out, size_t outsize)};

%include "PythonInterface.hpp"

%pythoncode %{
import atexit as _atexit
import warnings as _warnings

import numpy as _np

# PETSc and MPI end when Python exits (previously when the last claire object was deleted:
# MPI cannot start again, so a second registration in the same Python process failed)
_atexit.register(claire.finalize)


def _option_list(options):
    """Keyword arguments as options of claire: beta=1e-2 -> --beta 1e-2, newton_rtol=1e-2 ->
    --newton-rtol 1e-2, save=["velocity", "jacobian"] -> --save velocity,jacobian,
    rescaling=False -> --no-rescaling, monitor_cfl=True -> --monitor-cfl."""
    args = []
    for key, value in options.items():
        name = key.replace("_", "-")
        if value is None:
            continue
        if value is True:
            args.append("--" + name)
        elif value is False:
            args.append("--no-" + name)
        elif isinstance(value, (list, tuple)):
            args += ["--" + name, ",".join(str(v) for v in value)]
        else:
            args += ["--" + name, str(value)]
    return args


class Registration:
    """CLAIRE for 3D NumPy arrays of one shape (n1, n2, n3).

    The keyword arguments are options of claire (see 'claire --help'): beta=1e-2 is --beta 1e-2,
    newton_rtol=1e-2 is --newton-rtol 1e-2, rescaling=False is --no-rescaling. The grid size is
    the shape of the arrays. The images are of any numeric type; the outputs are float64.
    Component i of the velocity and of the deformation map is along axis i of the arrays.

    With several MPI ranks (e.g., srun -n 4 --mpi=pmix python3 script.py; one GPU per rank),
    every rank passes the same arrays and gets the whole results.

        r = Registration(reference.shape, beta=1e-2)
        r.run(reference, template)    # or: r = register(reference, template, beta=1e-2)
        r.velocity, r.deformed_template, r.converged
        r.det_deformation_gradient(), r.deformation_map()
        r.transport(image), r.transport_labels(labels)

    A velocity can also be set (r.velocity = v, e.g., one of an earlier registration), to
    transport images with it. The GPU memory is freed when the object is deleted (del r).
    """

    def __init__(self, shape, **options):
        shape = tuple(int(n) for n in shape)
        if len(shape) != 3:
            raise ValueError("CLAIRE registers 3D images: the shape (n1, n2, n3) is needed, got %s" % (shape,))
        if "grid_size" in options:
            raise ValueError("grid_size is the shape of the arrays (%s); do not pass it" % (shape,))
        self.shape = shape
        self.size = shape[0] * shape[1] * shape[2]
        self._claire = claire()
        self._claire.setParameters(["--grid-size", "x".join(str(n) for n in shape)] + _option_list(options))
        self.converged = None
        self.deformed_template = None

    @property
    def rank(self):
        """the MPI rank of this process (e.g., to print or save only on rank 0)"""
        return self._claire.getRank()

    @property
    def number_of_ranks(self):
        return self._claire.getNumberOfRanks()

    def _array(self, x, what, components=1):
        a = _np.asarray(x)
        shape = self.shape if components == 1 else (components,) + self.shape
        if a.shape != shape:
            raise ValueError("%s: the shape is %s, expected %s" % (what, a.shape, shape))
        if _np.iscomplexobj(a) or not (_np.issubdtype(a.dtype, _np.number) or a.dtype == bool):
            raise ValueError("%s: the data type %s is not a real number type" % (what, a.dtype))
        # a copy in float64 and C order (the order of CLAIRE's grid)
        return _np.array(a, dtype=_np.float64, order="C").ravel()

    def _new(self, components=1):
        return _np.empty(components * self.size, dtype=_np.float64)

    def _shaped(self, x, components=1):
        return x.reshape(self.shape if components == 1 else (components,) + self.shape)

    def run(self, reference, template, _stacklevel=2):
        """Registers the template image to the reference image: computes the velocity and the
        deformed template image: the template image transported with the velocity, in its units,
        as transport(template) (claire's deformed-template-image is the transported template
        after the smoothing of the registration, --sigma). If the solver did not
        converge (claire's exit code 3), a RuntimeWarning, converged is False, and the results
        are those of the last iteration."""
        self._claire.setReferenceImage(self._array(reference, "reference image"))
        self._claire.setTemplateImage(self._array(template, "template image"))
        self.converged = bool(self._claire.runRegistration())
        if not self.converged:
            _warnings.warn("CLAIRE did not converge (claire's exit code 3): the results are those of the "
                           "last iteration", RuntimeWarning, stacklevel=_stacklevel)
        self._claire.runForwardSolver()
        m = self._new()
        self._claire.getFinalState(m)
        self.deformed_template = self._shaped(m)
        return self

    @property
    def velocity(self):
        """the velocity, shape (3, n1, n2, n3); component i along axis i"""
        v = self._new(3)
        self._claire.getVelocityField(v)
        return self._shaped(v, 3)

    @velocity.setter
    def velocity(self, v):
        self._claire.setVelocityField(self._array(v, "velocity", 3))
        self.converged = None
        self.deformed_template = None

    def det_deformation_gradient(self):
        """det(grad y), the local change of volume of the deformation"""
        d = self._new()
        self._claire.getDetDeformationGradient(d)
        return self._shaped(d)

    def deformation_map(self):
        """the deformation map y, shape (3, n1, n2, n3), in CLAIRE's coordinates [0, 2 pi) per axis
        (as deformation-map.nii.gz of claire); in voxels along axis i: y[i] * n_i / (2 pi)"""
        y = self._new(3)
        self._claire.getDeformationMap(y)
        return self._shaped(y, 3)

    def transport(self, image):
        """an image transported with the velocity, as the template image (claire-tools
        transport-image): the values in the units of the image"""
        out = self._new()
        self._claire.transportImage(self._array(image, "image"), out, False)
        return self._shaped(out)

    def transport_labels(self, labels):
        """a label map transported with the velocity (claire-tools transport-label-map): each label
        (other than 0, the background) is smoothed (--sigma) and transported; each point gets the
        label with the largest transported value, or 0 where the background is larger. The output
        has the data type of the input"""
        a = _np.asarray(labels)
        self._array(a, "label map")    # checks the shape and the data type
        best = _np.zeros(self.shape)
        total = _np.zeros(self.shape)
        out = _np.zeros(self.shape, dtype=a.dtype)
        p = self._new()
        for label in _np.unique(a):
            if label == 0:
                continue
            self._claire.transportImage(_np.ascontiguousarray(a == label, dtype=_np.float64).ravel(), p, True)
            q = self._shaped(p)
            total += q
            larger = q > best
            out[larger] = label
            best[larger] = q[larger]
        out[1.0 - total > best] = 0
        return out


def register(reference, template, **options):
    """Registers the template image to the reference image (3D NumPy arrays of the same shape) with
    CLAIRE and returns the Registration: velocity, deformed_template, converged, ...; the keyword
    arguments are options of claire, e.g., register(mR, mT, beta=1e-2, newton_rtol=1e-2)."""
    reference = _np.asarray(reference)
    r = Registration(reference.shape, **options)
    return r.run(reference, template, _stacklevel=3)
%}
