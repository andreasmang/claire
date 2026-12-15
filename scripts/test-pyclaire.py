#!/usr/bin/env python3
"""Test of the pyclaire bindings (make BUILD_PYTHON=yes test-python; also part of make test):
registers Gaussian blobs with the low-level class claire and with register()/Registration, and
checks the outputs, the units, the axis order, the errors raised and the warning if the solver
does not converge. Runs on any number of MPI ranks (e.g., srun -n 2 --mpi=pmix python3 ...):
every rank passes the whole arrays.

usage: test-pyclaire.py <folder with pyclaire.py and _pyclaire.so>
"""
import gc
import sys
import warnings

import numpy as np

sys.path.insert(0, sys.argv[1])
import pyclaire  # noqa: E402

failures = 0
checks = 0
rank = 0


def say(text):
    if rank == 0:
        print(text, flush=True)


def check(ok, what):
    global failures, checks
    checks += 1
    failures += 0 if ok else 1
    if not ok or rank == 0:
        print(("PASS " if ok else "FAIL ") + ("" if rank == 0 else "(rank %d) " % rank) + what, flush=True)


def blob(shape, center):
    """a Gaussian on CLAIRE's grid [0, 2 pi)^3 (grid spacing 2 pi/n_i), in C order"""
    x = [2 * np.pi * np.arange(n) / n for n in shape]
    X = np.meshgrid(*x, indexing="ij")
    return np.exp(-sum((X[i] - center[i]) ** 2 for i in range(3)) / (2 * 0.6 ** 2))


def mismatch(a, b, ref):
    return np.linalg.norm(a - b) / np.linalg.norm(ref)


def dice(a, b):
    return 2 * np.sum(a & b) / (np.sum(a) + np.sum(b))


def raises(error, what, f, *args, text="", **kwargs):
    try:
        f(*args, **kwargs)
        check(False, "%s raises %s" % (what, error.__name__))
    except error as e:
        check(text in str(e), "%s raises %s: %s" % (what, error.__name__, e))


# ------------------------------------------------------------------ the low-level class claire
c = pyclaire.claire()
rank = c.getRank()
say("pyclaire test on %d rank(s)" % c.getNumberOfRanks())
raises(ValueError, "an invalid option", c.setParameters, ["--regularizaton", "h1-seminorm"],
       text="did you mean --regularization")
raises(ValueError, "setReferenceImage before setParameters", c.setReferenceImage, np.zeros(10),
       text="call setParameters")

n = 32
shape = (n, n, n)
c.setParameters(["--grid-size", "32", "--newton-rtol", "1e-2", "--beta", "1e-2"])
check(tuple(c.getGridSize()) == shape, "getGridSize: %s" % (tuple(c.getGridSize()),))
raises(ValueError, "runRegistration without images", c.runRegistration, text="set the reference and the template image")
# images in other units than [0, 1]: 20..120
mT = 100 * blob(shape, (np.pi, np.pi, np.pi)).ravel() + 20
mR = 100 * blob(shape, (np.pi + 0.4, np.pi, np.pi)).ravel() + 20
c.setReferenceImage(mR)
c.setTemplateImage(mT)
raises(ValueError, "an image of the wrong size", c.setReferenceImage, np.zeros(10), text="expected %d values" % n ** 3)
raises(ValueError, "a grid size other than the first", c.setParameters, ["--grid-size", "16"], text="cannot change")
converged = c.runRegistration()
check(converged is True, "runRegistration returns True (converged)")
v = np.zeros(3 * n ** 3)
c.getVelocityField(v)
c.runForwardSolver()
m1 = np.zeros(n ** 3)
c.getFinalState(m1)
before, after = mismatch(mR, mT, mR), mismatch(mR, m1, mR)
say("low-level: relative mismatch before %.6e, after %.6e; max |v| %.6e" % (before, after, np.abs(v).max()))
check(after < 0.5 * before, "the registration reduces the mismatch by at least half")
check(m1.min() > 15 and m1.max() > 90, "getFinalState in the units of the template (range %.3g..%.3g, template 20..120)"
      % (m1.min(), m1.max()))
v1, v2, v3 = np.split(v, 3)
check(np.abs(v1).max() > 3 * max(np.abs(v2).max(), np.abs(v3).max()), "the velocity points along x1")
del c
gc.collect()

# ------------------------------------------------------------------ register(), Registration
# a grid of three different sizes and a blob that moves along axis 0: velocity[0] dominates
shape = (32, 24, 16)
reference = blob(shape, (np.pi + 0.4, np.pi, np.pi)).astype(np.float32)
template = np.round(1000 * blob(shape, (np.pi, np.pi, np.pi))).astype(np.int16)
r = pyclaire.register(reference, template, beta=1e-2, newton_rtol=1e-2)
check(r.number_of_ranks >= 1 and r.rank == rank, "Registration.rank")
check(r.converged is True, "register: converged")
check(r.deformed_template.shape == shape and r.deformed_template.dtype == np.float64,
      "deformed_template: shape %s, %s" % (r.deformed_template.shape, r.deformed_template.dtype))
before = mismatch(1000 * reference, template, 1000 * reference)
after = mismatch(1000 * reference, r.deformed_template, 1000 * reference)
say("register (32x24x16): relative mismatch before %.6e, after %.6e" % (before, after))
check(after < 0.5 * before, "register reduces the mismatch by at least half")
velocity = r.velocity
check(velocity.shape == (3,) + shape, "velocity: shape %s" % (velocity.shape,))
check(np.abs(velocity[0]).max() > 3 * max(np.abs(velocity[1]).max(), np.abs(velocity[2]).max()),
      "the velocity points along axis 0")
# the template transported again: the deformed template
t = r.transport(template)
check(mismatch(t, r.deformed_template, r.deformed_template) < 1e-4,
      "transport(template) = deformed_template (relative difference %.2e)" % mismatch(t, r.deformed_template, r.deformed_template))
det = r.det_deformation_gradient()
check(det.shape == shape and det.min() > 0 and abs(det.mean() - 1) < 1e-2,
      "det(grad y): min %.4f, mean %.6f, max %.4f" % (det.min(), det.mean(), det.max()))
y = r.deformation_map()
grid = np.stack(np.meshgrid(*[2 * np.pi * np.arange(k) / k for k in shape], indexing="ij"))
u = (y - grid + np.pi) % (2 * np.pi) - np.pi    # the displacement (the domain is periodic)
check(y.shape == (3,) + shape and np.abs(u[0]).max() > 3 * max(np.abs(u[1]).max(), np.abs(u[2]).max()),
      "deformation map: y - x is largest along axis 0 (max |y - x| %.3e, %.3e, %.3e)"
      % tuple(np.abs(u[i]).max() for i in range(3)))
# a label map: labels 3 and 7 in the two halves (along axis 1) of the blob; expected: the same
# labels in the deformed template (the label maps are smoothed with --sigma, 1 voxel, before
# the transport: on this small grid, a Dice of about 0.9 without any transport)
def halves(image):
    return np.where(image > 100, np.where(np.arange(shape[1])[None, :, None] < shape[1] // 2, 3, 7), 0)
labels = halves(template).astype(np.uint8)
expected = halves(r.deformed_template)
moved = r.transport_labels(labels)
for label in (3, 7):
    d = dice(moved == label, expected == label)
    d0 = dice(labels == label, expected == label)
    check(d > 0.85 and d > d0 + 0.05, "transport_labels: label %d, Dice with the deformed template %.4f (not transported %.4f)"
          % (label, d, d0))
check(moved.dtype == np.uint8 and set(np.unique(moved).tolist()) == {0, 3, 7},
      "transport_labels: %s, labels %s" % (moved.dtype, sorted(set(np.unique(moved).tolist()))))
# a velocity set from outside (e.g., one of an earlier registration): the same transport
r2 = pyclaire.Registration(shape, beta=1e-2)
r2.velocity = velocity
check(np.array_equal(r2.transport(template), t), "Registration.velocity = v: the same transport")
# zero velocity: the deformation map is the regular grid
r2.velocity = np.zeros((3,) + shape)
check(np.abs(r2.deformation_map() - grid).max() < 1e-5, "zero velocity: the deformation map is the grid")
raises(ValueError, "an image of the wrong shape", r.transport, np.zeros((32, 24)), text="expected (32, 24, 16)")
raises(ValueError, "grid_size", pyclaire.Registration, shape, grid_size=32, text="shape of the arrays")
del r, r2
gc.collect()

# not converged (claire's exit code 3): a RuntimeWarning, converged False; as in test-cli.sh,
# steepest descent, which stops at the default iteration limit (a limit set with
# --newton-max-iter counts as converged). Also: a registration after the others were deleted
# (previously MPI ended with the last object)
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    r = pyclaire.register(reference, template, beta=1e-2, newton_rtol=1e-6, hessian="identity")
    warned = [x for x in w if issubclass(x.category, RuntimeWarning) and "did not converge" in str(x.message)]
check(r.converged is False and len(warned) == 1 and warned[0].filename == __file__,
      "not converged: converged %s, %d RuntimeWarning(s) at the caller" % (r.converged, len(warned)))

say("pyclaire test summary: %d checks, %d failed" % (checks, failures))
sys.exit(1 if failures else 0)
