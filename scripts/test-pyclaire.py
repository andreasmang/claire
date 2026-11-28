#!/usr/bin/env python3
"""Smoke test of the pyclaire bindings (make BUILD_PYTHON=yes test-python): registers two shifted
Gaussian blobs on a 32^3 grid and checks the errors raised for invalid input.

usage: test-pyclaire.py <folder with pyclaire.py and _pyclaire.so>

The arrays passed to pyclaire hold the part of the grid on the calling rank, so the test runs on
one rank only.
"""
import os
import sys

import numpy as np

for var in ("OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "SLURM_STEP_NUM_TASKS"):
    if int(os.environ.get(var, "1") or "1") > 1:
        print("pyclaire test skipped: it runs on one rank (%s=%s)" % (var, os.environ[var]))
        sys.exit(0)

sys.path.insert(0, sys.argv[1])
import pyclaire  # noqa: E402

failures = 0


def check(ok, what):
    global failures
    print(("PASS " if ok else "FAIL ") + what)
    failures += 0 if ok else 1


n = 32
x = 2 * np.pi * np.arange(n) / n
X1, X2, X3 = np.meshgrid(x, x, x, indexing="ij")   # CLAIRE's layout: x1 slowest, x3 fastest


def blob(c1):
    return np.exp(-((X1 - c1) ** 2 + (X2 - np.pi) ** 2 + (X3 - np.pi) ** 2) / (2 * 0.6 ** 2)).ravel()


mT = blob(np.pi)
mR = blob(np.pi + 0.4)

c = pyclaire.claire()

try:
    c.setParameters(["--regularizaton", "h1-seminorm"])
    check(False, "an invalid option raises ValueError")
except ValueError as e:
    check("did you mean --regularization" in str(e), "an invalid option raises ValueError: %s" % e)

c.setParameters(["--grid-size", "32", "--newton-rtol", "1e-2", "--beta", "1e-2"])
c.setReferenceImage(mR)
c.setTemplateImage(mT)

try:
    c.setReferenceImage(np.zeros(10))
    check(False, "an image of the wrong size raises ValueError")
except ValueError as e:
    check(True, "an image of the wrong size raises ValueError: %s" % e)
c.setReferenceImage(mR)

c.runRegistration()
v = np.zeros(3 * n ** 3)
c.getVelocityField(v)
m1 = np.zeros(n ** 3)
c.runForwardSolver()
c.getFinalState(m1)

before = np.linalg.norm(mR - mT) / np.linalg.norm(mR)
after = np.linalg.norm(mR - m1) / np.linalg.norm(mR)
print("relative mismatch: before %.3e, after %.3e; max |v| %.3e" % (before, after, np.abs(v).max()))
check(np.abs(v).max() > 0, "the velocity is not zero")
check(after < 0.5 * before, "the registration reduces the mismatch by at least half")

# the blob moves along x1 only: v1 dominates
v1, v2, v3 = np.split(v, 3)
check(np.abs(v1).max() > 3 * max(np.abs(v2).max(), np.abs(v3).max()), "the velocity points along x1")

print("pyclaire test: %d failed" % failures)
sys.exit(1 if failures else 0)
