#!/usr/bin/env python3
"""Registers brain02 (template) to brain01 (reference) with pyclaire and saves the deformed template
image and det(grad y) as NIfTI files (needs nibabel: pip install nibabel).

Build CLAIRE with the Python bindings (make BUILD_PYTHON=yes) and start it from doc/examples, e.g.
    PYTHONPATH=../../lib python3 pyclaire01.py
    srun -n 1 --mpi=pmix python3 pyclaire01.py      (Slurm; -n 2 for two GPUs)
    apptainer exec --nv claire.sif python3 pyclaire01.py      (container image)
"""
import os
import sys

import nibabel as nib
import numpy as np

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib"))
import pyclaire  # noqa: E402

datdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
reference = nib.load(os.path.join(datdir, "brain01.nii.gz"))
template = nib.load(os.path.join(datdir, "brain02.nii.gz"))

# the keyword arguments are options of claire: beta=1e-2 is --beta 1e-2
r = pyclaire.register(reference.get_fdata(), template.get_fdata(), beta=1e-2)
# with several MPI ranks, every rank calls the functions of pyclaire (they use all GPUs) and gets
# the whole results
det = r.det_deformation_gradient()

if r.rank == 0:   # save the results once
    before = np.linalg.norm(reference.get_fdata() - template.get_fdata())
    after = np.linalg.norm(reference.get_fdata() - r.deformed_template)
    print("converged: %s; mismatch after/before %.4f; det(grad y) in [%.3f, %.3f]"
          % (r.converged, after / before, det.min(), det.max()))
    # the deformed template in the units of the template image; the header (voxel size,
    # orientation) of the reference image
    nib.save(nib.Nifti1Image(r.deformed_template.astype(np.float32), reference.affine), "deformed-template-image.nii.gz")
    nib.save(nib.Nifti1Image(det.astype(np.float32), reference.affine), "det-deformation-grad.nii.gz")
