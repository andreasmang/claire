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

#ifndef _READWRITEREG_CPP_
#define _READWRITEREG_CPP_



#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <new>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef REG_HAS_NIFTI
#include <zlib.h>  // the parallel compression of .nii.gz files (WriteNiftiFile)
#endif

#include "ReadWriteReg.hpp"




namespace reg {

#ifdef REG_HAS_NIFTI
/********************************************************************
 * @brief the NIfTI data types that CLAIRE reads and writes: integer
 * and real numbers, one per voxel (not complex or RGB data)
 *******************************************************************/
static bool IsSupportedNiftiType(int datatype) {
    switch (datatype) {
        case NIFTI_TYPE_UINT8: case NIFTI_TYPE_INT8: case NIFTI_TYPE_UINT16: case NIFTI_TYPE_INT16:
        case NIFTI_TYPE_UINT32: case NIFTI_TYPE_INT32: case NIFTI_TYPE_UINT64: case NIFTI_TYPE_INT64:
        case NIFTI_TYPE_FLOAT32: case NIFTI_TYPE_FLOAT64:
            return true;
        default:
            return false;
    }
}

/********************************************************************
 * @brief converts a value to the data type of an image. Integer types:
 * rounded and clamped to the range of the type. Previously a cast, which
 * truncates, and for values out of range (e.g., an overshoot of the
 * interpolation below 0 in a uint8 image) is undefined behavior: such
 * values wrapped around (-1 became 255)
 *******************************************************************/
template <typename T> static inline T ToImageType(ScalarType value) {
    if (!std::numeric_limits<T>::is_integer) return static_cast<T>(value);
    const double v = std::round(static_cast<double>(value));
    if (std::isnan(v)) return static_cast<T>(0);
    if (v <= static_cast<double>(std::numeric_limits<T>::lowest())) return std::numeric_limits<T>::lowest();
    if (v >= static_cast<double>(std::numeric_limits<T>::max())) return std::numeric_limits<T>::max();
    return static_cast<T>(v);
}

/********************************************************************
 * @brief reads the data of an image whose header was read
 * (nifti_image_read(..., false)); false if the file has less data than
 * the header announces (e.g., an incomplete .nii.gz). nifti_image_load
 * (nifticlib 2.0.0) misses this: nifti_read_buffer returns (size_t)-1 for
 * a short read, which passes its check (< ntot), so that the missing
 * voxels were read as zeros. The same steps as nifti_image_load_prep
 * (static in the library); a negative offset (ANALYZE): nifti_image_load
 *******************************************************************/
static bool LoadNiftiData(nifti_image* image) {
    if (image->data != NULL) return true;
    if (image->iname == NULL || image->iname_offset < 0 || image->nbyper <= 0 || image->nvox <= 0) {
        return nifti_image_load(image) == 0;
    }
    const size_t ntot = nifti_get_volsize(image);
    char* name = nifti_findimgname(image->iname, image->nifti_type);
    if (name == NULL) return false;
    znzFile fp = znzopen(name, "rb", nifti_is_gzfile(name));
    free(name);
    if (znz_isnull(fp)) return false;
    if (znzseek(fp, static_cast<long>(image->iname_offset), SEEK_SET) < 0) {znzclose(fp); return false;}
    image->data = calloc(1, ntot);  // freed by nifti_image_free
    if (image->data == NULL) {znzclose(fp); return false;}
    const size_t nread = nifti_read_buffer(fp, image->data, ntot, image);
    znzclose(fp);
    if (nread != ntot) {free(image->data); image->data = NULL; return false;}
    return true;
}

/********************************************************************
 * @brief writes an image; 0, or the error (errno) if the file was
 * not written. A single file (.nii, .nii.gz): nifticlib writes the
 * header and the extensions, then the data are appended; in a
 * compressed file (.nii.gz) in chunks of 4 MiB, each compressed by a
 * thread into a gzip member of its own, at level 1. A file of
 * concatenated gzip members is a valid gzip file (as pigz writes
 * them; zlib's gzread, gzip, nibabel and Python's gzip read it as one
 * stream). Previously nifticlib compressed on one thread at level 6
 * (4 to 7 s for a float image of 256x300x256; 37 s for the 13 outputs
 * of a registration of NIREP brains), and a failed write was only
 * reported on stderr. Floating-point data compress to 74 to 92% at
 * level 1 and level 6 alike. Other files (.hdr/.img): nifti_image_write
 *******************************************************************/
static int WriteNiftiFile(nifti_image* image) {
    if (image->nifti_type != NIFTI_FTYPE_NIFTI1_1 || image->data == NULL || image->fname == NULL) {
        nifti_image_write(image);  // reports its errors on stderr only
        return 0;
    }
    const bool gz = nifti_is_gzfile(image->fname);
    // the header and the extensions (2: without the data); NULL if the file cannot be opened or
    // the header not written (in a .nii.gz file, nifticlib adds zeros up to the data)
    errno = 0;
    znzFile fp = nifti_image_write_hdr_img2(image, 2, "wb", NULL, NULL);
    if (znz_isnull(fp)) return errno != 0 ? errno : EIO;
    znzclose(fp);

    errno = 0;
    std::FILE* f = std::fopen(image->fname, "ab");
    if (f == NULL) return errno != 0 ? errno : EIO;
    int err = 0;
    const size_t nbytes = static_cast<size_t>(image->nvox)*static_cast<size_t>(image->nbyper);
    const unsigned char* src = static_cast<const unsigned char*>(image->data);

    if (!gz) {
        // the data start at iname_offset (the end of the header and the extensions)
        long size = -1;
        if (std::fseek(f, 0, SEEK_END) == 0) size = std::ftell(f);
        if (size < 0 || size > static_cast<long>(image->iname_offset)) {
            err = errno != 0 ? errno : EIO;
        } else if (size < static_cast<long>(image->iname_offset)) {
            const std::vector<unsigned char> zeros(static_cast<size_t>(image->iname_offset - size), 0);
            if (std::fwrite(zeros.data(), 1, zeros.size(), f) != zeros.size()) err = errno != 0 ? errno : EIO;
        }
        if (err == 0 && std::fwrite(src, 1, nbytes, f) != nbytes) err = errno != 0 ? errno : EIO;
    } else {
        // the threads: the CPUs this task may use (its affinity mask; with Slurm: srun -c), at
        // most 16 (16 threads compress about 8 times as fast as one); not --threads, which sets
        // the OpenMP threads of the solver (1 by default)
        int nthreads = 1;
#ifdef _OPENMP
        nthreads = std::max(1, std::min(omp_get_num_procs(), 16));
#endif
        const size_t chunk = static_cast<size_t>(4) << 20;
        const long long nchunks = static_cast<long long>((nbytes + chunk - 1)/chunk);
        // chunks compressed at a time (4 per thread): the memory is about 4 MiB per chunk
        const long long batch = 4LL*nthreads;
        std::vector<std::vector<unsigned char> > out(static_cast<size_t>(std::min(batch, nchunks)));
        for (long long c0 = 0; c0 < nchunks && err == 0; c0 += batch) {
            const long long c1 = std::min(c0 + batch, nchunks);
            int nomem = 0, failed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) reduction(+:nomem, failed) num_threads(nthreads)
#endif
            for (long long c = c0; c < c1; ++c) {
                const size_t off = static_cast<size_t>(c)*chunk;
                const size_t len = std::min(chunk, nbytes - off);
                std::vector<unsigned char>& buf = out[static_cast<size_t>(c - c0)];
                z_stream zs;
                zs.zalloc = Z_NULL; zs.zfree = Z_NULL; zs.opaque = Z_NULL;
                // 15 + 16: a gzip header and trailer
                if (deflateInit2(&zs, 1, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY) != Z_OK) {++nomem; continue;}
                try {
                    buf.resize(deflateBound(&zs, static_cast<uLong>(len)));
                } catch (const std::bad_alloc&) {
                    deflateEnd(&zs); ++nomem; continue;
                }
                zs.next_in = const_cast<Bytef*>(src + off);
                zs.avail_in = static_cast<uInt>(len);
                zs.next_out = buf.data();
                zs.avail_out = static_cast<uInt>(buf.size());
                if (deflate(&zs, Z_FINISH) == Z_STREAM_END) {
                    buf.resize(zs.total_out);
                } else {
                    ++failed;
                }
                deflateEnd(&zs);
            }
            if (nomem > 0) {err = ENOMEM; break;}
            if (failed > 0) {err = EIO; break;}
            for (long long c = c0; c < c1 && err == 0; ++c) {
                const std::vector<unsigned char>& buf = out[static_cast<size_t>(c - c0)];
                if (std::fwrite(buf.data(), 1, buf.size(), f) != buf.size()) err = errno != 0 ? errno : EIO;
            }
        }
    }
    // a full disk can show up only here (the last buffer)
    errno = 0;
    if (std::fclose(f) != 0 && err == 0) err = errno != 0 ? errno : EIO;
    return err;
}

/********************************************************************
 * @brief what differs in the geometry of two images on the same grid
 * (empty if nothing): the voxel size, or the orientation or position
 * (sform, else qform; not compared if an image has neither)
 *******************************************************************/
static std::string GeometryDifference(const nifti_image* a, const nifti_image* b) {
    double h = 0.0;
    for (int i = 1; i <= 3; ++i) {
        const double pa = std::abs(a->pixdim[i]), pb = std::abs(b->pixdim[i]);
        if (std::abs(pa - pb) > 1E-3*std::max(pa, pb)) return "voxel sizes";
        h = std::max(h, std::max(pa, pb));
    }
    auto affine = [](const nifti_image* im, mat44& m) -> bool {
        if (im->sform_code > 0) {m = im->sto_xyz; return true;}
        if (im->qform_code > 0) {m = im->qto_xyz; return true;}
        return false;
    };
    mat44 ma, mb;
    if (h > 0.0 && affine(a, ma) && affine(b, mb)) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 4; ++j) {
                // the axes: 1e-3 of a voxel; the position: a tenth of a voxel
                const double tol = (j < 3 ? 1E-3 : 1E-1)*h;
                if (std::abs(static_cast<double>(ma.m[i][j]) - static_cast<double>(mb.m[i][j])) > tol) {
                    return "orientations or positions (sform/qform)";
                }
            }
        }
    }
    return "";
}
#endif

/********************************************************************
 * @brief default constructor
 *******************************************************************/
ReadWriteReg::ReadWriteReg() {
    this->Initialize();
}




/********************************************************************
 * @brief constructor
 *******************************************************************/
ReadWriteReg::ReadWriteReg(RegOpt* opt) {
    this->Initialize();
    this->m_Opt = opt;
}




/********************************************************************
 * @brief default destructor
 *******************************************************************/
ReadWriteReg::~ReadWriteReg() {
    this->ClearMemory();
}




/********************************************************************
 * @brief init class variables
 *******************************************************************/
PetscErrorCode ReadWriteReg::Initialize() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt = NULL;
    this->m_Data = NULL;

#ifdef REG_HAS_NIFTI
    this->m_ReferenceImage.data = NULL;
#endif
    this->m_ReferenceImage.datatype = DOUBLE;
    this->m_ReferenceImage.nx[0] = -1;
    this->m_ReferenceImage.nx[1] = -1;
    this->m_ReferenceImage.nx[2] = -1;
    this->m_ReferenceImage.read = false;
    this->m_ReferenceImage.write = false;
    this->m_ReferenceImage.shift.clear();
    this->m_ReferenceImage.scale.clear();

#ifdef REG_HAS_NIFTI
    this->m_TemplateImage.data = NULL;
#endif
    this->m_TemplateImage.datatype = DOUBLE;
    this->m_TemplateImage.nx[0] = -1;
    this->m_TemplateImage.nx[1] = -1;
    this->m_TemplateImage.nx[2] = -1;
    this->m_TemplateImage.read = false;
    this->m_TemplateImage.write = false;
    this->m_TemplateImage.shift.clear();
    this->m_TemplateImage.scale.clear();

#ifdef REG_HAS_NIFTI
    this->m_ImageData = NULL;
#endif

    this->m_NumProcs = 0;
    this->m_iSizeC = NULL;
    this->m_iStartC = NULL;

    this->m_nSend = NULL;
    this->m_nOffset = NULL;

    this->m_nx[0] = -1;
    this->m_nx[1] = -1;
    this->m_nx[2] = -1;

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief clear class variables
 *******************************************************************/
PetscErrorCode ReadWriteReg::ClearMemory() {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    if (this->m_Data != NULL) {
        delete [] this->m_Data;
        this->m_Data = NULL;
    }
    if (this->m_iSizeC != NULL) {
        delete [] this->m_iSizeC;
        this->m_iSizeC = NULL;
    }
    if (this->m_iStartC != NULL) {
        delete [] this->m_iStartC;
        this->m_iStartC = NULL;
    }
    if (this->m_nOffset != NULL) {
        delete [] this->m_nOffset;
        this->m_nOffset = NULL;
    }
    if (this->m_nSend != NULL) {
        delete [] this->m_nSend;
        this->m_nSend = NULL;
    }

#ifdef REG_HAS_NIFTI
    if (this->m_ReferenceImage.data != NULL) {
        nifti_image_free(this->m_ReferenceImage.data);
        this->m_ReferenceImage.data = NULL;
    }
    if (this->m_TemplateImage.data != NULL) {
        nifti_image_free(this->m_TemplateImage.data);
        this->m_TemplateImage.data = NULL;
    }

    if (this->m_ImageData != NULL) {
        nifti_image_free(this->m_ImageData);
        this->m_ImageData = NULL;
    }
#endif

    PetscFunctionReturn(ierr);
}


/********************************************************************
 * @brief collect data distribution sizes and collect them on master
 *******************************************************************/
PetscErrorCode ReadWriteReg::CollectSizes() {
    PetscErrorCode ierr = 0;
    int nprocs, rank, rval;
    IntType isize[3], istart[3], offset, nsend;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &nprocs);

    this->m_NumProcs = nprocs;

    isize[0] = this->m_Opt->m_Domain.isize[0];
    isize[1] = this->m_Opt->m_Domain.isize[1];
    isize[2] = this->m_Opt->m_Domain.isize[2];

    istart[0] = this->m_Opt->m_Domain.istart[0];
    istart[1] = this->m_Opt->m_Domain.istart[1];
    istart[2] = this->m_Opt->m_Domain.istart[2];

    // read data only on master rank
    if (rank == 0) {
        // get all the sizes to read and assign data correctly
        if (this->m_iSizeC == NULL) {
            try {this->m_iSizeC = new IntType[3*nprocs];}
            catch (std::bad_alloc&) {
                ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
            }
        }
        if (this->m_iStartC == NULL) {
            try {this->m_iStartC = new IntType[3*nprocs];}
            catch (std::bad_alloc&) {
                ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
            }
        }
    }

    if (this->m_nSend == NULL) {
        try {this->m_nSend = new int[3*nprocs];}
        catch (std::bad_alloc&) {
             ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }
    if (this->m_nOffset == NULL) {
        try {this->m_nOffset = new int[3*nprocs];}
        catch (std::bad_alloc&) {
             ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }

    // gather isize and istart on master rank
    rval = MPI_Gather(isize, 3, MPIU_INT, this->m_iSizeC, 3, MPIU_INT, 0, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);

    rval = MPI_Gather(istart, 3, MPIU_INT, this->m_iStartC, 3, MPIU_INT, 0, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);

    // compute offset and number of entries to send
    if (rank == 0) {
        offset = 0;
        for (int p = 0; p < nprocs; ++p) {
            nsend = 1;
            for (int i = 0; i < 3; ++i) {
               nsend *= this->m_iSizeC[p*3+i];
            }
            this->m_nSend[p] = static_cast<int>(nsend);
            this->m_nOffset[p] = offset;
            offset += nsend;
        }
    }  // on master rank

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief x -> x*scale[k] + shift[k] for each component k (the units of the
 * input image), or with normalize the map of Normalize, (x - shift[k])/scale[k]
 *******************************************************************/
static PetscErrorCode MapIntensities(Vec x, const std::vector<ScalarType>& shift,
                                     const std::vector<ScalarType>& scale, bool normalize) {
    PetscErrorCode ierr = 0;
    ScalarType* p_x = NULL;
    IntType nl;
    PetscFunctionBegin;

    const IntType nc = static_cast<IntType>(shift.size());
    ierr = VecGetLocalSize(x, &nl); CHKERRQ(ierr);
    nl /= nc;
    ierr = VecGetArray(x, &p_x); CHKERRQ(ierr);
    for (IntType k = 0; k < nc; ++k) {
        for (IntType i = k*nl; i < (k+1)*nl; ++i) {
            p_x[i] = normalize ? (p_x[i] - shift[k])/scale[k] : p_x[i]*scale[k] + shift[k];
        }
    }
    ierr = VecRestoreArray(x, &p_x); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read reference image from filename
 *******************************************************************/
PetscErrorCode ReadWriteReg::ReadR(Vec* x, std::vector< std::string > filenames) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

#ifdef REG_HAS_NIFTI
    if (this->m_ReferenceImage.data != NULL) {
        nifti_image_free(this->m_ReferenceImage.data);
        this->m_ReferenceImage.data = NULL;
    }
#endif
    this->m_ReferenceImage.read = true;

    ierr = this->Read(x, filenames); CHKERRQ(ierr);

    this->m_ReferenceImage.read = false;

    // not normalized (yet): see SetNormalizationR
    this->m_ReferenceImage.shift.clear();
    this->m_ReferenceImage.scale.clear();

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read template image from filename
 *******************************************************************/
PetscErrorCode ReadWriteReg::ReadT(Vec* x, std::vector< std::string > filenames) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

#ifdef REG_HAS_NIFTI
    if (this->m_TemplateImage.data != NULL) {
        nifti_image_free(this->m_TemplateImage.data);
        this->m_TemplateImage.data = NULL;
    }
#endif
    this->m_TemplateImage.read = true;

    ierr = this->Read(x, filenames); CHKERRQ(ierr);

    this->m_TemplateImage.read = false;

    // not normalized (yet): see SetNormalizationT
    this->m_TemplateImage.shift.clear();
    this->m_TemplateImage.scale.clear();
    
    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read data from file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Read(Vec* x, std::vector< std::string > filenames) {
    PetscErrorCode ierr = 0;
    std::string file, filename;
    IntType nc, nl, ng;
    std::stringstream ss;
    Vec xk = NULL;
    ScalarType *p_x = NULL, *p_xk = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    //ierr = Assert(!filename.empty(), "filename not set"); CHKERRQ(ierr);

    nc = this->m_Opt->m_Domain.nc;
    ierr = Assert(filenames.size() == static_cast<unsigned int>(nc), "size mismatch"); CHKERRQ(ierr);

    for (IntType k = 0; k < nc; ++k) {
        filename = filenames[k];

        // get file name without path
        ierr = GetFileName(file, filename); CHKERRQ(ierr);

        // check if file exists
        ss << "file " << file << " does not exist";
        ierr = Assert(FileExists(filename), ss.str()); CHKERRQ(ierr);
        ss.clear(); ss.str(std::string());

        // display what we are doing
        if (this->m_Opt->m_Verbosity > 2) {
            ss << "reading " << file;
            ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
            ss.clear(); ss.str(std::string());
        }
        
        // read component
        this->m_FileName = filename;
        ierr = this->Read(&xk); CHKERRQ(ierr);

        // display how we are doing
        if (this->m_Opt->m_Verbosity > 2) {
            ierr = ShowValues(xk); CHKERRQ(ierr);
        }

        ierr = Assert(this->m_Opt->m_SetupDone, "error in setup"); CHKERRQ(ierr);
        nl = this->m_Opt->m_Domain.nl;
        ng = this->m_Opt->m_Domain.ng;

        if (*x == NULL) {
            // a vector of the solver's type (VECCUDA in the GPU build): the solver reads it on
            // the GPU, which fails silently for a host vector on more than one rank
            ierr = VecCreate(*x, nc*nl, nc*ng); CHKERRQ(ierr);
        }

        ierr = VecGetArray(*x, &p_x); CHKERRQ(ierr);
        // extract individual components
        ierr = VecGetArray(xk, &p_xk); CHKERRQ(ierr);
        try {std::copy(p_xk, p_xk+nl, p_x+k*nl);}
        catch (std::exception& err) {
            ierr = ThrowError(err); CHKERRQ(ierr);
        }
        ierr = VecRestoreArray(xk, &p_xk); CHKERRQ(ierr);
        ierr = VecRestoreArray(*x, &p_x); CHKERRQ(ierr);

        // delete temporary variable
        if (xk != NULL) {
            ierr = VecDestroy(&xk); CHKERRQ(ierr); xk = NULL;
        }
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read data from file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Read(Vec* x, std::string filename) {
    PetscErrorCode ierr = 0;
    std::string file, msg;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(!filename.empty(), "filename not set"); CHKERRQ(ierr);

    // get file name without path
    ierr = GetFileName(file, filename); CHKERRQ(ierr);

    // check if file exists
    msg = "file " + file + " does not exist";
    ierr = Assert(FileExists(filename), msg); CHKERRQ(ierr);

    // display what we are doing
    if (this->m_Opt->m_Verbosity > 2) {
        msg = "reading " + file;
        ierr = DbgMsg(msg); CHKERRQ(ierr);
    }
    this->m_FileName = filename;
    ierr = this->Read(x); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read data from file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Read(Vec* x) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);
    
    ZeitGeist_define(IO_READ);
    ZeitGeist_tick(IO_READ);

    ierr = Assert(!this->m_FileName.empty(), "filename not set"); CHKERRQ(ierr);

    if (this->m_FileName.find(".nii") != std::string::npos) {
#ifdef REG_HAS_NIFTI
        ierr = this->ReadNII(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install nifit library/enable nifti support"); CHKERRQ(ierr);
#endif
    } else if (this->m_FileName.find(".nii.gz") != std::string::npos) {
#ifdef REG_HAS_NIFTI
        ierr = this->ReadNII(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install nifit library/enable nifti support"); CHKERRQ(ierr);
#endif
    } else if (this->m_FileName.find(".hdr") != std::string::npos) {
#ifdef REG_HAS_NIFTI
        ierr = this->ReadNII(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install nifit library/enable nifti support"); CHKERRQ(ierr);
#endif
    } else if (this->m_FileName.find(".bin") != std::string::npos) {
        ierr = this->ReadBIN(x); CHKERRQ(ierr);
    } else if (this->m_FileName.find(".nc") != std::string::npos) {
#ifdef REG_HAS_PNETCDF
        ierr = this->ReadNC(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install pnetcdf library/enable pnetcdf support"); CHKERRQ(ierr);
#endif
    } else {
        ierr = ThrowError("could not read: data type not supported"); CHKERRQ(ierr);
    }
    
    ZeitGeist_tock(IO_READ);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read data from file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Read(VecField* v, std::string fnx1,
                                               std::string fnx2,
                                               std::string fnx3) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(v != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(!fnx1.empty(), "filename not set"); CHKERRQ(ierr);
    ierr = Assert(!fnx2.empty(), "filename not set"); CHKERRQ(ierr);
    ierr = Assert(!fnx3.empty(), "filename not set"); CHKERRQ(ierr);

    ierr = this->Read(&v->m_X1, fnx1); CHKERRQ(ierr);
    ierr = this->Read(&v->m_X2, fnx2); CHKERRQ(ierr);
    ierr = this->Read(&v->m_X3, fnx3); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write template image to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::WriteR(Vec x, std::string filename, bool multicomponent) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // in the units of the input: the inverse of its normalization in the solver (Normalize), for
    // the image or all its components; a single component of a multi-component image (the
    // background of probability maps) is written as it is. Previously Rescale(x, min, max), which
    // mapped the range of x to [0, max]: the minimum of the input was lost (an image in [100, 321]
    // was written in [0, 321]; one in [-100, 121] in [0, 121]), and x was stretched to that range
    const std::vector<ScalarType>& shift = this->m_ReferenceImage.shift;
    const std::vector<ScalarType>& scale = this->m_ReferenceImage.scale;
    const size_t ncx = multicomponent ? static_cast<size_t>(this->m_Opt->m_Domain.nc) : 1;
    const bool rescale = this->m_Opt->m_RegFlags.applyrescaling && shift.size() == ncx;
    if (rescale) {
        if (this->m_Opt->m_Verbosity > 1) {
            ierr = DbgMsg("writing in the units of the input image (inverse of the normalization)"); CHKERRQ(ierr);
        }
        ierr = MapIntensities(x, shift, scale, false); CHKERRQ(ierr);
    }

    this->m_ReferenceImage.write = true;
    ierr = this->Write(x, filename, multicomponent); CHKERRQ(ierr);
    this->m_ReferenceImage.write = false;

    // x as before (normalized)
    if (rescale) {
        ierr = MapIntensities(x, shift, scale, true); CHKERRQ(ierr);
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write template image to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::WriteT(Vec x, std::string filename, bool multicomponent) {
    PetscErrorCode ierr = 0;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // in the units of the input: the inverse of its normalization in the solver (Normalize), for
    // the image or all its components; a single component of a multi-component image (the
    // background of probability maps) is written as it is. Previously Rescale(x, min, max), which
    // mapped the range of x to [0, max]: the minimum of the input was lost (an image in [100, 321]
    // was written in [0, 321]; one in [-100, 121] in [0, 121]), and x was stretched to that range
    const std::vector<ScalarType>& shift = this->m_TemplateImage.shift;
    const std::vector<ScalarType>& scale = this->m_TemplateImage.scale;
    const size_t ncx = multicomponent ? static_cast<size_t>(this->m_Opt->m_Domain.nc) : 1;
    const bool rescale = this->m_Opt->m_RegFlags.applyrescaling && shift.size() == ncx;
    if (rescale) {
        if (this->m_Opt->m_Verbosity > 1) {
            ierr = DbgMsg("writing in the units of the input image (inverse of the normalization)"); CHKERRQ(ierr);
        }
        ierr = MapIntensities(x, shift, scale, false); CHKERRQ(ierr);
    }

    this->m_TemplateImage.write = true;
    ierr = this->Write(x, filename, multicomponent); CHKERRQ(ierr);
    this->m_TemplateImage.write = false;

    // x as before (normalized)
    if (rescale) {
        ierr = MapIntensities(x, shift, scale, true); CHKERRQ(ierr);
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief the normalization of the reference (template) image in the
 * solver (Normalize: x -> (x - shift[k])/scale[k] for each component k);
 * WriteR (WriteT) write x*scale[k] + shift[k]. Set by CLAIREInterface,
 * which normalizes the images (unless --no-rescaling)
 *******************************************************************/
PetscErrorCode ReadWriteReg::SetNormalizationR(const std::vector<ScalarType>& shift,
                                               const std::vector<ScalarType>& scale) {
    PetscFunctionBegin;
    this->m_ReferenceImage.shift = shift;
    this->m_ReferenceImage.scale = scale;
    PetscFunctionReturn(0);
}
PetscErrorCode ReadWriteReg::SetNormalizationT(const std::vector<ScalarType>& shift,
                                               const std::vector<ScalarType>& scale) {
    PetscFunctionBegin;
    this->m_TemplateImage.shift = shift;
    this->m_TemplateImage.scale = scale;
    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief write data to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Write(Vec x, std::string filename, bool multicomponent) {
    PetscErrorCode ierr = 0;
    IntType nc, nl, ng;
    Vec xk = NULL;
    std::string msg, path, file, ext;
    std::stringstream ss;
    ScalarType *p_xk = NULL, *p_x = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(!filename.empty(), "filename not set"); CHKERRQ(ierr);
    ierr = Assert(x != NULL, "null pointer"); CHKERRQ(ierr);

    // get file name without path
    ierr = GetFileName(file, filename); CHKERRQ(ierr);

    // display what we are doing
    if (this->m_Opt->m_Verbosity > 2) {
        msg = "writing " + file;
        ierr = DbgMsg(msg); CHKERRQ(ierr);
        ierr = ShowValues(x); CHKERRQ(ierr);
    }

    if (multicomponent == false) {
        this->m_FileName = this->m_Opt->m_FileNames.xfolder + filename;
        ierr = this->Write(x); CHKERRQ(ierr);
    } else {
        ierr = GetFileName(path, file, ext, filename); CHKERRQ(ierr);
        if (path.empty()) {
            filename = file;
        } else {
            filename = path + "/" + file;
        }

        nc = this->m_Opt->m_Domain.nc;
        nl = this->m_Opt->m_Domain.nl;
        ng = this->m_Opt->m_Domain.ng;

        // allocate data
        //ierr = VecCreate(xk, nl, ng); CHKERRQ(ierr);
        ierr = VecCreate(PETSC_COMM_WORLD, &xk); CHKERRQ(ierr);
        ierr = VecSetSizes(xk, nl, ng); CHKERRQ(ierr);
        ierr = VecSetType(xk, VECSTANDARD); CHKERRQ(ierr);

        ierr = VecGetArray(x, &p_x); CHKERRQ(ierr);
        for (IntType k = 0; k < nc; ++k) {
            if (this->m_Opt->m_Verbosity > 2) {
                //msg = "writing component " + std::to_string(static_cast<int>(k));
                msg = "writing component " + std::to_string(static_cast<long long>(k));
                ierr = DbgMsg(msg); CHKERRQ(ierr);
            }

            // extract individual components
            ierr = VecGetArray(xk, &p_xk); CHKERRQ(ierr);
            try {std::copy(p_x+k*nl, p_x+(k+1)*nl, p_xk);}
            catch(std::exception&) {
                ierr = ThrowError("copy failed"); CHKERRQ(ierr);
            }
            ierr = VecRestoreArray(xk, &p_xk); CHKERRQ(ierr);

            // construct file name and write out component
            ss  << filename << "-" << std::setw(3) << std::setfill('0') << k << ext;
            this->m_FileName = this->m_Opt->m_FileNames.xfolder + ss.str();

            ierr = this->Write(xk); CHKERRQ(ierr);

            ss.str(std::string()); ss.clear();
        }
        ierr = VecRestoreArray(x, &p_x); CHKERRQ(ierr);
    }

    if (xk != NULL) {
        ierr = VecDestroy(&xk); CHKERRQ(ierr); xk = NULL;
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write data to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Write(Vec x) {
    PetscErrorCode ierr;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);
    
    ZeitGeist_define(IO_WRITE);
    ZeitGeist_tick(IO_WRITE);

    ierr = Assert(x != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(!this->m_FileName.empty(), "filename not set"); CHKERRQ(ierr);

    // fail if the file cannot be opened, with the reason (e.g., "No such file or directory" if
    // the folder does not exist, "Is a directory")
    {
        int rank = 0, status = 0;
        MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
        if (rank == 0) {
            errno = 0;
            std::ofstream file(this->m_FileName.c_str(), std::ios::out | std::ios::app | std::ios::binary);
            if (!file.is_open()) status = errno != 0 ? errno : EIO;
        }
        MPI_Bcast(&status, 1, MPI_INT, 0, PETSC_COMM_WORLD);
        if (status != 0) {
            ierr = ThrowCollectiveError("cannot write " + this->m_FileName + ": " + std::strerror(status)); CHKERRQ(ierr);
        }
    }

    if (this->m_FileName.find(".nii") != std::string::npos) {
#ifdef REG_HAS_NIFTI
        ierr = this->WriteNII(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install nifit library/enable nifti support"); CHKERRQ(ierr);
#endif
    } else if (this->m_FileName.find(".nii.gz") != std::string::npos) {
#ifdef REG_HAS_NIFTI
        ierr = this->WriteNII(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install nifit library/enable nifti support"); CHKERRQ(ierr);
#endif
    } else if (this->m_FileName.find(".hdr") != std::string::npos) {
#ifdef REG_HAS_NIFTI
        ierr = this->WriteNII(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install nifit library/enable nifti support"); CHKERRQ(ierr);
#endif
    } else if (this->m_FileName.find(".bin") != std::string::npos) {
        ierr = this->WriteBIN(x); CHKERRQ(ierr);
    } else if (this->m_FileName.find(".nc") != std::string::npos) {
#ifdef REG_HAS_PNETCDF
        ierr = this->WriteNC(x); CHKERRQ(ierr);
#else
        ierr = ThrowError("install pnetcdf library/enable pnetcdf support"); CHKERRQ(ierr);
#endif
    } else {
        ierr = ThrowError("could not write: data type not supported"); CHKERRQ(ierr);
    }
    
    ZeitGeist_tock(IO_WRITE);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}




/********************************************************************
 * @brief write data to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::Write(VecField* v, std::string filename) {
    PetscErrorCode ierr = 0;
    std::string fnx1, fnx2, fnx3, path, file, ext;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    ierr = Assert(v != NULL, "null pointer"); CHKERRQ(ierr);
    ierr = Assert(!filename.empty(), "filename not set"); CHKERRQ(ierr);

    ierr = GetFileName(path, file, ext, filename); CHKERRQ(ierr);
    if (path.empty()) {
        fnx1 = file + "-x1" + ext;
        fnx2 = file + "-x2" + ext;
        fnx3 = file + "-x3" + ext;
    } else {
        fnx1 = path + "/" + file + "-x1" + ext;
        fnx2 = path + "/" + file + "-x2" + ext;
        fnx3 = path + "/" + file + "-x3" + ext;
    }

    ierr = this->Write(v->m_X1, fnx1); CHKERRQ(ierr);
    ierr = this->Write(v->m_X2, fnx2); CHKERRQ(ierr);
    ierr = this->Write(v->m_X3, fnx3); CHKERRQ(ierr);

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read nifty image
 *******************************************************************/
#ifdef REG_HAS_NIFTI
PetscErrorCode ReadWriteReg::ReadNII(Vec* x) {
    PetscErrorCode ierr = 0;
    std::string file;
    std::stringstream ss;
    int rank, rval;
    IntType ng, nl, nglobal, nx[3];
    ScalarType *p_x = NULL;
    nifti_image *image = NULL;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    // get file name without path
    ierr = GetFileName(file, this->m_FileName); CHKERRQ(ierr);

    // read header file
    image = nifti_image_read(this->m_FileName.c_str(), false);
    if (image == NULL) {
        ierr = CommandLineError("could not read the image " + this->m_FileName + " (not a NIfTI file?)"); CHKERRQ(ierr);
    }

    // checks of the header (read on every rank), so that every rank stops with exit code 2;
    // previously, an unsupported data type stopped only rank 0 (a PETSc error), a file with
    // several volumes was read as its first volume (the outputs had the same number of volumes,
    // all but the first uninitialized), and a 2D image stopped with a message about the grid
    if (!IsSupportedNiftiType(image->datatype)) {
        ierr = CommandLineError("the image " + this->m_FileName + " has the data type "
                                + nifti_datatype_string(image->datatype) + ", which CLAIRE does not read "
                                "(integer or real numbers, one per voxel)"); CHKERRQ(ierr);
    }
    {
        const long long n3 = static_cast<long long>(image->nx)*image->ny*image->nz;
        const long long nvolumes = n3 > 0 ? static_cast<long long>(image->nvox)/n3 : 0;
        ss << image->nx << "x" << image->ny << "x" << image->nz;
        if (image->nx < 2 || image->ny < 2 || image->nz < 2) {
            ierr = CommandLineError("the image " + this->m_FileName + " is not 3D (" + ss.str()
                                    + "); CLAIRE registers 3D images"); CHKERRQ(ierr);
        }
        if (nvolumes != 1) {
            ss << ", " << nvolumes << " volumes";
            ierr = CommandLineError("the image " + this->m_FileName + " has more than one volume (" + ss.str()
                                    + "); CLAIRE reads one 3D volume per file"); CHKERRQ(ierr);
        }
        ss.clear(); ss.str(std::string());
    }

    // load the data on rank 0, which distributes it; every rank learns whether it could be read
    // (previously, e.g. for an incomplete .nii.gz, only rank 0 stopped)
    {
        int loaded = 1;
        if (rank == 0) loaded = LoadNiftiData(image) ? 1 : 0;
        MPI_Bcast(&loaded, 1, MPI_INT, 0, PETSC_COMM_WORLD);
        if (!loaded) {
            ierr = CommandLineError("could not read the data of the image " + this->m_FileName
                                    + " (is the file incomplete or damaged?)"); CHKERRQ(ierr);
        }
    }

    // get number of grid points
//    nx[0] = static_cast<IntType>(image->nx);
//    nx[1] = static_cast<IntType>(image->ny);
//    nx[2] = static_cast<IntType>(image->nz);
    nx[2] = static_cast<IntType>(image->nx);
    nx[1] = static_cast<IntType>(image->ny);
    nx[0] = static_cast<IntType>(image->nz);

    if (this->m_ReferenceImage.read) {
        if (this->m_Opt->m_Verbosity > 2) {
            ss << "reading reference image " + file;
            ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
            ss.clear(); ss.str(std::string());
        }
        if (this->m_ReferenceImage.data == NULL) {
            this->m_ReferenceImage.data = image;
            this->m_ReferenceImage.nx[0] = nx[0];
            this->m_ReferenceImage.nx[1] = nx[1];
            this->m_ReferenceImage.nx[2] = nx[2];
        } else {
            ierr = Assert(this->m_ReferenceImage.nx[0] == nx[0], "dimension mismatch"); CHKERRQ(ierr);
            ierr = Assert(this->m_ReferenceImage.nx[1] == nx[1], "dimension mismatch"); CHKERRQ(ierr);
            ierr = Assert(this->m_ReferenceImage.nx[2] == nx[2], "dimension mismatch"); CHKERRQ(ierr);
        }
    } else if (this->m_TemplateImage.read) {
        if (this->m_Opt->m_Verbosity > 2) {
            ss << "reading template image " + file;
            ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
            ss.clear(); ss.str(std::string());
        }

        if (this->m_TemplateImage.data == NULL) {
            this->m_TemplateImage.data = image;
            this->m_TemplateImage.nx[0] = nx[0];
            this->m_TemplateImage.nx[1] = nx[1];
            this->m_TemplateImage.nx[2] = nx[2];
        } else {
            ierr = Assert(this->m_TemplateImage.nx[0] == nx[0], "dimension mismatch"); CHKERRQ(ierr);
            ierr = Assert(this->m_TemplateImage.nx[1] == nx[1], "dimension mismatch"); CHKERRQ(ierr);
            ierr = Assert(this->m_TemplateImage.nx[2] == nx[2], "dimension mismatch"); CHKERRQ(ierr);
        }
    } else {
        // do nothing
    }


    // if we read images, we want to make sure that they have the same size
    if ((this->m_nx[0] == -1) && (this->m_nx[1] == -1) && (this->m_nx[2] == -1)) {
        for (int i = 0; i < 3; ++i) {
            this->m_nx[i] = nx[i];
        }
        if (this->m_Opt->m_Verbosity > 2) {
            ss << "reading image with grid size (" << nx[0] << "," << nx[1] << "," << nx[2] << ")";
            ierr = DbgMsg(ss.str()); CHKERRQ(ierr);
            ss.clear(); ss.str(std::string());
        }
    } else if (this->m_nx[0] != nx[0] || this->m_nx[1] != nx[1] || this->m_nx[2] != nx[2]) {
        // an error in the input: a message and exit code 2 before the solve (previously a PETSc
        // error with exit code 1); the sizes in the order of the file (nx, ny, nz)
        ss << "the input images have different grid sizes (" << file << ": " << nx[2] << "x" << nx[1] << "x"
           << nx[0] << ", before: " << this->m_nx[2] << "x" << this->m_nx[1] << "x" << this->m_nx[0]
           << "); register them affinely to the same grid first";
        ierr = CommandLineError(ss.str()); CHKERRQ(ierr);
    }

    // the same grid, but a different geometry in the headers (a warning): CLAIRE registers the
    // voxel grids, and the outputs get the geometry of the reference image
    {
        const nifti_image* other = NULL;
        if (this->m_TemplateImage.read && this->m_ReferenceImage.data != NULL && this->m_ReferenceImage.data != image) {
            other = this->m_ReferenceImage.data;
        } else if (this->m_ReferenceImage.read && this->m_TemplateImage.data != NULL && this->m_TemplateImage.data != image) {
            other = this->m_TemplateImage.data;
        }
        if (other != NULL && rank == 0) {
            const std::string diff = GeometryDifference(other, image);
            if (!diff.empty()) {
                std::string otherfile;
                ierr = GetFileName(otherfile, other->fname != NULL ? std::string(other->fname) : std::string("")); CHKERRQ(ierr);
                fprintf(stderr, "warning: the images %s and %s have the same grid size but different %s; CLAIRE "
                        "registers the voxel grids and ignores the geometry in the headers (the outputs get that of "
                        "the reference image); resample the images to the same grid first (e.g., by affine "
                        "registration)\n", otherfile.c_str(), file.c_str(), diff.c_str());
                fflush(stderr);
            }
        }
    }

    // pass number of grid points to options
    for (int i = 0; i < 3; ++i) {
        this->m_Opt->m_Domain.nx[i] = nx[i];
    }

    // do the setup before running the code (this essentially
    // concerns the memory distribution/the setup of accfft
    if (!this->m_Opt->m_SetupDone) {
        ierr = this->m_Opt->DoSetup(); CHKERRQ(ierr);
    }

    // get local size
    nl = this->m_Opt->m_Domain.nl;
    ng = this->m_Opt->m_Domain.ng;

    //check global size
    nglobal = 1;
    for (int i = 0; i < 3; ++i) {
        nglobal *= nx[i];
    }
    ierr = Assert(ng == nglobal, "problem in setup"); CHKERRQ(ierr);

    // allocate vector
    //if (*x != NULL) {
    //    ierr = VecDestroy(x); CHKERRQ(ierr); *x = NULL;
    //}
    if (*x == NULL) {
      // a vector of the solver's type (see the reader for several files)
      ierr = VecCreate(*x, nl, ng); CHKERRQ(ierr);
    }

    // compute offset and number of entries to send
    ierr = this->CollectSizes(); CHKERRQ(ierr);

    // read the image data
    if (rank == 0) {
        ierr = this->ReadNII(image); CHKERRQ(ierr);
    }

    ierr = VecGetArray(*x, &p_x); CHKERRQ(ierr);
    rval = MPI_Scatterv(this->m_Data, this->m_nSend, this->m_nOffset, MPIU_SCALAR, p_x, nl, MPIU_SCALAR, 0, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);
    ierr = VecRestoreArray(*x, &p_x); CHKERRQ(ierr);

    if (!this->m_ReferenceImage.read && !this->m_TemplateImage.read) {
        if (image != NULL) {
            nifti_image_free(image); image = NULL;
        }
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}
#endif




/********************************************************************
 * @brief read nifty image with right component type
 *******************************************************************/
#ifdef REG_HAS_NIFTI
PetscErrorCode ReadWriteReg::ReadNII(nifti_image* image) {
    PetscErrorCode ierr;
    DataType datatype = DOUBLE;
    std::string msg;
    int rank;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    msg = "should only be called on master/root rank";
    ierr = Assert(rank == 0, msg); CHKERRQ(ierr);

    switch (image->datatype) {
        case NIFTI_TYPE_UINT8:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type uint8 (uchar)"); CHKERRQ(ierr);
            }
            datatype = UCHAR;
            ierr = this->ReadNII<unsigned char>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_INT8:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type int8 (char)"); CHKERRQ(ierr);
            }
            datatype = CHAR;
            // signed char: char is unsigned on some platforms (e.g., ARM)
            ierr = this->ReadNII<signed char>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_UINT16:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type uint16 (unsigned short)"); CHKERRQ(ierr);
            }
            datatype = USHORT;
            ierr = this->ReadNII<unsigned short>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_INT16:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type int16 (short)"); CHKERRQ(ierr);
            }
            datatype = SHORT;
            ierr = this->ReadNII<short>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_UINT32:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type uint32 (unsigned int)"); CHKERRQ(ierr);
            }
            datatype = UINT;
            ierr = this->ReadNII<unsigned int>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_INT32:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type int32 (int)"); CHKERRQ(ierr);
            }
            datatype = INT;
            ierr = this->ReadNII<int>(image); CHKERRQ(ierr);
            break;
        }
        // 64-bit integers (e.g., label maps written by nibabel from NumPy integer arrays);
        // previously not supported
        case NIFTI_TYPE_UINT64:
        {
            datatype = ULONGLONG;
            ierr = this->ReadNII<uint64_t>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_INT64:
        {
            datatype = LONGLONG;
            ierr = this->ReadNII<int64_t>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_FLOAT32:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type float32 (float)"); CHKERRQ(ierr);
            }
            datatype = FLOAT;
            ierr = this->ReadNII<float>(image); CHKERRQ(ierr);
            break;
        }
        case NIFTI_TYPE_FLOAT64:
        {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("reading data of type float64 (double)"); CHKERRQ(ierr);
            }
            datatype = DOUBLE;
            ierr = this->ReadNII<double>(image); CHKERRQ(ierr);
            break;
        }
        default:
        {
            ierr = ThrowError("image data not supported"); CHKERRQ(ierr);
            break;
        }
    }

    // if we read the reference image and the template
    // image we have to remember the data type
    if (this->m_ReferenceImage.read) {
        this->m_ReferenceImage.datatype = datatype;
    }

    if (this->m_TemplateImage.read) {
        this->m_TemplateImage.datatype = datatype;
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}
#endif




/********************************************************************
 * @brief get component type of NII images
 *******************************************************************/
#ifdef REG_HAS_NIFTI
template <typename T> PetscErrorCode ReadWriteReg::ReadNII(nifti_image* image) {
    PetscErrorCode ierr = 0;
    T *data = NULL;
    std::string msg;
    IntType ng, nx[3];
    int rank, master = 0;
    std::stringstream ss;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    msg = "should only be called on master/root rank";
    ierr = Assert(rank == master, msg); CHKERRQ(ierr);

    // get number of grid points
    ng = this->m_Opt->m_Domain.ng;

    // allocate data buffer
    if (this->m_Data == NULL) {
        try {this->m_Data = new ScalarType[ng];}
        catch (std::bad_alloc&) {
            ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }

    // load the image (loaded already by ReadNII(Vec*), which checks that it can be read)
    if (!LoadNiftiData(image)) {
        msg = "could not read image " + this->m_FileName;
        ierr = ThrowError(msg); CHKERRQ(ierr);
    }

    // assign data
    data = static_cast<T*>(image->data);
    ierr = Assert(data != NULL, "null pointer"); CHKERRQ(ierr);

    // get global number of points
    ng = this->m_Opt->m_Domain.ng;
    nx[0] = this->m_Opt->m_Domain.nx[0];
    nx[1] = this->m_Opt->m_Domain.nx[1];
    nx[2] = this->m_Opt->m_Domain.nx[2];

    IntType k = 0;
    for (int p = 0; p < this->m_NumProcs; ++p) {
        for (IntType i1 = 0; i1 < this->m_iSizeC[3*p+0]; ++i1) {  // x1
            for (IntType i2 = 0; i2 < this->m_iSizeC[3*p+1]; ++i2) {  // x2
                for (IntType i3 = 0; i3 < this->m_iSizeC[3*p+2]; ++i3) {  // x3
                    IntType j1 = i1 + this->m_iStartC[3*p+0];
                    IntType j2 = i2 + this->m_iStartC[3*p+1];
                    IntType j3 = i3 + this->m_iStartC[3*p+2];
                    IntType l = GetLinearIndex(j1, j2, j3, nx);
                    this->m_Data[k++] = static_cast<ScalarType>(data[l]);
                }  // for i1
            }  // for i2
        }  // for i3
    }  // for all procs

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}
#endif




/********************************************************************
 * @brief write buffer to nii files
 *******************************************************************/
#ifdef REG_HAS_NIFTI
PetscErrorCode ReadWriteReg::WriteNII(Vec x) {
    PetscErrorCode ierr;
    nifti_image* image = NULL;
    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // if we write the template or refernence image to file,
    // we'll use the data we have read in; if this data has not
    // been read, we'll pass a NULL pointer resulting in an image
    // being allocated
    if (this->m_TemplateImage.write) {
        image = this->m_TemplateImage.data;
    } else if (this->m_ReferenceImage.write) {
        image = this->m_ReferenceImage.data;
    } else {
        // now we have to deal with the case that a reference
        // image might have been read, so we want to use
        // all the information within its header (including the
        // orientation), but write out the data using the
        // datatype we have used for our computations
        if (this->m_ImageData == NULL) {   // only do this once
            // the header of the reference image if it was read, else that of the template image
            // (every rank reads the headers; only rank 0 writes)
            if (this->m_ReferenceImage.data != NULL) {
                this->m_ImageData = nifti_copy_nim_info(this->m_ReferenceImage.data);
            } else {
                if (this->m_TemplateImage.data != NULL) {
                    this->m_ImageData = nifti_copy_nim_info(this->m_TemplateImage.data);
                }
            }
            if (this->m_ImageData != NULL) {
                // switch precision in io
#if defined(PETSC_USE_REAL_SINGLE)
                this->m_ImageData->datatype = NIFTI_TYPE_FLOAT32; // single precision
#else
                this->m_ImageData->datatype = NIFTI_TYPE_FLOAT64; // double precision
#endif
                this->m_ImageData->nbyper = sizeof(ScalarType);
                // the values are written as they are: no scaling (scl_slope, scl_inter) and no
                // display range (cal_min, cal_max) of the input image, which do not apply to the
                // velocity, det(grad y), ... (previously copied: a viewer, or nibabel, scaled them)
                this->m_ImageData->scl_slope = 1.0;
                this->m_ImageData->scl_inter = 0.0;
                this->m_ImageData->cal_min = 0.0;
                this->m_ImageData->cal_max = 0.0;
                // the image buffer, on the rank that writes (WriteNII<T>), with malloc: freed by
                // nifti_image_free (previously new[], on every rank)
                int rank;
                MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
                if (rank == 0) {
                    this->m_ImageData->data = calloc(this->m_ImageData->nvox, sizeof(ScalarType));
                    if (this->m_ImageData->data == NULL) {
                        ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
                    }
                }
            }
        }
        image = this->m_ImageData;
    }

    // if nifty image is null pointer default to double
    if (image == NULL) {
        ierr = this->WriteNII<ScalarType>(&image, x); CHKERRQ(ierr);
    } else {
        switch (image->datatype) {
            case NIFTI_TYPE_UINT8:
            {
                ierr = this->WriteNII<unsigned char>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_INT8:
            {
                ierr = this->WriteNII<signed char>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_UINT16:
            {
                ierr = this->WriteNII<unsigned short>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_INT16:
            {
                ierr = this->WriteNII<short>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_UINT32:
            {
                ierr = this->WriteNII<unsigned int>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_INT32:
            {
                ierr = this->WriteNII<int>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_UINT64:
            {
                ierr = this->WriteNII<uint64_t>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_INT64:
            {
                ierr = this->WriteNII<int64_t>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_FLOAT32:
            {
                ierr = this->WriteNII<float>(&image, x); CHKERRQ(ierr);
                break;
            }
            case NIFTI_TYPE_FLOAT64:
            {
                ierr = this->WriteNII<double>(&image, x); CHKERRQ(ierr);
                break;
            }
            default:
            {
                ierr = ThrowError("image data not supported"); CHKERRQ(ierr);
                break;
            }
        }
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}
#endif




/********************************************************************
 * @brief write buffer to nii files
 *******************************************************************/
#ifdef REG_HAS_NIFTI
template <typename T>
PetscErrorCode ReadWriteReg::WriteNII(nifti_image** image, Vec x) {
    PetscErrorCode ierr;
    T* data = NULL;
    ScalarType *p_xc = NULL;
    int nprocs, rank, rval, master = 0, status = 0;
    IntType nx[3], ng, nl;
    bool deleteimage = false;
    std::string msg;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // get number of ranks
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &nprocs);

    ng = this->m_Opt->m_Domain.ng;
    nl = this->m_Opt->m_Domain.nl;

    // allocate the index buffers on master rank
    if (rank == master) {
        // we need to allocate the image if it's a zero pointer; this
        // will also create a standard header file; not tested (might need
        // to parse the dimensions of the data)
        if ((*image) == NULL) {
            if (this->m_Opt->m_Verbosity > 2) {
                ierr = DbgMsg("allocating nifti image buffer"); CHKERRQ(ierr);
            }
            ierr = this->AllocateImage(image, x); CHKERRQ(ierr);
            deleteimage = true;
        }
        ierr = Assert((*image) != NULL, "null pointer"); CHKERRQ(ierr);

        // construct file name
        std::string file(this->m_FileName);

        // get temp extension
        const char* exttemp = nifti_find_file_extension(file.c_str());
        if (exttemp == NULL) {exttemp = ".nii";}

        // set extension
        const std::string ext(exttemp);

        // get base file name
        char* bnametemp = nifti_makebasename(file.c_str());
        const std::string bname(bnametemp);
        free(bnametemp);

        // is file compressed
        const std::string::size_type sep = ext.rfind(".gz");
        const bool iscompressed = (sep == std::string::npos) ? false : true;

        if ((ext == ".nii") || (ext == ".nii.gz")) {
            (*image)->nifti_type = NIFTI_FTYPE_NIFTI1_1;
        } else if (ext == ".nia") {
            (*image)->nifti_type = NIFTI_FTYPE_ASCII;
        } else if ((ext == ".hdr") || (ext == ".img") || (ext == ".hdr.gz") || (ext == ".img.gz")) {
            (*image)->nifti_type = NIFTI_FTYPE_NIFTI1_2;
        } else {
            ierr = ThrowError("file extension not supported"); CHKERRQ(ierr);
        }

        (*image)->fname = nifti_makehdrname(bname.c_str(), (*image)->nifti_type, false, iscompressed);
        (*image)->iname = nifti_makeimgname(bname.c_str(), (*image)->nifti_type, false, iscompressed);
    }

    // allocate data buffer
    if (this->m_Data == NULL) {
        try {this->m_Data = new ScalarType[ng];}
        catch (std::bad_alloc&) {
            ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }

    // collect sizes and compute number of data to send
    ierr = this->CollectSizes(); CHKERRQ(ierr);

    // gather data on master rank
    ierr = VecGetArray(x, &p_xc); CHKERRQ(ierr);
    rval = MPI_Gatherv(p_xc, nl, MPIU_SCALAR, this->m_Data, this->m_nSend, this->m_nOffset, MPIU_SCALAR, master, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);
    ierr = VecRestoreArray(x, &p_xc); CHKERRQ(ierr);

    nx[0] = this->m_Opt->m_Domain.nx[0];
    nx[1] = this->m_Opt->m_Domain.nx[1];
    nx[2] = this->m_Opt->m_Domain.nx[2];

    if (rank == master) {
        // cast pointer of nifti image data
        data = reinterpret_cast<T*>((*image)->data);

        IntType k = 0;
        for (int p = 0; p < nprocs; ++p) {
            for (IntType i1 = 0; i1 < this->m_iSizeC[3*p+0]; ++i1) {  // x1
                for (IntType i2 = 0; i2 < this->m_iSizeC[3*p+1]; ++i2) {  // x2
                    for (IntType i3 = 0; i3 < this->m_iSizeC[3*p+2]; ++i3) {  // x3
                        IntType j1 = i1 + this->m_iStartC[3*p+0];
                        IntType j2 = i2 + this->m_iStartC[3*p+1];
                        IntType j3 = i3 + this->m_iStartC[3*p+2];
                        IntType l = GetLinearIndex(j1, j2, j3, nx);
                        data[l] = ToImageType<T>(this->m_Data[k++]);
                    }  // for i1
                }  // for i2
            }  // for i3
        }  // for all procs

        // write image to file
        status = WriteNiftiFile(*image);
    }  // if on master

    // every rank stops if the file was not written, e.g., on a full disk (previously nifticlib
    // only printed an error, and the exit code was 0)
    rval = MPI_Bcast(&status, 1, MPI_INT, master, PETSC_COMM_WORLD);
    ierr = MPIERRQ(rval); CHKERRQ(ierr);
    if (status != 0) {
        ierr = ThrowCollectiveError("cannot write " + this->m_FileName + ": " + std::strerror(status)); CHKERRQ(ierr);
    }


    if (deleteimage) {
        if (this->m_Opt->m_Verbosity > 2) {
            ierr = DbgMsg("deleting nifti image buffer"); CHKERRQ(ierr);
        }
        nifti_image_free(*image); *image = NULL;
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}
#endif



/********************************************************************
 * @brief allocate buffer for nifty image
 *******************************************************************/
#ifdef REG_HAS_NIFTI
PetscErrorCode ReadWriteReg::AllocateImage(nifti_image** image, Vec x) {
    PetscErrorCode ierr = 0;
    IntType n, nl;
    int rank;

    PetscFunctionBegin;

    this->m_Opt->Enter(__func__);

    // get rank
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

    nl = this->m_Opt->m_Domain.nl;

    // init nifty image
    *image = nifti_simple_init_nim();

    // dimensionalty of data: default is 5 (space, time, components)
    (*image)->dim[0] = (*image)->ndim = 5;

    ierr = VecGetLocalSize(x, &n); CHKERRQ(ierr);
    (*image)->dim[1] = (*image)->nx = this->m_Opt->m_Domain.nx[2];
    (*image)->dim[2] = (*image)->ny = this->m_Opt->m_Domain.nx[1];
    (*image)->dim[3] = (*image)->nz = this->m_Opt->m_Domain.nx[0];

//    (*image)->dim[1] = (*image)->nx = this->m_Opt->m_Domain.nx[0];
//    (*image)->dim[2] = (*image)->ny = this->m_Opt->m_Domain.nx[1];
//    (*image)->dim[3] = (*image)->nz = this->m_Opt->m_Domain.nx[2];

    (*image)->pixdim[1] = static_cast<float>(this->m_Opt->m_Domain.hx[0]);  // x direction
    (*image)->pixdim[2] = static_cast<float>(this->m_Opt->m_Domain.hx[1]);  // y direction
    (*image)->pixdim[3] = static_cast<float>(this->m_Opt->m_Domain.hx[2]);  // z direction

    // TODO: add temporal support
    if (n == nl) {  // scalar field
        (*image)->dim[4] = (*image)->nt = 1;
        (*image)->dim[5] = (*image)->nu = 1;

        // temporal step size
        (*image)->pixdim[4] = 1.0;
    } else if (n == 2*nl) {  // 2D vector field
        (*image)->dim[4] = (*image)->nt = 1;
        (*image)->dim[5] = (*image)->nu = 2;

        // temporal step size
        (*image)->pixdim[4] = 1.0;

        // step size (vector field)
        (*image)->pixdim[5] = (*image)->du = static_cast<float>(this->m_Opt->m_Domain.hx[0]);
        (*image)->pixdim[6] = (*image)->dv = static_cast<float>(this->m_Opt->m_Domain.hx[1]);
    } else if (n == 3*nl) {  // 3D vector field
        (*image)->dim[4] = (*image)->nt = 1;
        (*image)->dim[5] = (*image)->nu = 3;

        // temporal step size
        (*image)->pixdim[4] = 1.0;

        // step size (vector field)
        (*image)->pixdim[5] = (*image)->du = static_cast<float>(this->m_Opt->m_Domain.hx[0]);
        (*image)->pixdim[6] = (*image)->dv = static_cast<float>(this->m_Opt->m_Domain.hx[1]);
        (*image)->pixdim[7] = (*image)->dw = static_cast<float>(this->m_Opt->m_Domain.hx[2]);
    }

    // switch precision in io
#if defined(PETSC_USE_REAL_SINGLE)
    (*image)->datatype = NIFTI_TYPE_FLOAT32; // single precision
#else
    (*image)->datatype = NIFTI_TYPE_FLOAT64; // double precision
#endif
    (*image)->nbyper = sizeof(ScalarType);
    // compute number of voxels (space and time)
    (*image)->nvox = 1;
    for (int i = 1; i <= 4; ++i) {
        (*image)->nvox *= (*image)->dim[i];
    }
    (*image)->nvox *= (*image)->nu;

    // only allocate image buffer on root
    if (rank == 0) {
        try {(*image)->data = new ScalarType[(*image)->nvox];}
        catch (std::bad_alloc&) {
            ierr = ThrowError("allocation failed"); CHKERRQ(ierr);
        }
    }

    this->m_Opt->Exit(__func__);

    PetscFunctionReturn(0);
}
#endif




/********************************************************************
 * @brief write binary data set to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::ReadBIN(Vec* x) {
    PetscErrorCode ierr = 0;
    IntType nl, ng;
    PetscViewer viewer = NULL;
    PetscFunctionBegin;

    //if (*x != NULL) {
    //   ierr = VecDestroy(x); CHKERRQ(ierr);
    //    *x = NULL;
    //}

    if (!this->m_Opt->m_SetupDone) {
        ierr = this->m_Opt->DoSetup(); CHKERRQ(ierr);
    }
    nl = this->m_Opt->m_Domain.nl;
    ng = this->m_Opt->m_Domain.ng;
    if (*x == NULL) {
      // a vector of the solver's type (see the reader for several files)
      ierr = VecCreate(*x, nl, ng); CHKERRQ(ierr);
    }

    ierr = PetscViewerBinaryOpen(PETSC_COMM_WORLD, this->m_FileName.c_str(), FILE_MODE_READ, &viewer); CHKERRQ(ierr);
    ierr = Assert(viewer != NULL, "could not read binary file"); CHKERRQ(ierr);
    ierr = PetscViewerBinarySetFlowControl(viewer, 2); CHKERRQ(ierr);
    ierr = VecLoad(*x, viewer); CHKERRQ(ierr);

    // clean up
    if (viewer != NULL) {
        ierr = PetscViewerDestroy(&viewer); CHKERRQ(ierr);
        viewer = NULL;
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief write bin to file
 *******************************************************************/
PetscErrorCode ReadWriteReg::WriteBIN(Vec x) {
    PetscErrorCode ierr = 0;
    PetscViewer viewer = NULL;
    PetscFunctionBegin;

    ierr = PetscViewerBinaryOpen(PETSC_COMM_WORLD, this->m_FileName.c_str(), FILE_MODE_WRITE, &viewer); CHKERRQ(ierr);
    ierr = Assert(viewer != NULL, "could not write binary file"); CHKERRQ(ierr);
    ierr = VecView(x, viewer); CHKERRQ(ierr);

    // clean up
    if (viewer != NULL) {
        ierr = PetscViewerDestroy(&viewer); CHKERRQ(ierr);
        viewer = NULL;
    }

    PetscFunctionReturn(ierr);
}




/********************************************************************
 * @brief read a netcdf file
 *******************************************************************/
#ifdef REG_HAS_PNETCDF
PetscErrorCode ReadWriteReg::ReadNC(Vec* x) {
    // a NetCDF file as WriteNC writes it: the 3D variable "data" (of any numeric type), its
    // dimensions in the order of CLAIRE's memory (the first varies slowest), named z, y, x as the
    // axes of the NIfTI file (CLAIRE <= v0.09d named them x, y, z); the names are not used here.
    // Errors in the file: a message and exit code 2 on every rank (the calls are collective)
    PetscErrorCode ierr = 0;
    int ncerr, fileid, varid, ndims, dimid[3];
    IntType nl, nx[3];
    MPI_Offset len, istart[3], isize[3];
    ScalarType *p_x = NULL;
    std::string file;
    std::stringstream ss;
    PetscFunctionBegin;

    ierr = GetFileName(file, this->m_FileName); CHKERRQ(ierr);

    ncerr = ncmpi_open(PETSC_COMM_WORLD, this->m_FileName.c_str(), NC_NOWRITE, MPI_INFO_NULL, &fileid);
    if (ncerr != NC_NOERR) {
        ierr = CommandLineError("could not read the image " + this->m_FileName + " (not a NetCDF file? "
                                + ncmpi_strerror(ncerr) + ")"); CHKERRQ(ierr);
    }
    if (ncmpi_inq_varid(fileid, "data", &varid) != NC_NOERR) {
        ierr = CommandLineError("the NetCDF file " + this->m_FileName + " has no variable \"data\" "
                                "(CLAIRE reads the 3D variable \"data\", as it writes it)"); CHKERRQ(ierr);
    }
    ncerr = ncmpi_inq_varndims(fileid, varid, &ndims); ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    if (ndims != 3) {
        ierr = CommandLineError("the variable \"data\" of the NetCDF file " + this->m_FileName + " is not 3D ("
                                + std::to_string(ndims) + " dimensions)"); CHKERRQ(ierr);
    }
    ncerr = ncmpi_inq_vardimid(fileid, varid, dimid); ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    for (int i = 0; i < 3; ++i) {
        ncerr = ncmpi_inq_dimlen(fileid, dimid[i], &len); ierr = NCERRQ(ncerr); CHKERRQ(ierr);
        nx[i] = static_cast<IntType>(len);
    }

    // all images on the same grid (as for NIfTI files; the sizes in the order x, y, z)
    if (this->m_nx[0] == -1 && this->m_nx[1] == -1 && this->m_nx[2] == -1) {
        for (int i = 0; i < 3; ++i) this->m_nx[i] = nx[i];
    } else if (this->m_nx[0] != nx[0] || this->m_nx[1] != nx[1] || this->m_nx[2] != nx[2]) {
        ss << "the input images have different grid sizes (" << file << ": " << nx[2] << "x" << nx[1] << "x"
           << nx[0] << ", before: " << this->m_nx[2] << "x" << this->m_nx[1] << "x" << this->m_nx[0]
           << "); register them affinely to the same grid first";
        ierr = CommandLineError(ss.str()); CHKERRQ(ierr);
    }

    if (!this->m_Opt->m_SetupDone) {
        for (int i = 0; i < 3; ++i) this->m_Opt->m_Domain.nx[i] = nx[i];
        ierr = this->m_Opt->DoSetup(); CHKERRQ(ierr);
    } else if (this->m_Opt->m_Domain.nx[0] != nx[0] || this->m_Opt->m_Domain.nx[1] != nx[1]
               || this->m_Opt->m_Domain.nx[2] != nx[2]) {
        ss << "the image " << file << " (" << nx[2] << "x" << nx[1] << "x" << nx[0] << ") is not on the grid of "
           << "the problem (" << this->m_Opt->m_Domain.nx[2] << "x" << this->m_Opt->m_Domain.nx[1] << "x"
           << this->m_Opt->m_Domain.nx[0] << ")";
        ierr = CommandLineError(ss.str()); CHKERRQ(ierr);
    }

    nl = this->m_Opt->m_Domain.nl;
    if (*x == NULL) {
        // a vector of the solver's type (see the reader for several files)
        ierr = VecCreate(*x, nl, this->m_Opt->m_Domain.ng); CHKERRQ(ierr);
    }

    // each rank reads its part of the grid (collective; converted to ScalarType by PnetCDF)
    for (int i = 0; i < 3; ++i) {
        istart[i] = static_cast<MPI_Offset>(this->m_Opt->m_Domain.istart[i]);
        isize[i] = static_cast<MPI_Offset>(this->m_Opt->m_Domain.isize[i]);
    }
    ierr = VecGetArrayWrite(*x, &p_x); CHKERRQ(ierr);
    ncerr = ncmpi_get_vara_all(fileid, varid, istart, isize, p_x, static_cast<MPI_Offset>(nl), MPIU_SCALAR);
    ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    ierr = VecRestoreArrayWrite(*x, &p_x); CHKERRQ(ierr);

    ncerr = ncmpi_close(fileid); ierr = NCERRQ(ncerr); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}
#endif




/********************************************************************
 * @brief write netcdf to file
 *******************************************************************/
#ifdef REG_HAS_PNETCDF
PetscErrorCode ReadWriteReg::WriteNC(Vec x) {
    // the 3D variable "data" (float in the single precision build), its dimensions in the order of
    // CLAIRE's memory, named z, y, x as the axes of the NIfTI file; each rank writes its part
    PetscErrorCode ierr = 0;
    int ncerr, mode, dims[3], varid, iscdf5, fileid;
    MPI_Offset nl, istart[3], isize[3];
    const ScalarType *p_x = NULL;
    PetscFunctionBegin;

    ierr = Assert(x != NULL, "null pointer"); CHKERRQ(ierr);

    // CDF-2 (64-bit offsets; read by any NetCDF library) if the variable fits (less than 4 GiB),
    // else CDF-5 (64-bit data, e.g., 1024^3 floats; read by NetCDF >= 4.4); previously always CDF-2
    const double bytes = static_cast<double>(this->m_Opt->m_Domain.ng)*sizeof(ScalarType);
    const bool usecdf5 = bytes > 4294967292.0;
    mode = NC_CLOBBER | (usecdf5 ? NC_64BIT_DATA : NC_64BIT_OFFSET);

    ncerr = ncmpi_create(this->m_Opt->m_Domain.mpicomm, this->m_FileName.c_str(), mode, MPI_INFO_NULL, &fileid);
    ierr = NCERRQ(ncerr); CHKERRQ(ierr);

    const char* names[3] = {"z", "y", "x"};
    for (int i = 0; i < 3; ++i) {
        ncerr = ncmpi_def_dim(fileid, names[i], static_cast<MPI_Offset>(this->m_Opt->m_Domain.nx[i]), &dims[i]);
        ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    }
#if defined(PETSC_USE_REAL_SINGLE)
    ncerr = ncmpi_def_var(fileid, "data", NC_FLOAT, 3, dims, &varid);
#else
    ncerr = ncmpi_def_var(fileid, "data", NC_DOUBLE, 3, dims, &varid);
#endif
    ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    iscdf5 = usecdf5 ? 1 : 0;
    ncerr = ncmpi_put_att_int(fileid, NC_GLOBAL, "CDF-5 mode", NC_INT, 1, &iscdf5);
    ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    ncerr = ncmpi_enddef(fileid); ierr = NCERRQ(ncerr); CHKERRQ(ierr);

    for (int i = 0; i < 3; ++i) {
        istart[i] = static_cast<MPI_Offset>(this->m_Opt->m_Domain.istart[i]);
        isize[i] = static_cast<MPI_Offset>(this->m_Opt->m_Domain.isize[i]);
    }
    nl = static_cast<MPI_Offset>(this->m_Opt->m_Domain.nl);
    ierr = Assert(nl == isize[0]*isize[1]*isize[2], "size error"); CHKERRQ(ierr);

    ierr = VecGetArrayRead(x, &p_x); CHKERRQ(ierr);
    ncerr = ncmpi_put_vara_all(fileid, varid, istart, isize, p_x, nl, MPIU_SCALAR);
    ierr = NCERRQ(ncerr); CHKERRQ(ierr);
    ierr = VecRestoreArrayRead(x, &p_x); CHKERRQ(ierr);

    ncerr = ncmpi_close(fileid); ierr = NCERRQ(ncerr); CHKERRQ(ierr);

    PetscFunctionReturn(ierr);
}
#endif




}  // namespace reg




#endif  // _READWRITEREG_CPP_
