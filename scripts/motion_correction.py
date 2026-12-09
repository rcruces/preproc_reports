#!/usr/bin/env python3
"""
ANTsPy motion correction for BIDS-style 4D dynamic PET.

The function registers every 3D frame to a fixed reference frame (default:
the middle frame), then applies the resulting transform once to the original
frame. The original input NIfTI and JSON are never modified.

Notes
-----
* `reference="middle"` selects `n_frames // 2` (zero-based).
* An integer `reference` is a zero-based frame index.
* `type_of_transform="Rigid"` is the default. For rigid transforms the six
  reported motion values (3 translations, 3 rotations) fully describe the
  transform.
* For non-rigid linear transforms (e.g. "Affine", "Similarity"), the six
  reported motion values are a best-fit rigid decomposition of the matrix.
  They do not describe scaling/shearing; the original ANTs transform files
  are therefore saved and are the authoritative record.
* Transform parameter extraction uses the ITK/ANTs LPS physical-coordinate
  convention. Rotations are reported in degrees using an XYZ Euler
  decomposition. For large rotations, Euler angles are convention-dependent.
* `threads` sets the number of ITK threads used by ANTs. ITK reads this
  setting only once, when ANTs is first used in a process, so the heavy work
  runs in a freshly spawned worker process that starts with the requested
  value. Scripts that import this module should therefore keep their entry
  point under an ``if __name__ == "__main__":`` guard.
"""

from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import os
import shutil
import sys
import tempfile
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

import ants
import nibabel as nib
import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation

_ITK_THREADS_ENV = "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS"
_DEFAULT_THREADS = 4
_PARAM_NAMES = (
    "TranslationX", "TranslationY", "TranslationZ",
    "RotationX", "RotationY", "RotationZ",
)
# Transform types whose six motion parameters are exact (no scale/shear).
_RIGID_ONLY_TRANSFORMS = {"rigid", "quickrigid", "denserigid", "boldrigid"}


# --------------------------------------------------------------------------
# Path / validation helpers
# --------------------------------------------------------------------------
def _abs_path(path: Union[str, Path]) -> Path:
    """
    Absolute, normalized path WITHOUT resolving symlinks.

    `Path.resolve()` follows symlinks, which breaks BIDS-root discovery on
    datalad/git-annex datasets (files are symlinks into `.git/annex/objects`).
    """
    return Path(os.path.abspath(os.path.expanduser(str(path))))


def _infer_json_path(pet_path: Path) -> Path:
    """Infer the BIDS JSON sidecar corresponding to a .nii or .nii.gz file."""
    name = pet_path.name
    if name.endswith(".nii.gz"):
        json_name = name[:-7] + ".json"
    elif name.endswith(".nii"):
        json_name = name[:-4] + ".json"
    else:
        raise ValueError(f"Expected a NIfTI file (.nii or .nii.gz): {pet_path}")
    return pet_path.with_name(json_name)


def _bids_output_name(pet_path: Path) -> str:
    """Insert desc-mc before the _pet suffix, preserving BIDS entities."""
    name = pet_path.name
    if name.endswith(".nii.gz"):
        stem, ext = name[:-7], ".nii.gz"
    elif name.endswith(".nii"):
        stem, ext = name[:-4], ".nii"
    else:
        raise ValueError(f"Expected a NIfTI file (.nii or .nii.gz): {pet_path}")

    if stem.endswith("_pet"):
        stem = stem[:-4] + "_desc-mc_pet"
    else:
        # Keep a usable name for non-standard inputs, while making the
        # derivative descriptor explicit.
        stem = stem + "_desc-mc"
    return stem + ext


def _available_cpus() -> int:
    """CPUs available to this process (respects SLURM/cgroup affinity)."""
    if hasattr(os, "sched_getaffinity"):
        return max(1, len(os.sched_getaffinity(0)))
    return max(1, os.cpu_count() or 1)


def _validate_threads(threads: Any) -> int:
    """Validate the thread count; warn if it exceeds the available CPUs."""
    if isinstance(threads, bool) or not isinstance(threads, (int, np.integer)):
        raise TypeError(f"threads must be an integer >= 1, got {threads!r}")
    threads = int(threads)
    if threads < 1:
        raise ValueError(f"threads must be >= 1, got {threads}")
    available = _available_cpus()
    if threads > available:
        warnings.warn(
            f"threads={threads} exceeds the {available} CPU(s) available to "
            "this process; performance may degrade."
        )
    return threads


# --------------------------------------------------------------------------
# Transform parameter extraction
# --------------------------------------------------------------------------
def _affine_to_rigid_parameters(transform_path: str) -> Dict[str, float]:
    """
    Read an ANTs linear transform and derive translation + XYZ Euler angles.

    ANTs transform parameters are represented in ITK LPS physical
    coordinates. The 3x3 matrix is decomposed with a polar decomposition
    (SVD) to obtain the closest proper rotation. Translation is the
    homogeneous-matrix offset (ITK's center-based representation converted
    to y = A x + offset).

    For rigid transforms the six values are exact. For transforms with
    scaling/shear they are only a rigid summary.
    """
    tx = ants.read_transform(transform_path)
    params = np.asarray(tx.parameters, dtype=float)

    # ITK AffineTransform3D: 9 row-major matrix parameters followed by
    # 3 translation parameters; fixed parameters hold the center.
    if params.size < 12:
        raise ValueError(
            f"Expected a 3D linear transform with >=12 parameters, got {params.size}"
        )

    matrix = params[:9].reshape(3, 3)
    itk_translation = params[9:12]
    center = np.asarray(tx.fixed_parameters, dtype=float)
    # y = A(x - c) + t + c = A x + (t + c - A c)
    translation = itk_translation + center - matrix @ center

    # Closest proper rotation matrix (remove scale/shear contribution).
    u, _, vt = np.linalg.svd(matrix)
    rot = u @ vt
    if np.linalg.det(rot) < 0:
        u[:, -1] *= -1
        rot = u @ vt

    # XYZ Euler angles, degrees. Explicit convention documented above.
    angles = Rotation.from_matrix(rot).as_euler("xyz", degrees=True)

    return {
        "TranslationX": float(translation[0]),
        "TranslationY": float(translation[1]),
        "TranslationZ": float(translation[2]),
        "RotationX": float(angles[0]),
        "RotationY": float(angles[1]),
        "RotationZ": float(angles[2]),
    }


def _framewise_displacement(
    translations: np.ndarray,
    rotations_deg: np.ndarray,
    head_radius_mm: float = 50.0,
) -> np.ndarray:
    """
    Approximate framewise displacement from parameter differences.

    Rotational displacement is approximated as radians * head_radius_mm.
    This is a PET motion summary, not a universally standardized FD metric.
    """
    n = translations.shape[0]
    fd = np.zeros(n, dtype=float)
    if n <= 1:
        return fd

    d_trans = np.abs(np.diff(translations, axis=0)).sum(axis=1)
    d_rot = np.abs(np.diff(rotations_deg, axis=0)).sum(axis=1)
    fd[1:] = d_trans + np.deg2rad(d_rot) * head_radius_mm
    return fd


# --------------------------------------------------------------------------
# Worker: registration runs in a fresh process so ITK picks up `threads`
# --------------------------------------------------------------------------
def _register_frames_worker(job: Dict[str, Any]) -> Dict[str, Any]:
    """
    Register all frames, write the corrected 4D NIfTI, return per-frame info.

    Runs in a spawned process whose environment already carries the desired
    ITK thread count. Frames are handed to ANTs in memory (no temporary
    NIfTI files) and each corrected frame overwrites the original frame in
    the single float32 working array, keeping peak memory near 1x the 4D
    volume.
    """
    pet_path = Path(job["pet_path"])
    corrected_path = Path(job["corrected_path"])
    output_path = Path(job["output_path"])
    transform_root = Path(job["transform_root"])
    reference_index = int(job["reference_index"])
    type_of_transform = job["type_of_transform"]
    interpolation = job["interpolation"]
    kwargs = job["kwargs"]
    save_transforms = job["save_transforms"]
    verbose = job["verbose"]

    # Forward the caller's ants.config.set_ants_deterministic() setting (it lives in
    # the parent's ANTsPy state and is not inherited by a spawned process).
    # Must run before any other ANTs call; note it forces a single ITK thread.
    if job["deterministic"]:
        ants.config.set_ants_deterministic(True, job["random_seed"])

    nii = nib.load(str(pet_path))
    n_frames = nii.shape[3]

    # Single float32 working array (scaling applied, never a memmap view).
    data = nii.get_fdata(dtype=np.float32, caching="unchanged")
    if not data.flags.writeable or not data.flags.owndata:
        data = np.array(data, dtype=np.float32)

    # Geometry template: read through ANTs so origin/spacing/direction follow
    # ANTs' own NIfTI conventions, then keep a single 3D frame.
    image_4d = ants.image_read(str(pet_path))
    geometry = ants.slice_image(image_4d, axis=3, idx=reference_index)
    del image_4d

    def to_ants(frame: np.ndarray) -> "ants.ANTsImage":
        return geometry.new_image_like(np.ascontiguousarray(frame, dtype=np.float32))

    fixed = to_ants(data[..., reference_index])

    mask = None
    if job["mask_path"] is not None:
        mask = ants.image_read(str(job["mask_path"]))
        if mask.dimension != 3:
            raise ValueError("Registration mask must be a 3D image")
        if tuple(mask.shape) != tuple(fixed.shape):
            raise ValueError(
                f"Mask shape {tuple(mask.shape)} does not match PET frame "
                f"shape {tuple(fixed.shape)}"
            )
        if not np.allclose(mask.spacing, fixed.spacing, rtol=1e-3, atol=1e-4):
            raise ValueError(
                f"Mask voxel spacing {tuple(mask.spacing)} does not match PET "
                f"spacing {tuple(fixed.spacing)}"
            )
        if not (
            np.allclose(mask.origin, fixed.origin, atol=1e-2)
            and np.allclose(mask.direction, fixed.direction, atol=1e-3)
        ):
            warnings.warn(
                "Mask origin/direction differ from the PET geometry; check "
                "that the mask is in the same space as the PET."
            )

    motion_rows: List[Dict[str, Any]] = []
    transform_records: List[Dict[str, Any]] = []

    # When transforms are not kept, ANTs still needs a writable prefix; use a
    # system temp dir that is always cleaned up (never the derivatives tree).
    with tempfile.TemporaryDirectory(prefix="pet_mc_") as scratch:
        for frame_idx in range(n_frames):
            if verbose:
                print(f"Registering frame {frame_idx + 1}/{n_frames}", flush=True)

            if frame_idx == reference_index:
                motion_rows.append(
                    {"Frame": frame_idx, **{k: 0.0 for k in _PARAM_NAMES}}
                )
                transform_records.append({
                    "Frame": frame_idx,
                    "TransformFiles": [],
                    "IsReference": True,
                })
                continue

            moving = to_ants(data[..., frame_idx])

            if save_transforms:
                frame_dir = transform_root / f"frame-{frame_idx:04d}"
            else:
                frame_dir = Path(scratch) / "frame"
            frame_dir.mkdir(parents=True, exist_ok=True)
            outprefix = str(frame_dir / "transform_")

            reg = ants.registration(
                fixed=fixed,
                moving=moving,
                type_of_transform=type_of_transform,
                mask=mask,
                outprefix=outprefix,
                **kwargs,
            )

            fwd = reg.get("fwdtransforms", [])
            if not fwd:
                raise RuntimeError(f"No forward transforms returned for frame {frame_idx}")

            # Apply exactly once to the original moving frame, in fixed space.
            corrected = ants.apply_transforms(
                fixed=fixed,
                moving=moving,
                transformlist=fwd,
                interpolator=interpolation,
            )
            data[..., frame_idx] = corrected.numpy()

            # For Rigid/Affine the list holds one affine file. For
            # multi-stage transforms, use the affine file when available;
            # otherwise record NaNs and retain transform files.
            affine_candidates = [
                p for p in fwd if str(p).lower().endswith((".mat", ".txt"))
            ]
            if affine_candidates:
                params = _affine_to_rigid_parameters(affine_candidates[-1])
            else:
                warnings.warn(
                    f"Could not identify an affine transform for frame {frame_idx}; "
                    "six motion parameters will be NaN. Full transforms are saved."
                )
                params = {k: float("nan") for k in _PARAM_NAMES}

            motion_rows.append({"Frame": frame_idx, **params})
            transform_records.append({
                "Frame": frame_idx,
                "TransformFiles": (
                    [str(Path(p).relative_to(output_path)) for p in fwd]
                    if save_transforms else []
                ),
                "IsReference": False,
            })

    # Preserve the original affine/header and 4D dimensions. Datatype is
    # float32 because interpolation produces floating-point values.
    out_header = nii.header.copy()
    out_header.set_data_dtype(np.float32)
    out_header.set_data_shape(data.shape)
    out_img = nib.Nifti1Image(data, nii.affine, header=out_header)
    out_img.set_qform(nii.get_qform(), code=int(nii.header["qform_code"]))
    out_img.set_sform(nii.get_sform(), code=int(nii.header["sform_code"]))
    nib.save(out_img, str(corrected_path))

    return {"motion_rows": motion_rows, "transform_records": transform_records}


def _run_in_fresh_process(job: Dict[str, Any], threads: int) -> Dict[str, Any]:
    """
    Run `_register_frames_worker` in a spawned process started with the
    requested ITK thread count already in its environment.
    """
    previous = os.environ.get(_ITK_THREADS_ENV)
    os.environ[_ITK_THREADS_ENV] = str(threads)
    try:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=1, mp_context=context) as pool:
            return pool.submit(_register_frames_worker, job).result()
    finally:
        if previous is None:
            os.environ.pop(_ITK_THREADS_ENV, None)
        else:
            os.environ[_ITK_THREADS_ENV] = previous


# --------------------------------------------------------------------------
# Public API
# --------------------------------------------------------------------------
def motion_correct_dynamic_pet(
    pet_file: Union[str, Path],
    json_file: Optional[Union[str, Path]] = None,
    output_dir: Optional[Union[str, Path]] = None,
    type_of_transform: str = "Rigid",
    registration_kwargs: Optional[Dict[str, Any]] = None,
    reference: Union[str, int] = "middle",
    interpolation: str = "linear",
    mask_file: Optional[Union[str, Path]] = None,
    save_transforms: bool = True,
    save_json: bool = True,
    verbose: bool = True,
    threads: int = _DEFAULT_THREADS,
):
    """
    Motion-correct a 4D dynamic PET NIfTI using ANTsPy.

    Parameters
    ----------
    pet_file : str or pathlib.Path
        Input 4D PET NIfTI.
    json_file : str or pathlib.Path, optional
        BIDS JSON sidecar. If omitted, inferred from `pet_file`.
    output_dir : str or pathlib.Path, optional
        Output directory. If omitted, the BIDS root (the nearest parent
        containing `dataset_description.json`) is located and outputs are
        written to
        `<bids_root>/derivatives/dynamic_pet_motion_correction/<relative path>`,
        preserving the subject/session/datatype hierarchy. A derivatives
        `dataset_description.json` is created if missing. If no BIDS root is
        found, an error is raised and `output_dir` must be given.
    type_of_transform : str, default="Rigid"
        ANTsPy transform type, e.g. "Rigid", "Affine", "Similarity".
    registration_kwargs : dict, optional
        Extra keyword arguments passed directly to `ants.registration()`.
        Must be JSON-serializable (they are recorded in the output JSON).
        Do not include `fixed`, `moving`, `type_of_transform`, `mask`,
        `mask_all_stages`, or `outprefix`; these are controlled here.
    reference : str or int, default="middle"
        Fixed registration reference. "middle" selects `n_frames // 2`.
        An integer selects an explicit zero-based frame index. Negative or
        out-of-range indices are rejected. An external reference image path
        is not currently supported.
    interpolation : str, default="linear"
        Interpolation used by `ants.apply_transforms()`. "linear" is the
        default; "nearestNeighbor", "bspline", and other ANTs interpolators
        may also be accepted by the installed ANTsPy version.
    mask_file : str or pathlib.Path, optional
        Optional fixed-space registration mask. Its shape and voxel spacing
        must match a single PET frame.
    save_transforms : bool, default=True
        Save per-frame forward transform files. When False, transforms are
        written to a temporary directory and removed; nothing is left in the
        output directory.
    save_json : bool, default=True
        Write inherited JSON plus a `MotionCorrection` object.
    verbose : bool, default=True
        Print progress messages.
    threads : int, default=4
        Number of ITK threads used by ANTs for registration and resampling.
        Must be >= 1; a warning is issued if it exceeds the CPUs available.
        Multithreaded ANTs runs are not guaranteed to be bit-reproducible.
        If `ants.config.set_ants_deterministic()` was called in the calling process
        it is forwarded to the worker, which forces a single thread.

    Returns
    -------
    corrected_pet : str
        Path to motion-corrected 4D NIfTI.
    corrected_json : str or None
        Path to updated JSON sidecar, or None if `save_json=False`.
    motion_parameters : pandas.DataFrame
        One row per frame, with translations, rotations and framewise
        displacement.

    Important
    ---------
    For rigid transforms ("Rigid"), the six motion parameters fully describe
    the transform. For "Affine" or "Similarity", they are a rigid summary
    obtained by polar decomposition; scaling and shearing are not
    represented in those six columns, and the saved transform files preserve
    the full transformation.
    """
    threads = _validate_threads(threads)

    pet_path = _abs_path(pet_file)
    if not pet_path.exists():
        raise FileNotFoundError(f"PET file not found: {pet_path}")

    if json_file is None:
        sidecar_path = _infer_json_path(pet_path)
    else:
        sidecar_path = _abs_path(json_file)

    if not sidecar_path.exists():
        raise FileNotFoundError(f"JSON sidecar not found: {sidecar_path}")

    with sidecar_path.open("r", encoding="utf-8") as f:
        inherited_metadata = json.load(f)

    nii = nib.load(str(pet_path))
    if len(nii.shape) != 4:
        raise ValueError(f"Expected a 4D PET image, got shape {nii.shape}")

    nx, ny, nz, n_frames = nii.shape
    if n_frames < 1:
        raise ValueError("PET image contains no frames")

    # Validate frame timing metadata if present.
    for key in ("FrameTimesStart", "FrameDuration"):
        if key in inherited_metadata:
            if len(inherited_metadata[key]) != n_frames:
                raise ValueError(
                    f"JSON {key} has {len(inherited_metadata[key])} entries, "
                    f"but PET has {n_frames} volumes"
                )

    if isinstance(reference, str):
        if reference != "middle":
            raise ValueError(
                "reference must be 'middle' or a zero-based integer index; "
                "external reference paths are not supported in this version."
            )
        reference_index = n_frames // 2
        reference_method = "middle_frame"
    elif isinstance(reference, (int, np.integer)) and not isinstance(reference, bool):
        reference_index = int(reference)
        if reference_index < 0 or reference_index >= n_frames:
            raise IndexError(
                f"reference index {reference_index} outside valid range "
                f"[0, {n_frames - 1}]"
            )
        reference_method = "explicit_frame"
    else:
        raise TypeError("reference must be 'middle' or an integer frame index")

    # Validate registration kwargs up front (before any expensive work):
    # they are recorded in the output JSON, so they must be serializable.
    kwargs = dict(registration_kwargs or {})
    reserved = {
        "fixed", "moving", "type_of_transform", "mask", "mask_all_stages",
        "outprefix", "write_composite_transform",
    }
    conflict = reserved.intersection(kwargs)
    if conflict:
        raise ValueError(
            "Do not pass these controlled arguments in registration_kwargs: "
            + ", ".join(sorted(conflict))
        )
    try:
        json.dumps(kwargs, allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "registration_kwargs must be JSON-serializable (they are saved in "
            f"the output JSON): {exc}"
        ) from exc

    mask_path = None
    if mask_file is not None:
        mask_path = _abs_path(mask_file)
        if not mask_path.exists():
            raise FileNotFoundError(f"Mask file not found: {mask_path}")

    if output_dir is None:
        # Locate the BIDS root and preserve the subject/session/datatype path.
        candidates = (pet_path.parent, *pet_path.parents)
        bids_root = next(
            (parent for parent in candidates
             if (parent / "dataset_description.json").is_file()),
            None,
        )
        if bids_root is None:
            raise ValueError(
                "Could not locate BIDS dataset_description.json. "
                "Pass output_dir explicitly or use a valid BIDS dataset."
            )
        relative_parent = pet_path.parent.relative_to(bids_root)
        derivatives_root = bids_root / "derivatives" / "dynamic_pet_motion_correction"
        output_path = derivatives_root / relative_parent
        derivatives_root.mkdir(parents=True, exist_ok=True)

        # Create the required BIDS Derivatives dataset description once.
        derivative_description = derivatives_root / "dataset_description.json"
        if not derivative_description.exists():
            raw_description_path = bids_root / "dataset_description.json"
            with raw_description_path.open("r", encoding="utf-8") as f:
                raw_description = json.load(f)
            derivative_description_data = {
                "Name": "Dynamic PET motion-correction derivatives",
                "BIDSVersion": raw_description.get("BIDSVersion", "1.9.0"),
                "DatasetType": "derivative",
                "GeneratedBy": [{
                    "Name": "ANTsPy dynamic PET motion correction",
                    "Version": getattr(ants, "__version__", "unknown")
                }]
            }
            with derivative_description.open("w", encoding="utf-8") as f:
                json.dump(derivative_description_data, f, indent=4)
    else:
        output_path = _abs_path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    output_name = _bids_output_name(pet_path)
    corrected_path = output_path / output_name
    corrected_json_path = corrected_path.with_name(
        corrected_path.name[:-7] + ".json"
        if corrected_path.name.endswith(".nii.gz")
        else corrected_path.name[:-4] + ".json"
    )

    transform_root = output_path / (
        pet_path.name.replace(".nii.gz", "").replace(".nii", "") + "_transforms"
    )
    if save_transforms:
        transform_root.mkdir(parents=True, exist_ok=True)

    if verbose:
        print(f"Input: {pet_path}")
        print(f"PET dimensions: {nx} x {ny} x {nz} x {n_frames}")
        print(f"Reference frame: {reference_index} (zero-based)")
        print(f"Transform: {type_of_transform}")
        print(f"Threads: {threads}")

    ants_config = getattr(ants, "config", None)
    deterministic = bool(getattr(ants_config, "_deterministic", False))
    if deterministic and threads != 1:
        warnings.warn(
            "ants.config.set_ants_deterministic() is active; ANTsPy forces a single "
            f"ITK thread, so threads={threads} will not be used."
        )

    job = {
        "deterministic": deterministic,
        "random_seed": getattr(ants_config, "_random_seed", None),
        "pet_path": str(pet_path),
        "corrected_path": str(corrected_path),
        "output_path": str(output_path),
        "transform_root": str(transform_root),
        "reference_index": reference_index,
        "type_of_transform": type_of_transform,
        "interpolation": interpolation,
        "mask_path": str(mask_path) if mask_path is not None else None,
        "kwargs": kwargs,
        "save_transforms": save_transforms,
        "verbose": verbose,
    }
    result = _run_in_fresh_process(job, threads)
    motion_rows = result["motion_rows"]
    transform_records = result["transform_records"]

    motion_df = pd.DataFrame(motion_rows).sort_values("Frame").reset_index(drop=True)
    translations = motion_df[
        ["TranslationX", "TranslationY", "TranslationZ"]
    ].to_numpy(dtype=float)
    rotations = motion_df[
        ["RotationX", "RotationY", "RotationZ"]
    ].to_numpy(dtype=float)
    motion_df["FramewiseDisplacement"] = _framewise_displacement(
        translations, rotations
    )

    json_output = None
    if save_json:
        rigid_only = type_of_transform.lower() in _RIGID_ONLY_TRANSFORMS
        output_metadata = dict(inherited_metadata)
        motion_block: Dict[str, Any] = {
            "Software": "ANTsPy",
            "SoftwareVersion": getattr(ants, "__version__", "unknown"),
            "TransformType": type_of_transform,
            "Reference": {
                "Method": reference_method,
                "Frame": int(reference_index),
                "FrameNumbering": "zero_based",
            },
            "Interpolation": interpolation,
            "Threads": threads,
            "CoordinateSystem": "LPS",
            "TranslationUnits": "mm",
            "RotationUnits": "degrees",
            "RotationConvention": "XYZ Euler angles (scipy extrinsic 'xyz')",
        }
        if not rigid_only:
            motion_block["AffineParameterNote"] = (
                "For non-rigid linear transforms, the six reported motion "
                "parameters are a rigid summary (polar decomposition). "
                "Scaling and shearing are retained only in the saved full "
                "transform files."
            )
        motion_block["RegistrationKwargs"] = kwargs
        motion_block["FrameParameters"] = {
            "Frame": motion_df["Frame"].astype(int).tolist(),
            "TranslationX": [float(v) if np.isfinite(v) else None for v in motion_df["TranslationX"]],
            "TranslationY": [float(v) if np.isfinite(v) else None for v in motion_df["TranslationY"]],
            "TranslationZ": [float(v) if np.isfinite(v) else None for v in motion_df["TranslationZ"]],
            "RotationX": [float(v) if np.isfinite(v) else None for v in motion_df["RotationX"]],
            "RotationY": [float(v) if np.isfinite(v) else None for v in motion_df["RotationY"]],
            "RotationZ": [float(v) if np.isfinite(v) else None for v in motion_df["RotationZ"]],
            "FramewiseDisplacement": [
                float(v) if np.isfinite(v) else None
                for v in motion_df["FramewiseDisplacement"]
            ],
        }
        motion_block["Transforms"] = transform_records if save_transforms else []
        output_metadata["MotionCorrection"] = motion_block
        with corrected_json_path.open("w", encoding="utf-8") as f:
            json.dump(output_metadata, f, indent=4, allow_nan=False)
        json_output = str(corrected_json_path)

    if verbose:
        print(f"Corrected PET: {corrected_path}")
        if json_output:
            print(f"Corrected JSON: {json_output}")
        print("Motion correction complete.")

    return str(corrected_path), json_output, motion_df


# --------------------------------------------------------------------------
# Command-line interface
# --------------------------------------------------------------------------
def _positive_int(value: str) -> int:
    """argparse type: integer >= 1."""
    try:
        parsed = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"must be an integer, got {value!r}") from exc
    if parsed < 1:
        raise argparse.ArgumentTypeError(f"must be >= 1, got {parsed}")
    return parsed


def _build_arg_parser() -> argparse.ArgumentParser:
    """Build command-line interface."""
    parser = argparse.ArgumentParser(
        description=(
            "Motion-correct a 4D dynamic PET NIfTI using ANTsPy. "
            "Writes a BIDS-style desc-mc derivative and motion JSON."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("pet_file", help="Input 4D PET NIfTI (.nii or .nii.gz)")
    parser.add_argument(
        "--json-file", default=None,
        help="Input BIDS JSON sidecar (default: inferred from PET filename)",
    )
    parser.add_argument(
        "--output-dir", default=None,
        help=(
            "Output directory (default: "
            "<bids_root>/derivatives/dynamic_pet_motion_correction/...)"
        ),
    )
    parser.add_argument(
        "--transform", dest="type_of_transform", default="Rigid",
        help="ANTsPy type_of_transform, e.g. Rigid, Affine, Similarity",
    )
    parser.add_argument(
        "--reference", default="middle",
        help=(
            "Fixed reference: 'middle' or a zero-based integer volume index. "
            "Examples: --reference middle or --reference 7"
        ),
    )
    parser.add_argument(
        "--interpolation", default="linear",
        help="ANTsPy interpolation method used when resampling",
    )
    parser.add_argument(
        "--mask-file", default=None,
        help="Optional 3D fixed-space registration mask",
    )
    parser.add_argument(
        "--registration-kwargs", default=None,
        help=(
            "JSON string or path to a JSON file containing extra kwargs "
            "passed to ants.registration(), e.g. '{\"aff_metric\":\"mattes\"}'"
        ),
    )
    parser.add_argument(
        "--threads", type=_positive_int, default=_DEFAULT_THREADS,
        help="Number of ITK threads used by ANTs",
    )
    parser.add_argument(
        "--no-save-transforms", action="store_true",
        help="Do not retain per-frame transform files",
    )
    parser.add_argument(
        "--no-save-json", action="store_true",
        help="Do not write the updated JSON sidecar",
    )
    parser.add_argument(
        "--quiet", action="store_true",
        help="Suppress progress messages",
    )
    return parser


def _parse_reference_argument(value: str) -> Union[str, int]:
    """Interpret 'middle' or a zero-based integer reference index."""
    if value == "middle":
        return value
    try:
        return int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            "reference must be 'middle' or a zero-based integer index"
        ) from exc


def _load_registration_kwargs(value: Optional[str]) -> Optional[Dict[str, Any]]:
    """Load registration kwargs from inline JSON or a JSON file."""
    if value is None:
        return None

    candidate = Path(value).expanduser()
    if candidate.is_file():
        with candidate.open("r", encoding="utf-8") as f:
            parsed = json.load(f)
    else:
        try:
            parsed = json.loads(value)
        except json.JSONDecodeError as exc:
            raise ValueError(
                "--registration-kwargs must be valid inline JSON or a path "
                "to a JSON file"
            ) from exc

    if not isinstance(parsed, dict):
        raise ValueError("--registration-kwargs JSON must contain an object")
    return parsed


def main(argv: Optional[list] = None) -> int:
    """Command-line entry point."""
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    try:
        reference_value = _parse_reference_argument(args.reference)
        registration_kwargs = _load_registration_kwargs(args.registration_kwargs)

        corrected_pet, corrected_json, motion = motion_correct_dynamic_pet(
            pet_file=args.pet_file,
            json_file=args.json_file,
            output_dir=args.output_dir,
            type_of_transform=args.type_of_transform,
            registration_kwargs=registration_kwargs,
            reference=reference_value,
            interpolation=args.interpolation,
            mask_file=args.mask_file,
            save_transforms=not args.no_save_transforms,
            save_json=not args.no_save_json,
            verbose=not args.quiet,
            threads=args.threads,
        )

        print(f"Corrected PET: {corrected_pet}")
        if corrected_json is not None:
            print(f"Corrected JSON: {corrected_json}")
        print(f"Motion report: {len(motion)} frames")
        return 0

    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
