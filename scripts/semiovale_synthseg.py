#!/usr/bin/env python3
"""
semiovale_synthseg.py
=====================

Build a bilateral, anatomically constrained centrum-semiovale-like
white-matter reference mask from a SynthSeg segmentation.

Method (per hemisphere, in scanner RAS+ millimetre space)
---------------------------------------------------------
* Inferior boundary: for every AP (RAS-Y, 1 mm bin) the lowest RAS-Z of the
  ipsilateral lateral ventricle. Gaps are linearly interpolated *between*
  observed samples only (no extrapolation).
* Superior boundary: for every (RAS-X, RAS-Y) column the lowest RAS-Z of the
  ipsilateral cortex (interpolated along AP, again without extrapolation).
* Cerebral WM voxels strictly between the two boundaries form the candidate.
* Anatomy-driven erosion using a physical-space Euclidean distance transform.
* Gaussian smoothing -> keep the N most "central" voxels, where N is derived
  from the requested percentage of candidate volume.

Usage
-----
    python semiovale_synthseg.py synthseg.nii.gz -o semiovale.nii.gz
    python semiovale_synthseg.py seg.nii.gz --erosion-percentage 0.7 --fwhm 10 \
        --save-intermediates qc/

A QC summary is always written next to the output mask, with the same name
and a .json extension (out.nii.gz -> out.json).
As a library
------------
    from semiovale_synthseg import semiovale_from_synthseg
    res = semiovale_from_synthseg("seg.nii.gz", "out.nii.gz")
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from typing import Dict, Optional, Sequence, Tuple

import numpy as np
from scipy import ndimage

__all__ = ["semiovale_from_synthseg", "main"]

log = logging.getLogger("semiovale")

# SynthSeg label IDs (left, right) - the input is always a SynthSeg segmentation
DEFAULT_WM = (2, 41)
DEFAULT_VENT = (4, 43)
DEFAULT_CTX = (3, 42)

# Keep this much eroded volume available relative to the final target volume.
# This is an internal reserve, not a user-facing parameter.
EROSION_SAFETY_FACTOR = 1.5


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def _ijk_to_ras(ijk: np.ndarray, affine: np.ndarray) -> np.ndarray:
    """Apply a 4x4 affine to an (n, 3) array of voxel indices."""
    return ijk.astype(np.float64) @ affine[:3, :3].T + affine[:3, 3]


def _interp_between_samples(profile: np.ndarray) -> Optional[np.ndarray]:
    """
    Linearly fill NaNs strictly between the first and last finite sample.
    Returns None if fewer than 2 finite samples exist (no extrapolation).
    """
    valid = np.flatnonzero(np.isfinite(profile))
    if valid.size < 2:
        return None
    out = np.full_like(profile, np.nan)
    span = np.arange(valid[0], valid[-1] + 1)
    out[valid[0]: valid[-1] + 1] = np.interp(span, valid, profile[valid])
    return out


def _load_segmentation(segmentation):
    import nibabel as nib

    if isinstance(segmentation, (str, bytes, os.PathLike)):
        img = nib.load(os.fspath(segmentation))
    else:
        img = segmentation
    shape = img.shape
    if len(shape) == 4 and shape[3] == 1:
        data = np.asarray(img.dataobj)[..., 0]
    elif len(shape) == 3:
        data = np.asarray(img.dataobj)
    else:
        raise ValueError(f"Expected a 3D segmentation; got shape {shape}")
    return img, data


def _hemisphere_candidate(
    seg: np.ndarray,
    affine: np.ndarray,
    wm_id: int,
    vent_id: int,
    ctx_id: int,
    name: str,
) -> Tuple[np.ndarray, dict]:
    """
    Vectorised candidate computation for one hemisphere.
    Returns (voxel indices (n,3) of candidate WM, profile dict).

    Hemisphere membership comes from the (side-specific) labels themselves,
    so no assumption is made that the scanner midline sits at RAS x = 0.
    """
    wm_ijk = np.argwhere(seg == wm_id)
    vent_ijk = np.argwhere(seg == vent_id)
    ctx_ijk = np.argwhere(seg == ctx_id)

    for lab, arr in (("WM", wm_ijk), ("ventricle", vent_ijk), ("cortex", ctx_ijk)):
        if arr.shape[0] == 0:
            raise ValueError(f"{name}: no {lab} voxels found (check label IDs).")

    wm_ras = _ijk_to_ras(wm_ijk, affine)
    vent_ras = _ijk_to_ras(vent_ijk, affine)
    ctx_ras = _ijk_to_ras(ctx_ijk, affine)

    wx, wy = np.rint(wm_ras[:, 0]).astype(int), np.rint(wm_ras[:, 1]).astype(int)
    wz = wm_ras[:, 2]
    vy, vz = np.rint(vent_ras[:, 1]).astype(int), vent_ras[:, 2]
    cx, cy = np.rint(ctx_ras[:, 0]).astype(int), np.rint(ctx_ras[:, 1]).astype(int)
    cz = ctx_ras[:, 2]

    y0 = int(min(wy.min(), vy.min(), cy.min()))
    y1 = int(max(wy.max(), vy.max(), cy.max()))
    x0, x1 = int(wx.min()), int(wx.max())
    ny, nx = y1 - y0 + 1, x1 - x0 + 1
    ap_values = np.arange(y0, y1 + 1)
    x_values = np.arange(x0, x1 + 1)

    # --- inferior boundary: lowest ventricular Z per AP bin ----------------
    vent_min = np.full(ny, np.inf)
    np.minimum.at(vent_min, vy - y0, vz)
    vent_min[np.isinf(vent_min)] = np.nan
    vent_interp = _interp_between_samples(vent_min)
    if vent_interp is None:
        raise ValueError(f"{name}: insufficient ventricular AP samples.")

    # --- superior boundary: lowest cortical Z per (X, Y) column ------------
    keep = (cx >= x0) & (cx <= x1)

    # only cortex lying above the ventricular floor at that AP position
    zinf_c = vent_interp[cy - y0]
    keep &= np.isfinite(zinf_c) & (cz > zinf_c)

    ctx_min = np.full((nx, ny), np.inf)
    np.minimum.at(ctx_min, (cx[keep] - x0, cy[keep] - y0), cz[keep])
    ctx_min[np.isinf(ctx_min)] = np.nan

    ctx_interp = np.full((nx, ny), np.nan)
    for ix in range(nx):
        filled = _interp_between_samples(ctx_min[ix])
        if filled is not None:
            ctx_interp[ix] = filled

    # --- combine ------------------------------------------------------------
    z_inf = vent_interp[wy - y0]
    z_sup = ctx_interp[wx - x0, wy - y0]
    ok = np.isfinite(z_inf) & np.isfinite(z_sup) & (wz > z_inf) & (wz < z_sup)

    profiles = {
        "ap_ras_y_mm": ap_values,
        "ras_x_mm": x_values,
        "inferior_boundary_ras_z_mm": vent_interp,
        "superior_boundary_ras_z_mm": ctx_interp,  # shape (n_x, n_y)
    }
    return wm_ijk[ok], profiles


# ----------------------------------------------------------------------------
# main function
# ----------------------------------------------------------------------------
def semiovale_from_synthseg(
    segmentation,
    output_path=None,
    erosion_percentage: float = 0.7,
    gaussian_fwhm_mm: float = 5.0,
    return_intermediates: bool = True,
) -> Dict:
    """
    Create a bilateral semiovale-like WM reference mask from SynthSeg labels.

    Parameters
    ----------
    segmentation : str | PathLike | nibabel.Nifti1Image
    output_path : str, optional
        Where to write the binary mask (NIfTI).
    erosion_percentage : float
        Fraction of the anatomical candidate volume to remove. For example,
        0.7 means the target mask volume is 30% of the candidate volume.
    gaussian_fwhm_mm : float
        FWHM of the smoothing kernel used to rank voxels by centrality.
    return_intermediates : bool
        Also return candidate/eroded masks, smoothed map and boundaries.
    """
    import nibabel as nib
    from scipy import ndimage as ndi

    # -- 1. load -------------------------------------------------------------
    seg_img, seg = _load_segmentation(segmentation)
    affine = np.asarray(seg_img.affine, dtype=float)
    zooms = np.asarray(seg_img.header.get_zooms()[:3], dtype=float)
    voxel_volume = abs(float(np.linalg.det(affine[:3, :3])))
    if np.any(zooms <= 0) or voxel_volume <= 0:
        raise ValueError("Invalid NIfTI geometry.")
    if not 0.0 <= erosion_percentage < 1.0:
        raise ValueError("erosion_percentage must be >= 0 and < 1.")
    if gaussian_fwhm_mm < 0:
        raise ValueError("gaussian_fwhm_mm must be >= 0.")

    # -- 2/3. per-hemisphere boundaries and candidate ---------------------------
    hemi_map = np.zeros(seg.shape, dtype=np.uint8)  # 1 = left, 2 = right
    profiles = {}
    for code, name, w, v, c in (
        (1, "left", DEFAULT_WM[0], DEFAULT_VENT[0], DEFAULT_CTX[0]),
        (2, "right", DEFAULT_WM[1], DEFAULT_VENT[1], DEFAULT_CTX[1]),
    ):
        ijk, prof = _hemisphere_candidate(seg, affine, w, v, c, name)
        hemi_map[tuple(ijk.T)] = code
        profiles[name] = prof
        log.info("%s candidate: %.1f mL", name, ijk.shape[0] * voxel_volume / 1000)

    candidate = hemi_map > 0
    if not candidate.any():
        raise ValueError(
            "Anatomical restrictions produced an empty mask. "
            "Check label IDs and anatomical boundaries."
        )

    # -- 4. derive target volume and anatomy-driven erosion -----------------------
    candidate_voxels = int(candidate.sum())
    candidate_volume_ml = candidate_voxels * voxel_volume / 1000.0
    target_volume_ml = candidate_volume_ml * (1.0 - erosion_percentage)
    n_target = int(round(target_volume_ml * 1000.0 / voxel_volume))
    if n_target <= 0:
        raise ValueError(
            "The requested erosion percentage leaves a target smaller than "
            "one voxel."
        )

    # Compute each candidate voxel's distance to the nearest background voxel.
    # Sampling uses the NIfTI voxel dimensions, so distances are in millimetres.
    # SynthSeg inputs are expected to be 1x1x1 mm, but using sampling keeps the
    # physical-space interpretation explicit and safe.
    distance_mm = ndi.distance_transform_edt(candidate, sampling=zooms)
    candidate_distances = distance_mm[candidate]

    # Choose the largest radius that leaves at least the safety-factor reserve
    # of eligible voxels. np.partition avoids sorting the complete distance list.
    required_voxels = int(np.ceil(n_target * EROSION_SAFETY_FACTOR))
    if required_voxels > candidate_voxels:
        raise ValueError(
            f"Target volume ({target_volume_ml:.2f} mL) is too large to maintain "
            f"the internal erosion safety factor "
            f"({EROSION_SAFETY_FACTOR:.2f}). Increase --erosion-percentage."
        )

    kth_index = candidate_distances.size - required_voxels
    distance_threshold_mm = float(
        np.partition(candidate_distances, kth_index)[kth_index]
    )

    # Use the next representable value below the threshold so that voxels at
    # the selected distance are included, guaranteeing the required reserve.
    erosion_radius_mm = float(
        np.nextafter(distance_threshold_mm, -np.inf)
    )
    eroded = candidate & (distance_mm > erosion_radius_mm)

    n_available = int(eroded.sum())
    if n_available < n_target:
        raise ValueError(
            f"Only {n_available * voxel_volume / 1000.0:.2f} mL available after "
            f"anatomy-driven erosion; {target_volume_ml:.2f} mL requested."
        )

    # -- 5. smoothing (restricted to the padded bounding box) ------------------------
    sigma_vox = (gaussian_fwhm_mm / np.sqrt(8.0 * np.log(2.0))) / zooms
    pad = np.ceil(4.0 * sigma_vox).astype(int) + 1
    nz = np.argwhere(eroded)
    lo = np.maximum(nz.min(0) - pad, 0)
    hi = np.minimum(nz.max(0) + pad + 1, seg.shape)
    box = tuple(slice(a, b) for a, b in zip(lo, hi))

    smoothed = np.zeros(seg.shape, dtype=np.float32)
    smoothed[box] = ndi.gaussian_filter(
        eroded[box].astype(np.float32), sigma=sigma_vox, mode="constant"
    )

    # -- 6. select target volume ---------------------------------------------------
    if n_available < n_target:
        raise ValueError(
            f"Only {n_available * voxel_volume / 1000:.2f} mL available after "
            f"erosion; {target_volume_ml:.2f} mL requested."
        )

    def _top_n(flat_idx: np.ndarray, n: int) -> np.ndarray:
        # stable sort -> deterministic tie handling
        order = np.argsort(-smoothed.ravel()[flat_idx], kind="stable")[:n]
        return flat_idx[order]

    eligible = np.flatnonzero(eroded)
    chosen = _top_n(eligible, n_target)

    final_mask = np.zeros(seg.shape, dtype=np.uint8)
    final_mask.ravel()[chosen] = 1
    
    # -- 6.a Keep 2 clusters ------------------------------------------------------------------------
    # Label connected components (3D)
    labels, n_components = ndimage.label(final_mask)

    # Count voxels per component (excluding background)
    sizes = np.bincount(labels.ravel())
    sizes[0] = 0

    # Keep only the two largest components
    largest = np.argsort(sizes)[-2:]

    final_mask = np.isin(labels, largest).astype(np.uint8)

    # -- 7. save ------------------------------------------------------------------------
    out_img = nib.Nifti1Image(final_mask, affine, seg_img.header.copy())
    out_img.set_data_dtype(np.uint8)
    if output_path is not None:
        nib.save(out_img, os.fspath(output_path))

    # -- 8. results -----------------------------------------------------------------------
    hemi_final = hemi_map.ravel()[chosen]
    result = {
        "mask_img": out_img,
        "mask": final_mask,
        "actual_volume_ml": final_mask.sum() * voxel_volume / 1000.0,
        "target_voxels": n_target,
        "target_volume_ml": target_volume_ml,
        "erosion_percentage": erosion_percentage,
        "erosion_radius_mm": erosion_radius_mm,
        "erosion_safety_factor": EROSION_SAFETY_FACTOR,
        "voxel_volume_mm3": voxel_volume,
        "hemisphere_volumes_ml": {
            "left": float((hemi_final == 1).sum() * voxel_volume / 1000.0),
            "right": float((hemi_final == 2).sum() * voxel_volume / 1000.0),
        },
        "candidate_volume_ml": float(candidate.sum() * voxel_volume / 1000.0),
        "eroded_volume_ml": float(n_available * voxel_volume / 1000.0),
    }
    if return_intermediates:
        result.update(
            candidate_mask=candidate.astype(np.uint8),
            eroded_mask=eroded.astype(np.uint8),
            smoothed=smoothed,
            hemisphere_map=hemi_map,
            boundary_profiles=profiles,
        )
    return result


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def _strip_nii_ext(path: str) -> str:
    for ext in (".nii.gz", ".nii"):
        if path.endswith(ext):
            return path[: -len(ext)]
    return os.path.splitext(path)[0]


def _default_output(path: str) -> str:
    base = os.path.basename(_strip_nii_ext(path))
    return os.path.join(os.path.dirname(os.path.abspath(path)), base + "_semiovale.nii.gz")


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="semiovale_synthseg",
        description="Create a semiovale-like WM reference mask from a SynthSeg segmentation.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("segmentation", help="SynthSeg segmentation (.nii/.nii.gz)")
    p.add_argument("-o", "--output", help="output mask (default: <input>_semiovale.nii.gz)")
    p.add_argument(
        "--erosion-percentage",
        type=float,
        default=0.7,
        help="fraction of candidate volume to remove (0.7 means retain 30%%)",
    )
    p.add_argument("--fwhm", type=float, default=10.0, help="Gaussian FWHM (mm)")
    p.add_argument("--save-intermediates", metavar="DIR",
                   help="write candidate/eroded/smoothed/hemisphere NIfTIs to DIR")
    p.add_argument("-v", "--verbose", action="store_true")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s: %(message)s",
    )

    if not os.path.isfile(args.segmentation):
        print(f"error: file not found: {args.segmentation}", file=sys.stderr)
        return 2
    out = args.output or _default_output(args.segmentation)

    try:
        res = semiovale_from_synthseg(
            args.segmentation,
            output_path=out,
            erosion_percentage=args.erosion_percentage,
            gaussian_fwhm_mm=args.fwhm,
            return_intermediates=bool(args.save_intermediates),
        )
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    if args.save_intermediates:
        import nibabel as nib

        os.makedirs(args.save_intermediates, exist_ok=True)
        ref = res["mask_img"]
        for key, dtype in (("candidate_mask", np.uint8), ("eroded_mask", np.uint8),
                           ("smoothed", np.float32), ("hemisphere_map", np.uint8)):
            img = nib.Nifti1Image(res[key].astype(dtype), ref.affine)
            img.set_data_dtype(dtype)
            nib.save(img, os.path.join(args.save_intermediates, f"{key}.nii.gz"))

    summary = {
        "input": os.path.abspath(args.segmentation),
        "output": os.path.abspath(out),
        "actual_volume_ml": float(res["actual_volume_ml"]),
        "target_voxels": res["target_voxels"],
        "target_volume_ml": float(res["target_volume_ml"]),
        "erosion_percentage": float(res["erosion_percentage"]),
        "erosion_radius_mm": float(res["erosion_radius_mm"]),
        "erosion_safety_factor": float(res["erosion_safety_factor"]),
        "voxel_volume_mm3": res["voxel_volume_mm3"],
        "hemisphere_volumes_ml": res["hemisphere_volumes_ml"],
        "candidate_volume_ml": res["candidate_volume_ml"],
        "eroded_volume_ml": res["eroded_volume_ml"],
        "parameters": {k: (list(v) if isinstance(v, tuple) else v) for k, v in vars(args).items()
                       if k not in ("segmentation", "output", "verbose",
                                    "save_intermediates")},
    }
    json_path = _strip_nii_ext(out) + ".json"
    with open(json_path, "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"Wrote {out}")
    print(f"Wrote {json_path}")
    print(f"  volume: {summary['actual_volume_ml']:.2f} mL "
          f"(L {summary['hemisphere_volumes_ml']['left']:.2f} / "
          f"R {summary['hemisphere_volumes_ml']['right']:.2f})")
    print(f"  candidate {summary['candidate_volume_ml']:.1f} mL -> "
          f"eroded {summary['eroded_volume_ml']:.1f} mL")
    return 0


if __name__ == "__main__":
    sys.exit(main())