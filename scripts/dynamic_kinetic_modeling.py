#!/usr/bin/env python3
"""
Voxelwise SRTM2 kinetic modeling of dynamic UCB-J PET -> one quantitative DVR volume.

Design notes
------------
* The SRTM2 solver is implemented here (NumPy/SciPy) rather than delegated to NiftyPAD,
  because the plan requires (a) frame-integrated modeling, (b) an explicitly documented
  global k2' estimation, and (c) explicit failed-voxel handling. These could not be
  confirmed for NiftyPAD without inspecting it, and the plan says not to assume them.
* Model (all rate constants in 1/min, time in minutes internally):

      C_T(t) = R1 * [ C_R(t) + (k2' - k2a) * (C_R (x) exp(-k2a t)) ]
      k2     = R1 * k2'
      k2a    = k2 / (1 + BP_ND)
      DVR    = k2 / k2a = 1 + BP_ND = R1 * k2' / k2a

  For fixed (k2', k2a) the model is linear in R1, so each voxel is solved by a
  basis-function search over a log-spaced k2a grid with closed-form weighted
  least-squares R1.
* Frame-integrated: the basis functions are averaged over each frame interval
  [start, start + duration] on a fine (1 s) time grid.
* Global k2' (when not supplied): ONE subject-specific k2' is found by minimising the
  summed (mean-normalised) residual of the SRTM2 voxelwise fit over a random subsample
  of high-signal brain voxels (bounded 1-D optimisation). The method is recorded in the
  sidecar. Nothing is taken as an arbitrary median of voxel estimates.
* Decay: validate only. Data must already be decay corrected (e.g. DecayCorrection=START).
  Nothing is modified or re-corrected. Original metadata is never altered.
* Failed / invalid voxels are written as NaN (never DVR = 1).

Outputs (BIDS-like names derived from pet_file):
    <prefix>_model-SRTM2_desc-dvr_pet.nii.gz
    <prefix>_model-SRTM2_desc-dvr_pet.json
    <prefix>_model-SRTM2_desc-referenceTAC.tsv
    <prefix>_model-SRTM2_desc-fitdiagnostics.tsv
"""

import argparse
import json
import logging
import math
import os
import platform
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.optimize import minimize_scalar

try:  # optional: controls BLAS/OpenMP threads
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None

logger = logging.getLogger("dynamic_kinetic_modeling")

# ----------------------------------------------------------------------------
# Defaults (units: rate constants 1/min, R1 dimensionless)
# ----------------------------------------------------------------------------
_DEFAULT_BOUNDS = {
    "k2_prime": (0.005, 0.5),
    "k2a": (0.001, 1.0),
    "R1": (0.05, 5.0),
}
_C11_HALF_LIFE_S = 1220.04
_FINE_DT_S = 1.0
_N_K2A_GRID = 500          # voxelwise basis grid
_N_K2A_GRID_K2P = 250      # grid used inside k2' estimation
_K2P_SAMPLE_SIZE = 20000
_CHUNK = 20000
_RANDOM_SEED = 0


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def _jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _jsonable(obj.tolist())
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return None if not math.isfinite(v) else v
    if isinstance(obj, float):
        return None if not math.isfinite(obj) else obj
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def _output_prefix(pet_file, model):
    name = Path(pet_file).name
    for ext in (".nii.gz", ".nii"):
        if name.endswith(ext):
            name = name[: -len(ext)]
            break
    if name.endswith("_pet"):
        name = name[:-4]
    parts = [p for p in name.split("_") if not p.startswith(("desc-", "model-"))]
    return "_".join(parts) + f"_model-{model}"


def _merge_bounds(parameter_bounds):
    bounds = dict(_DEFAULT_BOUNDS)
    if parameter_bounds:
        for key, val in parameter_bounds.items():
            if key not in bounds:
                raise ValueError(
                    f"Unknown parameter in parameter_bounds: '{key}'. "
                    f"Allowed: {sorted(bounds)}"
                )
            lo, hi = float(val[0]), float(val[1])
            if not (0 < lo < hi):
                raise ValueError(f"Invalid bounds for {key}: {val}")
            bounds[key] = (lo, hi)
    return bounds


# ----------------------------------------------------------------------------
# Metadata validation (never modifies metadata)
# ----------------------------------------------------------------------------
def _validate_metadata(meta, n_frames):
    """Return (starts_s, durations_s, ref_times_s, warnings, info)."""
    warnings = []

    for key in ("FrameTimesStart", "FrameDuration"):
        if key not in meta:
            raise ValueError(f"JSON metadata is missing required key '{key}'.")

    starts = np.asarray(meta["FrameTimesStart"], dtype=float)
    durs = np.asarray(meta["FrameDuration"], dtype=float)
    if starts.size != n_frames or durs.size != n_frames:
        raise ValueError(
            f"Frame count mismatch: image has {n_frames} frames, JSON has "
            f"{starts.size} FrameTimesStart and {durs.size} FrameDuration entries."
        )
    if np.any(durs <= 0):
        raise ValueError("FrameDuration contains non-positive values.")
    if np.any(np.diff(starts) <= 0):
        raise ValueError("FrameTimesStart is not strictly increasing.")

    # Timing consistency (BIDS: seconds)
    gaps = starts[1:] - (starts[:-1] + durs[:-1])
    if np.any(np.abs(gaps) > 1e-3):
        warnings.append(
            "Gaps/overlaps between consecutive frames detected "
            f"(max |gap| = {np.max(np.abs(gaps)):.3f} s)."
        )
    if starts.max() > 1e5 or durs.max() > 1e4:
        warnings.append(
            "Frame times look large for seconds (BIDS unit). Verify timing units."
        )

    if "FrameReferenceTime" in meta:
        ref = np.asarray(meta["FrameReferenceTime"], dtype=float)
        if ref.size != n_frames:
            raise ValueError("FrameReferenceTime length does not match number of frames.")
    else:
        ref = starts + durs / 2.0
        warnings.append("FrameReferenceTime missing; using frame mid-times for the TSV.")

    # Decay handling: validate only
    dc = meta.get("DecayCorrection", None)
    dc_str = str(dc).strip().upper() if dc is not None else "UNKNOWN"
    if dc_str in ("FALSE", "NONE", "NO", "0"):
        raise ValueError(
            "DecayCorrection indicates the data are NOT decay corrected. This function "
            "validates only and never applies decay correction (decay_handling="
            "'validate_only'). Provide decay-corrected data."
        )
    if dc_str == "UNKNOWN":
        warnings.append("DecayCorrection not found in JSON; cannot confirm decay correction.")
    elif dc_str != "START":
        warnings.append(f"DecayCorrection = '{dc}' (expected 'START' for this study).")

    if "DecayFactor" in meta:
        df = np.asarray(meta["DecayFactor"], dtype=float)
        if df.size != n_frames:
            warnings.append("DecayFactor length does not match number of frames.")

    hl = meta.get("RadionuclideHalfLife", meta.get("HalfLife", None))
    if hl is not None and abs(float(hl) - _C11_HALF_LIFE_S) > 1.0:
        warnings.append(
            f"Half-life {hl} s differs from carbon-11 ({_C11_HALF_LIFE_S} s)."
        )

    # Injected radioactivity plausibility (reported only; metadata is not altered)
    inj = meta.get("InjectedRadioactivity", None)
    inj_units = str(meta.get("InjectedRadioactivityUnits", "")).strip()
    if inj is not None:
        try:
            inj_v = float(inj)
            if inj_units.lower() == "mbq" and inj_v > 1.0e4:
                warnings.append(
                    f"InjectedRadioactivity = {inj_v:g} {inj_units} is implausible "
                    "(possible unit error, e.g. 555000000 Bq reported as MBq). "
                    "Verify the ORIGINAL metadata; no correction was applied. "
                    "It is not used by the SRTM2 fit."
                )
        except (TypeError, ValueError):
            warnings.append("InjectedRadioactivity is not numeric.")

    units = meta.get("Units", None)
    if units is not None and str(units).strip().lower() not in ("bq/ml", "bq/cc"):
        warnings.append(f"PET Units = '{units}' (expected Bq/mL).")

    info = {
        "DecayCorrection": dc,
        "TimeZero": meta.get("TimeZero"),
        "AcquisitionTime": meta.get("AcquisitionTime"),
        "Units": units,
        "InjectedRadioactivity": inj,
        "InjectedRadioactivityUnits": meta.get("InjectedRadioactivityUnits"),
        "HalfLife_s": hl,
    }
    return starts, durs, ref, warnings, info


# ----------------------------------------------------------------------------
# SRTM2 numerical core
# ----------------------------------------------------------------------------
class _SRTM2Basis:
    """Frame-integrated SRTM2 basis functions for a given reference TAC."""

    def __init__(self, ref_tac, mid_min, starts_min, ends_min, dt_min):
        self.dt = dt_min
        self.starts = starts_min
        self.ends = ends_min
        self.durs = ends_min - starts_min
        n = int(math.ceil(ends_min.max() / dt_min)) + 1
        self.n = n
        t = np.arange(n) * dt_min
        # Reference activity is taken as zero at t = 0 (tracer not yet arrived)
        self.c_fine = np.interp(t, np.r_[0.0, mid_min], np.r_[0.0, ref_tac])

    def _frame_avg(self, B):
        dt, n = self.dt, self.n
        cum = np.concatenate(
            [np.zeros((B.shape[0], 1)),
             np.cumsum(0.5 * (B[:, 1:] + B[:, :-1]) * dt, axis=1)], axis=1)

        def at(x):
            idx = x / dt
            i0 = np.clip(np.floor(idx).astype(int), 0, n - 2)
            f = idx - i0
            return cum[:, i0] * (1.0 - f) + cum[:, i0 + 1] * f

        return (at(self.ends) - at(self.starts)) / self.durs

    def build(self, k2a, k2p):
        """Return (n_k2a, n_frames) frame-averaged basis B(k2a) = C_R + (k2'-k2a) C_R(x)e^{-k2a t}."""
        dt = self.dt
        decay = np.exp(-k2a * dt)
        E = np.zeros((k2a.size, self.n))
        c = self.c_fine
        for i in range(1, self.n):
            E[:, i] = E[:, i - 1] * decay + 0.5 * dt * (c[i - 1] * decay + c[i])
        B = c[None, :] + (k2p - k2a)[:, None] * E
        return self._frame_avg(B)


def _solve_chunk(Y, sqrt_w, Bw, den, k2a, k2p, r1_bounds):
    """Basis-function WLS for a chunk. Returns dvr, r1, k2a_hat, sse, ok, edge."""
    Yw = Y * sqrt_w[None, :]
    yy = np.einsum("ij,ij->i", Yw, Yw)
    num = Yw @ Bw.T                                  # (nv, nk)
    r1 = num / den[None, :]
    sse = yy[:, None] - num * r1
    bad = (r1 < r1_bounds[0]) | (r1 > r1_bounds[1]) | ~np.isfinite(sse)
    sse = np.where(bad, np.inf, sse)
    j = np.argmin(sse, axis=1)
    rows = np.arange(Y.shape[0])
    best_sse = sse[rows, j]
    ok = np.isfinite(best_sse) & (yy > 0)
    r1_hat = r1[rows, j]
    k2a_hat = k2a[j]
    dvr = r1_hat * k2p / k2a_hat
    edge = ok & ((j == 0) | (j == k2a.size - 1))
    dvr = np.where(ok, dvr, np.nan)
    return dvr, r1_hat, k2a_hat, np.maximum(best_sse, 0.0), yy, ok, edge


def _estimate_k2p(Y_sample, sqrt_w, basis, k2a_bounds, k2p_bounds, initial=None):
    """Global k2' by minimising summed normalised SRTM2 residuals over sampled voxels."""
    k2a = np.geomspace(k2a_bounds[0], k2a_bounds[1], _N_K2A_GRID_K2P)
    Yn = Y_sample / Y_sample.mean(axis=1, keepdims=True)
    Yw = Yn * sqrt_w[None, :]
    yy = np.einsum("ij,ij->i", Yw, Yw)

    def objective(k2p):
        Bw = basis.build(k2a, k2p) * sqrt_w[None, :]
        den = np.einsum("ij,ij->i", Bw, Bw)
        num = Yw @ Bw.T
        sse = yy[:, None] - num * num / den[None, :]
        return float(np.sum(np.min(sse, axis=1)))

    res = minimize_scalar(
        objective, bounds=k2p_bounds, method="bounded",
        options={"xatol": 1e-4, "maxiter": 60},
    )
    at_bound = bool(
        abs(res.x - k2p_bounds[0]) < 1e-3 * k2p_bounds[1]
        or abs(res.x - k2p_bounds[1]) < 1e-3 * k2p_bounds[1]
    )
    return float(res.x), {
        "converged": bool(res.success),
        "n_function_evaluations": int(res.nfev),
        "objective_at_solution": float(res.fun),
        "at_bound": at_bound,
    }


# ----------------------------------------------------------------------------
# Public API
# ----------------------------------------------------------------------------
def dynamic_kinetic_modeling(
    pet_file,
    json_file=None,
    output_dir=None,
    # Kinetic model
    model="SRTM2",
    # Reference and analysis masks
    reference_region_mask=None,
    brain_mask=None,
    # SRTM2 parameters
    k2_prime=None,
    parameter_bounds=None,
    initial_values=None,
    # Computation
    num_threads=4,
    # Outputs
    output_parameter="DVR",
    save_reference_tac=True,
    save_fit_diagnostics=True,
    save_json=True,
    # Data handling
    decay_handling="validate_only",
    verbose=True,
):
    """
    Voxelwise SRTM2 on a motion-corrected, decay-corrected dynamic PET -> one DVR NIfTI.

    Parameters
    ----------
    pet_file : str | Path
        Motion-corrected 4D dynamic PET NIfTI (Bq/mL, decay corrected).
    json_file : str | Path
        PET acquisition JSON (required: frame timing is needed for the fit).
    output_dir : str | Path | None
        Defaults to the directory of pet_file.
    model : {"SRTM2"}
    reference_region_mask : str | Path
        Validated centrum semiovale mask (3D, same grid as the PET). Required.
    brain_mask : str | Path | None
        Optional 3D analysis mask. If None, all voxels with finite, positive
        time-mean signal are analysed.
    k2_prime : float | None
        Reference efflux rate in 1/min. None -> estimated globally (see module doc).
    parameter_bounds : dict | None
        Keys among {"k2_prime", "k2a", "R1"} -> (low, high). k2' and k2a in 1/min.
    initial_values : dict | None
        Only {"k2_prime": value} (1/min) is used, to report/validate a starting guess;
        the estimator itself is a bounded 1-D search and does not require one.
    num_threads : int
        Limits BLAS/OpenMP threads used by the numerical routines.
    output_parameter : {"DVR"}
    decay_handling : {"validate_only"}

    Returns
    -------
    dict of output file paths (keys: dvr, json, reference_tac, fit_diagnostics).
    """
    logging.basicConfig(level=logging.INFO if verbose else logging.WARNING,
                        format="%(message)s")

    # ---- argument validation ------------------------------------------------
    if str(model).upper() != "SRTM2":
        raise NotImplementedError("Only model='SRTM2' is supported.")
    if str(output_parameter).upper() != "DVR":
        raise NotImplementedError("Only output_parameter='DVR' is supported.")
    if decay_handling != "validate_only":
        raise NotImplementedError(
            "Only decay_handling='validate_only' is supported (no automatic correction)."
        )
    if json_file is None:
        raise ValueError("json_file is required: frame timing is needed for kinetic modeling.")
    if reference_region_mask is None:
        raise ValueError("reference_region_mask (validated centrum semiovale mask) is required.")
    if num_threads is not None and int(num_threads) < 1:
        raise ValueError("num_threads must be >= 1.")

    pet_file = Path(pet_file)
    json_file = Path(json_file)
    for p in (pet_file, json_file, Path(reference_region_mask)):
        if not p.exists():
            raise FileNotFoundError(p)
    if brain_mask is not None and not Path(brain_mask).exists():
        raise FileNotFoundError(brain_mask)

    out_dir = Path(output_dir) if output_dir else pet_file.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = _output_prefix(pet_file, "SRTM2")
    paths = {
        "dvr": out_dir / f"{prefix}_desc-dvr_pet.nii.gz",
        "json": out_dir / f"{prefix}_desc-dvr_pet.json",
        "reference_tac": out_dir / f"{prefix}_desc-referenceTAC.tsv",
        "fit_diagnostics": out_dir / f"{prefix}_desc-fitdiagnostics.tsv",
    }

    bounds = _merge_bounds(parameter_bounds)

    ctx = threadpool_limits(limits=int(num_threads)) if (
        threadpool_limits is not None and num_threads) else None
    if ctx is None and num_threads:
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ.setdefault(var, str(int(num_threads)))
        logger.warning("threadpoolctl not installed: thread limit applied only via "
                       "environment variables (effective only if set before NumPy loads).")

    try:
        # ---- load images ----------------------------------------------------
        logger.info("Loading PET and masks...")
        pet_img = nib.load(str(pet_file))
        if len(pet_img.shape) != 4:
            raise ValueError(f"PET must be 4D, got shape {pet_img.shape}.")
        spatial = pet_img.shape[:3]
        n_frames = pet_img.shape[3]
        pet = np.asarray(pet_img.get_fdata(dtype=np.float32))

        def _load_mask(path, label):
            m_img = nib.load(str(path))
            if m_img.shape[:3] != spatial or (
                    len(m_img.shape) == 4 and m_img.shape[3] != 1):
                raise ValueError(f"{label} shape {m_img.shape} does not match PET {spatial}.")
            if not np.allclose(m_img.affine, pet_img.affine, atol=1e-3):
                raise ValueError(f"{label} affine does not match the PET affine.")
            data = np.asarray(m_img.get_fdata()).reshape(spatial)
            return data > 0

        ref_mask = _load_mask(reference_region_mask, "reference_region_mask")

        # ---- metadata -------------------------------------------------------
        with open(json_file) as fh:
            meta = json.load(fh)
        starts_s, durs_s, reftimes_s, warn_list, meta_info = _validate_metadata(meta, n_frames)

        # ---- reference TAC --------------------------------------------------
        ref_vox = pet[ref_mask]                                   # (N, nt)
        finite_ref = np.all(np.isfinite(ref_vox), axis=1)
        if finite_ref.sum() == 0:
            raise ValueError("Reference mask contains no voxels with finite data.")
        if finite_ref.sum() < ref_vox.shape[0]:
            warn_list.append(
                f"{int((~finite_ref).sum())} reference voxels had non-finite values and "
                "were excluded from the reference TAC."
            )
        ref_vox = ref_vox[finite_ref]
        ref_tac = ref_vox.mean(axis=0).astype(np.float64)
        ref_sd = ref_vox.std(axis=0, ddof=1) if ref_vox.shape[0] > 1 else np.zeros(n_frames)
        n_ref = int(ref_vox.shape[0])
        if n_ref < 100:
            warn_list.append(f"Reference mask has only {n_ref} valid voxels.")
        if not np.all(ref_tac > 0):
            raise ValueError("Reference TAC has non-positive values; check mask/PET alignment.")

        # ---- analysis mask --------------------------------------------------
        finite_all = np.all(np.isfinite(pet), axis=3)
        mean_sig = np.where(finite_all, pet.mean(axis=3), 0.0)
        if brain_mask is not None:
            analysis = _load_mask(brain_mask, "brain_mask")
            mask_source = str(brain_mask)
        else:
            analysis = np.ones(spatial, dtype=bool)
            mask_source = "all voxels with finite, positive time-mean signal"
        valid_mask = analysis & finite_all & (mean_sig > 0)
        n_attempted = int(valid_mask.sum())
        if n_attempted == 0:
            raise ValueError("No valid voxels to fit.")

        # ---- timing in minutes ---------------------------------------------
        starts_min = starts_s / 60.0
        ends_min = (starts_s + durs_s) / 60.0
        mid_min = (starts_min + ends_min) / 2.0
        sqrt_w = np.sqrt(durs_s / durs_s.sum() * n_frames)       # duration weighting
        basis = _SRTM2Basis(ref_tac, mid_min, starts_min, ends_min, _FINE_DT_S / 60.0)

        Y_all = pet[valid_mask].astype(np.float64)               # (nv, nt)
        del pet

        # ---- k2' ------------------------------------------------------------
        k2p_lo, k2p_hi = bounds["k2_prime"]
        k2p_info = {}
        if k2_prime is not None:
            k2p = float(k2_prime)
            if not np.isfinite(k2p) or k2p <= 0:
                raise ValueError("k2_prime must be a positive number in 1/min.")
            if not (k2p_lo <= k2p <= k2p_hi):
                raise ValueError(
                    f"k2_prime={k2p} 1/min is outside bounds {bounds['k2_prime']}. "
                    "k2_prime must be supplied in 1/min (not 1/s)."
                )
            k2p_method = "user-supplied"
            k2p_info = {"converged": None}
            logger.info(f"Using supplied k2' = {k2p:.5f} 1/min")
        else:
            logger.info("Estimating global k2' (subsample global SRTM2 fit)...")
            rng = np.random.default_rng(_RANDOM_SEED)
            vm = Y_all.mean(axis=1)
            cand = np.flatnonzero(vm >= np.median(vm))           # higher-signal half
            if cand.size > _K2P_SAMPLE_SIZE:
                cand = rng.choice(cand, _K2P_SAMPLE_SIZE, replace=False)
            if initial_values and "k2_prime" in initial_values:
                iv = float(initial_values["k2_prime"])
                if not (k2p_lo <= iv <= k2p_hi):
                    raise ValueError("initial_values['k2_prime'] is outside k2_prime bounds.")
                k2p_info["initial_value_supplied"] = iv
            k2p, est = _estimate_k2p(Y_all[cand], sqrt_w, basis, bounds["k2a"],
                                     bounds["k2_prime"])
            k2p_info.update(est)
            k2p_info["n_voxels_used"] = int(cand.size)
            k2p_method = ("global SRTM2: single k2' minimising summed mean-normalised "
                          "weighted residuals of voxelwise SRTM2 basis-function fits over a "
                          "random subsample of the higher-signal half of analysis voxels "
                          "(bounded 1-D search)")
            if est["at_bound"]:
                warn_list.append("Estimated k2' lies at a bound; consider widening bounds.")
            if not est["converged"]:
                warn_list.append("k2' optimiser did not report convergence.")
            logger.info(f"Estimated k2' = {k2p:.5f} 1/min")

        # ---- voxelwise fit --------------------------------------------------
        logger.info(f"Fitting SRTM2 in {n_attempted} voxels...")
        k2a_grid = np.geomspace(bounds["k2a"][0], bounds["k2a"][1], _N_K2A_GRID)
        Bw = basis.build(k2a_grid, k2p) * sqrt_w[None, :]
        den = np.einsum("ij,ij->i", Bw, Bw)

        nv = Y_all.shape[0]
        dvr_vals = np.full(nv, np.nan, dtype=np.float32)
        ok_all = np.zeros(nv, dtype=bool)
        edge_all = np.zeros(nv, dtype=bool)
        nrmse = np.full(nv, np.nan, dtype=np.float64)
        for s in range(0, nv, _CHUNK):
            e = min(s + _CHUNK, nv)
            dvr, r1, k2a_h, sse, yy, ok, edge = _solve_chunk(
                Y_all[s:e], sqrt_w, Bw, den, k2a_grid, k2p, bounds["R1"])
            dvr_vals[s:e] = dvr
            ok_all[s:e] = ok
            edge_all[s:e] = edge
            with np.errstate(invalid="ignore", divide="ignore"):
                nrmse[s:e] = np.where(ok, np.sqrt(sse / n_frames) /
                                      np.sqrt(yy / n_frames), np.nan)
            if verbose and (e // _CHUNK) % 10 == 0:
                logger.info(f"  {e}/{nv} voxels")

        n_ok = int(ok_all.sum())
        n_fail = n_attempted - n_ok
        if n_ok == 0:
            raise RuntimeError("SRTM2 fitting failed in all voxels.")
        if n_fail > 0.2 * n_attempted:
            warn_list.append(f"{100 * n_fail / n_attempted:.1f}% of voxels failed to fit.")
        n_edge = int(edge_all.sum())
        if n_edge > 0.05 * n_ok:
            warn_list.append(
                f"{100 * n_edge / n_ok:.1f}% of fits hit the k2a grid edge; "
                "consider adjusting k2a bounds.")

        # ---- assemble DVR image (NaN = invalid / failed) -------------------
        dvr_img = np.full(spatial, np.nan, dtype=np.float32)
        dvr_img[valid_mask] = dvr_vals
        hdr = pet_img.header.copy()
        hdr.set_data_dtype(np.float32)
        out_img = nib.Nifti1Image(dvr_img, pet_img.affine, header=hdr)
        out_img.header.set_zooms(pet_img.header.get_zooms()[:3])
        out_img.header.set_slope_inter(None, None)
        out_img.header["descrip"] = b"SRTM2 DVR (dimensionless); NaN = not fitted"
        nib.save(out_img, str(paths["dvr"]))

        # ---- reference TAC TSV ---------------------------------------------
        if save_reference_tac:
            with open(paths["reference_tac"], "w") as fh:
                fh.write("frame\tframe_start_s\tframe_duration_s\tframe_reference_time_s\t"
                         "reference_mean_activity_bq_ml\treference_sd_bq_ml\n")
                for i in range(n_frames):
                    fh.write(f"{i + 1}\t{starts_s[i]:.4f}\t{durs_s[i]:.4f}\t"
                             f"{reftimes_s[i]:.4f}\t{ref_tac[i]:.6g}\t{ref_sd[i]:.6g}\n")

        # ---- diagnostics TSV ------------------------------------------------
        diag = [
            ("n_voxels_attempted", n_attempted),
            ("n_successful_fits", n_ok),
            ("n_failed_fits", n_fail),
            ("percent_successful_fits", f"{100.0 * n_ok / n_attempted:.3f}"),
            ("n_fits_at_k2a_grid_edge", n_edge),
            ("normalised_rmse_median", f"{np.nanmedian(nrmse):.5g}"),
            ("normalised_rmse_mean", f"{np.nanmean(nrmse):.5g}"),
            ("normalised_rmse_p95", f"{np.nanpercentile(nrmse, 95):.5g}"),
            ("dvr_median", f"{np.nanmedian(dvr_vals):.5g}"),
            ("k2_prime_per_min", f"{k2p:.6g}"),
            ("k2_prime_method", k2p_method),
            ("k2_prime_optimiser_converged", k2p_info.get("converged")),
            ("n_reference_voxels", n_ref),
            ("n_warnings", len(warn_list)),
        ]
        diag += [(f"warning_{i + 1}", w) for i, w in enumerate(warn_list)]
        if save_fit_diagnostics:
            with open(paths["fit_diagnostics"], "w") as fh:
                fh.write("metric\tvalue\n")
                for k, v in diag:
                    fh.write(f"{k}\t{v}\n")

        # ---- JSON sidecar ---------------------------------------------------
        if save_json:
            sidecar = {
                "Description": "Voxelwise distribution volume ratio (DVR) from SRTM2.",
                "Units": "unitless (dimensionless ratio)",
                "InvalidVoxelValue": "NaN (outside mask or fit failed; never set to 1)",
                "Model": {
                    "Name": "SRTM2",
                    "Implementation": "In-house NumPy/SciPy basis-function solver "
                                      "(NiftyPAD not used)",
                    "FrameIntegrated": True,
                    "FineGridStep_s": _FINE_DT_S,
                    "Weighting": "frame duration",
                    "Equations": {
                        "operational": "C_T(t) = R1*[C_R(t) + (k2' - k2a) * "
                                       "(C_R conv exp(-k2a*t))]",
                        "R1": "K1/K1'",
                        "k2": "R1 * k2'",
                        "k2a": "k2 / (1 + BP_ND)",
                        "BP_ND": "k2/k2a - 1",
                        "DVR": "k2/k2a = BP_ND + 1 = R1*k2'/k2a",
                    },
                    "ParameterDefinitions": {
                        "R1": "relative delivery (estimated per voxel, not saved)",
                        "k2_prime": "reference-region efflux rate, global, 1/min",
                        "k2": "target efflux rate = R1*k2' (derived, not saved)",
                        "k2a": "apparent target efflux, 1/min (per voxel, not saved)",
                        "BP_ND": "intermediate, not saved",
                        "DVR": "output",
                    },
                    "RateConstantUnits": "1/min",
                    "ReferenceTAC_t0": "assumed 0 at t=0 (linear interpolation from "
                                       "frame mid-times)",
                },
                "ReferenceRegion": {
                    "Name": "centrum semiovale",
                    "MaskPath": str(reference_region_mask),
                    "NValidVoxels": n_ref,
                    "Note": "Mask provenance (e.g. published UCB-J CS_AAL) must be "
                            "documented by the user; not validated here.",
                },
                "K2Prime": {"Value_per_min": k2p, "Method": k2p_method, "Details": k2p_info},
                "AnalysisMask": mask_source,
                "FitConfiguration": {
                    "Bounds": bounds,
                    "K2aGridPoints": _N_K2A_GRID,
                    "K2aGridSpacing": "log",
                    "RandomSeed": _RANDOM_SEED,
                    "NumThreads": num_threads,
                    "FailureHandling": "NaN",
                },
                "FrameTiming": {
                    "FrameTimesStart_s": starts_s,
                    "FrameDuration_s": durs_s,
                    "FrameReferenceTime_s": reftimes_s,
                },
                "DecayHandling": {"Mode": decay_handling, **meta_info,
                                  "Note": "Validated only; no decay correction applied."},
                "Warnings": warn_list,
                "Provenance": {
                    "PETFile": str(pet_file),
                    "JSONFile": str(json_file),
                    "ReferenceMaskFile": str(reference_region_mask),
                    "BrainMaskFile": str(brain_mask) if brain_mask else None,
                    "Software": {
                        "python": sys.version.split()[0],
                        "platform": platform.platform(),
                        "numpy": np.__version__,
                        "nibabel": nib.__version__,
                        "scipy": __import__("scipy").__version__,
                    },
                },
            }
            with open(paths["json"], "w") as fh:
                json.dump(_jsonable(sidecar), fh, indent=2)

        for w in warn_list:
            logger.warning(f"WARNING: {w}")
        logger.info(f"Done. {n_ok}/{n_attempted} voxels fitted. DVR -> {paths['dvr']}")
        return {k: str(v) for k, v in paths.items()
                if (k != "reference_tac" or save_reference_tac)
                and (k != "fit_diagnostics" or save_fit_diagnostics)
                and (k != "json" or save_json)}
    finally:
        if ctx is not None:
            ctx.unregister() if hasattr(ctx, "unregister") else None


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="Perform dynamic kinetic modeling on 4D PET data.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # ---------------------------------------------------------
    # Input / output
    # ---------------------------------------------------------
    io_group = parser.add_argument_group("Input / output")

    io_group.add_argument(
        "--pet-file",
        required=True,
        help="Path to the 4D PET NIfTI file.",
    )

    io_group.add_argument(
        "--json-file",
        default=None,
        help="Path to the PET metadata JSON file.",
    )

    io_group.add_argument(
        "--output-dir",
        default=None,
        help="Output directory.",
    )

    # ---------------------------------------------------------
    # Kinetic model
    # ---------------------------------------------------------
    model_group = parser.add_argument_group("Kinetic model")

    model_group.add_argument(
        "--model",
        type=str,
        default="SRTM2",
        choices=["SRTM", "SRTM2", "Logan", "MRTM2"],
        help="Kinetic modeling method.",
    )

    # ---------------------------------------------------------
    # Reference and analysis masks
    # ---------------------------------------------------------
    mask_group = parser.add_argument_group("Reference and analysis masks")

    mask_group.add_argument(
        "--reference-region-mask",
        default=None,
        help="Path to the reference region mask.",
    )

    mask_group.add_argument(
        "--brain-mask",
        default=None,
        help="Path to the brain analysis mask.",
    )

    # ---------------------------------------------------------
    # SRTM2 parameters
    # ---------------------------------------------------------
    srtm_group = parser.add_argument_group("SRTM2 parameters")

    srtm_group.add_argument(
        "--k2-prime",
        type=float,
        default=None,
        help="Fixed reference-region efflux rate constant (k2').",
    )

    srtm_group.add_argument(
        "--parameter-bounds",
        type=json.loads,
        default=None,
        help='Parameter bounds as a JSON dictionary. Example: '
             '\'{"R1": [0.1, 3.0], "k2": [0.01, 1.0]}\'',
    )

    srtm_group.add_argument(
        "--initial-values",
        type=json.loads,
        default=None,
        help='Initial parameter values as a JSON dictionary. Example: '
             '\'{"R1": 1.0, "k2": 0.1}\'',
    )

    # ---------------------------------------------------------
    # Computation
    # ---------------------------------------------------------
    computation_group = parser.add_argument_group("Computation")

    computation_group.add_argument(
        "--num-threads",
        type=int,
        default=4,
        help="Number of CPU threads.",
    )

    # ---------------------------------------------------------
    # Outputs
    # ---------------------------------------------------------
    output_group = parser.add_argument_group("Outputs")

    output_group.add_argument(
        "--output-parameter",
        type=str,
        default="DVR",
        help="Primary kinetic parameter to save.",
    )

    output_group.add_argument(
        "--save-reference-tac",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Save the reference tissue time-activity curve.",
    )

    output_group.add_argument(
        "--save-fit-diagnostics",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Save model fitting diagnostics.",
    )

    output_group.add_argument(
        "--save-json",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Save output metadata JSON.",
    )

    # ---------------------------------------------------------
    # Data handling
    # ---------------------------------------------------------
    data_group = parser.add_argument_group("Data handling")

    data_group.add_argument(
        "--decay-handling",
        type=str,
        default="validate_only",
        choices=["validate_only", "correct", "ignore"],
        help="Radioactive decay handling strategy.",
    )

    # ---------------------------------------------------------
    # Verbosity
    # ---------------------------------------------------------
    parser.add_argument(
        "--verbose",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Enable verbose output.",
    )

    return parser


def main():
    parser = build_arg_parser()
    args = parser.parse_args()

    dynamic_kinetic_modeling(
        pet_file=args.pet_file,
        json_file=args.json_file,
        output_dir=args.output_dir,
        model=args.model,
        reference_region_mask=args.reference_region_mask,
        brain_mask=args.brain_mask,
        k2_prime=args.k2_prime,
        parameter_bounds=args.parameter_bounds,
        initial_values=args.initial_values,
        num_threads=args.num_threads,
        output_parameter=args.output_parameter,
        save_reference_tac=args.save_reference_tac,
        save_fit_diagnostics=args.save_fit_diagnostics,
        save_json=args.save_json,
        decay_handling=args.decay_handling,
        verbose=args.verbose,
    )


if __name__ == "__main__":
    main()
