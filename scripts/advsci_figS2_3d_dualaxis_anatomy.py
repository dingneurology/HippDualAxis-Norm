#!/usr/bin/env python3
"""
Render ADNI-sourced FreeSurfer v8.2.0 3D Glass-Brain & High-Resolution
Dual-Axis (HBT) Hippocampal Anatomy Atlas + 3D Hero Renders for Wiley Advanced Science:
  1. AdvSci_FigS2_3D_DualAxis_Anatomy.{pdf,png}  (SI Landscape Atlas: silky frosted-glass
     3D Glass-Brain + Bilateral 3D Dual-Axis Subfields + Left HBT Long-Axis +
     0.333 mm Light-Theme HBT Multiplanar Slices, zero title/subtitle overlap)
  2. hero_toc_glassbrain_3d.png                  (Transparent 600-dpi 3D ADNI Glass-Brain +
     Sculptural 3D Long-Axis Hippocampus for 55x50 mm ToC Graphic)
  3. hero_overview_glassbrain_3d.png             (Transparent 600-dpi 3D ADNI Glass-Brain +
     Sculptural 3D Long-Axis Hippocampus for 4:5 Graphical Abstract Overview Tier 1)

Source: De-identified representative ADNI cognitively normal participant (development cohort;
zero subject identifiers printed in any artwork).
"""

from __future__ import annotations

import os
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy import sparse
from scipy.ndimage import gaussian_filter, binary_erosion, binary_closing, binary_fill_holes
from skimage.measure import marching_cubes

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_cache_adni3d")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import FancyBboxPatch
from matplotlib.gridspec import GridSpec

SCRATCH_ADNI = Path(os.environ.get("ADNI_FS82_SUBJECT_DIR", "./representative_adni_cn_fs82"))
MRI_DIR      = SCRATCH_ADNI / "mri"
SURF_DIR     = SCRATCH_ADNI / "surf"
FIG_DIR      = Path(os.environ.get("ADVSCI_FIG_DIR", "./figures"))
GA_DIR       = Path(os.environ.get("ADVSCI_GA_DIR", "./graphical_abstract"))
HERO_DIR     = GA_DIR / "hero_3d_adni"
HERO_DIR.mkdir(parents=True, exist_ok=True)

# FreeSurfer v8.2.0 True HBT Dual-Axis Label Definitions (verified vs hippoSfVolumes.txt)
DUAL_AXIS_GROUPS = [
    ("CA1–Subiculum (head)",   {237, 235}, "#3B7DD8"),
    ("CA1–Subiculum (body)",   {238, 236}, "#2558B0"),
    ("Presubiculum (head)",    {233},      "#C85A32"),
    ("Presubiculum (body)",    {234},      "#E08448"),
    ("CA4–DG (head)",          {241, 243}, "#149084"),
    ("CA4–DG (body)",          {242, 244}, "#0F766E"),
    ("Hippocampal tail",       {226},      "#1E3A8A"),
    ("CA3 (head/body)",        {239, 240}, "#64C2B1"),
    ("Molecular layer",        {245, 246}, "#E5AE62"),
    ("Fimbria",                {212},      "#E8D474"),
    ("HATA",                   {211},      "#82C088"),
    ("Parasubiculum (Ctrl)",   {203},      "#D982AE"),
]

HBT_ATLAS_SPEC = [
    ("Head", {232}, "#C85A32"),
    ("Body", {231}, "#0F766E"),
    ("Tail", {226}, "#1D4ED8"),
]

HBT_HERO_SPEC = [
    ("Head", {232}, "#D46427"),
    ("Body", {231}, "#3B7ED0"),
    ("Tail", {226}, "#1D46A8"),
]

AMYG_IDS = {7001, 7003, 7005, 7006, 7007, 7008, 7009, 7010, 7015}
ALL_HIPPO_IDS = set().union(*(ids for _, ids, _ in DUAL_AXIS_GROUPS))


def hex_to_rgb(hx: str) -> np.ndarray:
    return np.array([int(hx[i:i+2], 16) / 255.0 for i in (1, 3, 5)], dtype=np.float32)


def taubin_smooth(verts: np.ndarray, faces: np.ndarray, lamb: float = 0.5, nu: float = -0.53, iterations: int = 12) -> np.ndarray:
    n = len(verts)
    i0, i1, i2 = faces[:, 0], faces[:, 1], faces[:, 2]
    rows = np.concatenate([i0, i1, i1, i2, i2, i0])
    cols = np.concatenate([i1, i0, i2, i1, i0, i2])
    A = sparse.coo_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(n, n)).tocsr()
    A.sum_duplicates()
    A.data[:] = 1.0
    deg = np.asarray(A.sum(axis=1)).ravel()
    inv_deg = np.where(deg > 0, 1.0 / np.maximum(deg, 1.0), 0.0).astype(np.float32)
    W = sparse.diags(inv_deg) @ A
    v = verts.astype(np.float32).copy()
    for _ in range(iterations):
        v = v + lamb * (W @ v - v)
        v = v + nu * (W @ v - v)
    return v


def fix_outward_normals(verts: np.ndarray, faces: np.ndarray) -> np.ndarray:
    v0 = verts[faces[:, 0]]
    v1 = verts[faces[:, 1]]
    v2 = verts[faces[:, 2]]
    signed_vol = np.sum(np.einsum("ij,ij->i", v0, np.cross(v1, v2))) / 6.0
    if signed_vol < 0:
        return faces[:, [0, 2, 1]].copy()
    return faces


def extract_smooth_mesh(vol_mask: np.ndarray, affine: np.ndarray, sigma: float = 0.85,
                        level: float = 0.42, taubin_iters: int = 12, step_size: int = 2):
    if not np.any(vol_mask):
        return None
    pad = 3
    padded = np.pad(vol_mask.astype(np.float32), pad, mode="constant", constant_values=0.0)
    smooth = gaussian_filter(padded, sigma=sigma)
    if smooth.max() < level:
        return None
    verts, faces, _, _ = marching_cubes(smooth, level=level, step_size=step_size)
    verts = verts - pad
    verts_ras = nib.affines.apply_affine(affine, verts).astype(np.float32)
    faces = faces.astype(np.int32)
    verts_ras = taubin_smooth(verts_ras, faces, lamb=0.5, nu=-0.53, iterations=taubin_iters)
    faces = fix_outward_normals(verts_ras, faces)
    return verts_ras, faces


def build_frosted_glass_cortex(pial_path: Path, grid_mm: float = 2.0, close_iters: int = 3,
                               blur_sigma: float = 2.4, step_size: int = 2, taubin_iters: int = 16):
    """
    Build a silky, frosted-glass cerebral hemisphere envelope in native scanner RAS space
    from FreeSurfer pial vertices (voxelized outer envelope -> morphological closing + hole fill
    -> Gaussian blur -> marching cubes -> Taubin smoothing). Eliminates sulcal micro-crinkles
    for museum-grade glass-brain aesthetics!
    """
    verts_tkr, _, meta = nib.freesurfer.read_geometry(str(pial_path), read_metadata=True)
    cras = meta.get("cras", np.zeros(3, dtype=np.float32))
    verts = (verts_tkr + cras).astype(np.float32)

    pad_mm = 12.0
    mn = verts.min(axis=0) - pad_mm
    mx = verts.max(axis=0) + pad_mm
    shape = tuple(np.ceil((mx - mn) / grid_mm).astype(int) + 1)

    ijk = np.round((verts - mn) / grid_mm).astype(int)
    mask = np.zeros(shape, dtype=bool)
    mask[ijk[:, 0], ijk[:, 1], ijk[:, 2]] = True
    # Close small gaps between pial samples & fill interior solid hemisphere
    mask = binary_closing(mask, iterations=close_iters)
    mask = binary_fill_holes(mask)

    smooth = gaussian_filter(mask.astype(np.float32), sigma=blur_sigma)
    v_mc, f_mc, _, _ = marching_cubes(smooth, level=0.45, step_size=step_size)
    verts_ras = (mn + v_mc * grid_mm).astype(np.float32)
    faces = f_mc.astype(np.int32)
    verts_ras = taubin_smooth(verts_ras, faces, lamb=0.5, nu=-0.53, iterations=taubin_iters)
    faces = fix_outward_normals(verts_ras, faces)
    return verts_ras, faces


def collect_meshes(img_can, spec, include_amyg: bool = False, step_size: int = 2):
    data = np.asarray(img_can.dataobj)
    affine = img_can.affine
    items = []
    for name, id_set, hx in spec:
        mask = np.isin(data, list(id_set))
        res = extract_smooth_mesh(mask, affine, sigma=0.85, level=0.42, taubin_iters=12, step_size=step_size)
        if res is not None:
            items.append((name, res[0], res[1], hex_to_rgb(hx), 1.0, "solid"))
    if include_amyg:
        amyg_mask = np.isin(data, list(AMYG_IDS))
        res = extract_smooth_mesh(amyg_mask, affine, sigma=1.1, level=0.45, taubin_iters=14, step_size=step_size)
        if res is not None:
            items.append(("Amygdala", res[0], res[1], np.array([0.76, 0.83, 0.92], dtype=np.float32), 0.24, "glass_amyg"))
    return items


def rotation_matrix(azim_deg: float, elev_deg: float) -> np.ndarray:
    az = np.deg2rad(azim_deg)
    el = np.deg2rad(elev_deg)
    Rz = np.array([
        [ np.cos(az), -np.sin(az), 0.0],
        [ np.sin(az),  np.cos(az), 0.0],
        [ 0.0,         0.0,        1.0],
    ], dtype=np.float32)
    Rx = np.array([
        [1.0,  0.0,         0.0       ],
        [0.0,  np.cos(el), -np.sin(el)],
        [0.0,  np.sin(el),  np.cos(el)],
    ], dtype=np.float32)
    B = np.array([
        [1.0,  0.0, 0.0],
        [0.0,  0.0, 1.0],
        [0.0, -1.0, 0.0],
    ], dtype=np.float32)
    return Rx @ B @ Rz


def render_scene(ax, mesh_items, azim_deg: float, elev_deg: float, pad_frac: float = 0.10,
                 bg_color: str | None = "#F8FAFC", border_color: str | None = "#E2E8F0",
                 glass_alpha_base: float = 0.04, glass_alpha_rim: float = 0.30,
                 hippo_scale_boost: float = 1.0, hippo_y_shift: float = 0.0):
    R = rotation_matrix(azim_deg, elev_deg)

    all_v = np.vstack([v for _, v, _, _, _, _ in mesh_items])
    center = 0.5 * (all_v.min(axis=0) + all_v.max(axis=0))

    opaque_verts_list = [v for _, v, _, _, _, kind in mesh_items if kind == "solid"]
    hippo_center = 0.5 * (np.vstack(opaque_verts_list).min(axis=0) + np.vstack(opaque_verts_list).max(axis=0)) if opaque_verts_list else center

    key_dir = np.array([0.45, 0.65, 0.62], dtype=np.float32); key_dir /= np.linalg.norm(key_dir)
    fill_dir = np.array([-0.68, 0.20, 0.70], dtype=np.float32); fill_dir /= np.linalg.norm(fill_dir)
    rim_dir = np.array([0.05, 0.75, -0.66], dtype=np.float32); rim_dir /= np.linalg.norm(rim_dir)
    view_dir = np.array([0.0, 0.0, 1.0], dtype=np.float32)
    half_key = key_dir + view_dir; half_key /= np.linalg.norm(half_key)

    back_polys, back_depths, back_colors = [], [], []
    solid_polys, solid_depths, solid_colors = [], [], []
    front_polys, front_depths, front_colors = [], [], []
    all_xy = []

    for _, verts, faces, base_rgb, alpha, kind in mesh_items:
        v_use = verts
        if kind == "solid":
            if abs(hippo_scale_boost - 1.0) > 1e-4:
                v_use = hippo_center + (v_use - hippo_center) * hippo_scale_boost
            if abs(hippo_y_shift) > 1e-4:
                v_use = v_use + np.array([0.0, 0.0, hippo_y_shift], dtype=np.float32)
        v_cam = (v_use - center) @ R.T
        tris = v_cam[faces]

        e1 = tris[:, 1] - tris[:, 0]
        e2 = tris[:, 2] - tris[:, 0]
        fn = np.cross(e1, e2)
        norms = np.linalg.norm(fn, axis=1, keepdims=True)
        valid = norms[:, 0] > 1e-8
        tris = tris[valid]
        fn = fn[valid] / norms[valid]
        if len(tris) == 0:
            continue

        all_xy.append(tris[:, :, :2].reshape(-1, 2))
        depths = tris[:, :, 2].mean(axis=1)

        if kind == "glass_cortex":
            front = fn[:, 2] > 0.0
            tris_f, fn_f, dep_f = tris[front], fn[front], depths[front]
            back = ~front
            if np.any(back):
                tris_b, fn_b, dep_b = tris[back], -fn[back], depths[back]
                fres_b = np.power(1.0 - np.clip(fn_b[:, 2], 0.0, 1.0), 2.2)
                col_b = np.clip(base_rgb[None, :] * (0.90 + 0.10 * np.clip(fn_b @ key_dir, 0, 1)[:, None]), 0, 1)
                alp_b = np.clip(0.055 + 0.14 * fres_b, 0.0, 0.28)[:, None]
                back_polys.append(tris_b[:, :, :2])
                back_depths.append(dep_b)
                back_colors.append(np.concatenate([col_b, alp_b], axis=1))
            if len(tris_f) > 0:
                fres = np.power(1.0 - np.clip(fn_f[:, 2], 0.0, 1.0), 2.4)
                diff_k = np.clip(fn_f @ key_dir, 0.0, 1.0)
                spec = np.power(np.clip(fn_f @ half_key, 0.0, 1.0), 24.0)
                col_f = np.clip(
                    base_rgb[None, :] * (0.76 + 0.22 * diff_k[:, None])
                    + np.array([0.78, 0.86, 0.96], dtype=np.float32)[None, :] * (0.28 * fres[:, None])
                    + np.array([1.0, 1.0, 1.0], dtype=np.float32)[None, :] * (0.16 * spec[:, None]),
                    0.0, 1.0,
                )
                alp_f = np.clip(glass_alpha_base + glass_alpha_rim * fres, 0.0, 0.50)[:, None]
                front_polys.append(tris_f[:, :, :2])
                front_depths.append(dep_f)
                front_colors.append(np.concatenate([col_f, alp_f], axis=1))
        else:
            front = fn[:, 2] > -0.05
            tris = tris[front]
            fn = fn[front]
            depths = depths[front]
            if len(tris) == 0:
                continue
            flip = fn[:, 2] < 0
            fn[flip] *= -1.0
            diff_key = np.clip(fn @ key_dir, 0.0, 1.0)
            diff_fill = np.clip(fn @ fill_dir, 0.0, 1.0)
            spec = np.power(np.clip(fn @ half_key, 0.0, 1.0), 28.0)
            rim = np.power(1.0 - np.clip(fn[:, 2], 0.0, 1.0), 2.4) * np.clip(fn @ rim_dir + 0.5, 0.0, 1.0)
            hemi_amb = 0.28 + 0.12 * np.clip(fn[:, 1], -1.0, 1.0)
            lit = (
                base_rgb[None, :] * (hemi_amb[:, None] + 0.60 * diff_key[:, None] + 0.24 * diff_fill[:, None])
                + np.array([1.0, 0.99, 0.97], dtype=np.float32)[None, :] * (0.22 * spec[:, None])
                + np.array([0.86, 0.92, 1.0], dtype=np.float32)[None, :] * (0.10 * rim[:, None])
            )
            lit = np.clip(lit, 0.0, 1.0)
            rgba = np.concatenate([lit, np.full((len(lit), 1), alpha, dtype=np.float32)], axis=1)
            if kind == "solid":
                solid_polys.append(tris[:, :, :2])
                solid_depths.append(depths)
                solid_colors.append(rgba)
            else:
                front_polys.append(tris[:, :, :2])
                front_depths.append(depths)
                front_colors.append(rgba)

    ax.set_facecolor("none" if bg_color is None else bg_color)

    if back_polys:
        bp, bd, bc = np.concatenate(back_polys), np.concatenate(back_depths), np.concatenate(back_colors)
        ob = np.argsort(bd)
        ax.add_collection(PolyCollection(bp[ob], facecolors=bc[ob], edgecolors="none", antialiaseds=True))

    if solid_polys:
        sp, sd, sc = np.concatenate(solid_polys), np.concatenate(solid_depths), np.concatenate(solid_colors)
        os_ = np.argsort(sd)
        ax.add_collection(PolyCollection(sp[os_], facecolors=sc[os_], edgecolors="face", antialiaseds=True, linewidths=0.14))

    if front_polys:
        fp, fd, fc = np.concatenate(front_polys), np.concatenate(front_depths), np.concatenate(front_colors)
        of = np.argsort(fd)
        ax.add_collection(PolyCollection(fp[of], facecolors=fc[of], edgecolors="none", antialiaseds=True))

    xy = np.concatenate(all_xy, axis=0)
    xmin, ymin = xy.min(axis=0)
    xmax, ymax = xy.max(axis=0)
    dx, dy = xmax - xmin, ymax - ymin
    ax.set_xlim(xmin - dx * pad_frac, xmax + dx * pad_frac)
    ax.set_ylim(ymin - dy * pad_frac, ymax + dy * pad_frac)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values():
        if border_color is None:
            spine.set_visible(False)
        else:
            spine.set_color(border_color)
            spine.set_linewidth(0.9)


def add_scale_bar(ax, length_mm: float = 10.0, label: str = "10 mm", loc: str = "bl"):
    ax.figure.canvas.draw()
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    if loc == "bl":
        bx = x0 + 0.05 * (x1 - x0)
        by = y0 + 0.11 * (y1 - y0)
    elif loc == "bc":
        bx = 0.5 * (x0 + x1) - length_mm / 2.0
        by = y0 + 0.08 * (y1 - y0)
    else:
        bx = x1 - 0.05 * (x1 - x0) - length_mm
        by = y0 + 0.11 * (y1 - y0)
    ax.plot([bx, bx + length_mm], [by, by], color="#334155", lw=1.9, solid_capstyle="round")
    ax.text(bx + length_mm / 2.0, by + 0.025 * (y1 - y0), label,
            color="#334155", fontsize=7.6, fontweight="bold", ha="center", va="bottom")


def normalize_mri(vol: np.ndarray) -> np.ndarray:
    pos = vol[vol > 0]
    lo, hi = np.percentile(pos, [1.5, 99.2])
    return np.clip((vol - lo) / max(hi - lo, 1e-6), 0.0, 1.0)


def build_hires_left_hbt(norm_can, lh_full_can):
    data = np.asarray(lh_full_can.dataobj)
    mask = np.isin(data, list(ALL_HIPPO_IDS))
    ijk = np.argwhere(mask)
    xyz = nib.affines.apply_affine(lh_full_can.affine, ijk)
    pad = np.array([8.0, 9.0, 9.0])
    mn = xyz.min(axis=0) - pad
    mx = xyz.max(axis=0) + pad
    vox = np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])
    shape = tuple(np.ceil((mx - mn) / vox).astype(int) + 1)
    aff = np.diag([vox[0], vox[1], vox[2], 1.0])
    aff[:3, 3] = mn
    ref_img = nib.Nifti1Image(np.zeros(shape, dtype=np.float32), aff)

    mri_hi = normalize_mri(np.asarray(resample_from_to(norm_can, ref_img, order=3).dataobj, dtype=np.float32))
    seg_hi = np.asarray(resample_from_to(lh_full_can, ref_img, order=0).dataobj).astype(np.int32)
    seg_hi = np.where(np.isin(seg_hi, list(ALL_HIPPO_IDS)), seg_hi, 0)
    return mri_hi, seg_hi, aff


def make_dualaxis_overlay_rgba(seg2d: np.ndarray, alpha_fill: float = 0.74, alpha_edge: float = 0.96) -> np.ndarray:
    h, w = seg2d.shape
    rgba = np.zeros((h, w, 4), dtype=np.float32)
    for _, id_set, hx in DUAL_AXIS_GROUPS:
        mask = np.isin(seg2d, list(id_set))
        if not np.any(mask):
            continue
        r, g, b = hex_to_rgb(hx)
        eroded = binary_erosion(mask, iterations=1)
        edge = mask & (~eroded)
        rgba[eroded, 0] = r; rgba[eroded, 1] = g; rgba[eroded, 2] = b; rgba[eroded, 3] = alpha_fill
        rgba[edge, 0] = min(1.0, r * 1.12 + 0.06)
        rgba[edge, 1] = min(1.0, g * 1.12 + 0.06)
        rgba[edge, 2] = min(1.0, b * 1.12 + 0.06)
        rgba[edge, 3] = alpha_edge
    return rgba


def fit_window_2d(c0, c1, r0, r1, max_c, max_r, target_aspect: float):
    w = c1 - c0
    h = r1 - r0
    cc = 0.5 * (c0 + c1)
    rc = 0.5 * (r0 + r1)
    if w / max(h, 1) < target_aspect:
        w = int(round(h * target_aspect))
    else:
        h = int(round(w / target_aspect))
    nc0 = max(0, int(round(cc - w / 2)))
    nc1 = min(max_c, nc0 + w)
    nc0 = max(0, nc1 - w)
    nr0 = max(0, int(round(rc - h / 2)))
    nr1 = min(max_r, nr0 + h)
    nr0 = max(0, nr1 - h)
    return nc0, nc1, nr0, nr1


def main():
    print("Loading ADNI FreeSurfer v8.2.0 MRI volumes and pial surfaces...")
    norm_can    = nib.as_closest_canonical(nib.load(str(MRI_DIR / "norm.mgz")))
    lh_full_can = nib.as_closest_canonical(nib.load(str(MRI_DIR / "lh.hippoAmygLabels.mgz")))
    rh_full_can = nib.as_closest_canonical(nib.load(str(MRI_DIR / "rh.hippoAmygLabels.mgz")))
    lh_hbt_can  = nib.as_closest_canonical(nib.load(str(MRI_DIR / "lh.hippoAmygLabels.HBT.mgz")))
    rh_hbt_can  = nib.as_closest_canonical(nib.load(str(MRI_DIR / "rh.hippoAmygLabels.HBT.mgz")))

    print("Building silky frosted-glass cerebral cortex envelopes...")
    lh_pial_v, lh_pial_f = build_frosted_glass_cortex(SURF_DIR / "lh.pial", grid_mm=2.0, close_iters=3, blur_sigma=2.4, step_size=2, taubin_iters=16)
    rh_pial_v, rh_pial_f = build_frosted_glass_cortex(SURF_DIR / "rh.pial", grid_mm=2.0, close_iters=3, blur_sigma=2.4, step_size=2, taubin_iters=16)
    print(f"  Silky frosted glass cortex faces: LH={len(lh_pial_f):,}, RH={len(rh_pial_f):,}")

    cortex_rgb = np.array([0.82, 0.88, 0.95], dtype=np.float32)
    lh_glass = ("LH_cortex", lh_pial_v, lh_pial_f, cortex_rgb, 0.14, "glass_cortex")
    rh_glass = ("RH_cortex", rh_pial_v, rh_pial_f, cortex_rgb, 0.14, "glass_cortex")

    print("Extracting Taubin-smoothed 0.333 mm dual-axis hippocampal meshes...")
    lh_dual_meshes = collect_meshes(lh_full_can, DUAL_AXIS_GROUPS, include_amyg=True, step_size=2)
    rh_dual_meshes = collect_meshes(rh_full_can, DUAL_AXIS_GROUPS, include_amyg=True, step_size=2)
    bi_dual_meshes = lh_dual_meshes + rh_dual_meshes

    lh_hbt_atlas  = collect_meshes(lh_hbt_can, HBT_ATLAS_SPEC, include_amyg=True, step_size=2)
    rh_hbt_atlas  = collect_meshes(rh_hbt_can, HBT_ATLAS_SPEC, include_amyg=False, step_size=2)
    lh_hbt_noamyg = [m for m in lh_hbt_atlas if m[5] == "solid"]
    bi_hbt_atlas  = lh_hbt_noamyg + rh_hbt_atlas

    lh_hbt_hero   = collect_meshes(lh_hbt_can, HBT_HERO_SPEC, include_amyg=False, step_size=1)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })

    # ==========================================================================
    # PART 1: SI FIGURE S2 (Landscape 14.4 x 9.3 in — Zero Title Overlap!)
    # ==========================================================================
    print("Rendering polished SI Figure S2...")
    fig = plt.figure(figsize=(14.4, 9.3), dpi=300, facecolor="#FFFFFF")
    gs = GridSpec(
        3, 15, figure=fig,
        height_ratios=[1.22, 0.92, 0.30],
        hspace=0.28, wspace=0.20,
        left=0.020, right=0.980, top=0.925, bottom=0.020,
    )
    panel_bg = "#F8FAFC"

    def style_panel(ax, title: str, subtitle: str = "", dirs=None):
        # Two-line stacked left-aligned header: bold title above, crisp gray subtitle below — ZERO overlap!
        ax.text(0.0, 1.072, title, transform=ax.transAxes, color="#0F172A", fontsize=9.8, fontweight="bold", ha="left", va="bottom")
        if subtitle:
            ax.text(0.0, 1.018, subtitle, transform=ax.transAxes, color="#64748B", fontsize=7.9, ha="left", va="bottom")
        if dirs:
            for pos, txt in dirs:
                kw = dict(transform=ax.transAxes, color="#475569", fontsize=7.6, fontweight="bold")
                if pos == "tl": ax.text(0.03, 0.95, txt, ha="left", va="top", **kw)
                elif pos == "tr": ax.text(0.97, 0.95, txt, ha="right", va="top", **kw)
                elif pos == "bl": ax.text(0.03, 0.04, txt, ha="left", va="bottom", **kw)
                elif pos == "br": ax.text(0.97, 0.04, txt, ha="right", va="bottom", **kw)
                elif pos == "tc": ax.text(0.50, 0.95, txt, ha="center", va="top", **kw)
                elif pos == "bc": ax.text(0.50, 0.04, txt, ha="center", va="bottom", **kw)

    # Panel a: Frosted 3D Glass-Brain Localization
    ax_a = fig.add_subplot(gs[0, 0:5])
    render_scene(
        ax_a, [lh_glass, rh_glass] + bi_hbt_atlas,
        azim_deg=118, elev_deg=14, pad_frac=0.08,
        bg_color=panel_bg, glass_alpha_base=0.035, glass_alpha_rim=0.28,
    )
    style_panel(
        ax_a, "a  3D Glass-Brain Localization", "Left anterior–lateral oblique · ADNI CN cortex",
        dirs=[("tl", "Superior"), ("bl", "Anterior"), ("br", "Posterior")],
    )

    # Panel b: Bilateral 3D Dual-Axis Subfields + Glass Amygdala
    ax_b = fig.add_subplot(gs[0, 5:10])
    render_scene(
        ax_b, bi_dual_meshes,
        azim_deg=0, elev_deg=68, pad_frac=0.14,
        bg_color=panel_bg,
    )
    add_scale_bar(ax_b, 10.0, "10 mm", loc="bl")
    style_panel(
        ax_b, "b  Bilateral 3D Dual-Axis Subfields", "Dorsal–posterior oblique · glass amygdala",
        dirs=[("tl", "Left"), ("tr", "Right"), ("tc", "Anterior"), ("bc", "Posterior")],
    )

    # Panel c: Longitudinal Axis (Head-Body-Tail) + Glass Amygdala
    ax_c = fig.add_subplot(gs[0, 10:15])
    render_scene(
        ax_c, lh_hbt_atlas,
        azim_deg=-72, elev_deg=18, pad_frac=0.16,
        bg_color=panel_bg,
    )
    add_scale_bar(ax_c, 10.0, "10 mm", loc="bc")
    style_panel(
        ax_c, "c  Longitudinal Axis (Head–Body–Tail)", "Left medial–oblique · FreeSurfer v8.2.0 HBT",
        dirs=[("bl", "Posterior"), ("br", "Anterior")],
    )
    for idx_h, (nm, _, hx) in enumerate(HBT_ATLAS_SPEC + [("Amygdala (glass)", set(), "#B8C7DC")]):
        y_rel = 0.91 - idx_h * 0.082
        ax_c.scatter([0.055], [y_rel], s=48, color=hx, edgecolors="#475569", linewidths=0.5,
                     transform=ax_c.transAxes, zorder=10)
        ax_c.text(0.10, y_rel, nm, transform=ax_c.transAxes, color="#1E293B", fontsize=7.9,
                  va="center", ha="left")

    # Bottom Row: Height-matched 0.333 mm HBT MRI slices (d: aspect 2.08; e, f, g: aspect 1.00!)
    mri_hi, seg_hi, aff_hi = build_hires_left_hbt(norm_can, lh_full_can)
    lh_ijk = np.argwhere(seg_hi > 0)
    y_min, y_max = lh_ijk[:, 1].min(), lh_ijk[:, 1].max()
    lh_sag_x = int(round(np.median(lh_ijk[:, 0])))
    fracs = [0.78, 0.44, 0.14]
    cor_ys = [int(round(y_min + f * (y_max - y_min))) for f in fracs]
    cor_titles = [
        ("e  Coronal · Anterior Head",   "CA1–Sub · Presubiculum · CA4–DG"),
        ("f  Coronal · Mid-Body",        "T2-ASHS benchmark plane"),
        ("g  Coronal · Posterior Tail",  "Stage B tau vulnerability"),
    ]
    cor_tags = ["e", "f", "g"]

    ly0, ly1, lz0, lz1 = fit_window_2d(
        lh_ijk[:, 1].min() - 14, lh_ijk[:, 1].max() + 18,
        lh_ijk[:, 2].min() - 18, lh_ijk[:, 2].max() + 22,
        mri_hi.shape[1], mri_hi.shape[2], target_aspect=2.06,
    )
    m2d_s = mri_hi[lh_sag_x, ly0:ly1, lz0:lz1].T
    s2d_s = seg_hi[lh_sag_x, ly0:ly1, lz0:lz1].T
    x_w = nib.affines.apply_affine(aff_hi, [lh_sag_x, lh_ijk[:, 1].mean(), lh_ijk[:, 2].mean()])[0]
    pill_dark = dict(boxstyle="round,pad=0.18", facecolor="#0F172A", edgecolor="none", alpha=0.72)

    ax_d = fig.add_subplot(gs[1, 0:6])
    ax_d.imshow(m2d_s, cmap="gray", origin="lower", vmin=0.05, vmax=0.95, interpolation="bicubic", aspect="equal")
    ax_d.imshow(make_dualaxis_overlay_rgba(s2d_s, 0.72, 0.96), origin="lower", interpolation="nearest", aspect="equal")
    for y_sl, tag in zip(cor_ys, cor_tags):
        rel_y = y_sl - ly0
        ax_d.axvline(rel_y, color="#FACC15", lw=1.15, ls="--", alpha=0.92)
        ax_d.text(rel_y, m2d_s.shape[0] - 4, tag, color="#FACC15", fontsize=8.2, fontweight="bold",
                  ha="center", va="top", bbox=pill_dark)
    ax_d.text(0.025, 0.06, "Posterior", color="#F8FAFC", fontsize=7.8, fontweight="bold", transform=ax_d.transAxes, bbox=pill_dark)
    ax_d.text(0.975, 0.06, "Anterior", color="#F8FAFC", fontsize=7.8, fontweight="bold", transform=ax_d.transAxes, ha="right", bbox=pill_dark)
    ax_d.plot([10, 40], [18, 18], color="#FFFFFF", lw=2.0)
    ax_d.text(25, 22, "10 mm", color="#FFFFFF", fontsize=7.2, ha="center", va="bottom", fontweight="bold", bbox=pill_dark)
    ax_d.set_xticks([]); ax_d.set_yticks([])
    for sp in ax_d.spines.values(): sp.set_color("#CBD5E1"); sp.set_linewidth(0.9)
    x_str = f"\u2212{abs(x_w):.1f}" if x_w < 0 else f"{x_w:.1f}"
    style_panel(ax_d, "d  Left Sagittal Long-Axis (0.333 mm HBT)", f"T1 norm.mgz · x = {x_str} mm · cut planes e–g")

    lx0, lx1, cz0, cz1 = fit_window_2d(
        lh_ijk[:, 0].min() - 16, lh_ijk[:, 0].max() + 16,
        lh_ijk[:, 2].min() - 16, lh_ijk[:, 2].max() + 16,
        mri_hi.shape[0], mri_hi.shape[2], target_aspect=1.0,
    )
    for idx_c, (y_sl, (ctit, csub)) in enumerate(zip(cor_ys, cor_titles)):
        ax = fig.add_subplot(gs[1, 6 + idx_c * 3 : 9 + idx_c * 3])
        m2d_c = mri_hi[lx0:lx1, y_sl, cz0:cz1].T
        s2d_c = seg_hi[lx0:lx1, y_sl, cz0:cz1].T
        ax.imshow(m2d_c, cmap="gray", origin="lower", vmin=0.05, vmax=0.95, interpolation="bicubic", aspect="equal")
        ax.imshow(make_dualaxis_overlay_rgba(s2d_c, 0.72, 0.96), origin="lower", interpolation="nearest", aspect="equal")
        if idx_c == 0:
            ax.plot([6, 21], [6, 6], color="#FFFFFF", lw=2.0)
            ax.text(13.5, 9, "5 mm", color="#FFFFFF", fontsize=7.2, ha="center", va="bottom", fontweight="bold", bbox=pill_dark)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_color("#CBD5E1"); sp.set_linewidth(0.9)
        style_panel(ax, ctit, csub)

    # Bottom unified legend (2 rows x 6 cols)
    ax_leg = fig.add_subplot(gs[2, :])
    ax_leg.set_facecolor(panel_bg)
    ax_leg.set_xlim(0, 12); ax_leg.set_ylim(0, 2.15)
    ax_leg.set_xticks([]); ax_leg.set_yticks([])
    for sp in ax_leg.spines.values(): sp.set_color("#E2E8F0"); sp.set_linewidth(0.9)

    for idx_l, (name, _, hx) in enumerate(DUAL_AXIS_GROUPS):
        row = 1 if idx_l < 6 else 0
        col = idx_l % 6
        x0 = 0.16 + col * 1.98
        y0 = 0.28 + row * 0.94
        box = FancyBboxPatch(
            (x0, y0), 0.24, 0.48,
            boxstyle="round,pad=0.03,rounding_size=0.07",
            facecolor=hx, edgecolor="#334155", linewidth=0.5,
        )
        ax_leg.add_patch(box)
        ax_leg.text(x0 + 0.32, y0 + 0.24, name, color="#0F172A", fontsize=8.0, va="center", ha="left")

    s2_stem = FIG_DIR / "AdvSci_FigS2_3D_DualAxis_Anatomy"
    fig.savefig(s2_stem.with_suffix(".pdf"), facecolor="#FFFFFF")
    fig.savefig(s2_stem.with_suffix(".png"), dpi=300, facecolor="#FFFFFF")
    plt.close(fig)
    print(f"SAVED SI Fig S2: {s2_stem}.pdf ({s2_stem.with_suffix('.pdf').stat().st_size:,} B) & .png")

    # ==========================================================================
    # PART 2: 100% PURE-VECTOR SILKY FROSTED-GLASS HERO 3D RENDERS (PDF + SVG)
    # ==========================================================================
    print("Rendering 100% PURE-VECTOR 3D ADNI Glass-Brain Hero (PDF + SVG, zero raster)...")
    hero_cortex_rgb = np.array([0.66, 0.76, 0.88], dtype=np.float32)
    lh_glass_hero = ("LH_cortex", lh_pial_v, lh_pial_f, hero_cortex_rgb, 0.18, "glass_cortex")
    lh_hbt_hero_vec = collect_meshes(lh_hbt_can, HBT_HERO_SPEC, include_amyg=False, step_size=2)

    fig_h = plt.figure(figsize=(4.4, 3.2), dpi=300, facecolor="none")
    ax_h = fig_h.add_axes([0, 0, 1, 1])
    render_scene(
        ax_h, [lh_glass_hero] + lh_hbt_hero_vec,
        azim_deg=92, elev_deg=6, pad_frac=0.02,
        bg_color=None, border_color=None,
        glass_alpha_base=0.09, glass_alpha_rim=0.44,
        hippo_scale_boost=1.56,
    )
    toc_hero = HERO_DIR / "hero_toc_glassbrain_3d"
    fig_h.savefig(toc_hero.with_suffix(".pdf"), transparent=True)
    fig_h.savefig(toc_hero.with_suffix(".svg"), transparent=True)
    fig_h.savefig(toc_hero.with_suffix(".png"), dpi=600, transparent=True)
    plt.close(fig_h)
    print(f"SAVED PURE-VECTOR HERO 3D: {toc_hero.name}.pdf ({toc_hero.with_suffix('.pdf').stat().st_size:,} B) & .svg")


if __name__ == "__main__":
    main()
