"""Screen indexed EBSD pixels by acute surface/plane angle (unique-b monoclinic)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

VERSION = "1.1.0"
FRAMES = ("a_star_b_c", "a_b_c_star")
DIRECTIONS = ("lab2crystal", "crystal2lab")
DEFAULT_LATTICE = (6.790, 7.020, 6.467, 103.38)
DEFAULT_PLANES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def unit(v):
    v = np.asarray(v, dtype=float)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if not np.isfinite(v).all() or np.any(length == 0):
        raise ValueError("Expected finite nonzero vectors")
    return v / length


def direct(lattice, frame):
    """Direct lattice basis as columns, in the specified Cartesian frame."""
    a, b, c, beta = map(float, lattice)
    if not np.isfinite([a, b, c, beta]).all() or min(a, b, c) <= 0 or not 0 < beta < 180:
        raise ValueError("Invalid lattice parameters")
    s, k = np.sin(np.deg2rad(beta)), np.cos(np.deg2rad(beta))
    if frame == "a_star_b_c":
        return np.array([[a*s, 0, 0], [0, b, 0], [a*k, 0, c]])
    if frame == "a_b_c_star":
        return np.array([[a, 0, c*k], [0, b, 0], [0, 0, c*s]])
    raise ValueError(f"Unknown crystal frame: {frame}")


def normals(lattice, frame, planes):
    """Unit normals to the specified individual planes, not general families."""
    hkl = np.asarray(planes, dtype=float)
    if hkl.ndim != 2 or hkl.shape[1] != 3:
        raise ValueError("Expected Miller indices of shape (P, 3)")
    return unit(hkl @ np.linalg.inv(direct(lattice, frame)))


def bunge(e):
    """Passive Bunge matrix, numerically equal to inverse intrinsic ZXZ."""
    e = np.asarray(e, dtype=float)
    if e.ndim != 2 or e.shape[1] != 3:
        raise ValueError("Expected Euler angles (N,3), radians")
    p, P, q = e.T
    c, s = np.cos, np.sin
    return np.stack([
        c(p)*c(q)-s(p)*s(q)*c(P), s(p)*c(q)+c(p)*s(q)*c(P), s(q)*s(P),
        -c(p)*s(q)-s(p)*c(q)*c(P), -s(p)*s(q)+c(p)*c(q)*c(P), c(q)*s(P),
        s(p)*s(P), -c(p)*s(P), c(P)
    ], axis=-1).reshape(-1, 3, 3)


def sample_to_crystal(e, sample_normal=(0, 0, 1), direction="lab2crystal"):
    g = bunge(e)
    if direction == "crystal2lab":
        g = g.transpose(0, 2, 1)
    elif direction != "lab2crystal":
        raise ValueError(f"Unknown Euler direction: {direction}")
    return g @ unit(sample_normal)


def angular_deviation(crystal_vectors, plane_normals):
    return np.rad2deg(np.arccos(np.clip(
        np.abs(unit(crystal_vectors) @ unit(plane_normals).T), 0, 1)))


def angles(e, n, normal, direction):
    return angular_deviation(sample_to_crystal(e, normal, direction), n)


def valid_euler(e, phase, phase_id, unit_name):
    e = np.asarray(e, dtype=float)
    if unit_name == "degrees":
        e = np.deg2rad(e)
    elif unit_name != "radians":
        raise ValueError("Unknown Euler unit")
    valid = (phase == phase_id) & np.isfinite(e).all(axis=1)
    if not valid.any():
        raise ValueError("No valid target-phase pixels")
    selected = e[valid]
    if (np.any(selected < -1e-5) or np.any(selected > 2*np.pi+1e-5)
            or np.any(selected[:, 1] > np.pi+1e-5)):
        raise ValueError("Euler angles outside standard Bunge range; check units")
    return e, valid


def grid_indices(x, y, shape):
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Nonfinite coordinates")
    ux, ix = np.unique(x, return_inverse=True)
    uy, iy = np.unique(y, return_inverse=True)
    if (len(uy), len(ux)) != shape or len(np.unique(iy*shape[1]+ix)) != len(x):
        raise ValueError("Unsupported grid / duplicate coordinates")
    for axis in (ux, uy):
        if len(axis) > 2 and not np.allclose(np.diff(axis), np.median(np.diff(axis)),
                                            rtol=1e-3, atol=1e-5):
            raise ValueError("Irregular grid")
    return iy, ix


def read_h5oina(path, group="1/EBSD", phase_id=1, unit_name="radians", lattice=None):
    """Read only; retains original file-point order and reconstructs XY grid."""
    if phase_id <= 0:
        raise ValueError("Phase 0 is unindexed in standard H5OINA; select an indexed phase")
    import h5py
    with h5py.File(path, "r") as f:
        root = f[group]
        d, h = root["Data"], root["Header"]
        ph = h[f"Phases/{phase_id}"]
        name = ph["Phase Name"][()].ravel()[0]
        name = name.decode() if isinstance(name, bytes) else str(name)
        e = d["Euler"][()].astype(float)
        x, y, phase = [d[k][()].ravel() for k in ("X", "Y", "Phase")]
        dims = ph["Lattice Dimensions"][()].ravel()
        la = np.rad2deg(ph["Lattice Angles"][()].ravel())
        shape = (int(h["Y Cells"][()].item()), int(h["X Cells"][()].item()))
        unit_attr = d["Euler"].attrs.get("Unit", "")
        if isinstance(unit_attr, bytes):
            unit_attr = unit_attr.decode()
        unit_attr = str(unit_attr).lower()
    if e.shape != (len(x), 3) or len(y) != len(x) or len(phase) != len(x):
        raise ValueError("Inconsistent dataset lengths")
    if not np.allclose(la[[0, 2]], 90, atol=.01, rtol=0):
        raise ValueError("Only monoclinic unique-b (alpha=gamma=90 degrees) supported")
    if ((unit_attr in ("rad", "radian", "radians") and unit_name != "radians")
            or (unit_attr in ("deg", "degree", "degrees") and unit_name != "degrees")):
        raise ValueError(f"Euler unit option conflicts with header attribute {unit_attr!r}")
    e, valid = valid_euler(e, phase, phase_id, unit_name)
    row, col = grid_indices(x, y, shape)
    return dict(euler=e, x=x, y=y, phase=phase, valid=valid, row=row, col=col,
                shape=shape, phase_name=name,
                lattice=tuple(map(float, [*dims, la[1]] if lattice is None else lattice)),
                header_lattice_dimensions=dims.tolist(), header_lattice_angles_deg=la.tolist())


def to_grid(values, data, fill):
    values = np.asarray(values)
    grid = np.full((*data["shape"], *values.shape[1:]), fill, dtype=values.dtype)
    grid[data["row"], data["col"]] = values
    return grid


def classify(data, planes, frame, direction, normal, threshold):
    if not 0 < threshold <= 90:
        raise ValueError("Threshold must be in (0, 90]")
    n = normals(data["lattice"], frame, planes)
    v = data["valid"]
    theta = np.full((len(v), len(n)), np.nan)
    theta[v] = angles(data["euler"][v], n, normal, direction)
    return theta, theta < threshold, n


def add_data_arguments(p):
    p.add_argument("input", help="Path to H5OINA file")
    p.add_argument("--group", default="1/EBSD")
    p.add_argument("--phase", type=int, default=1)
    p.add_argument("--unit", choices=("radians", "degrees"), default="radians")
    p.add_argument("--direction", choices=DIRECTIONS, default="lab2crystal")
    p.add_argument("--frame", choices=FRAMES, default="a_star_b_c")
    p.add_argument("--normal", type=float, nargs=3, default=(0, 0, 1))
    p.add_argument("--lattice", type=float, nargs=4, metavar=("A", "B", "C", "BETA"))
    return p


def load_from_args(a):
    return read_h5oina(a.input, a.group, a.phase, a.unit, a.lattice)


def metadata(a, data):
    with Path(a.input).open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(version=VERSION, input=Path(a.input).name, input_sha256=digest,
                group=a.group, phase_id=a.phase, phase_name=data["phase_name"],
                frame=a.frame, frame_status="Provisional; not independently verified against AZtec",
                euler_direction=a.direction, euler_unit=a.unit,
                sample_normal=unit(a.normal).tolist(), lattice=list(data["lattice"]),
                lattice_source="header" if a.lattice is None else "manual",
                header_lattice_dimensions=data["header_lattice_dimensions"],
                header_lattice_angles_deg=data["header_lattice_angles_deg"],
                shape=list(data["shape"]), total_pixels=len(data["valid"]),
                valid_pixels=int(data["valid"].sum()), image_origin="lower",
                python=platform.python_version(), numpy=np.__version__)


def screening_outputs(a, data, out):
    import matplotlib
    import matplotlib.pyplot as plt
    planes = np.asarray(a.planes or DEFAULT_PLANES, dtype=int)
    if len(np.unique(planes, axis=0)) != len(planes):
        raise ValueError("Repeated plane indices are not supported")
    theta, masks, n = classify(data, planes, a.frame, a.direction, a.normal, a.threshold)
    valid = data["valid"]
    np.savez_compressed(out/"pixel_results.npz", **{k: data[k] for k in
                        ("x","y","phase","valid","row","col")}, angles_deg=theta,
                        mask=masks, planes=planes)
    fig, axs = plt.subplots(2, len(planes), figsize=(4*len(planes), 8),
                            squeeze=False, layout="constrained")
    cmap = plt.get_cmap("plasma").copy()
    cmap.set_bad("#dddddd")
    nvalid = int(valid.sum())
    with (out/"summary.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["h","k","l","selected_pixels","valid_pixels","fraction"])
        for j, p in enumerate(planes):
            label = "_".join(map(str, p))
            title = "(" + " ".join(map(str,p)) + ")"
            m = to_grid(masks[:,j], data, False)
            z = to_grid(theta[:,j], data, np.nan)
            count = int(masks[:,j].sum())
            im = axs[0,j].imshow(z, origin="lower", cmap=cmap, vmin=0, vmax=90,
                                  interpolation="nearest")
            axs[0,j].set_title(f"{title} acute angle")
            axs[1,j].imshow(m, origin="lower", cmap="gray", vmin=0, vmax=1,
                            interpolation="nearest")
            axs[1,j].set_title(f"{title} | {count/nvalid:.2%}")
            plt.imsave(out/f"angle_{label}.png", z, origin="lower", cmap=cmap, vmin=0, vmax=90)
            plt.imsave(out/f"mask_{label}.png", m.astype(float), origin="lower",
                       cmap="gray", vmin=0, vmax=1)
            w.writerow([*p, count, nvalid, count/nvalid])
    for ax in axs.flat:
        ax.axis("off")
    fig.colorbar(im, ax=axs[0,:], label="Acute angle (degrees)")
    fig.suptitle(f"Plane screening: angle < {a.threshold:g} degrees | percentage of valid pixels")
    fig.savefig(out/"overview.png", dpi=180)
    plt.close(fig)
    # A categorical map: black invalid, gray other, white overlapping.
    if np.array_equal(planes, np.asarray(DEFAULT_PLANES)):
        rgb = np.zeros((len(valid), 3), dtype=np.float32)
        rgb[valid] = .28
        palette = [[.86,.22,.22], [.19,.65,.36], [.23,.44,.87]]
        for j, color in enumerate(palette):
            rgb[masks[:,j]] = color
        rgb[masks.sum(axis=1)>1] = 1
        plt.imsave(out/"combined.png", to_grid(rgb,data,0), origin="lower")
    meta = metadata(a, data)
    meta.update(planes=planes.tolist(), normals=n.tolist(), threshold_deg=a.threshold,
                threshold_rule="strict less than", selected_pixels=masks.sum(axis=0).tolist(),
                indexed_zero_euler=int((valid & np.all(data["euler"] == 0, axis=1)).sum()),
                overlap_pixels=int((masks.sum(axis=1)>1).sum()),
                matplotlib=matplotlib.__version__)
    (out/"metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"Valid pixels: {nvalid:,}; selected: {masks.sum(axis=0).tolist()}")
    return meta


def main():
    p = add_data_arguments(argparse.ArgumentParser(description=__doc__))
    p.add_argument("--output", default="ebsd_output")
    p.add_argument("--threshold", type=float, default=30.0)
    p.add_argument("--planes", type=int, nargs=3, action="append")
    a = p.parse_args()
    data = load_from_args(a)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=False)
    screening_outputs(a, data, out)


if __name__ == "__main__":
    main()
