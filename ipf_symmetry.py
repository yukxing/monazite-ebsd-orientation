"""Shared unique-b 2/m symmetry and Orix TSL direction colouring."""
import numpy as np
from ebsd_orientation import unit

COLOUR_SCHEME = "Orix TSL, unique-b 2/m (Y parallel b)"
BOUNDARY_RULE = "Y >= 0, Z >= 0; on Z = 0 choose X >= 0 (tolerance 1e-12)"
SIGNS = np.array([[1, 1, 1], [-1, 1, -1], [-1, -1, -1], [1, -1, 1]])


def monazite_symmetry():
    """Do not use the predefined C2h, whose twofold axis is Z."""
    from orix.quaternion import symmetry
    group = symmetry.Symmetry.from_generators(symmetry.C2y, symmetry.Ci)
    group.name = "2/m"
    return group


def reduce_directions(v):
    """Canonical upper half disk for unique-b 2/m, including boundary ties.

    A twofold rotation about Y changes X and Z together, never Z alone.
    The mirror normal to Y changes only Y. Inversion is their product.
    """
    d = unit(v).copy()
    d[np.abs(d) < 1e-12] = 0.0
    flip = (d[..., 2] < 0) | ((d[..., 2] == 0) & (d[..., 0] < 0))
    d[..., 0] = np.where(flip, -d[..., 0], d[..., 0])
    d[..., 2] = np.where(flip, -d[..., 2], d[..., 2])
    d[..., 1] = np.abs(d[..., 1])
    return unit(d)


def direction_key():
    from orix.plot import DirectionColorKeyTSL
    return DirectionColorKeyTSL(monazite_symmetry())


def direction_colours(v, key=None, chunk_size=100000):
    """Same mapping for the EBSD map, colour key and CSV."""
    from orix.vector import Vector3d
    reduced = reduce_directions(v)
    flat = reduced.reshape(-1, 3)
    if key is None:
        key = direction_key()
    rgb = np.empty_like(flat)
    for start in range(0, len(flat), chunk_size):
        stop = min(start + chunk_size, len(flat))
        rgb[start:stop] = key.direction2color(Vector3d(flat[start:stop]))
    if not np.isfinite(rgb).all():
        raise RuntimeError("Nonfinite Orix direction colours")
    return np.clip(rgb, 0, 1).reshape(reduced.shape)


def check_colour_symmetry(key=None):
    """Runtime check for the selected Orix key and deterministic boundaries."""
    if key is None:
        key = direction_key()
    probes = np.array([[.4,.3,-.8],[.6,.8,0],[1,0,0],[0,1,0],[0,0,1]])
    equivalents = probes[:,None,:] * SIGNS[None,:,:]
    rgb = direction_colours(equivalents, key)
    error = float(np.max(np.abs(rgb-rgb[:,:1,:])))
    # Check the actual Orix reducer independently on a generic direction.
    from orix.vector import Vector3d
    raw = key.direction2color(Vector3d(equivalents[0]).unit)
    orix_error = float(np.max(np.abs(raw-raw[:1])))
    # Distinguish the erroneous Z-only mirror for a generic direction.
    distinct = float(np.max(np.abs(
        direction_colours([.4,.3,-.8], key) -
        direction_colours([.4,.3,.8], key))))
    if max(error, orix_error) > 1e-7 or distinct < 1e-5:
        raise RuntimeError("Unique-b IPF colour validation failed")
    return dict(canonical_equivalence_max_rgb_error=error,
                orix_generic_equivalence_max_rgb_error=orix_error,
                non_equivalent_direction_rgb_difference=distinct)
