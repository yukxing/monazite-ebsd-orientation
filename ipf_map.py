"""Generate Orix TSL inverse pole figure maps using the shared EBSD input settings."""
import argparse
import json
from pathlib import Path

import numpy as np
from ebsd_orientation import (add_data_arguments, load_from_args, metadata,
                              sample_to_crystal, to_grid, unit)
from ipf_symmetry import (COLOUR_SCHEME, BOUNDARY_RULE, monazite_symmetry,
                          direction_key, direction_colours, check_colour_symmetry)
from ipf_colour_key import colour_background, draw_background


def main():
    p = add_data_arguments(argparse.ArgumentParser(description=__doc__))
    p.add_argument("--output", default="ipf_output")
    a = p.parse_args()
    import matplotlib.pyplot as plt
    import orix
    from orix.quaternion import Orientation
    from orix.vector import Vector3d
    data = load_from_args(a)
    valid = data["valid"]
    e = data["euler"][valid]
    direction = Vector3d(unit(a.normal))
    ori = Orientation.from_euler(e, symmetry=monazite_symmetry(),
                                 direction=a.direction, degrees=False)
    # Same convention check as the previously user-tested IPF script.
    expected = sample_to_crystal(e[:100], a.normal, a.direction)
    error = float(np.max(np.abs((ori[:len(expected)] * direction).data - expected)))
    if error > 1e-7:
        raise RuntimeError(f"Orix/NumPy direction check failed: {error:g}")
    key = direction_key()
    colour_validation = check_colour_symmetry(key)
    rgb = direction_colours((ori * direction).data, key)
    if rgb.shape != (int(valid.sum()), 3) or not np.isfinite(rgb).all():
        raise RuntimeError("Unexpected Orix colour output")
    values = np.zeros((len(valid), 3), dtype=np.float32)
    values[valid] = np.clip(rgb, 0, 1)
    image = to_grid(values, data, 0)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=False)
    tag = "IPF_Z" if np.allclose(unit(a.normal), [0,0,1]) else "IPF_direction"
    plt.imsave(out/f"{tag}_raw.png", image, origin="lower")
    fig, ax = plt.subplots(figsize=(12,8))
    ax.imshow(image, origin="lower", interpolation="nearest")
    ax.axis("off")
    ax.set_title(f"{tag.replace('_','-')} | Orix TSL unique b | {valid.sum():,} indexed phase pixels")
    fig.savefig(out/f"{tag}_map.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    X,Y,_,_,rgba = colour_background(1001,key)
    fig,_ = draw_background(X,Y,rgba)
    fig.savefig(out/f"{tag}_colour_key.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    meta = metadata(a, data)
    meta.update(orix=orix.__version__, colour_scheme=COLOUR_SCHEME, boundary_rule=BOUNDARY_RULE,
                colour_validation=colour_validation,
                sample_normal_max_error=error,
                frame_note="Frame interprets directions; changing it alone does not recolour the map.")
    (out/"metadata.json").write_text(json.dumps(meta,indent=2), encoding="utf-8")
    print(f"Saved {out.resolve()} | direction error {error:.3e}")


if __name__ == "__main__":
    main()
