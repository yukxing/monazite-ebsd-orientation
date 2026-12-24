"""Independent numerical comparison of core Bunge implementation with Orix."""
import argparse
import json
from pathlib import Path

import numpy as np
from ebsd_orientation import (VERSION, add_data_arguments, load_from_args, normals,
                              DEFAULT_PLANES, bunge, sample_to_crystal, unit,
                              angular_deviation)


def main():
    p=add_data_arguments(argparse.ArgumentParser(description=__doc__))
    p.add_argument("--n", type=int, default=10000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--output", default="rotation_validation.json")
    a=p.parse_args()
    import orix
    from orix.quaternion import Orientation, symmetry
    from orix.vector import Vector3d
    if a.n < 1:
        p.error("n must be positive")
    data=load_from_args(a)
    e=data["euler"][data["valid"]]
    index=np.random.default_rng(a.seed).choice(len(e),size=min(a.n,len(e)),replace=False)
    e=e[index]
    ori=Orientation.from_euler(e,symmetry=symmetry.C1,direction=a.direction,degrees=False)
    g=bunge(e)
    if a.direction=="crystal2lab":
        g=g.transpose(0,2,1)
    g_orix=ori.to_matrix()
    d=unit(a.normal)
    v_orix=(ori*Vector3d(d)).data
    v_numpy=sample_to_crystal(e,d,a.direction)
    n=normals(data["lattice"],a.frame,DEFAULT_PLANES)
    angle_error=np.max(np.abs(angular_deviation(v_orix,n)-
                              angular_deviation(v_numpy,n)),axis=0)
    matrix_error=float(np.max(np.abs(g_orix-g)))
    vector_error=float(np.max(np.abs(v_orix-v_numpy)))
    # Near 0-degree angles acos amplifies roundoff; tolerance remains
    # much smaller than any experimental angular uncertainty.
    passed=matrix_error<1e-12 and vector_error<1e-12 and np.max(angle_error)<1e-5
    report=dict(version=VERSION,orix=orix.__version__, tested_pixels=len(e), seed=a.seed,
                input=Path(a.input).name, frame=a.frame, direction=a.direction,
                sample_normal=d.tolist(), lattice=list(data["lattice"]),
                direct_matrix_error=matrix_error,
                transposed_matrix_error=float(np.max(np.abs(g_orix-g.transpose(0,2,1)))),
                sample_normal_error=vector_error,
                max_angle_error_deg=angle_error.tolist(),
                passed=bool(passed),
                scope="Computational consistency only; not independent physical reference-frame validation.")
    out=Path(a.output)
    with out.open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
    if not passed:
        raise SystemExit(1)


if __name__=="__main__":
    main()
