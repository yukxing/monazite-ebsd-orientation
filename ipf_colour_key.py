"""Monoclinic unique-b TSL colour key with plane poles and angular contours."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from ebsd_orientation import (VERSION, DEFAULT_LATTICE, DEFAULT_PLANES,
                              FRAMES, direct, normals, read_h5oina, unit)
from ipf_symmetry import (COLOUR_SCHEME, BOUNDARY_RULE, direction_key,
                          direction_colours, reduce_directions, check_colour_symmetry)


def projection_grid(resolution=1001):
    """Upper stereographic hemisphere, Y >= 0 half disk."""
    x = np.linspace(-1, 1, resolution)
    y = np.linspace(0, 1, resolution)
    X, Y = np.meshgrid(x, y)
    r2 = X**2 + Y**2
    vectors = np.stack([2*X, 2*Y, 1-r2], axis=-1)/(1+r2)[...,None]
    return X, Y, r2 <= 1, vectors


def project(v):
    """Stereographic projection after physical unique-b reduction."""
    v = reduce_directions(v)
    return v[..., :2] / (1+v[..., 2:3])


def colour_background(resolution, key):
    X,Y,inside,vectors = projection_grid(resolution)
    rgba = np.zeros((*X.shape,4), dtype=np.float32)
    rgba[inside,:3] = direction_colours(vectors[inside],key)
    rgba[inside,3] = 1
    return X,Y,inside,vectors,rgba


def draw_background(X,Y,rgba):
    """Use ordinary Matplotlib axes to avoid misleading Orix Miller labels."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8,4.6))
    dx = X[0,1]-X[0,0]
    dy = Y[1,0]-Y[0,0]
    ax.imshow(rgba, origin="lower", interpolation="nearest",
              extent=[-1-dx/2,1+dx/2,-dy/2,1+dy/2])
    t = np.linspace(0,np.pi,721)
    ax.plot(np.cos(t),np.sin(t),color="black",lw=1.5)
    ax.plot([-1,1],[0,0],color="black",lw=1.5)
    ax.text(-1,-.055,"-X",ha="center",va="top")
    ax.text(1,-.055,"+X",ha="center",va="top")
    ax.text(0,-.055,"+Z",ha="center",va="top")
    ax.text(0,1.045,"+Y",ha="center",va="bottom")
    ax.set_title("2/m (unique b) | crystal Cartesian directions",fontsize=12)
    ax.set_xlim(-1.10,1.10)
    ax.set_ylim(-.14,1.13)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig,ax


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", help="Optional H5OINA file to read lattice from header")
    p.add_argument("--group", default="1/EBSD")
    p.add_argument("--phase", type=int, default=1)
    p.add_argument("--unit", choices=("radians","degrees"), default="radians")
    p.add_argument("--lattice", type=float, nargs=4)
    p.add_argument("--frame", choices=FRAMES, default="a_star_b_c")
    p.add_argument("--threshold", type=float, default=30)
    p.add_argument("--output", default="ipf_key_output")
    p.add_argument("--resolution", type=int, default=1001)
    a = p.parse_args()
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import orix
    if not 0 < a.threshold < 90:
        p.error("Contour threshold must be in (0,90)")
    if not 101 <= a.resolution <= 3001:
        p.error("Resolution must be 101 to 3001")
    lattice = (read_h5oina(a.input,a.group,a.phase,a.unit,a.lattice)["lattice"]
               if a.input else (a.lattice or DEFAULT_LATTICE))
    n = normals(lattice,a.frame,DEFAULT_PLANES)
    d = unit(direct(lattice,a.frame).T)
    key = direction_key()
    errors = check_colour_symmetry(key)
    X,Y,inside,vectors,rgba = colour_background(a.resolution,key)
    markers = ("o","s","^")
    lines = ("-","--",":")
    names = ("(100)","(010)","(001)")
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=False)

    for technical in (False,True):
        fig,ax = draw_background(X,Y,rgba)
        handles = []
        for j, normal in enumerate(n):
            if technical:
                theta = np.rad2deg(np.arccos(np.clip(np.abs(vectors @ normal),0,1)))
                theta = np.ma.masked_where(~inside, theta)
                ax.contour(X,Y,theta,levels=[a.threshold],colors=["black"],
                           linestyles=lines[j],linewidths=1.5,zorder=8)
            px,py = project(normal)
            ax.scatter(px,py,c="black",marker=markers[j],s=45,zorder=10,clip_on=False)
            handles.append(Line2D([0],[0],c="black",marker=markers[j],
                linestyle=lines[j] if technical else "None",label=names[j]))
        if technical:
            # Larger open diamonds leave coincident plane-pole markers visible.
            for direction in d:
                px,py = project(direction)
                ax.scatter(px,py,facecolors="none",edgecolors="#1260a0",
                           marker="D",s=105,linewidths=1.7,zorder=11,clip_on=False)
            handles.append(Line2D([0],[0],color="#1260a0",marker="D",markerfacecolor="none",
                linestyle="None",label="Direct axes"))
        ax.legend(handles=handles,loc="upper center",bbox_to_anchor=(.5,-.015),
                  ncol=len(handles),frameon=False,fontsize=9)
        stem = f"Monazite_IPF_key_{a.threshold:g}deg" if technical else "Monazite_IPF_key"
        fig.savefig(out/f"{stem}.svg",bbox_inches="tight")
        fig.savefig(out/f"{stem}.png",dpi=600,bbox_inches="tight")
        plt.close(fig)
    with (out/"directions.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["type","label","x","y","z","reduced_x","reduced_y","reduced_z","R","G","B"])
        for kind, labels, vecs in [("plane normal",names,n),
                                   ("direct axis",("[100]","[010]","[001]"),d)]:
            for label, vec in zip(labels,vecs):
                w.writerow([kind,label,*vec,*reduce_directions(vec),*direction_colours(vec,key)])
    (out/"legend.txt").write_text(
        "Filled circle / solid: (100); filled square / dashed: (010); "
        "filled triangle / dotted: (001). Open blue diamonds: direct axes [100], [010], "
        "[001] (may overlap plane symbols). See directions.csv for individual labels. "
        "Contours are acute spherical-angle thresholds, not circular distances on the image. "
        "X/Y/Z labels denote Cartesian directions, not Miller indices. "
        "Symmetry: unique-b 2/m, with boundary ties assigned to X >= 0. "
        "Equivalent boundary points share colour; seams may occur near the sector boundary.",
        encoding="utf-8")
    (out/"metadata.json").write_text(json.dumps(dict(version=VERSION,frame=a.frame,lattice=list(lattice),
        threshold_deg=a.threshold,orix=orix.__version__,resolution=a.resolution,
        colour_scheme=COLOUR_SCHEME,boundary_rule=BOUNDARY_RULE,
        colour_validation=errors,frame_status="Provisional for Oxford exports"),indent=2),encoding="utf-8")
    print("Saved",out.resolve(),"| colour symmetry error",errors["orix_generic_equivalence_max_rgb_error"])


if __name__ == "__main__":
    main()
