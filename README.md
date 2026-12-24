# Monazite EBSD Orientation

[![DOI](https://zenodo.org/badge/github/1509734818.svg)](https://doi.org/10.5281/zenodo.25592374)

**Version 1.1.0 · Yukun Xing, The University of Melbourne**

A Python tool for screening the crystallographic orientation of polished monazite surfaces using indexed electron backscatter diffraction (EBSD) data in the Oxford Instruments H5OINA format.

The tool calculates the angular deviation between the sample surface normal and selected crystallographic plane normals. It produces angle maps, threshold-based masks and pixel-level statistics, with optional inverse pole figure (IPF) maps and colour keys. The geometry is designed for unique-b monoclinic crystals.

![Synthetic example of plane screening](examples/synthetic_screening.png)

*Illustration using entirely synthetic orientations; no experimental data are distributed with this repository.*

## Installation

Python 3.11 or later is recommended. Open a terminal in the repository folder and install the core dependencies:

```bash
python -m pip install -r requirements.txt
```

For optional IPF colouring and rotation validation against Orix:

```bash
python -m pip install -r requirements-ipf.txt
```

The IPF modules were tested with Orix 0.13.2. Orix is not required for the core plane-screening calculation.

## Quick start

Replace `sample.h5oina` with your input filename or absolute path. Run the commands from the repository folder.

```bash
python ebsd_orientation.py "sample.h5oina" --output sample_screening
```

By default, the tool screens indexed pixels within a strict 30° angular deviation of the (100), (010) and (001) planes.

Optional outputs and numerical verification:

```bash
python ipf_map.py "sample.h5oina" --output sample_ipf
python ipf_colour_key.py --input "sample.h5oina" --output sample_key
python validate_rotation.py "sample.h5oina" --output sample_validation.json
```

In Jupyter Notebook, navigate to the repository folder and replace `python` at the start of each command with `%run`. Run each command in a separate cell. Input files are read-only; output directories and files must not already exist.

To try the workflow without experimental data:

```bash
python examples/make_synthetic.py synthetic.h5oina
python ebsd_orientation.py synthetic.h5oina --output synthetic_screening
```

## Configuration

| Option | Default | Description |
|---|---|---|
| `--frame` | `a_star_b_c` | Crystal Cartesian frame: X ∥ a*, Y ∥ b, Z ∥ c. Alternative: `a_b_c_star` (X ∥ a, Y ∥ b, Z ∥ c*). |
| `--direction` | `lab2crystal` | Bunge sample-to-crystal transformation. Use `crystal2lab` for the inverse convention. |
| `--normal` | `0 0 1` | Sample-frame surface normal, normalised internally. |
| `--unit` | `radians` | Euler-angle units; alternatively `degrees`. |
| `--lattice` | File header | Override with a, b, c (Å) and β (degrees); standalone colour key defaults to 6.790, 7.020, 6.467, 103.38. |
| `--threshold` | 30 | Strict acute-angle threshold in degrees. |
| `--phase` | 1 | Selected indexed phase ID in the H5OINA data. |
| `--group` | `1/EBSD` | H5OINA EBSD data group. |
| `--planes` | (100), (010), (001) | Plane screening only. Repeat the option for specific planes, e.g. `--planes 1 0 0 --planes 0 0 1`. |

Example: use the alternative crystal frame and a 20° threshold, **only if these settings suit the input and analysis**.

```bash
python ebsd_orientation.py "sample.h5oina" --frame a_b_c_star --threshold 20 --output sample_screening_20
```

Run each script with `--help` for its applicable arguments. Use consistent frame, Euler convention, lattice, surface normal and threshold settings where applicable. Custom plane indices identify individual planes with opposite normals treated as equivalent; they are not automatically expanded to all symmetry-equivalent members of a general {hkl} family.

## Method

Let A be the direct lattice basis matrix, with basis vectors stored as columns. The reciprocal basis is B = A⁻ᵀ. A crystallographic plane (hkl) has a unit normal n proportional to B(h,k,l)ᵀ.

For a passive Bunge sample-to-crystal rotation g, the sample surface normal s is transformed to crystal coordinates as s_c = gs. The acute angular deviation is:

```text
theta = acos(clip(abs(dot(unit(s_c), unit(n))), 0, 1))
selected = theta_degrees < threshold
```

The absolute dot product treats opposite plane normals as equivalent. This is a **plane-normal** calculation using the full monoclinic lattice geometry, not a comparison with direct crystallographic axes or a classification based on IPF colour. Indexed pixels with finite Euler angles are selected by phase ID; valid zero Euler angles are retained.

The optional IPF maps use Orix TSL direction colours with explicit unique-b 2/m symmetry (twofold axis along Y). The IPF maps, colour keys and RGB tables share the same colouring function. These colours are not intended to reproduce the proprietary Oxford AZtec colour algorithm exactly.

## Outputs

| Script | Main outputs |
|---|---|
| `ebsd_orientation.py` | Acute-angle maps (0–90°), separate binary masks, overview, combined classification map for the default three planes, `summary.csv`, `pixel_results.npz`, `metadata.json`. |
| `ipf_map.py` | IPF map in native pixel resolution and presentation PNG, colour key and metadata. |
| `ipf_colour_key.py` | PNG/SVG keys with plane-normal markers, optional threshold contours and direct axes, direction/RGB CSV, legend and metadata. |
| `validate_rotation.py` | JSON report comparing raw rotation matrices, sample-normal transformations and plane angles against Orix. |

The default combined map uses red for (100), green for (010), blue for (001), grey for other indexed pixels, black for excluded pixels and white for overlapping masks. Percentages refer to valid pixels of the selected phase, **not grain counts**. Thresholds or plane sets that overlap produce independent masks. The NPZ stores continuous angles and the coordinate-to-grid mapping so results can be filtered again without repeating the rotation calculation.

## Validation and assumptions

**What has been verified**

- Monoclinic direct/reciprocal geometry, angle calculations and rotation conventions against independent numerical implementations.
- H5OINA reading and coordinate-based grid reconstruction using synthetic and experimental data.
- Unique-b symmetry reduction, IPF projection and colour consistency for symmetry-equivalent directions.
- Successful screening of multiple experimental maps, and an approximate external comparison of the IPF direction mapping with an original AZtec output.
- All nine automated tests passed in the tested Python/Orix environment.

**What users must verify before interpreting their results**

- **Crystal reference frame:** confirm the Cartesian basis used by the exported Euler angles, particularly Z ∥ c versus Z ∥ c*. The default is a working convention, not an automatic identification of the export's reference frame.
- **Sample reference frame and Euler convention:** confirm the transformation direction, units and that the specified sample normal is the actual polished-surface normal. No additional stage or scan rotation is imposed.
- **Data quality:** confirm the phase ID, lattice parameters, EBSD indexing quality, regular orthogonal grid and suitable angular threshold.
- **Spatial alignment:** check image orientation and registration against the experimental images; output rasters use `origin="lower"`.
- **Scope:** the software screens pixels; it does not perform indexing, grain segmentation, physical reference-frame calibration or automated registration.

See [VALIDATION.md](VALIDATION.md) for the scope of the checks and instructions for reproducing them. Numerical agreement does not establish the physical coordinate conventions of an arbitrary EBSD export.

## References

- Bunge, H.-J. (1982). *Texture Analysis in Materials Science: Mathematical Methods*. Butterworths.
- Oxford Instruments. [H5OINA File Specification](https://github.com/oinanoanalysis/h5oina/blob/master/H5OINAFile.md).
- [Orix documentation](https://orix.readthedocs.io/) and [source code](https://github.com/pyxem/orix).

## Citation

If this software is used in research, please cite the specific version used. For v1.1.0: Xing, Y. (2026). *Monazite EBSD Orientation* (v1.1.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25592375. See [CITATION.cff](CITATION.cff). The [concept DOI](https://doi.org/10.5281/zenodo.25592374) identifies all versions of the software.

## Acknowledgements

ChatGPT (OpenAI) was used to assist with code development, debugging, numerical verification and documentation. The author reviewed and tested the software and is responsible for its scientific application.

## Licence

Distributed under the [MIT License](LICENSE).
