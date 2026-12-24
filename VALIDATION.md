# Validation and scope

The software was tested with synthetic fixtures and experimental Oxford H5OINA EBSD maps. This document distinguishes computational verification from assumptions that must be checked for each dataset. No experimental datasets or unpublished figures are included.

## Computational verification

| Verification | Scope and outcome |
|---|---|
| Crystal geometry | The direct and reciprocal bases, unit plane normals and angular-deviation calculations were checked against analytic monoclinic geometry in both supported crystal frames. |
| Rotation conventions | The passive Bunge sample-to-crystal matrix was checked against SciPy's intrinsic ZXZ rotation convention and Orix 0.13.2. A comparison of 10,000 indexed experimental pixels reported matrix and transformed-vector discrepancies below 10⁻¹², and angular differences below 10⁻¹¹ degrees for the three default planes. These are numerical consistency checks, not EBSD accuracy estimates. |
| Data handling | Synthetic H5OINA-style round-trip testing and experimental file reading verified phase-based validity, retention of valid zero Euler angles, pixel counts and coordinate-based reconstruction of the map grid. |
| IPF and symmetry | Unique-b 2/m symmetry operations, canonical boundary reduction and stereographic projection were checked. Four generic symmetry-equivalent directions returned identical Orix RGB values. Both IPF scripts perform a runtime colour-equivalence check. |
| Experimental outputs | Screening and IPF plotting were exercised on experimental H5OINA datasets. A separate comparison of original AZtec IPF output and Euler-derived directions supported the working sample-to-crystal and sample-Z conventions; it also identified a difference in image display orientation. The comparison was approximate and does not demonstrate exact RGB reproduction or unambiguously distinguish c from c*. |

All nine automated tests passed with the final computational implementation in the local Windows Python 3.12 environment (Orix 0.13.2, NumPy 1.26.4, h5py 3.11.0, Matplotlib 3.9.2). The final version retains the tested computational code; the release version identifier and public documentation were updated.

## Reproduce the checks

From the repository root:

```bash
python -m pip install -r requirements-test.txt
python -m pip install -r requirements-ipf.txt
python -m unittest discover -s tests -v
```

The suite covers rotation, lattice geometry, plane-normal symmetry, pixel-grid mapping and validity, H5OINA round-trip, IPF projection, unique-b reduction and colour equivalence. Tests requiring unavailable optional dependencies are reported as skipped, not passed.

For a specific experimental file:

```bash
python validate_rotation.py "sample.h5oina" --output sample_validation.json
```

The validator quantifies component-wise matrix and vector differences and differences in the acute plane angles for a seeded random subset of indexed pixels. It uses raw rotations without crystallographic symmetry reduction and does not establish the physical correctness of an input reference frame.

## Application limits

- The input is assumed to have indexed, regular orthogonal-grid EBSD data, Bunge angles and a unique-b monoclinic lattice. An appropriate phase ID and lattice parameters are required.
- Confirm the actual export's crystal Cartesian basis and sample surface normal; choose the Euler transformation and units accordingly. Neither the program nor a matching IPF colour alone can identify the physical frame automatically.
- Verify image-axis orientation and register the map with the experimental images before identifying grains or measurements.
- IPF colours are a visual aid, not the crystallographic classification criterion. The Orix unique-b colour key uses a deterministic symmetry-boundary convention; colour seams may occur near sector boundaries.

All conclusions drawn from application to new data remain subject to the quality and reference-frame conventions of those data.
