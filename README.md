# cwspy

Pure-Python reader for Circle CVI42 `.cvi42ws` cardiac MR workspace files.

`cwspy` decompresses and parses the `.cvi42ws` files produced by [Circle Cardiovascular Imaging's CVI42](https://www.circlecvi.com/) and exposes the saved contours through a small, dependency-free API that mirrors the one most groups already use for the matching `.cvi42wsx` XML exports.

Sadly the latest version of CVI,  though a huge improvement,  don't have the XML export - I assume this must be a mistake on Circle's side, and indeed they've even told me at conferences they will sort out access!  But nothing as yet...  so I built this to allow researchers to continue to access their contours.

I've only tried this on flow contours (2D and 4D), so I'm sorry if other things don't work. It also has a 4D-flow extractor that pulls out the vessel contours (drawn on reformatted MPR planes across cardiac phases) and the per-vessel computation rectangles — same `CviWs(path)` call gets you both 2D and 4D in one go.

This was quite messy to do.  I realised quickly that the saved files clearly include zipped up serialised Qt objects,  but I just could not get them to deserialise easily.  In the end,  it was just easier to traverse over them entries and pull out the contour coordinates.

> **Disclaimer.** This project is an independent, unofficial reader. It is **not affiliated with, endorsed by, or supported by Circle Cardiovascular Imaging Inc.** "CVI42", "cvi42ws", and any related marks are the property of their respective owners. The file format was inspected from files the author was entitled to read; no Circle source code or proprietary documentation was used. The software is released into the public domain under [The Unlicense](LICENSE) and is provided **"AS IS", without warranty of any kind**. Use at your own risk — and never commit patient data to a public repository.

---

## Install

Straight from GitHub with pip:

```bash
pip install git+https://github.com/jphdotam/cwspy.git
```

Or with [uv](https://docs.astral.sh/uv/):

```bash
uv pip install git+https://github.com/jphdotam/cwspy.git
```

Pin to a specific commit / tag / branch:

```bash
pip install git+https://github.com/jphdotam/cwspy.git@v0.1.0
```

To add it as a dependency of another project, drop this line in your
`pyproject.toml`:

```toml
[project]
dependencies = [
    "cwspy @ git+https://github.com/jphdotam/cwspy.git",
]
```

`cwspy` is pure Python (3.9+) and has **no runtime dependencies**.

## Quick start

```python
from cwspy import CviWs

ws = CviWs("path/to/exam.cvi42ws")

print(ws.study_uid)            # '1.2.840.113619.2.....'
print(ws.contour_names())      # ['saendocardialContour', 'flow1Contour', ...]

# All contours of a given type, keyed by the DICOM SOP Instance UID of
# the image they were drawn on:
for instance_uid, points in ws.contours_by_name["saendocardialContour"].items():
    # points is a list of {'x': float, 'y': float} in pixel space
    ...

# Or the same data sliced the other way — all contours on one image:
for name, points in ws.contours_by_instance[instance_uid].items():
    ...

# Convenience accessor:
pts = ws.points_for(instance_uid, "saendocardialContour")
```

For 4D-flow files, the same `CviWs` instance also has a `.flow4d` attribute:

```python
from cwspy import CviWs

ws = CviWs("path/to/4d_flow.cvi42ws")

if ws.flow4d.has_data:
    print(ws.flow4d.phases)            # [0, 1, ..., 24]
    print(ws.flow4d.planes)            # [1, 2, 3, 4]

    # Vessel contours, keyed by (cardiac_phase, anatomical_plane).
    # 'Flow' is the only AnalysisPage that carries drawn contours;
    # Registration / WSS / EL / RPM / Valve / PWV pages are empty captures.
    flow1 = ws.flow4d.vessel_contours["Flow"]["flow1Contour"]
    pts   = flow1[(0, 1)]              # [(x, y), ...] on plane 1, phase 0

    # Computation-plane rectangles. Each carries a DICOM image UID for
    # the reformatted slice the velocity-sampling algorithm worked on.
    r = ws.flow4d.rect_rois[0]
    r["uuid"], r["image_uid"], r["corners"]
```

The 4D-flow vessel contours don't carry per-image DICOM UIDs — they're drawn on reformatted views that CVI42 computes on the fly from the underlying 3D 4D-flow volume rather than on stored DICOM frames. Only the `rect_rois` (computation planes) and the file-level `study_uid` reference DICOM.

## Tests

The test suite uses uv-native [dependency groups](https://peps.python.org/pep-0735/) so test dependencies aren't pulled in by users of the package:

```bash
uv sync --group test
uv run pytest
```

(Pip-only equivalent: `pip install -e . pytest lxml && pytest`.)

The suite needs real `.cvi42ws` / `.cvi42wsx` files dropped into `tests/data/`. Without them, every test **skips cleanly** rather than fails. See [`tests/data/README.md`](tests/data/README.md) for the expected filenames. Patient data is gitignored (`tests/data/*` is blocked, with only `.gitkeep` and `README.md` tracked).

## License

Released into the public domain under [The Unlicense](LICENSE). No
warranty, no liability, no rights reserved. Do whatever you want with
it.
