"""cwspy — read Circle CVI42 ``.cvi42ws`` workspace files in pure Python.

These files are zlib-compressed Qt-style binary streams that store
contours, annotations, and per-image metadata for cardiac MR analysis.

Public API:
    CviWs(path)              - high-level wrapper. After construction, exposes
                               both the regular 2D contours and (if present)
                               the 4D-flow vessel contours + computation-plane
                               rectangles from a single parse of the file.
    Contour                  - dataclass for one 2D contour
    Flow4D                   - dataclass for the 4D-flow segment of the file
    decompress(path)         - raw decompressed bytes
    parse_schema(data)       - (schema_entries, end_offset)
    extract_contours(path)   - list[Contour] (low-level helper)
    extract_flow4d(path)     - Flow4D (low-level helper)

The 2D extractor is validated against the matching ``.cvi42wsx`` XML
export: every contour reproduced byte-for-byte.
"""

from __future__ import annotations

import re
import struct
import zlib
from collections import defaultdict
from dataclasses import dataclass, field, asdict
from pathlib import Path

__version__ = "0.2.0"


# ---------------------------------------------------------------------------
# Low-level helpers
# ---------------------------------------------------------------------------

MAGIC = b"\xb0\x01\xa7\xae"
USER_TYPE_MARKER = 0x00000100  # QMetaType::User in Qt 4
UID_RE = re.compile(r"^\d[\d\.]{20,}\d$")
# Qt-style GUIDs (e.g. "{1d2e53a2-9983-4b30-8fbf-dac4d334b1f4}") that newer
# .cvi42ws exports insert between the semantic contour name and the polygon.
# We need to skip these when walking backwards from a polygon so we land on
# the human-readable label (e.g. "flow1Contour") instead.
GUID_RE = re.compile(
    r"^\{[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-"
    r"[0-9a-fA-F]{4}-[0-9a-fA-F]{12}\}$"
)

# 4D-flow specific patterns
_GROUP_RE = re.compile(r"AnalysisPage_(\w+)_Phase_(\d+)_Plane_(\d+)")
_VESSEL_NAME_RE = re.compile(r"^flow[0-9]+Contour$")
_RECT_NAME = "flow4dRectRoiContour"


def decompress(path):
    """Read a .cvi42ws file and return its decompressed bytes."""
    raw = Path(path).read_bytes()
    data = zlib.decompress(raw)
    if not data.startswith(MAGIC):
        raise ValueError(
            f"Decompressed stream does not start with cvi42 magic "
            f"({MAGIC.hex()}); got {data[:4].hex()}"
        )
    return data


def _try_schema_entry(data, p):
    if p + 12 > len(data):
        return None
    keylen = struct.unpack(">I", data[p:p + 4])[0]
    if not (2 <= keylen <= 400 and keylen % 2 == 0):
        return None
    if p + 4 + keylen + 12 > len(data):
        return None
    blob = data[p + 4:p + 4 + keylen]
    try:
        key = blob.decode("utf-16-be")
    except UnicodeDecodeError:
        return None
    if not key or "\x00" in key or not all(c.isprintable() or c == " " for c in key):
        return None
    p2 = p + 4 + keylen
    type_marker = struct.unpack(">I", data[p2:p2 + 4])[0]
    if type_marker != USER_TYPE_MARKER:
        return None
    namelen = struct.unpack(">I", data[p2 + 4:p2 + 8])[0]
    if not (1 <= namelen <= 60):
        return None
    name_blob = data[p2 + 8:p2 + 8 + namelen]
    if not all(32 <= b < 127 for b in name_blob):
        return None
    try:
        tname = name_blob.decode("ascii")
    except UnicodeDecodeError:
        return None
    return key, tname, p2 + 8 + namelen


def parse_schema(data, start=20):
    """Parse the schema table at the start of the file.

    Returns (schema, end_offset).
    """
    schema = []
    p = start
    while True:
        r = _try_schema_entry(data, p)
        if r is not None:
            key, tname, p = r
            schema.append((key, tname))
            continue
        found = False
        for gap in (4, 8, 12, 16, 20):
            r = _try_schema_entry(data, p + gap)
            if r is not None:
                key, tname, p = r
                schema.append((key, tname))
                found = True
                break
        if not found:
            break
    return schema, p


def _looks_like_utf16be_text(s):
    """Reject strings that are clearly ASCII bytes misinterpreted as UTF-16BE."""
    if not s:
        return False
    ascii_chars = sum(1 for c in s if ord(c) < 128)
    return ascii_chars / len(s) >= 0.5


def _find_utf16_strings(buf, base=0):
    out = []
    i = 0
    n = len(buf)
    while i < n - 4:
        L = struct.unpack(">I", buf[i:i + 4])[0]
        if 2 <= L <= 400 and L % 2 == 0 and i + 4 + L <= n:
            blob = buf[i + 4:i + 4 + L]
            try:
                s = blob.decode("utf-16-be")
                if (
                    s
                    and "\x00" not in s
                    and all(c.isprintable() or c == " " for c in s)
                    and _looks_like_utf16be_text(s)
                ):
                    out.append((base + i, s))
                    i += 4 + L
                    continue
            except UnicodeDecodeError:
                pass
        i += 1
    return out


def _find_ascii_strings(buf, base=0, max_len=60):
    out = []
    i = 0
    n = len(buf)
    while i < n - 4:
        L = struct.unpack(">I", buf[i:i + 4])[0]
        if 1 <= L <= max_len and i + 4 + L <= n:
            blob = buf[i + 4:i + 4 + L]
            if blob and all(32 <= b < 127 or b == 0 for b in blob):
                s = blob.rstrip(b"\x00").decode("ascii", errors="ignore")
                if s and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", s):
                    out.append((base + i, s))
                    i += 4 + L
                    continue
        i += 1
    return out


def _utf16_strs_in(data, start, end):
    """Lighter UTF-16BE scanner used by the 4D-flow extractor.

    Differs from _find_utf16_strings in maximum length cap (200 vs 400)
    and that it returns offsets relative to the original ``data`` buffer
    directly rather than via a separate ``base`` argument.
    """
    out = []
    i = start
    while i < end - 4:
        L = struct.unpack(">I", data[i:i + 4])[0]
        if 2 <= L <= 200 and L % 2 == 0 and i + 4 + L <= end:
            try:
                s = data[i + 4:i + 4 + L].decode("utf-16-be")
                if s and "\x00" not in s and all(c.isprintable() or c == " " for c in s):
                    if sum(1 for c in s if ord(c) < 128) / len(s) >= 0.5:
                        out.append((i, s))
                        i += 4 + L
                        continue
            except UnicodeDecodeError:
                pass
        i += 1
    return out


def _closest_uid_before(data, off, window=2000):
    """Return the closest DICOM-shaped UID found in data[off-window:off]."""
    start = max(0, off - window)
    best = None
    i = start
    while i < off - 4:
        L = struct.unpack(">I", data[i:i + 4])[0]
        if 20 <= L <= 200 and L % 2 == 0 and i + 4 + L <= off:
            try:
                s = data[i + 4:i + 4 + L].decode("utf-16-be")
                if UID_RE.match(s):
                    best = s
                    i += 4 + L
                    continue
            except UnicodeDecodeError:
                pass
        i += 1
    return best


# ---------------------------------------------------------------------------
# Polygon (contour) extraction
# ---------------------------------------------------------------------------


@dataclass
class Contour:
    """One drawn contour with surrounding context.

    ``points`` are in the sub-pixel grid. Divide by ``subpixel_resolution``
    to convert to pixel coordinates.
    """

    binary_offset: int
    name: object
    contour_type: object
    image_uid: object
    point_count: int
    subpixel_resolution: object = None
    points: list = field(default_factory=list)

    def to_dict(self):
        d = asdict(self)
        d["points"] = [list(p) for p in self.points]
        return d


def _read_field(data, p):
    """Read one (length, payload) field at byte p."""
    if p + 4 > len(data):
        return None
    L = struct.unpack(">I", data[p:p + 4])[0]
    if p + 4 + L > len(data) or L > 1_000_000:
        return None
    return L, data[p + 4:p + 4 + L], p + 4 + L


def _extract_subpixel_resolution(data, polygon_end):
    """Read SubpixelResolution which sits at offset +3 fields after the
    Points polygon in the observed contour layout: PointsBeforeRotation,
    RotationAngle, SubpixelResolution. Returns None on unexpected layout.
    """
    p = polygon_end
    r = _read_field(data, p)
    if r is None: return None
    _, _, p = r
    r = _read_field(data, p)
    if r is None: return None
    L2, _, p = r
    if L2 != 8:
        return None
    r = _read_field(data, p)
    if r is None: return None
    L3, payload, _ = r
    if L3 != 2:
        return None
    return struct.unpack(">h", payload)[0]


def _find_polygons(data):
    """Yield (offset, count, points, polygon_end) for every QPolygon."""
    i = 8
    n = len(data)
    while i < n - 8:
        cnt = struct.unpack(">I", data[i:i + 4])[0]
        if 1 <= cnt <= 100_000 and i + 4 + cnt * 8 <= n:
            outer_len = struct.unpack(">I", data[i - 4:i])[0]
            if outer_len == 4 + cnt * 8:
                coords = struct.unpack(f">{cnt * 2}i", data[i + 4:i + 4 + cnt * 8])
                if all(0 <= c <= 100_000 for c in coords):
                    xs = coords[0::2]
                    ys = coords[1::2]
                    end = i + 4 + cnt * 8
                    yield i, cnt, list(zip(xs, ys)), end
                    i = end
                    continue
        i += 1


def _context_for_polygon(data, polygon_offset, window=5000):
    """Walk back to find name, contour type, image UID."""
    start = max(0, polygon_offset - window)
    chunk = data[start:polygon_offset]

    u16 = _find_utf16_strings(chunk, base=start)
    name = None
    image_uid = None
    for _, s in reversed(u16):
        if image_uid is None and UID_RE.match(s):
            image_uid = s
            continue
        # Skip Qt object GUIDs — they sit between the human-readable contour
        # name and the polygon in newer .cvi42ws files but are not the label.
        if GUID_RE.match(s):
            continue
        if name is None and not UID_RE.match(s) and len(s) >= 3:
            name = s
        if name is not None and image_uid is not None:
            break

    contour_type = None
    near_start = max(0, polygon_offset - 64)
    near = _find_ascii_strings(data[near_start:polygon_offset], base=near_start)
    if near:
        contour_type = near[-1][1]

    return name, contour_type, image_uid


def _find_first_dicom_uid(data):
    """The Study UID is the first DICOM-style UID stored as UTF-16BE
    in the file (lives near the top of the data section in StudyMapStates).
    """
    for _, s in _find_utf16_strings(data):
        if UID_RE.match(s):
            return s
    return None


def _extract_contours_from_data(data, polys=None):
    """Extract every 2D contour from already-decompressed bytes."""
    if polys is None:
        polys = list(_find_polygons(data))
    out = []
    for off, cnt, pts, end in polys:
        name, ctype, uid = _context_for_polygon(data, off)
        sub = _extract_subpixel_resolution(data, end)
        out.append(
            Contour(
                binary_offset=off,
                name=name,
                contour_type=ctype,
                image_uid=uid,
                point_count=cnt,
                subpixel_resolution=sub,
                points=pts,
            )
        )
    return out


def extract_contours(path):
    """Extract every 2D contour from a .cvi42ws workspace file."""
    return _extract_contours_from_data(decompress(path))


# ---------------------------------------------------------------------------
# 4D-flow extraction
# ---------------------------------------------------------------------------

# The 4D-flow file format is two sections rather than one:
#
# 1. VolumeStates / per-vessel section (early bytes):
#    ~4,400 flow4dRectRoiContour records — one per "computation plane" the
#    analysis algorithm uses for velocity sampling along each vessel. Each
#    record has a 4-corner bounding rectangle plus a reference to a DICOM
#    image UID (the reformatted slice the algorithm worked on).
#
# 2. StudyMapStates / MprSysCapture section (last ~1 MB of the file):
#    The user-visible vessel-boundary contours (flow1Contour, flow2Contour,
#    flow3Contour) drawn on 4 anatomical planes across 25 cardiac phases.
#    Each contour sits inside a Phase_X_Plane_Y group on an
#    AnalysisPage_<name> parent (only the "Flow" page carries contours;
#    the others — Registration / WSS / EL / RPM / Valve / PWV — are view
#    captures with no drawn ROIs).
#
# So contour data is 2D per (Plane, Phase): a 2D contour shape on each of
# 4 anatomical cross-sectional planes, replicated across 25 cardiac frames.
#
# About DICOM image UIDs:
#   - RECT ROIs: each carries a reachable DICOM image UID (extracted here).
#   - Vessel contours: NO DICOM image UID is stored in the file alongside
#     them, because they're drawn on reformatted views that CVI42 computes
#     on the fly from the underlying 3D 4D-flow volume rather than on
#     stored DICOM frames. Only the parent study_uid is available.


@dataclass
class Flow4D:
    """4D-flow contents of a workspace file.

    Attributes:
        phases: sorted list of cardiac-phase indices present.
        planes: sorted list of anatomical-plane indices present.
        vessel_contours: nested dict::

            vessel_contours[page][name][(phase, plane)] = [(x, y), ...]

            ``page`` is the AnalysisPage name (usually only ``"Flow"`` has
            drawn contours), ``name`` is the vessel ROI label
            (e.g. ``"flow1Contour"``). Points are in pixel space.

        rect_rois: list of computation-plane rectangles. Each is a dict::

            {"uuid": str | None,
             "image_uid": str | None,       # DICOM SOP Instance UID
             "corners": [(x, y), (x, y), (x, y), (x, y)],
             "binary_offset": int}
    """

    phases: list = field(default_factory=list)
    planes: list = field(default_factory=list)
    vessel_contours: dict = field(default_factory=dict)
    rect_rois: list = field(default_factory=list)

    @property
    def has_data(self):
        """True if this file actually carries 4D-flow content."""
        return bool(self.vessel_contours) or bool(self.rect_rois)

    def to_json_friendly(self):
        """Convert tuple-keyed dicts to string-keyed for JSON serialisation."""
        vc = {}
        for page, by_name in self.vessel_contours.items():
            vc[page] = {
                nm: {f"phase{p}_plane{pl}": pts for (p, pl), pts in by_pp.items()}
                for nm, by_pp in by_name.items()
            }
        return {
            "phases":          self.phases,
            "planes":          self.planes,
            "vessel_contours": vc,
            "rect_rois":       self.rect_rois,
        }


def _extract_flow4d_from_data(data, polys=None):
    """Extract the 4D-flow section from already-decompressed bytes."""
    if polys is None:
        polys = list(_find_polygons(data))

    # --- 1. Vessel-boundary contours (the user-relevant segmentation) ---
    vessel = defaultdict(lambda: defaultdict(dict))
    seen_vessel = set()
    for off, cnt, pts, end in polys:
        if cnt < 50:
            continue  # skip RECT (4-pt) and 3-vector misreads
        strs = _utf16_strs_in(data, max(0, off - 4000), off)
        name = next((s for _, s in reversed(strs) if _VESSEL_NAME_RE.match(s)), None)
        grp = next((s for _, s in reversed(strs) if "Phase_" in s and "Plane_" in s), None)
        if not (name and grp):
            continue
        m = _GROUP_RE.search(grp)
        if not m:
            continue
        page, phase, plane = m.group(1), int(m.group(2)), int(m.group(3))
        key = (page, name, phase, plane)
        if key in seen_vessel:
            continue  # skip duplicate PointsBeforeRotation polygon
        seen_vessel.add(key)
        sub = _extract_subpixel_resolution(data, end) or 1
        vessel[page][name][(phase, plane)] = [(x / sub, y / sub) for x, y in pts]

    # --- 2. RECT ROIs (computation planes) — each carries a DICOM UID ---
    rects = []
    seen_rect = set()
    for off, cnt, pts, end in polys:
        if cnt != 4:
            continue
        strs = _utf16_strs_in(data, max(0, off - 200), off)
        rname = next((s for _, s in reversed(strs) if s == _RECT_NAME), None)
        if rname is None:
            continue
        guid = next((s for _, s in reversed(strs)
                     if s.startswith("{") and s.endswith("}")), None)
        # The DICOM image UID sits ~350-400 bytes before each RECT polygon.
        image_uid = _closest_uid_before(data, off, window=2000)
        # Skip the second (PointsBeforeRotation) polygon of the same record.
        if guid and guid in seen_rect:
            continue
        if guid:
            seen_rect.add(guid)
        sub = _extract_subpixel_resolution(data, end) or 1
        rects.append({
            "uuid":          guid,
            "image_uid":     image_uid,
            "corners":       [(x / sub, y / sub) for x, y in pts],
            "binary_offset": off,
        })

    phases = sorted({p for pg in vessel.values() for nm in pg.values() for (p, _) in nm})
    planes = sorted({pl for pg in vessel.values() for nm in pg.values() for (_, pl) in nm})

    return Flow4D(
        phases=phases,
        planes=planes,
        vessel_contours={pg: dict(nm) for pg, nm in vessel.items()},
        rect_rois=rects,
    )


def extract_flow4d(path):
    """Parse the 4D-flow section of a .cvi42ws file.

    Returns a :class:`Flow4D`. If the file has no 4D-flow content, the
    returned object will have empty ``vessel_contours`` / ``rect_rois``
    (check ``.has_data``).
    """
    return _extract_flow4d_from_data(decompress(path))


# ---------------------------------------------------------------------------
# High-level wrapper (mirrors the CVIXML API for .cvi42wsx XML files)
# ---------------------------------------------------------------------------


class CviWs:
    """High-level reader for a ``.cvi42ws`` workspace file.

    Parses the file once on construction and exposes both the regular
    2D contours and (if present) the 4D-flow data::

        ws = CviWs("data/...cvi42ws")

        # 2D API — mirrors the CVIXML helper used for .cvi42wsx XML exports
        ws.study_uid                                # '1.2.840...'
        ws.contours_by_name['flow1Contour'][uid]    # [{'x':..,'y':..}, ...]
        ws.contours_by_instance[uid]['flow1Contour']
        ws.points_for(uid, 'flow1Contour')

        # 4D-flow API — populated when the file carries 4D-flow content
        ws.flow4d.has_data                          # True for 4D-flow files
        ws.flow4d.phases                            # [0, 1, ..., 24]
        ws.flow4d.planes                            # [1, 2, 3, 4]
        ws.flow4d.vessel_contours['Flow']['flow1Contour'][(phase, plane)]
        ws.flow4d.rect_rois[i]                      # {'uuid', 'image_uid', ...}

    Coordinates surfaced by ``contours_by_name`` / ``contours_by_instance``
    / ``points_for`` are already in pixel space (raw sub-pixel integers
    divided by the per-contour ``SubpixelResolution``). Raw integer
    coordinates and per-contour metadata are kept on ``self.contours``.
    """

    def __init__(self, path):
        self.path = str(path)
        self.study_uid = None
        self.contours = []
        self.contours_by_name = {}
        self.contours_by_instance = {}
        self.flow4d = Flow4D()
        self._parse()

    def _parse(self):
        data = decompress(self.path)
        polys = list(_find_polygons(data))
        self.study_uid = _find_first_dicom_uid(data)
        self.contours = _extract_contours_from_data(data, polys=polys)
        self.contours_by_name = self._build_by_name()
        self.contours_by_instance = self._build_by_instance()
        self.flow4d = _extract_flow4d_from_data(data, polys=polys)

    def _points_in_pixel_space(self, contour):
        sub = contour.subpixel_resolution or 1
        return [{"x": x / sub, "y": y / sub} for x, y in contour.points]

    def _resolved_contours(self):
        """Resolve duplicate (name, image_uid) entries.

        Each contour in the binary file appears as two polygons: a "Points"
        polygon (with SubpixelResolution stored as the +3 field after it,
        so subpixel_resolution is populated) and a "PointsBeforeRotation"
        polygon that has no adjacent SubpixelResolution and therefore
        loses the sub-pixel scale.  Both share the same image_uid.

        We must keep the one with subpixel_resolution set, otherwise raw
        sub-pixel integers (e.g. 360) are interpreted as pixel coords and
        the resulting contour falls outside the image, producing an empty
        mask.  When both polygons have subpixel_resolution set or both
        don't, we keep the first (smallest binary_offset).
        """
        best = {}
        for c in self.contours:
            if c.name is None or c.image_uid is None:
                continue
            key = (c.name, c.image_uid)
            existing = best.get(key)
            if existing is None:
                best[key] = c
                continue
            # Prefer the polygon with subpixel_resolution set.
            existing_has_sub = existing.subpixel_resolution is not None
            current_has_sub = c.subpixel_resolution is not None
            if current_has_sub and not existing_has_sub:
                best[key] = c
        return list(best.values())

    def _build_by_name(self):
        out = {}
        for c in self._resolved_contours():
            out.setdefault(c.name, {})[c.image_uid] = self._points_in_pixel_space(c)
        return out

    def _build_by_instance(self):
        out = {}
        for c in self._resolved_contours():
            out.setdefault(c.image_uid, {})[c.name] = self._points_in_pixel_space(c)
        return out

    def contour_names(self):
        return list(self.contours_by_name.keys())

    def instance_uids(self):
        return list(self.contours_by_instance.keys())

    def points_for(self, instance_uid, contour_name):
        """Equivalent of CVIXML._get_points_for_instance."""
        return self.contours_by_instance.get(instance_uid, {}).get(contour_name, [])

    def __repr__(self):
        head = list(self.contours_by_name.keys())[:3]
        tail = "..." if len(self.contours_by_name) > 3 else ""
        flow4d_marker = ", flow4d=yes" if self.flow4d.has_data else ""
        return (
            f"CviWs(path={self.path!r}, study_uid={self.study_uid!r}, "
            f"contours={len(self.contours)}, names={head}{tail}{flow4d_marker})"
        )


__all__ = [
    "Contour",
    "CviWs",
    "Flow4D",
    "decompress",
    "extract_contours",
    "extract_flow4d",
    "parse_schema",
    "__version__",
]
