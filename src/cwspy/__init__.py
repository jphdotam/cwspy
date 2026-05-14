"""cwspy — read Circle CVI42 ``.cvi42ws`` workspace files in pure Python.

These files are zlib-compressed Qt-style binary streams that store
contours, annotations, and per-image metadata for cardiac MR analysis.

Public API:
    decompress(path)         - raw decompressed bytes
    parse_schema(data)       - (schema_entries, end_offset)
    extract_contours(path)   - list[Contour]
    CviWs(path)              - high-level wrapper with .study_uid,
                               .contours_by_name, .contours_by_instance
                               (mirrors the CVIXML API used for the
                               ``.cvi42wsx`` XML files).

Validated against the matching ``.cvi42wsx`` XML export: every contour
extracted with byte-for-byte matching coordinates.
"""

from __future__ import annotations

import re
import struct
import zlib
from dataclasses import dataclass, field, asdict
from pathlib import Path

__version__ = "0.1.0"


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


def extract_contours(path):
    """Extract every contour from a .cvi42ws workspace file."""
    data = decompress(path)
    out = []
    for off, cnt, pts, end in _find_polygons(data):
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


# ---------------------------------------------------------------------------
# High-level wrapper (mirrors the CVIXML API for .cvi42wsx XML files)
# ---------------------------------------------------------------------------


def _find_first_dicom_uid(data):
    """The Study UID is the first DICOM-style UID stored as UTF-16BE
    in the file (lives near the top of the data section in StudyMapStates).
    """
    for _, s in _find_utf16_strings(data):
        if UID_RE.match(s):
            return s
    return None


class CviWs:
    """High-level reader for a ``.cvi42ws`` workspace file.

    Mirrors the CVIXML API used for the matching XML export::

        ws = CviWs("data/...cvi42ws")
        ws.study_uid                                # '1.2.840...'
        ws.contours_by_name['flow1Contour'][uid]    # [{'x':..,'y':..}, ...]
        ws.contours_by_instance[uid]['flow1Contour']

    Coordinates are reported in pixel space (already divided by the
    per-contour SubpixelResolution). Raw sub-pixel integers and metadata
    are kept in ``self.contours``.
    """

    def __init__(self, path):
        self.path = str(path)
        self.study_uid = None
        self.contours = []
        self.contours_by_name = {}
        self.contours_by_instance = {}
        self._parse()

    def _parse(self):
        data = decompress(self.path)
        self.study_uid = _find_first_dicom_uid(data)
        self.contours = extract_contours(self.path)
        self.contours_by_name = self._build_by_name()
        self.contours_by_instance = self._build_by_instance()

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
        return (
            f"CviWs(path={self.path!r}, study_uid={self.study_uid!r}, "
            f"contours={len(self.contours)}, names={list(self.contours_by_name.keys())})"
        )


__all__ = [
    "Contour",
    "CviWs",
    "decompress",
    "extract_contours",
    "parse_schema",
    "__version__",
]
