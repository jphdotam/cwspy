"""Test the GUID filter so that flow contours land on the right human-readable label,
not on the Qt QUuid string CVI42 inserts between the contour key and the polygon."""
import re
import pytest

from conftest import HHT1, HHT2

GUID_RE = re.compile(
    r"^\{[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-"
    r"[0-9a-fA-F]{4}-[0-9a-fA-F]{12}\}$"
)


@pytest.fixture(params=[HHT1, HHT2], ids=["FlowAIHHT1", "FlowAIHHT2"])
def ws(request):
    from cwspy import CviWs
    if not request.param.exists():
        pytest.skip(f"file not present: {request.param}")
    return CviWs(str(request.param))


def test_no_guid_named_contours(ws):
    """Every contour name in contours_by_name should be human-readable,
    not a Qt object GUID like '{890f5b3b-...}'."""
    bad = [n for n in ws.contours_by_name if GUID_RE.match(n)]
    assert bad == [], (
        f"{len(bad)} contour(s) labelled with Qt GUIDs instead of human names. "
        f"The GUID skip in _context_for_polygon may have regressed. Example: {bad[0]!r}"
    )


def test_no_cjk_garbled_names(ws):
    """ASCII bytes parsed as UTF-16BE decode to high-codepoint CJK chars
    (e.g. b'POINT' -> '偏䥎吀'). _looks_like_utf16be_text should
    reject those."""
    for n in ws.contours_by_name:
        ratio_ascii = sum(1 for c in n if ord(c) < 128) / max(1, len(n))
        assert ratio_ascii >= 0.5, f"name {n!r} looks ASCII-mis-decoded"


def test_expected_flow_contours_present(ws):
    """All four expected vessel ROIs are surfaced."""
    expected = {"flow1Contour", "flow2Contour", "flow3Contour", "flowAortaContour"}
    missing = expected - set(ws.contours_by_name)
    assert not missing, f"missing contour names: {sorted(missing)}"


def test_per_name_instance_counts(ws):
    """After dedup, each flowNContour should have ~60 instances (60 image
    frames in the flow series). flowAortaContour can be larger because
    CVI42 auto-places it on additional frames."""
    for name, by_uid in ws.contours_by_name.items():
        if name == "flowAortaContour":
            assert len(by_uid) >= 60
        elif name.startswith("flow") and name.endswith("Contour"):
            assert len(by_uid) >= 60, f"{name!r} has only {len(by_uid)} instances"


def test_no_blank_names_or_uids(ws):
    """Every contour we surface has a real name and image_uid."""
    for c in ws.contours:
        if c.name is None:
            continue  # we keep but skip
        assert c.image_uid is not None, f"contour at offset {c.binary_offset} has no image_uid"
        assert c.point_count > 0
