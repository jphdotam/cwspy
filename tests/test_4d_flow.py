"""Test the 4D-flow extractor against known dimensionality and counts.

These tests also assert that loading via the unified ``CviWs`` entry
point gives the same ``Flow4D`` content as calling ``extract_flow4d``
directly — i.e. you don't need to load the file twice to get both APIs.
"""
import re
import pytest

from conftest import FLOW4D


@pytest.fixture(scope="module")
def flow4d():
    from cwspy import extract_flow4d
    if not FLOW4D.exists():
        pytest.skip(f"file not present: {FLOW4D}")
    return extract_flow4d(str(FLOW4D))


@pytest.fixture(scope="module")
def ws():
    """Same file loaded through the unified CviWs class."""
    from cwspy import CviWs
    if not FLOW4D.exists():
        pytest.skip(f"file not present: {FLOW4D}")
    return CviWs(str(FLOW4D))


def test_dimensionality_phases_planes(flow4d):
    """The 4D-flow file should carry 25 cardiac phases and 4 anatomical planes."""
    assert flow4d.phases == list(range(25))
    assert flow4d.planes == [1, 2, 3, 4]


def test_study_uid_present(ws):
    """study_uid lives on the CviWs (it's a file-level thing, not per-section)."""
    assert ws.study_uid is not None
    assert ws.study_uid.startswith("1.3.12.2.1107")


def test_unified_loader_matches_standalone(ws, flow4d):
    """CviWs(path).flow4d == extract_flow4d(path)."""
    assert ws.flow4d.phases == flow4d.phases
    assert ws.flow4d.planes == flow4d.planes
    assert ws.flow4d.vessel_contours == flow4d.vessel_contours
    assert ws.flow4d.rect_rois == flow4d.rect_rois
    assert ws.flow4d.has_data


def test_only_flow_page_has_contours(flow4d):
    """Of the 7 AnalysisPages (Flow, Registration, WSS, EL, RPM, Valve, PWV),
    only 'Flow' carries drawn vessel contours."""
    assert list(flow4d.vessel_contours.keys()) == ["Flow"]


def test_vessel_contour_names(flow4d):
    """Three vessel ROIs: flow1Contour, flow2Contour, flow3Contour."""
    names = set(flow4d.vessel_contours["Flow"])
    assert names == {"flow1Contour", "flow2Contour", "flow3Contour"}


def test_vessel_contour_counts_per_name(flow4d):
    """flow1/2 cover one plane each across all 25 phases (25 contours).
    flow3 covers two planes (3 and 4), so ~50 contours minus a couple
    of empty-polygon (phase, plane) gaps in this file."""
    vc = flow4d.vessel_contours["Flow"]
    assert len(vc["flow1Contour"]) == 25
    assert len(vc["flow2Contour"]) == 25
    assert len(vc["flow3Contour"]) == 48


def test_total_vessel_contours(flow4d):
    total = sum(len(by_pp) for by_pp in flow4d.vessel_contours["Flow"].values())
    assert total == 98


def test_phase_plane_keys_well_formed(flow4d):
    """Each (phase, plane) key is a tuple of ints in the expected ranges."""
    for name, by_pp in flow4d.vessel_contours["Flow"].items():
        for (phase, plane), pts in by_pp.items():
            assert 0 <= phase <= 24, f"{name}: bad phase {phase}"
            assert 1 <= plane <= 4,  f"{name}: bad plane {plane}"
            assert len(pts) >= 50,    f"{name}: implausibly small contour at ({phase},{plane})"


def test_flow1_only_on_plane_1(flow4d):
    """flow1Contour appears only on Plane 1 across all phases."""
    planes_used = {pl for (_, pl) in flow4d.vessel_contours["Flow"]["flow1Contour"]}
    assert planes_used == {1}


def test_flow2_only_on_plane_2(flow4d):
    planes_used = {pl for (_, pl) in flow4d.vessel_contours["Flow"]["flow2Contour"]}
    assert planes_used == {2}


def test_flow3_spans_planes_3_and_4(flow4d):
    planes_used = {pl for (_, pl) in flow4d.vessel_contours["Flow"]["flow3Contour"]}
    assert planes_used == {3, 4}


def test_rect_roi_count(flow4d):
    """4400 computation-plane rectangles."""
    assert len(flow4d.rect_rois) == 4400


def test_every_rect_has_image_uid(flow4d):
    """Each RECT ROI carries a DICOM image UID for the reformatted slice it
    was computed against."""
    missing = [r for r in flow4d.rect_rois if not r["image_uid"]]
    assert not missing, f"{len(missing)}/{len(flow4d.rect_rois)} RECTs lack an image_uid"


def test_rect_image_uids_are_dicom_shaped(flow4d):
    """Image UIDs follow DICOM-shape: digits and dots only."""
    pat = re.compile(r"^\d[\d\.]{20,}\d$")
    bad = [r for r in flow4d.rect_rois if not pat.match(r["image_uid"])]
    assert not bad, f"non-DICOM image_uid example: {bad[0]['image_uid']!r}"


def test_rect_corners_are_4_points(flow4d):
    """Every RECT ROI has exactly 4 corners (it's a rectangle)."""
    for r in flow4d.rect_rois:
        assert len(r["corners"]) == 4, f"RECT @{r['binary_offset']} has {len(r['corners'])} corners"


def test_rect_uuids_are_unique(flow4d):
    """The 4400 RECT ROIs each have a distinct Qt QUuid."""
    uuids = [r["uuid"] for r in flow4d.rect_rois if r["uuid"]]
    assert len(uuids) == len(set(uuids)) == 4400


def test_to_json_friendly_roundtrip(flow4d):
    """Flow4D.to_json_friendly() produces a dict that's json-serialisable."""
    import json
    j = flow4d.to_json_friendly()
    s = json.dumps(j)  # would raise if there were tuple keys etc.
    assert len(s) > 0
    # Vessel contours have been stringified
    fc = j["vessel_contours"]["Flow"]["flow1Contour"]
    assert all(k.startswith("phase") and "_plane" in k for k in fc)
