"""Test the 2D-contour extractor against the matching .cvi42wsx XML.

Strongest test: byte-exact coordinate comparison for all 61 contours.
"""
import pytest

from conftest import WS_2D, XML_2D

# lxml is only needed for these tests; keep the import inside the module
# but tolerate it being absent so unrelated tests can still run.
lxml_etree = pytest.importorskip("lxml.etree")

NS = {
    "Workspace": "http://www.circlecvi.com/cvi42/Workspace/",
    "Hash":      "http://www.circlecvi.com/cvi42/Workspace/Hash/",
    "Point":     "http://www.circlecvi.com/cvi42/Workspace/Point/",
    "List":      "http://www.circlecvi.com/cvi42/Workspace/List/",
}
HK = "{%s}key" % NS["Hash"]


def xml_ground_truth():
    """Mini-parse the .cvi42wsx XML into the same dict shape as CviWs.contours_by_name."""
    tree = lxml_etree.parse(str(XML_2D))
    root = tree.getroot()
    truth = []
    for ch in root.xpath(".//Hash:item[@Hash:key='Contours']", namespaces=NS):
        parent = ch.getparent()
        img_uid = parent.get(HK)
        for cn in ch.findall("Hash:item", NS):
            rec = {
                "name":      cn.get(HK),
                "image_uid": img_uid,
                "type":      None,
                "subpixel":  None,
                "points":    [],
            }
            for f in cn.findall("Hash:item", NS):
                k = f.get(HK)
                if k == "Points":
                    for li in f.findall("List:item", NS):
                        x = li.find("Point:x", NS); y = li.find("Point:y", NS)
                        if x is not None and y is not None:
                            rec["points"].append([int(x.text), int(y.text)])
                elif k == "Type":
                    rec["type"] = f.text
                elif k == "SubpixelResolution":
                    rec["subpixel"] = int(f.text)
            if rec["points"]:
                truth.append(rec)
    return truth


@pytest.fixture(scope="module")
def truth():
    if not XML_2D.exists():
        pytest.skip(f"XML ground truth not present: {XML_2D}")
    return xml_ground_truth()


@pytest.fixture(scope="module")
def ws():
    from cwspy import CviWs
    if not WS_2D.exists():
        pytest.skip(f"Binary file not present: {WS_2D}")
    return CviWs(str(WS_2D))


def test_contour_count_matches_xml(ws, truth):
    """The binary parser finds the same number of contours as the XML."""
    assert len(ws.contours) == len(truth) == 61


def test_study_uid_matches(ws, truth):
    """study_uid is the one DICOM-style UID at the top of the file."""
    # Just assert we parsed *something* DICOM-shaped
    assert ws.study_uid and "." in ws.study_uid


def test_contour_names_match(ws, truth):
    """Both 'flow1Contour' and the user annotation appear in both parsers."""
    xml_names = {t["name"] for t in truth}
    bin_names = set(ws.contours_by_name)
    assert xml_names == bin_names
    assert "flow1Contour" in xml_names
    assert "aliasing absent§§§§§userAnnotationText" in xml_names


def test_every_contour_matches_byte_exact(ws, truth):
    """For each XML contour, the binary parser produced byte-exact same points."""
    bin_records = []
    for c in ws.contours:
        if c.name is None or c.image_uid is None:
            continue
        bin_records.append({
            "name":      c.name,
            "image_uid": c.image_uid,
            "type":      c.contour_type,
            "subpixel":  c.subpixel_resolution,
            "points":    [list(p) for p in c.points],
        })

    # Match by (image_uid, point_count) — unique within this file
    matched = 0
    truth_by_key = {(t["image_uid"], len(t["points"])): t for t in truth}
    for b in bin_records:
        key = (b["image_uid"], len(b["points"]))
        if key not in truth_by_key:
            continue
        t = truth_by_key.pop(key)
        assert b["points"] == t["points"], (
            f"point mismatch for image_uid={b['image_uid']} cnt={len(b['points'])}"
        )
        assert b["type"] == t["type"]
        assert b["subpixel"] == t["subpixel"]
        matched += 1
    assert matched == 61, f"matched {matched}/61"
    assert not truth_by_key, f"XML contours with no binary match: {list(truth_by_key)}"


def test_points_are_in_pixel_space_after_division(ws, truth):
    """contours_by_name surfaces points DIVIDED by subpixel_resolution."""
    t = truth[0]
    pts = ws.contours_by_name[t["name"]][t["image_uid"]]
    sub = t["subpixel"]
    expected = [{"x": p[0] / sub, "y": p[1] / sub} for p in t["points"]]
    assert pts == expected
