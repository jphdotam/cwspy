"""Pytest config for cwspy.

The package is installed (e.g. ``uv sync --group test`` or
``pip install -e .[test]``) so no sys.path tweaks are needed here.

Common test-data paths and skip helpers live here.
"""
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"

# Files the test suite expects under tests/data/. They are patient-derived
# and are gitignored; tests skip cleanly if a file is missing.
WS_2D    = DATA / "ANON201707031436451.2.840.846310145.7.1.1.9580811.cvi42ws"
XML_2D   = DATA / "ANON201707031436451.2.840.846310145.7.1.1.9580811.cvi42wsx"
HHT1     = DATA / "FlowAIHHT1.cvi42ws"
HHT2     = DATA / "FlowAIHHT2.cvi42ws"
FLOW4D   = DATA / "4d_flow.cvi42ws"
