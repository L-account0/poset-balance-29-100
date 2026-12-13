"""Replay the four exact arithmetic certificates in poset-balance.tex."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

import verify_poset_exterior as exterior
import verify_poset_peak_path as peak
import verify_poset_peak_ratio as ratio
from verify_poset_0278 import packed_height


def main():
    if not __debug__:
        raise RuntimeError("The verifiers require assertions. Disable Python optimization.")
    run_path(str(Path(__file__).with_name("verify_poset_boundary_drift.py")), run_name="__main__")
    peak.main()
    exterior.main()
    ratio.main()
    p = F(29, 100)
    t = F(64, 100)
    assert p == peak.CAP == ratio.CAP
    assert packed_height(t, p) == F("1.001291") > 1
    assert ratio.G0 == peak.FLOOR == F(".905")
    assert ratio.M0 == F(6, 5) and ratio.RHO == F(53, 2)
    q = F(exterior.LIMIT, exterior.SCALE)
    bound = p / (t * ratio.M0) + ratio.RHO * q
    assert bound == F(239449, 240000) < 1
    print(f"All four certificates passed. Final upper bound {bound} < 1.")


if __name__ == "__main__":
    main()
