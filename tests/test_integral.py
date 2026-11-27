import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bubbleplume_integral as bp


def test_surface_quantities_positive():
    s = bp.superficie(10.0, 100.0)
    assert s["D"] > 0 and s["u"] > 0 and s["Q"] > 0


def test_more_gas_gives_wider_faster_surface():
    a, b = bp.superficie(1.0, 100.0), bp.superficie(100.0, 100.0)
    assert b["D"] > a["D"] and b["u"] > a["u"]


def test_plume_widens_with_height():
    z, r, u, Q = bp.resolve(10.0, 100.0)
    assert r[-1] > r[0] and Q[-1] > Q[0]
