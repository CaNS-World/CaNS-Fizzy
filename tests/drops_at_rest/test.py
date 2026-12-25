#!/usr/bin/env python
def test_drops_at_rest():
    import numpy as np
    #
    # two drops at rest with a gap of three cells: the height-function columns of the cells that face the
    # other drop must end in the gap; otherwise these cells have no curvature, and the drops are pulled together
    # (capillary number of about 2.e-2 after these 300 time steps)
    #
    mu, sigma = 0.02, 1.
    ca = mu/sigma*max(np.max(np.abs(np.fromfile('data/ve'+c+'_fld_0000300.bin'))) for c in ['x','y','z'])
    assert np.isfinite(ca), "Invalid velocity."
    assert ca < 1.e-4, f"Capillary number of the largest velocity: {ca} (about 3.e-6 is expected)."
    #
    # interfacial cells with curvature from the average of their neighbours, and without an estimate
    #
    nfill, nnone = np.loadtxt('data/log_vof.out')[-1,-2:]
    assert nfill == 0 and nnone == 0, f"{nfill} interfacial cells without height functions, {nnone} without curvature."
if __name__ == "__main__":
    test_drops_at_rest()
    print("Passed!")
