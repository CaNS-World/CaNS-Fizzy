#!/usr/bin/env python
def test_drops_at_rest():
    import numpy as np
    #
    # two drops at rest, close to each other, must stay at rest:
    # - equal drops with a gap of three cells: the height-function columns of the cells that face the other drop must
    #   end in the gap; otherwise these cells have no curvature, and the drops are pulled together (capillary
    #   number of about 2.e-2 after these 300 time steps)
    # - a drop and another one of half its size with a gap of two cells: the surface tension force at the faces of the
    #   empty cells between them must take the curvature of the drop next to the face; with the average of both
    #   curvatures, the capillary number is also about 2.e-2
    #
    mu, sigma = 0.02, 1.
    for case, ca_exp, ca_max in [('equal', 3.e-6, 1.e-4), ('unequal', 1.e-4, 1.e-3)]:
        ca = mu/sigma*max(np.max(np.abs(np.fromfile(f'data-{case}/ve{c}_fld_0000300.bin'))) for c in ['x', 'y', 'z'])
        assert np.isfinite(ca), f"{case}: invalid velocity."
        assert ca < ca_max, f"{case}: capillary number of the largest velocity: {ca} (about {ca_exp} is expected)."
        #
        # interfacial cells with curvature from the average of their neighbours, and without an estimate
        #
        nfill, nnone = np.loadtxt(f'data-{case}/log_vof.out')[-1,-2:]
        assert nnone == 0, f"{case}: {nnone} interfacial cells without curvature."
        if case == 'equal':
            assert nfill == 0, f"{case}: {nfill} interfacial cells without height functions."
if __name__ == "__main__":
    test_drops_at_rest()
    print("Passed!")
