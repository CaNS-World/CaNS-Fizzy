#!/usr/bin/env python
def test_marangoni_drop():
    import numpy as np
    #
    # a circular drop of radius r0 = 1 at the centre of a periodic square of side 8 (Y-Z plane), with a surface
    # tension that varies with the scalar, sigma = sigma0 + ds*s, where s = cos(4*theta) (theta the polar angle
    # about the centre) does not diffuse and is hardly advected: the tangential (Marangoni) force has no net
    # resultant and holds the drop at rest, driving four pairs of counter-rotating cells inside and outside it;
    # in the Stokes limit, the stream function is f(r)*sin(4*theta), with f = a*r**4+b*r**6 inside and
    # c*r**(-4)+d*r**(-2) outside; the four coefficients follow from no flow through the interface (two
    # conditions), a continuous tangential velocity, and the jump of the shear stress, equal to the gradient of
    # the surface tension along the interface; the density is proportional to the viscosity, for a fast approach
    # to the steady state, which the density does not change
    #
    #   lam10 : drop 10 times more viscous than the fluid around it, geometric reconstruction, 64^2 cells
    #   lam0.1: drop 10 times less viscous
    #
    # the error is that of the velocity where the flow is, within twice the radius from the centre (the flow
    # decays like r**(-3)); the tolerances are about 1.4 times the errors (17 % and 20 % with 64^2 cells and the
    # default normal of the Marangoni force, against 105 % and 59 % without its viscosity weighting)
    #
    l = 8.; r0 = 1.; m = 4
    cases = {"lam10": (64,1.,0.1,1.e-3,2.3e-1), "lam0.1": (64,0.1,1.,1.e-3,2.9e-1)}
    def coeffs(mu_in,mu_out,ds):
        fi  = np.array([r0**m,r0**(m+2)])
        fi1 = np.array([m*r0**(m-1),(m+2)*r0**(m+1)])
        fi2 = np.array([m*(m-1)*r0**(m-2),(m+2)*(m+1)*r0**m])
        fo  = np.array([r0**(-m),r0**(2-m)])
        fo1 = np.array([-m*r0**(-m-1),(2-m)*r0**(1-m)])
        fo2 = np.array([m*(m+1)*r0**(-m-2),(2-m)*(1-m)*r0**(-m)])
        a = np.zeros((4,4)); r = np.zeros(4)
        a[0,0:2] = fi; a[1,2:4] = fo
        a[2,0:2] = fi1; a[2,2:4] = -fo1
        a[3,2:4] = mu_out*(fo1/r0-fo2); a[3,0:2] = -mu_in*(fi1/r0-fi2); r[3] = m*ds/r0
        return np.linalg.solve(a,r)
    def velocity(y,z,mu_in,mu_out,ds):
        c = coeffs(mu_in,mu_out,ds)
        dy = y-l/2; dz = z-l/2; rr = np.hypot(dy,dz); th = np.arctan2(dz,dy)
        inside = rr < r0
        f  = np.where(inside,c[0]*rr**m+c[1]*rr**(m+2),c[2]*rr**(-m)+c[3]*rr**(2-m))
        f1 = np.where(inside,m*c[0]*rr**(m-1)+(m+2)*c[1]*rr**(m+1),-m*c[2]*rr**(-m-1)+(2-m)*c[3]*rr**(1-m))
        ur = m*f/rr*np.cos(m*th); ut = -f1*np.sin(m*th)
        return ur*np.cos(th)-ut*np.sin(th),ur*np.sin(th)+ut*np.cos(th),rr
    for case,(n,mu_in,mu_out,ds,err_max) in cases.items():
        def load(field):
            data = np.fromfile("data-"+case+"/fld_"+field+".bin")
            assert np.all(np.isfinite(data)), f"{case}, {field}: invalid values."
            return data[:-2].reshape((1,n,n),order="F")[0] # the last two entries are the time and the time step number
        v = load("v"); w = load("w")
        h = l/n
        yc = (np.arange(n)+0.5)*h; yf = (np.arange(n)+1.)*h
        v_ex,_,rv = velocity(*np.meshgrid(yf,yc,indexing="ij"),mu_in,mu_out,ds)
        _,w_ex,rw = velocity(*np.meshgrid(yc,yf,indexing="ij"),mu_in,mu_out,ds)
        mv = rv < 2*r0; mw = rw < 2*r0
        err = np.sqrt((np.sum((v-v_ex)[mv]**2)+np.sum((w-w_ex)[mw]**2))/(np.sum(v_ex[mv]**2)+np.sum(w_ex[mw]**2)))
        assert err < err_max, f"{case}: the error of the velocity is too large: {err} >= {err_max}."
if __name__ == "__main__":
    test_marangoni_drop()
    print("Passed!")
