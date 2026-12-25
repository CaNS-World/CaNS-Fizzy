# About the input file `input.nml`

The input file is made of Fortran namelists, described below in this order:

| Namelist | What it sets | |
|---|---|---|
| [`&dns`](#about-the-input-file-inputnml) | grid, time step, initial velocity, end of the run and restart, output, boundary conditions, forcing, domain decomposition | required |
| [`&scalar`](#about-the-scalar-namelist-under-inputnml) | transport of the scalars | with `nscal > 0` |
| [`&two_fluid`](#about-the-two_fluid-namelist-under-inputnml) | initial interface and its boundary conditions, properties of the two fluids, interface method | optional |
| [`&numerics`](#about-the-numerics-namelist-under-inputnml) | implicit diffusion, interpolation of the properties, viscosity limiter | optional |
| [`&hypre`](#about-the-hypre-namelist-under-inputnml) | iterative solver of the variable-coefficient builds | optional |
| [`&other_options`](#about-the-other_options-namelist-under-inputnml) | debugging checks, timing | optional |
| [`&io`](#about-the-io-namelist-under-inputnml) | I/O backend, exact restart | optional |
| [`&cudecomp`](#about-the-cudecomp-namelist-under-inputnml) | communication backends of cuDecomp | optional, GPU builds |

The files that a run writes are listed [below](#about-the-output-files). Where to look for some common needs:

| To... | see |
|---|---|
| run a two-dimensional case | [`ng`](#grid) |
| choose the interface method (ACDI, THINC, geometric volume of fluid) | [`ifc_reconstruction`](#interface-method) |
| keep drops or bubbles from merging | [`nmarker`](#interface-method) |
| set a contact angle at a wall | [`contact_angle`](#contact-angle) |
| make the surface tension vary with the temperature | [`dsigma_ds`](#properties) |
| place drops, bubbles or films | [`inipsi` and the file `spheres.in`](#initial-interface) |
| drive a flow at constant mean momentum | [`is_forced`](#forcing) |
| keep the mean temperature of a flow heated or cooled by its walls | [`is_sforced`](#about-the-scalar-namelist-under-inputnml) |
| stop and restart a run, exactly if needed | [`restart`](#end-of-the-run-and-restart) and [`is_full_restart`](#about-the-io-namelist-under-inputnml) |
| integrate the diffusion implicitly | [`is_impdiff`](#about-the-numerics-namelist-under-inputnml) |
| use the variable-coefficient pressure solver | [`&hypre`](#about-the-hypre-namelist-under-inputnml) and [`INFO_COMPILING.md`](INFO_COMPILING.md) |

Consider the following input file as an example (corresponding to a turbulent plane channel flow with bubbles, and walls at different temperatures). `&dns` defines a Fortran namelist containing the necessary computational parameters to set a case.


```fortran
&dns
ng(1:3) = 512, 256, 144
l(1:3) = 6., 3., 1.
gtype = 1, gr = 0.
cfl = 0.95, dtmax = 1.e5, dt_f = -1.
is_solve_ns = T, is_track_interface = T
inivel = 'poi'
is_wallturb = T, is_forced_hit = F
nstep = 100000, time_max = 100., tw_max = 0.1
stop_type(1:3) = T, F, F
restart = F, is_overwrite_save = T, nsaves_max = 0
icheck = 10, iout0d = 10, iout1d = 100, iout2d = 500, iout3d = 10000, isave = 5000
cbcvel(0:1,1:3,1) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,2) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,3) = 'P','P',  'P','P',  'D','D'
cbcpre(0:1,1:3)   = 'P','P',  'P','P',  'N','N'
bcvel(0:1,1:3,1) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,2) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,3) =  0.,0.,   0.,0.,   0.,0.
bcpre(0:1,1:3  ) =  0.,0.,   0.,0.,   0.,0.
bforce(1:3) = 0., 0., 0.
is_forced(1:3) = T, F, F
gacc(1:3) = 0., 0., 0.
nscal = 1
dims(1:2) = 2, 2, ipencil_axis = 1
/
```

In addition, the `&two_fluid` namelist contains the physical and transport properties of the two phases and the parameters of the interface-capturing method, and the `&scalar` namelist, read when `nscal > 0`, the parameters of the transport of the scalars (e.g., temperature):

```fortran
&scalar
iniscal(1)         = 'cou'
cbcscal(0:1,1:3,1) = 'P','P',  'P','P',  'D','D'
bcscal(0:1,1:3,1)  =  0.,0. ,   0.,0. ,   1.,0.
ssource(1)         = 0.
is_boussinesq_buoyancy = F
/

&two_fluid
inipsi            = 'bub3'
cbcpsi(0:1,1:3)   = 'P','P',  'P','P',  'N','N'
bcpsi(0:1,1:3)    =  0.,0. ,   0.,0. ,   0.,0.
contact_angle(0:1,1:3) = 90.,90.,  90.,90.,  90.,90.
sigma             =  1.
dsigma_ds         =  0., s_ref = 0.
marangoni_normals = 'gradient'
rho12(1:2)        =  1., 1.
mu12(1:2)         =  0.01, 0.01
ka12(1:2,1)       =  0.01, 0.01
cp12(1:2,1)       =  1., 1.
beta12(1:2)       =  0., 0.
psi_thickness_factor = 0.51
ifc_reconstruction = 'acdi', ifc_advection = 'ab2', ifc_transport = 'ab2'
nmarker = 1
is_sdf_normals = T, is_hf_normals = F
is_brackbill_normalization = T
/
```
<details>

<summary>Tip for vim/nvim users</summary>
Consider adding the following lines in your `.vimrc` file for syntax highlighting of the namelist file:

```vim
if has("autocmd")
  au BufNewFile,BufRead *.nml set filetype=fortran
  au BufNewFile,BufRead *.namelist set filetype=fortran
endif
```

</details>

---
---

<a id="grid"></a>

```fortran
ng(1:3) = 512, 256, 144
l(1:3) = 6., 3., 1.
gtype = 1, gr = 0.
```

These lines set the computational grid.

`ng(1:3)` and `l(1:3)` are the **number of points**  and **domain length** in each direction.

For 2D simulations, use one grid cell with periodic boundary conditions for all variables along the homogeneous direction. Initialize the velocity normal to that direction to zero and leave its forcing disabled. Two periodic cells are supported as well.

The admissible MPI process grids depend on the homogeneous direction:

| Homogeneous direction | Grid | `dims(1:2)` | Process-count limit |
|---|---|---|---|
| X | `1, Ny, Nz` | `1, P` | `P <= min(Ny,Nz)` |
| Y | `Nx, 1, Nz` | `1, 1` | one MPI rank |
| Z | `Nx, Ny, 1` | `P, 1` | `P <= min(Nx,Ny)` |

`dims(1:2) = 0, 0` selects these process grids automatically.

With `ng(3)=1`, use `is_poisson_dtdma = F`, and use a uniform Z grid.

Grid and timestep formulas remain three-dimensional. Since the spacing in a one-cell direction equals its domain length, choose that length at least as large as the largest spacing in the two retained directions. Together with zero normal velocity, this avoids an artificial timestep restriction from the homogeneous direction. See the supplied 2D tests and examples, which use one cell along X; their two-dimensional initial conditions take the suffix `-x` (see `inivel`, `iniscal` and `inipsi` below).

`gtype` and `gr` are the **grid stretching type** and **grid stretching parameter** that tweak the non-uniform grid in the third direction; zero `gr` implies no stretching. See `initgrid.f90` for more details. The following options are available for `gtype`:

* `1`: grid clustered towards both ends (default)
* `2`: grid clustered towards the lower end
* `3`: grid clustered towards the upper end
* `4`: grid clustered towards the middle

---

```fortran
cfl = 0.95, dtmax = 1.e5, dt_f = -1.
```

This line controls the simulation time step size.

The time step size is set to be equal to `min(cfl*dt_cfl,dtmax)` if `dt_f < 0`, and to `dt_f` otherwise. In the former case, the code prescribes the minimum value between `dtmax` and `cfl` times the maximum allowable time step `dt_cfl` (computed every `icheck` time steps; see below). `dtmax` is therefore used when a constant time step, smaller than `cfl*dt_cfl`, is required. If not, it should be set to a high value so that the time step is dynamically adjusted to `cfl*dt_cfl`. Finally, a constant time step size may be forced, irrespective of the temporal stability evaluation through `dt_f`. A warning is printed at the start of the run if `dt_f` exceeds `dt_cfl`.

Note: the diffusion terms limit `dt_cfl` to `1/(4*nu*(1/dx**2+1/dy**2+1/dz**2))`, the stability limit of the AB2 scheme, with the largest diffusivity `nu` of the two fluids and the smallest grid spacing along each direction. The spacing along the invariant direction of a two-dimensional run counts too, so a large domain length along that direction avoids restricting the time step.

---

```fortran
is_solve_ns = T, is_track_interface = T
```

`is_solve_ns`, if true, enables the solution of the Navier-Stokes momentum equation. It can be set to false when a prescribed velocity field is desired.

`is_track_interface`, if true, enables the advection of the two-fluid interface. If false, the phase indicator keeps its initial value, and momentum and scalars are transported with the mass fluxes of that fixed field: exact for a single fluid (`inipsi = 'uni'` or `'zer'`), while for an interface that is held fixed in a flow that crosses it, mass and momentum transport cannot be consistent. With the HYPRE solver (`CONSTANT_COEFFS_POISSON=0`), the matrices then do not change, and are set up only once (those of the implicit diffusion, once per time-step size), which makes the time steps cheaper but takes more memory with `is_impdiff = T`.

The viscosities and densities of the two fluids are set in the `&two_fluid` namelist (see below).

---

```fortran
inivel = 'poi'
is_wallturb = T, is_forced_hit = F
```

These lines set the initial velocity field.

`inivel` **chooses the initial velocity field**. The following options are available:

* `zer`: zero velocity field
* `uni`: uniform velocity field equal to `uref`
* `cou`: plane Couette flow profile using the prescribed velocities at the normal walls
* `poi`: plane/duct Poiseuille flow profile with mean velocity `uref`
* `iop`: plane Poiseuille flow profile in the frame of reference that moves with its mean velocity, set by the wall velocities of `bcvel` (moving walls, zero mean flow)
* `tbl`: temporal boundary layer profile with wall velocity `uref`
* `pdc`: plane Poiseuille flow profile with constant pressure gradient
* `log`: logarithmic channel/duct profile with mean velocity `uref`
* `hcp`: half channel with plane Poiseuille profile and mean velocity `uref`
* `hcl`: half channel with logarithmic profile and mean velocity `uref`
* `hdc`: half plane Poiseuille flow profile with constant pressure gradient
* `tgv`: three-dimensional Taylor-Green vortex
* `tgv-2d-x`: two-dimensional Taylor-Green vortex in the Y–Z plane, with zero X velocity
* `tgv-2d-y`: two-dimensional Taylor-Green vortex in the Z–X plane, with zero Y velocity
* `tgv-2d-z`: two-dimensional Taylor-Green vortex in the X–Y plane, with zero Z velocity
* `ant`: three-dimensional Antuono vortex
* `rot-x`, `rot-y`, `rot-z`: solid-body rotation with angular velocity $2 \pi$ around the axis X, Y or Z
* `vor-x`, `vor-y`, `vor-z`: two-dimensional, time-dependent serpentine vortex in the plane normal to X, Y or Z
* `def`: three-dimensional, time-dependent deformation field of LeVeque, with a period of 3
* `dia`: uniform velocity field equal to `uref` along the three directions

The profile initializers (`zer`, `uni`, `cou`, `poi`, `tbl`, `iop`, `log`, `hcl`, `hcp`, `pdc`, `hdc`) accept `-x`, `-y`, or `-z` suffixes, for example `poi-y`. A bare name always means `-x`.

| Suffix | Flow direction | Main profile variation | Other transverse direction |
|---|---|---|---|
| `-x` | X | Z | Y |
| `-y` | Y | Z | X |
| `-z` | Z | X | Y |

Wall velocities and forcing are read from the corresponding physical entries of `bcvel`, `bforce` and `is_forced`; these inputs and the grid are not reordered. The reference velocity `uref` is equal to one.

`is_wallturb`, if true, **superimposes a high amplitude disturbance on the initial velocity field** that effectively triggers transition to turbulence in a wall-bounded shear flow.

See `initflow.f90` for more details. The subroutines in this file may be easily extended to accommodate other initial conditions.

`is_forced_hit`, if true, adds a **steady large-scale acceleration** to the momentum equation, e.g., to sustain homogeneous isotropic turbulence; it requires periodic boundaries in all directions. Two more inputs of this namelist, not shown above, set it: `forced_hit_type` selects the Taylor-Green (`'tgv'`, default) or the Arnold-Beltrami-Childress (`'abc'`) forcing, with two wavelengths per domain length, and `forced_hit_amp` (default `0.5`) its amplitude, in units of `(2*pi/l(3))**2`. See `forcing.f90` for more details.

---

<a id="end-of-the-run-and-restart"></a>

```fortran
nstep = 100000, time_max = 100., tw_max = 0.1
stop_type(1:3) = T, F, F
restart = F, is_overwrite_save = T, nsaves_max = 0
```

These lines set the simulation termination criteria and whether the simulation should be restarted from a checkpoint file.

`nstep` is the **total number of time steps**.

`time_max` is the **maximum physical time**.

`tw_max` is the **maximum total simulation wall-clock time**.

`stop_type` sets which criteria for terminating the simulation are to be used (more than one can be selected, and at least one of them must be `T`)

* `stop_type(1)`, if true (`T`), the simulation will terminate after `nstep` time steps have been simulated
* `stop_type(2)`, if true (`T`), the simulation will terminate after `time_max` physical time units have been reached
* `stop_type(3)`, if true (`T`), the simulation will terminate after `tw_max` simulation wall-clock time (in hours) has been reached

`restart`, if true, **restarts the simulation** from a previously saved checkpoint, made of one file per field, `fld_<var>.bin` (e.g., `fld_u.bin`, `fld_psi.bin`; `.h5` / `.bp` for the other supported backends), all from the same save.

`is_overwrite_save`, if true, overwrites the checkpoint files `fld_<var>.bin` at every save; if false, each checkpoint is saved to files `fld_???????_<var>.bin` (with `???????` denoting the time step number), and symbolic links `fld_<var>.bin` point to the last ones; to restart from another checkpoint, point the links to its files (e.g., `ln -sf fld_0000100_u.bin fld_u.bin`).

`nsaves_max`, if positive and `is_overwrite_save` is true, keeps instead the last `nsaves_max` checkpoints in rotating slots, `fld_????_<var>.bin` (with `????` denoting the slot number), with links `fld_<var>.bin` to the last one, and a log of the saves in `log_checkpoints.out`; a restarted run continues the rotation.

Finally, note that a checkpoint is also saved when the simulation ends, unless checkpoints are disabled (`isave = 0` and `tsave = 0.`) or the run is aborted by the divergence check. Checkpoints are written to temporary files (e.g., `fld_u.tmp.bin`), renamed once complete, so that an interrupted save leaves the previous checkpoint intact (except with the ADIOS2 backend). With the MPI-I/O backend, a save that fails (e.g., on a full disk) does too, and a warning is printed. See `is_full_restart` under `&io` for restarting the time integration exactly.

---

```fortran
icheck = 10, iout0d = 10, iout1d = 100, iout2d = 500, iout3d = 10000, isave = 5000
```

These lines set the frequency of time step checking and output:

* every `icheck` time steps **the new time step size** is computed according to the stability criterion and `cfl` (above), and the **velocity divergence is checked**: if it is too large or NaN, the simulation is aborted without saving a checkpoint (see also `is_mask_divergence_check` under `&other_options`)
* every `iout0d` time steps **history files with global scalar variables** are appended; e.g., the forcing and its balance, and the time step history
* every `iout1d` time steps **1d profiles** are written (e.g. velocity and its moments) to a file
* every `iout2d` time steps **2d slices of a 3d scalar field** are written to a file
* every `iout3d` time steps **3d scalar fields** are written to a file
* every `isave`  time steps a **checkpoint** is written (the files `fld_<var>.bin`; see `restart`, `is_overwrite_save` and `nsaves_max` above)

1d, 2d, and 3d outputs can be tweaked by modifying files `out?d.h90` and recompiling the source. See also `output.f90` for more details, and the [list of the output files](#about-the-output-files) below. _Set any of these variables to `0` to skip the corresponding operation._

```fortran
tout0d = 0., tout1d = 0., tout2d = 0., tout3d = 0., tsave = 0.
```

These optional entries of `&dns` set the same outputs in **physical time**: a positive period (default `0`) takes priority over the corresponding time-step interval above. An output is written at the end of the first time step that reaches a multiple of the period, at the actual time of that step (the time step is not adjusted).

---

```fortran
cbcvel(0:1,1:3,1) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,2) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,3) = 'P','P',  'P','P',  'D','D'
cbcpre(0:1,1:3)   = 'P','P',  'P','P',  'N','N'
bcvel(0:1,1:3,1) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,2) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,3) =  0.,0.,   0.,0.,   0.,0.
bcpre(0:1,1:3  ) =  0.,0.,   0.,0.,   0.,0.
```

These lines set the boundary conditions (BC).

The **type** (BC) for each field variable is set by a row of six characters, `X0 X1  Y0 Y1  Z0 Z1`, where:

* `X0` `X1` set the type of BC for the field variable at the **lower** and **upper** boundaries in `x`
* `Y0` `Y1` set the type of BC for the field variable at the **lower** and **upper** boundaries in `y`
* `Z0` `Z1` set the type of BC for the field variable at the **lower** and **upper** boundaries in `z`

The four rows correspond to the three velocity components, and pressure, i.e. `u`, `v`, `w`, and `p`. The boundary conditions of the scalar and of the interface fields are set in the `&scalar` and `&two_fluid` namelists.

The following options are available:

* `P` periodic
* `D` Dirichlet
* `N` Neumann

The **last four rows** follow the same logic, but now for the BC **values** (dummy for a periodic direction).

---

```fortran
slip_length(0:1,1:3) = 0.,0.,   0.,0.,   0.,0.
```

This optional line sets a **Navier slip length** on each boundary, in the order `X0 X1  Y0 Y1  Z0 Z1` (default: `0.`, i.e., no slip). On a wall with a positive slip length `λ`, the wall-tangential velocity components satisfy `u_t = λ du_t/dn` (with `n` the normal pointing into the domain) instead of `u_t = 0`. The wall must be at rest, i.e., with `D` velocity BCs with zero values and an `N` pressure BC, and the diffusion must be explicit (`is_impdiff = F`).

---

<a id="forcing"></a>

```fortran
bforce(1:3) = 0., 0., 0.
is_forced(1:3) = T, F, F
gacc(1:3) = 0., 0., 0.
```

These lines set the flow forcing.

`bforce` is a constant **body force density term** in the direction in question (e.g., the negative of a constant pressure gradient) that can be added to the right-hand side of the momentum equation. The three values correspond to the three domain directions.

`is_forced`, when true in a direction, adds a dynamically computed uniform correction to `bforce`. The controller balances the prescribed force, the AB2-extrapolated viscous wall traction, and the discrete integrals of gravity, surface tension (also of its variation with the scalar), and Boussinesq buoyancy. It preserves the initial domain-averaged mixture momentum, equivalently the streamwise-averaged mass-flux density, when the remaining pressure and conservative terms have zero global integral. It does not prescribe a target velocity or necessarily preserve volume flux or the instantaneous mass flux through every cross-section.

`velf(1:3)`, an optional entry of this namelist (default: `1., 1., 1.`), sets the **bulk velocity of the initial condition** along a dynamically forced direction, which the forcing then keeps. It applies to the profiles of `inivel` whose mean velocity it sets, as in *CaNS*: `poi`, `hcp`, `log` and `hcl`, along their direction, which is forced. The velocity along that direction is then scaled such that the mass-averaged velocity (total momentum over total mass) is exactly `velf` (not with a prescribed velocity field, `is_solve_ns = F`). The other velocity components, the other initial conditions (e.g., `iop`, `cou`, `pdc`, whose mean comes from `bforce`, or `tgv`), and restarted runs are left as they are.

A dynamically forced direction must be periodic. Its transverse boundaries must be periodic or impermeable, since momentum flux through an open boundary is not included in the balance.

`gacc` is a constant **acceleration** in the direction in question (e.g., gravity) added to the right-hand-side of the momentum equation. The three values correspond to three domain directions.

Along a periodic direction, and along a direction between two boundaries with zero pressure gradient (`cbcpre = 'N','N'`), the weight of the mean density of the domain is left out of this term. The pressure of the solver, and of the output files, is then the pressure without the hydrostatic one of the mean density, `rho_mean*gacc*x`. Between walls this does not change the flow; it keeps the pressure small and slowly varying, which makes the constant-coefficient pressure solver (`CONSTANT_COEFFS_POISSON=1`) more accurate when the densities differ much.

When fixed or dynamic forcing is active, `forcing.out` contains time, `bforce`, the three equivalent pressure gradients from the dynamic correction, and the three volume-averaged velocities. With dynamic forcing, `forcing_balance.out` additionally contains time followed by seven three-component vectors: wall compensation, gravity, surface tension, Boussinesq buoyancy, total applied force density, the measured change in total mixture momentum per unit time, and the force of the variation of the surface tension with the scalar (`dsigma_ds`, see the `&two_fluid` namelist), which the controller balances too. The sixth vector is therefore a final residual that also exposes contributions from terms assumed to have zero global integral, such as pressure and conservative advection.

At unequal density, the constant-coefficient pressure split does not in general have a zero global mixture-momentum contribution. In that configuration the controller still closes the listed source-force balance, while the sixth vector in `forcing_balance.out` reports the remaining pressure contribution. The variable-coefficient pressure solve does not have this limitation.

---

```fortran
dims(1:2) = 2, 2, ipencil_axis = 1
```

This line sets the domain decomposition and orientation of the computational subdomains.

`dims` is the **processor grid**, the number of domain partitions along the first and second decomposed directions (which depend on the selected default pencil orientation). `dims(1)*dims(2)` corresponds therefore to the total number of computational subdomains. Setting `dims(:) = [0,0]` will trigger a runtime autotuning step to find the processor grid that minimizes transpose times. Note, however, that other components of the algorithm (e.g., collective I/O) may also be affected by the choice of processor grid.

`ipencil_axis` sets the **orientation of the computational subdomains** (or pencils), being one of `[1,2,3]` for `[X,Y,Z]`-aligned pencils. X-aligned is the default if this option is not set, and should be optimal for all cases except for Z-implicit diffusion, where Z-pencils are recommended if `dims(2) > 1` in the input file; see the description of the `&numerics` namelist below.

# About the `&scalar` namelist under `input.nml`

This namelist is **optional** and defines the parameters needed to solve the transport equations of an arbitrary number of scalars (e.g., temperature, concentrations). The **number of scalars** `nscal` has to be set in the `&dns` namelist, e.g., for a single scalar:

```fortran
&dns
! (...)
nscal = 1
/
```

The default value of `nscal` is zero. The entries of this namelist, and the conductivity `ka12` and heat capacity `cp12` of the `&two_fluid` namelist, carry the index of the scalar as their last subscript, as in CaNS; e.g., for the second of two scalars:

```fortran
iniscal(2)         = 'zer'
cbcscal(0:1,1:3,2) = 'P','P',  'D','D',  'N','N'
bcscal(0:1,1:3,2)  =  0.,0.,   0.,1.,   0.,0.
ssource(2)         = 0.
```

and, in the `&two_fluid` namelist, `ka12(1:2,2)` and `cp12(1:2,2)`.

Every scalar `s` is transported in the form of an energy equation, `d(rho*cp*s)/dt + div(rho*cp*u*s) = div(ka*grad(s)) + source`, with the density, heat capacity and conductivity of each phase. For a quantity that is transported per unit volume, such as a concentration with diffusivity `D` in each phase, set `cp12 = 1/rho12` and `ka12 = D`. Only the first scalar enters the buoyancy term (see below).

The scalars are written to the files `sca_NNN_fld_*` (and `sca_NNN_slice_fld_*`), and saved in the checkpoint files `fld_s_NNN`, with `NNN` the index of the scalar (`001`, `002`, ...).

---

The following example namelist defines the parameters needed for the differentially heated cavity case that may be found under `examples/`.

```fortran
&scalar
iniscal(1)         = 'dhc-x'
cbcscal(0:1,1:3,1) = 'P','P',  'D','D',  'N','N'
bcscal(0:1,1:3,1)  =  0.,0.,   -0.5,0.5,   0.,0.
ssource(1)         = 0.
is_boussinesq_buoyancy = T
/
```

---

```fortran
iniscal(1)         = 'dhc-x'
```

This line sets the **initial scalar field**. The following options are available:

* `zer`: uniform scalar field equal to zero
* `uni`: uniform scalar field equal to `sref`, the mean of the boundary values along Z (or `scalf`, if the scalar is forced: see below)
* `cou`: linearly varying scalar field from bottom (`z = 0`) to top   (`z = l(3)`)
* `cos`: one cosine wave of unit amplitude along X (along Y with the suffix `-x`), uniform along the other directions
* `cos4t`: `cos(4*theta)`, with `theta` the polar angle about the centre of the X-Z plane (of the Y-Z plane with the suffix `-x`), uniform along the other direction; with a surface tension that varies with the scalar, it holds a drop at the centre of the plane at rest (see `tests/marangoni_drop`)
* `dhc`: linearly varying scalar field from left   (`x = 0`) to right (`x = l(1)`); with the suffix `-x`, i.e., `dhc-x`, the field varies along Y instead, for a cavity in the Y-Z plane

See `initflow.f90` for more details.

---

```fortran
cbcscal(0:1,1:3,1) = 'P','P',  'D','D',  'N','N'
bcscal(0:1,1:3,1)  =  0.,0.,   -0.5,0.5,   0.,0.
```

These lines set the **boundary conditions** for the scalar, just like for the pressure.

---

```fortran
ssource(1)         = 0.
```

`ssource` is a **uniform volumetric source term** added to the right-hand side of the scalar equation.

```fortran
is_sforced(1) = F, scalf(1) = 0.
```

`is_sforced`, if true for a scalar (default: false), replaces `ssource` by a dynamically computed uniform source that **balances the heat lost through the boundaries**, the counterpart for the scalar of the forcing of `is_forced` (see the `&dns` namelist): the heat flux through the boundaries per unit volume is extrapolated in time as the diffusion term is, and the source cancels it, so that the total of `rho*cp*s` in the domain stays constant. With implicit diffusion, the heat lost by the terms that are integrated implicitly is balanced together with the implicit solve, as for the momentum. `scalf` is the reference value of the initial field of a forced scalar, as in *CaNS*: `iniscal = 'uni'` starts from it, and the forcing then keeps it.

For each forced scalar, `forcing_scalar_NNN.out` contains, every `iout0d` time steps: time, the source applied, the measured rate of change of the mean of `rho*cp*s` (a residual, at round-off unless there is a flux through an open boundary), the mean of `rho*cp*s`, and the mean of the scalar weighted with `rho*cp`. With `is_full_restart = T`, the heat lost through the boundaries in the previous time step is saved in `fld_dt.out`, next to the wall force of the momentum.

---

**Buoyancy effects**

```fortran
is_boussinesq_buoyancy = T
```

`is_boussinesq_buoyancy`, if true, **activates the buoyancy term** of the so-called _Boussinesq approximation_ in the momentum equation, with the first scalar as the temperature difference. The thermal expansion coefficient of each fluid is set by `beta12` in the `&two_fluid` namelist, and the gravitational acceleration by `gacc` in the `&dns` namelist, e.g.:

```fortran
&dns
! (...)
gacc(1:3) = 0., 0., -1.
nscal = 1
/
```

which, in this example, defines a negative gravitational acceleration along `z` with unit magnitude. Its default value is `[0., 0., 0.]`.

# About the `&two_fluid` namelist under `input.nml`

This namelist defines the initial condition and the boundary conditions of the interface, the physical and transport properties of the two fluids, and the interface thickness.

<a id="initial-interface"></a>

```fortran
inipsi            = 'bub3'
```

`inipsi` **chooses the initial volume fraction field for phase 1** of the two-fluid system. The following options are available:

* `zer` : uniform (zero) volume fraction field
* `uni` : uniform (unitary) volume fraction field
* `flm` : flat interface at mid height (`z = l(3)/2`), with phase 1 above it
* `bub1`: planar film (lighter phase)
* `bub2`: two-dimensional (lighter phase) bubbles
* `bub3`: three-dimensional (lighter phase) bubbles
* `drp1`: planar film (heavier phase)
* `drp2`: two-dimensional (heavier phase) droplets
* `drp3`: three-dimensional (heavier phase) droplets
* `dis1`: planar film (same as `drp1`)
* `dis2`: two-dimensional dispersed circles (same as `drp2`)
* `dis3`: three-dimensional dispersed spheres (same as `drp3`)
* `cap-wav-1d`: planar small-amplitude capillary wave
* `zalesak-disk`: two-dimensional (lighter phase) slotted disk

The two-dimensional fields (`bub2`, `drp2`, `dis2`, `cap-wav-1d` and `zalesak-disk`) accept the suffixes `-x`, `-y` or `-z`, the direction normal to their plane; e.g., `bub2-x` are bubbles in the Y-Z plane. A bare name means `-y`, the X-Z plane.

With the geometric volume-of-fluid method (`ifc_reconstruction = 'plic'`, see below), these fields are sharp: each cell takes the exact volume fraction of phase 1, instead of a smooth profile.

See `two_fluid.f90` for more details. For the `bub[1-3]`, `drp[1-3]`, and `dis[1-3]` initial fields, the position and size of the films/bubbles/droplets can be specified by a `spheres.in` file, where each line corresponds to an individual spherical/circular/planar bubble/droplet, specifying the cartesian coordinates of its center of mass, and its radius. **Note:** _The recommended way to initialize a dispersed multiphase flow is to use `dis?`, with phase 1 being the dispersed phase, and phase 2 the continuous one. This is important because `inivel` above considers phase 2 as the continuous one._
For example, the following file introduces in the computational domain two bubbles/droplets, the first centered at `[x,y,z] = [0.3,1.,0.5]` with a radius of `0.25`, and the second centered at `[1.5,0.6,1.]` with radius `0.5`.

```fortran
0.3 1.  0.5 0.25
1.5 0.6 1.  0.5
```

In the case of a planar film (the one-dimensional limit of the sphere), the radius will represent the film thickness, and the film will be aligned along the X-Y plane.

Finally, if the `spheres.in` file is not specified, the solver will initialize a single sphere, located at the center of the domain, with a size of `0.25` times the smallest domain length, excluding homogeneous directions for 2D and 1D initializations.

---

```fortran
cbcpsi(0:1,1:3)   = 'P','P',  'P','P',  'P','P'
bcpsi(0:1,1:3)    =  0.,0. ,   0.,0. ,   0.,0.
```

These lines set the boundary conditions (BC) for the volume fraction of phase 1 (`cbcpsi`).

The **type** (BC) is set by a row of six characters, `X0 X1  Y0 Y1  Z0 Z1` where,

* `X0` `X1` set the type of BC on the **lower** and **upper** boundaries in `x`
* `Y0` `Y1` set the type of BC on the **lower** and **upper** boundaries in `y`
* `Z0` `Z1` set the type of BC on the **lower** and **upper** boundaries in `z`

The following options are available:

* `P` periodic
* `D` Dirichlet
* `N` Neumann

The corresponding BC **values** (dummy for a periodic direction) are set in `bcpsi`.

The volume fraction must be periodic along the periodic directions of the pressure (`cbcpre`), and only along those; the default, if `cbcpsi` is not set, is periodic in all directions.

The conditions of the interface normal and of the curvature follow from these: periodic where the volume fraction is periodic, and, at a boundary with a Neumann condition for the volume fraction, zero wall-normal component of the interface normal and zero gradient of its other two components (the interface meets the wall at 90 degrees).

Note: to conserve mass in the domain, a solid wall boundary requires a homogeneous Neumann BC for the volume fraction.

---

<a id="contact-angle"></a>

```fortran
contact_angle(0:1,1:3) = 90.,90.,  90.,90.,  90.,90.
```

This optional line sets a **static contact angle** on each boundary, in degrees and measured through phase 1, in the order `X0 X1  Y0 Y1  Z0 Z1` (default: `90.`). An angle other than 90 degrees requires a wall (homogeneous Neumann BC for the volume fraction) along a direction with more than two grid cells. The volume fraction keeps its condition at the wall, so that the volume is conserved; the angle enters through the geometry of the interface next to the wall:

* with `ifc_reconstruction = 'plic'`, the ghost cells of the wall take the volume fractions of the interface extended into the wall at that angle (Afkhami & Bussmann, *Int. J. Numer. Methods Fluids* 57 (2008) 453–472 and 61 (2009) 827–847), which the interface reconstruction and the height-function curvature next to the wall then see;
* with `acdi` and `thinc`, the interface normal at the wall is rotated to that angle (the wall adhesion of Brackbill et al., *J. Comput. Phys.* 100 (1992) 335–354), which the normals and the curvature of the cells next to the wall then see.

The contact line moves with the flow next to the wall.

---

<a id="properties"></a>

```fortran
sigma             = 1.
dsigma_ds         = 0., s_ref = 0.
marangoni_normals = 'gradient'
rho12(1:2)        = 10., 1.
mu12(1:2)         = 1.e-2, 1.e-3
ka12(1:2,1)       = 0.01, 0.01
cp12(1:2,1)       = 1., 1.
beta12(1:2)       = 0., 0.
```

These lines specify the physical and transport properties of the two-phase system.

* `sigma` sets the value of the surface tension coefficient at the two-phase interface.
* `dsigma_ds` and `s_ref` make the surface tension vary linearly with the first scalar (e.g., the temperature): `sigma + dsigma_ds*(s - s_ref)`; the default, `dsigma_ds = 0.`, is a constant surface tension. It requires `nscal > 0` (see below).
* `marangoni_normals` sets the interface normal of the tangential force of the variation of the surface tension (see below).
* `rho12` sets the value of the density of each phase, which must be positive. (Note: the initial conditions assume `rho12(1)` as the densest phase)
* `mu12` sets the value of the dynamic viscosity of each phase.
* `ka12` sets the value of the thermal conductivity of each phase, for each scalar (last subscript).
* `cp12` sets the value of the constant pressure specific heat capacity of each phase, for each scalar (last subscript); it must be positive when scalars are transported.
* `beta12` sets the value of the thermal expansion coefficient of each phase.

With `dsigma_ds /= 0.`, the gradient of the surface tension along the interface drives a flow (Marangoni or thermocapillary effect): the normal and tangential forces of the variation of the surface tension are added to the force of `sigma`, the tangential one weighted with the local viscosity over the mean viscosity of the two phases. Choose `s_ref` close to the mean value of the scalar at the interface. See the examples `thermocapillary_migration_2d` and `thermocapillary_migration_3d`.

The tangential force is directed along the interface with the normal set by `marangoni_normals`:

* `'compact'`: the gradient of the phase indicator averaged over the vertices of the face (default with `plic`);
* `'hf'`: the normals of the height functions, computed along with the curvature; only with `ifc_reconstruction = 'plic'`;
* `'gradient'`: the gradient of the phase indicator at the face, as in earlier versions (default with `acdi` and `thinc`, whose smooth profile makes it about as accurate as `'compact'`).

With the viscosity limiter (`is_visc_limiter`, see below) and different viscosities of the two fluids, the first two may give larger errors than `'gradient'`.

Note: with the geometric volume-of-fluid method, prefer the default arithmetic interpolation of the viscosity when Marangoni stresses matter and the viscosity ratio is 100 or more: with the harmonic one (`is_harmonic_interpolation = T`, see the `&numerics` namelist), the interface slips by an amount that grows with the viscosity ratio wherever it does not lie on a cell face.

By default, viscosity and thermal conductivity are interpolated arithmetically between the two phases. The input `is_harmonic_interpolation = T` (`&numerics` namelist, see below) switches both properties to harmonic phase interpolation.

---

```fortran
psi_thickness_factor = 0.51
```

This value sets the interface thickness (the higher, the thicker). It corresponds to the non-dimensional epsilon parameter (`eps`) from the ACDI method which, for ACDI, should always be larger than `0.5`; for the THINC/QQ VoF method, a corresponding `beta` parameter is related to this factor by `beta = 1./(2*eps)`. This parameter controls the interface thickness as given by the hyperbolic tangent function: `h = 0.5*(1.+tanh(r/(2.*eps))) = 0.5*(1.+tanh(r*beta))`, with `r` being the signed distance to the interface in computational space. The recommended default values are `psi_thickness_factor = 0.51` for ACDI (`eps = 0.51`), and `psi_thickness_factor = 0.5` to `0.25` (`beta = 1` to `2`), for the THINC/QQ VoF.

Note: the geometric volume-of-fluid method (`ifc_reconstruction = 'plic'`, see below) keeps the interface sharp, and does not use this parameter.

---

<a id="interface-method"></a>

```fortran
ifc_reconstruction = 'acdi', ifc_advection = 'ab2', ifc_transport = 'ab2'
nmarker = 1
is_sdf_normals = T, is_hf_normals = F
is_brackbill_normalization = T
```

These lines select the **interface-capturing method**, at run time. Three independent entries describe it; `ifc_advection` and `ifc_transport` may be left out, and then take the default of the reconstruction.

`ifc_reconstruction` sets how the interface is described:

* `acdi` (default): the phase field of the ACDI diffuse-interface method;
* `thinc`: the volume fraction of an algebraic volume-of-fluid method, with a hyperbolic-tangent (THINC) profile across the interface: the THINC/QQ method with `ifc_advection = 'ab2'`, and a hyperbolic-tangent profile along the direction of each sweep with `ifc_advection = 'split'`;
* `plic`: the volume fraction of the geometric volume-of-fluid method, with a piecewise-linear (PLIC) interface in each cut cell, and the curvature computed from height functions.

`ifc_advection` sets how the phase indicator is advected:

* `ab2` (default of `acdi` and `thinc`): with the AB2 scheme, as the other terms;
* `split` (default of `plic`, also available with `thinc`): with a conservative direction-split scheme, which conserves the volume and keeps the volume fraction bounded to round-off, with sub-steps when the CFL number along a direction exceeds 1/2. The fluxes are the volumes of the reconstructed interface that cross each cell face: exact for the planes of `plic`, and integrated analytically along the sweep direction for the profile of `thinc` (of steepness `vof_thinc_beta` times the component along the sweep of the unit interface normal, computed from the volume fraction as for `plic`).

`ifc_transport` sets how the momentum and the scalar are transported, consistently with the mass in all cases:

* `ab2` (with `ifc_advection = 'ab2'`): with the AB2 scheme and the mass fluxes of the phase indicator;
* `one-step` (default with `ifc_advection = 'split'`): in one step after the advection of the volume fraction, with its mass fluxes summed over the sweeps and central interpolation of the transported velocity: non-dissipative, but at large density ratios only robust at small CFL numbers (a ratio of 1000 needs a CFL number below about 0.1);
* `sweeps` (with `ifc_advection = 'split'`): along with the sweeps of the volume fraction: after each sweep, the momentum is updated with the mass fluxes of that sweep, and the velocity is the new momentum over the new mass, so that mass and momentum stay consistent throughout; the transported velocity is the average over the donor region of a linear reconstruction, limited near the interface and unlimited elsewhere. This is robust at any density ratio (a drop with a density ratio of 1e6 in a uniform flow keeps its velocity to round-off), at the cost of some numerical dissipation near the interface and of a higher cost per time step (about 1.5 times that of `one-step` on GPUs, and 2.5 times on CPUs, in a three-dimensional test). Sub-steps of the volume fraction do not extend the stability of this transport beyond `cfl < 1`.

The valid combinations are:

| `ifc_reconstruction` | `ifc_advection` | `ifc_transport` |
|---|---|---|
| `acdi` | `ab2` | `ab2` |
| `thinc` | `ab2` | `ab2` |
| `thinc` | `split` | `one-step` or `sweeps` |
| `plic` | `split` | `one-step` or `sweeps` |

Any other one stops the run with a message. Each task must hold at least as many grid cells along each direction as there are halo layers of the volume fraction, except along a periodic direction that is not split among tasks: one layer with `ifc_advection = 'ab2'`, four with `split` (five with `is_hf_normals = T`, six if also `ifc_transport = 'sweeps'`).

`nmarker` sets the number of **markers**: phase indicators over which the dispersed phase (the drops or bubbles of the initial condition) is distributed. The default is one. With more, each marker is advanced on its own, as the phase indicator of a run with its drops only, so that drops of different markers do not merge when they come within a few grid cells of each other, as drops of the same marker do; the fluid properties follow the total phase indicator, and the surface tension forces of the markers are summed. The marker of each drop is the fifth, optional column of the file `spheres.in` (1 if absent):

```
0.5 0.3 0.5 0.18 1
0.5 0.7 0.5 0.18 2
```

With several markers the file `spheres.in` is required, and its markers must lie between 1 and `nmarker`; with a single one, the fifth column is ignored. Blank lines of the file are skipped.

Where two markers overlap, the total phase indicator is clipped, and the markers are left as they are, each conserving its volume; there is no model of the film between two drops, which simply stay apart. Besides the total phase indicator (`psi_fld_*`, `fld_psi`), each marker is written to `psi_NNN_fld_*` and saved in the checkpoint file `fld_psi_NNN`. The curvature of each marker is written to `cur_NNN_fld_*`, instead of the single `cur_fld_*`. A restarted run needs the `nmarker` and the kind of `inipsi` (`bub*`, or `drp*`/`dis*`) of the run that saved the checkpoint, which is checked. Several markers need an initial condition made of spheres (`inipsi = 'bub*'`, `'drp*'` or `'dis*'`).

`is_sdf_normals`, if true (default), computes the interface normals and curvature of `acdi` and `thinc`, and the THINC/QQ reconstruction, from an approximate signed-distance function; if false, they are computed directly from the phase indicator. It has no role with `plic`.

`is_hf_normals`, if true, takes the interface normals of the `plic` reconstruction from height functions (columns of up to nine cells) wherever these are valid, and from the default mixed Youngs-centred scheme elsewhere; if false (default), from the latter everywhere. The height-function normals are second-order accurate and exact for a plane, but in our tests they do not change the advection errors systematically, and they widen the halo of the volume fraction from four to five layers (six with `ifc_transport = 'sweeps'`). It is only available with `plic`.

`is_brackbill_normalization`, if true (default), scales the surface tension force with the local density over the mean density of the two phases (Brackbill et al., *J. Comput. Phys.* 100 (1992) 335–354), which spreads the acceleration evenly across the interface; if false, the force is not scaled.

With `ifc_advection = 'split'`, every `iout0d` time steps the code appends to `log_vof.out` the time step number, the time, the volume of phase 1 and its relative change since the start of the run, the accumulated volume added by clipping round-off errors, the extrema of the volume fraction before clipping, the CFL numbers along the three directions, the number of sub-steps of the last time step, and the numbers of interfacial cells (of all markers, if several) whose curvature comes from height functions, from the average of neighbouring cells, and without an estimate (zero with `thinc`, whose normals and curvature are computed as with `ifc_advection = 'ab2'`). The volume change and the clipped volume are counted from the start of each run, also of a restarted one.

# About the `&numerics` namelist under `input.nml`

This namelist defines parameters related to the numerical discretization and computational method. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&numerics
is_impdiff = F, is_impdiff_1d = F
is_poisson_dtdma = F
is_harmonic_interpolation = F
is_visc_limiter = F
/
```

`is_impdiff_1d`, if true, enables the **implicit temporal integration of the diffusion along Z**, with the Crank-Nicolson scheme: the time step is then no longer restricted by the grid spacing along Z in the viscous (and scalar diffusion) terms, which pays off in wall-bounded flows with a fine grid near the walls at low Reynolds number or high viscosity. The terms integrated implicitly are the diffusion of each velocity component along Z due to its own gradient, with the local viscosity and density of the two-fluid mixture, and that of the scalar; the other viscous terms and the regularization of the interface remain explicit. Each line along Z is solved with a tridiagonal algorithm, which requires that **the domain is not decomposed along Z**: use `ipencil_axis = 3`, or `dims(2) = 1`; periodic boundaries along Z are not supported yet. The pressure field is then the one of the projection, and differs from the physical pressure by a small term proportional to the time step and the viscosity.

`is_impdiff`, if true and with `is_impdiff_1d = F`, enables the **implicit temporal integration of the diffusion in all directions**, so that the time step is not restricted by the diffusion terms. Its form follows the pressure solver of the build (see [`INFO_COMPILING.md`](INFO_COMPILING.md)):

* with the FFT-based solver (`CONSTANT_COEFFS_POISSON=1`, the default), **with constant coefficients**: the term integrated implicitly is the Laplacian of each velocity component (and of the scalar) times a reference diffusivity, the largest kinematic viscosity (thermal diffusivity) of the two fluids, and the remainder of the diffusion terms is integrated explicitly. The three (four, with a scalar) Helmholtz equations are solved with the FFT-based solver, as in *CaNS*, on CPUs and GPUs, with the same restrictions on the boundary conditions. This splitting is exact for a single-phase flow. With two fluids, the reference value must be the largest one for stability, so that the fluid with the smaller kinematic viscosity is integrated somewhat less accurately at time steps well beyond the explicit limit. Even so, the splitting is not unconditionally stable with two fluids: next to the interface, the discrete diffusion pairs the conductivity interpolated to a cell face with the heat capacity of the cell (and the viscosity interpolated to a cell edge with the density of the velocity control volume), and where one phase has both the larger conductivity and the larger heat capacity, the resulting diffusivity can exceed the reference several times, up to `(ka1 + ka2)/(2*rho2*cp2)`. The estimated stability limit accounts for this excess, and the time step may then be limited to about the explicit one, or less with a sharp interface. For the momentum, the viscosity limiter (`is_visc_limiter`, see below) removes most of it. The variable-coefficient implicit diffusion of the HYPRE build has no such limit for the terms that it integrates implicitly.
* with the HYPRE solver (`CONSTANT_COEFFS_POISSON=0`), **with variable coefficients**: the terms integrated implicitly are the diffusion of each velocity component due to its own gradient, and that of the scalar, with the local properties of the mixture, as for `is_impdiff_1d = T` but in all directions; the other viscous terms remain explicit. The three (four) linear systems are solved with HYPRE, with the second entry of the inputs of the `&hypre` namelist (see below); their unknown is the change of the field due to the implicit terms, so that the tolerance is relative to the size of the diffusive update.

In both cases the interface regularization remains explicit.

Note: at time steps beyond the explicit limit of the diffusion terms, other errors may take over. In particular, the error of the constant-coefficient pressure splitting (`CONSTANT_COEFFS_POISSON=1`) grows with the time step and the density ratio: at large density ratios it can dominate, for all the implicit options; it is absent with the variable-coefficient pressure solver.

Note: `is_impdiff` is set to true automatically with `is_impdiff_1d = T`.

`is_harmonic_interpolation`, if true, interpolates the viscosity and the thermal conductivity between the two fluids **harmonically** instead of arithmetically. The viscosities must then be positive. A conductivity may be zero: if it vanishes in one fluid, the interpolated conductivity vanishes wherever that fluid is present; if it vanishes in both, the scalar does not diffuse.

`is_visc_limiter`, if true, **limits the viscosity next to the interface**: the viscosity interpolated to a cell edge or centre is bounded such that the kinematic viscosity, relative to the lightest momentum control volume around it, does not exceed that of the phase that dominates there. Without it, a sharp interface can pair the viscosity of the heavy fluid with the density of the light one, and explicit diffusion goes unstable at large viscosity and density ratios. It should also be kept with the implicit diffusion of the HYPRE solver, whose cross terms remain explicit: without it, a 2D drop with a density ratio of 100 was unstable at `dt = 0.3*dl**2/nu`, and with it stable up to the largest time step tested, `4.3*dl**2/nu`. It is true by default with the geometric volume-of-fluid method (`ifc_reconstruction = 'plic'`), whose interface is sharp, and false otherwise. With implicit diffusion, the limiter acts on the terms that are integrated explicitly: the implicit operators of `is_impdiff_1d = T` and of the variable-coefficient solver keep the viscosity as interpolated.

Finally, `is_poisson_dtdma`, if `.true.`, solves the Poisson/Helmholtz equations along Z with a distributed tridiagonal matrix algorithm (DTDMA). This approach may result in major gains in scalability for pencil-distributed simulations at scale, on many GPUs. It requires X- or Y-aligned pencils (`ipencil_axis = 1` or `2`) and at least two grid points along Z per task.

# About the `&hypre` namelist under `input.nml`

This namelist is **optional**, and tunes the iterative solver of the [HYPRE](https://github.com/hypre-space/hypre) library that is used for the variable-coefficient pressure Poisson equation, in builds with `CONSTANT_COEFFS_POISSON=0` (see [`INFO_COMPILING.md`](INFO_COMPILING.md)). Each input has two entries: the first for the pressure, and the second for the implicit diffusion in all directions (`is_impdiff = T`, see above). The values below are the default ones.

```fortran
&hypre
hypre_solver_i(1:2)  = 5, 5
hypre_tol(1:2)       = 1.e-6, 1.e-6
hypre_maxiter(1:2)   = 50, 50
hypre_precond_i(1:2) = 1, 1
hypre_precond_maxiter(1:2) = 1, 1
hypre_is_symmetric(1:2) = F, F
hypre_print_level(1:2)  = 0, 0
/
```

`hypre_solver_i` selects the **solver**:

* `1`: SMG, a geometric multigrid solver
* `2`: PFMG, a geometric multigrid solver with semicoarsening
* `3`: GMRES
* `4`: BiCGSTAB
* `5`: Flexible GMRES (default)
* `6`: PCG (conjugate gradient), which takes less memory than Flexible GMRES

`hypre_tol` is the **relative tolerance** on the residual, and `hypre_maxiter` the **maximum number of iterations**; a warning is printed whenever the solver does not converge within it.

`hypre_precond_i` selects the **preconditioner** of the Krylov solvers (`3` to `6`), which is applied `hypre_precond_maxiter` times per iteration:

* `0`: SMG
* `1`: PFMG (default)
* `9`: none

The defaults were chosen from tests with three- and two-dimensional rising bubbles at density ratios up to 1000, with walls, periodic directions, stretched grids and an outflow. For a problem without a Dirichlet pressure boundary, the pressure is defined up to a constant, and the mean of the solution is set to zero; for such a problem, PFMG stops coarsening one level short of a single grid cell, where the operator would vanish and spoil the convergence. The same defaults suit the systems of the implicit diffusion, which are not singular and converge in a few iterations. The relaxation of PFMG is red/black Gauss-Seidel, except on GPUs and with PCG, where it is weighted Jacobi.

`hypre_is_symmetric`, if true, stores the matrices as **symmetric**, i.e., only their diagonal and lower neighbours, which saves memory and usually time; the results agree with those of the full storage to round-off.

For **faster runs on GPUs**, try `hypre_is_symmetric = T, T` with `hypre_pfmg_num_pre_relax = 2, 2` and `hypre_pfmg_num_post_relax = 2, 2`. The gain depends on the case and on the hardware: with several GPUs without a fast interconnect and few grid cells per GPU, the symmetric storage alone can be slower.

`hypre_print_level`, if positive, **prints the convergence** of every solve: the printout of the HYPRE solver at this level, and a line with the number of iterations and the final relative residual.

With an iterative solver, the **velocity divergence** follows the tolerance rather than the machine precision: with the default tolerance its maximum is typically `1.e-7` or smaller, and each factor of ten in `hypre_tol` lowers it by about as much, at a moderate cost (the solver gains roughly one digit per iteration). For this reason, the threshold test of the divergence check is skipped by default in these builds (`is_mask_divergence_check = T` under `&other_options`); it can be enforced again by setting it to false together with a tighter tolerance.

Note: a periodic direction must have an even number of grid cells (or a single one, for a two-dimensional case), a requirement of the multigrid solvers of HYPRE.

Note: the HYPRE solver is not available in single precision (`SINGLE_PRECISION=1`).

Note: other parameters (`hypre_gmres_k_dim`, `hypre_pfmg_relax_type`, `hypre_pfmg_num_pre_relax`, `hypre_pfmg_num_post_relax`, `hypre_pfmg_max_levels`) are meant for advanced use, and can be found in `param.f90`.

# About the `&other_options` namelist under `input.nml`

This namelist defines other parameters related to the monitoring, debugging, or benchmarking of a computation. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&other_options
is_debug = T, is_timing = T
is_mask_divergence_check = F
/
```

In these lines, `is_debug` performs some **sanity checks for debugging purposes** that do not introduce computational overhead, and `is_timing` reports the wall-clock time per step.

Finally, `is_mask_divergence_check`, if true, skips the threshold test of the **velocity divergence check** performed every `icheck` time steps: by default, the simulation is aborted when the maximum divergence exceeds a small, precision-dependent threshold, which may be smaller than the round-off divergence of very large grids in single precision. A NaN in the velocity field always aborts the simulation, regardless of this option. In builds with the iterative pressure solver (`CONSTANT_COEFFS_POISSON=0`) the default is true (see the `&hypre` namelist).

Note: other parameters for `&numerics` and `&other_options` are not exposed here, as they are meant for very specific, advanced use or developers. They can be found in `param.f90`.

# About the `&io` namelist under `input.nml`

This optional namelist selects the **I/O backend** used for checkpointing and field output.

```fortran
&io
io_backend = 'mpiio'
/
```

The following options are currently available for `io_backend`:

* `mpiio`: raw binary output based on MPI-I/O (default)
* `hdf5`: HDF5 output for checkpoint and visualization files (requires building with `USE_HDF5=1`)
* `adios2`: ADIOS2 output for checkpoint and visualization files (requires building with `USE_ADIOS2=1`)

The `hdf5` and `adios2` backends come from *CaNS*, and have not been tested yet with the two-fluid fields. With them, `is_use_compression = T` (default: false) compresses the field output files; it is ignored, with a warning, with `mpiio`.

```fortran
is_full_restart = F
```

`is_full_restart`, if true, saves in each checkpoint what is needed to **restart the time integration exactly**: the pressure and the right-hand sides of the previous time step (e.g., `fld_po.bin`, `fld_dudtrko.bin`), as one file per field, and the last two time step sizes in `fld_dt.out`. A run restarted from such a checkpoint reproduces an uninterrupted run. By default, or if these files are not found, a restarted run begins with a first-order time step. With `ifc_advection = 'split'`, the velocity and the scalar of the previous time step are saved as well (`fld_uo.bin`, `fld_so_001.bin`, ...), or the transported ones with `ifc_transport = 'sweeps'`.

If `&io` is not provided, *CaNS-Fizzy* defaults to `io_backend = 'mpiio'`. Note also that selecting `hdf5` or `adios2` requires compiling the code with support for the corresponding library; otherwise, *CaNS-Fizzy* falls back to `mpiio` with a warning at runtime.

# About the output files

All files are written to the directory `data/`. `NNNNNNN` is the time step number, and `NNN` the index of a scalar or of a marker; the extension `.bin` is that of the default I/O backend.

| File | Written | Content |
|---|---|---|
| `geometry.out`, `grid.out`, `grid.bin` | at the start | number of grid cells and domain lengths; grid along Z (in `grid.out`, for each `k` from 0 to `ng(3)+1`: `0`, `zf`, `zc`, `dzf`, `dzc`) |
| `time.out` | every `iout0d` steps | time step number, time step size, time |
| `forcing.out`, `forcing_balance.out` | every `iout0d` steps, with a forcing | see [`bforce` and `is_forced`](#forcing) |
| `forcing_scalar_NNN.out` | every `iout0d` steps, with a forced scalar | see [`is_sforced`](#about-the-scalar-namelist-under-inputnml) |
| `log_acdi.out` | every `iout0d` steps, with `acdi` | time step number, time, regularization velocity and interface thickness of the method |
| `log_vof.out` | every `iout0d` steps, with `ifc_advection = 'split'` | volume, bounds and curvature statistics of the volume fraction; see the [interface method](#interface-method) |
| `umean_z_fld_NNNNNNN.out`, `vmean_...`, `wmean_...` | every `iout1d` steps | profile along Z of each velocity component averaged over X and Y: `z`, value |
| `vex_slice_fld_NNNNNNN.bin`, `vey_...`, `vez_...`, `pre_...`, `psi_...`, `psi_NNN_...`, `sca_NNN_...` | every `iout2d` steps | velocity components, pressure, volume fraction (of each marker, if several) and scalars on the X-Z plane at mid Y; listed in `log_visu_2d_slice_1.out` |
| `vex_fld_NNNNNNN.bin`, `vey_...`, `vez_...`, `pre_...`, `psi_...`, `cur_...`, `sca_NNN_...` | every `iout3d` steps | the same fields in three dimensions, and the interface curvature; with several markers, `psi_NNN_...` and `cur_NNN_...` of each one; listed in `log_visu_3d.out` |
| `fld_<var>.bin` | every `isave` steps, and at the end | checkpoint, one file per field; see [`restart`](#end-of-the-run-and-restart) and [`is_full_restart`](#about-the-io-namelist-under-inputnml) |
| `log_checkpoints.out` | with `nsaves_max > 0` | log of the rotating checkpoints |

The fields are written at their staggered positions, as raw binary in the working precision; `utils/read_binary_data` reads them in Python or MATLAB, and `utils/visualize_fields` generates the Xdmf files to open them, e.g., in ParaView. The outputs can be changed in the files `out?d.h90`.

# About the `&cudecomp` namelist under `input.nml`

In GPU builds with the *cuDecomp* library (the default), this **optional** namelist sets some of its runtime configurations; CPU builds ignore it. Consider the following `&cudecomp` namelist, which corresponds to the default options in case the namelist is not provided:

```fortran
&cudecomp
cudecomp_t_comm_backend = 0, cudecomp_is_t_enable_nccl = T, cudecomp_is_t_enable_nvshmem = T
cudecomp_h_comm_backend = 0, cudecomp_is_h_enable_nccl = T, cudecomp_is_h_enable_nvshmem = T
/
```

The first line sets the configuration for the transpose communication backend autotuning. Here `cudecomp_t_comm_backend` can be one of:

* `1` -> `CUDECOMP_TRANSPOSE_COMM_MPI_P2P`
* `2` -> `CUDECOMP_TRANSPOSE_COMM_MPI_P2P_PL`
* `3` -> `CUDECOMP_TRANSPOSE_COMM_MPI_A2A`
* `4` -> `CUDECOMP_TRANSPOSE_COMM_NCCL`
* `5` -> `CUDECOMP_TRANSPOSE_COMM_NCCL_PL`
* `6` -> `CUDECOMP_TRANSPOSE_COMM_NVSHMEM`
* `7` -> `CUDECOMP_TRANSPOSE_COMM_NVSHMEM_PL`
* `8` -> `CUDECOMP_TRANSPOSE_COMM_NVSHMEM_SM`
* any other value -> enable runtime transpose backend autotuning

The other two boolean values, enable/disable the NCCL (`cudecomp_is_t_enable_nccl`) and NVSHMEM (`cudecomp_is_t_enable_nvshmem`) options for *transpose* communication backend autotuning.

The second line is analogous to the first one, but for halo communication backend autotuning. Here `cudecomp_h_comm_backend` can be one of:

* `1` -> `CUDECOMP_HALO_COMM_MPI`
* `2` -> `CUDECOMP_HALO_COMM_MPI_BLOCKING`
* `3` -> `CUDECOMP_HALO_COMM_NCCL`
* `4` -> `CUDECOMP_HALO_COMM_NVSHMEM`
* `5` -> `CUDECOMP_HALO_COMM_NVSHMEM_BLOCKING`
* any other value -> enable runtime halo backend autotuning

The other two boolean values, enable/disable the NCCL (`cudecomp_is_h_enable_nccl`) and NVSHMEM (`cudecomp_is_h_enable_nvshmem`) options for *halo* communication backend autotuning.

Finally, it is worth recalling that passing `dims(1:2) = [0,0]` under `&dns` will trigger the *processor grid* autotuning, so there is no need to provide that option in the `&cudecomp` namelist.
