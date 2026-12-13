# VortexLab

A small numerical model for experimenting with vortex behavior, with simplified
[CM1](https://www2.mmm.ucar.edu/people/bryan/cm1/)-style settings on sliders and
dropdowns. It runs entirely in your browser: **open `vortexlab.html`** (double-click it).
There is nothing to install and no zip to unpack.

## Two models

| Model | View | Good for |
|---|---|---|
| **Axisymmetric (r–z)**, fast | radius–height slice, mirrored about the axis | tornado-like vortices, swirl ratio (one-celled vs two-celled), corner flow, vortex spin-down, rotating thermals |
| **Full 3D (x–y–z)**, slower | horizontal or vertical slices at any position | non-axisymmetric behavior: vortex tilt, translating vortices, multiple-vortex breakdown at high swirl, thermals in 3D |

**Axisymmetric:** dry Boussinesq flow in a closed rotating cylinder. Prognostic tangential
wind `v`, azimuthal vorticity `η`, buoyancy `b` and a tracer; the meridional streamfunction
ψ is solved every stage. Forcing is a warm bubble, a steady Fiedler-type buoyancy column,
or an initial Rankine or Lamb–Oseen vortex.

**Full 3D:** dry Boussinesq, incompressible flow on a staggered C-grid like CM1's, periodic
in x and y with a rigid ground and lid. Each Runge–Kutta stage ends with a pressure
projection (FFT in x and y, tridiagonal in z). Same forcing options as the r–z model, plus a
base wind U(z) that makes the vortex translate and random noise to break the symmetry.
Grid points are set separately for x, y and z (powers of 2, which the FFT pressure solver
needs); dx = dy, so a smaller ny gives a narrower domain in y. 32×32×32 runs in real time;
the line under the sliders shows grid spacing and memory, and warns when a grid will be slow.

Both models use 3-stage Runge–Kutta time stepping with an adaptive time step (as CM1 does),
5th/3rd-order upwind advection and optional 6th-order hyperdiffusion.

### CM1-style settings

Each slider shows the closest CM1 namelist name: `nx`, `ny`, `nz`, `timax`, `tapfrq`, `dtl`,
`hadvordrs`/`vadvordrs`, `sgsmodel`, `c_s`, `Pr`, `bbc` (free-slip / no-slip / semi-slip),
`cnstcd`, `fcor`, `irdamp`/`zd`/`rdalpha`, `idiff`/`kdiff6`, warm-bubble `bhrad`/`bvrad`/`zc`, `iinit`.
Presets load sensible combinations; any change after that marks the run "Custom".

## Outputs

- **Live field plots:** winds, speed, vertical vorticity, pressure perturbation, θ′, eddy
  viscosity and tracer (plus azimuthal vorticity, angular momentum and ψ in r–z), with
  contours, wind vectors and the vortex track. In 3D, pick a horizontal slice at any height
  or a vertical x–z / y–z slice, optionally through the vortex center.
- **Time series:** max wind, min pressure, max vertical vorticity, max up/downdraft, energy,
  vortex position, and more
- **Profiles:** radial and vertical profiles (r–z) or azimuthal means about the vortex center
  at any height (3D)
- **3D NetCDF (.nc):** always 3D, with dimensions `(time, z, y, x)` and time as the unlimited
  record dimension, so VisIt's Slice operator works on it. The 3D model writes its own grid;
  the r–z model is swept around the axis onto an x–y–z grid with Cartesian winds `u`, `v`.
  Every saved frame (interval = `tapfrq`) by default; every setting is stored as a
  `param_*` global attribute.
- **CSV** time series, **PNG** of the current plot, and settings save/load as **JSON**

### Opening the .nc files

- **VisIt:** File → Open the .nc file. Add → Pseudocolor → a variable (e.g. `zvort`), then
  Operators → Slicing → **Slice**: normal Z for a horizontal cut, X or Y for a vertical cut,
  and set the origin. Draw, and use the time slider. Also try Contour (isosurfaces), Volume,
  and Streamline with the vector expression `{u, v, w}` (r–z file) or
  `{uinterp, vinterp, winterp}` (3D model file).
- **ParaView:** open with the *NetCDF CF Reader*, Apply, then Slice, Contour, Stream Tracer.
- **Panoply / ncview:** quick looks.
- **Python:** `xarray.open_dataset("vortexlab_3d_....nc")`

## Limits

No moisture, microphysics or radiation. The r–z model cannot produce non-axisymmetric
features (use the 3D model for those). The 3D model runs at coarse resolution because it
runs in a browser, so fine-scale features such as individual suction vortices are only
partly resolved. When the r–z vortex core shrinks to one or two grid points, the page warns
that values near the axis are no longer trustworthy: raise the eddy viscosity K or use a
finer grid.

## Editing the code

The page is built from `src/` (`core.js` = numerics and NetCDF writer, `params.js` =
sliders and presets, `ui.js` = interface, `style.css`, `template.html`):

```
python3 src/build.py   # writes vortexlab.html in the repo root (works from any folder)
```

`core.js` has no browser dependencies, so it also runs under Node.js:
`const Core = require('./src/core.js'); const m = new Core.Model3D(params); m.step();`
