# VortexLab

A small numerical model for experimenting with vortex behavior, with simplified
[CM1](https://www2.mmm.ucar.edu/people/bryan/cm1/)-style settings on sliders and
dropdowns. It runs entirely in your browser: **open `vortexlab.html`** (double-click it).
There is nothing to install and no zip to unpack.

## Two models

| Model | View | Good for |
|---|---|---|
| **Axisymmetric (r–z)** | radius–height slice, mirrored about the axis | tornado-like vortices, swirl ratio (one-celled vs two-celled), corner flow, vortex spin-down, rotating thermals, mesocyclone-scale spin-up |
| **2D horizontal (x–y)** | top-down vorticity | multiple-vortex breakdown, polygonal eyewalls, vortex merger, β-drift, shear-zone (QLCS/gust-front) rollup, 2D turbulence |

**Axisymmetric:** dry Boussinesq flow in a closed rotating cylinder. Prognostic tangential
wind `v`, azimuthal vorticity `η`, buoyancy `b` and a tracer; the meridional streamfunction
ψ is solved every stage. Forcing is a warm bubble, a steady Fiedler-type buoyancy column,
or an initial Rankine or Lamb–Oseen vortex.

**2D horizontal:** barotropic vorticity equation on a doubly periodic grid with an FFT
Poisson solver, optional β-plane, linear drag, viscosity and 6th-order hyperdiffusion.

Both models use 3-stage Runge–Kutta time stepping with an adaptive time step (as CM1 does)
and a choice of advection schemes (5th/3rd-order upwind, 2nd-order centered, Arakawa).

### CM1-style settings

Each slider shows the closest CM1 namelist name: `nx`, `nz`, `timax`, `tapfrq`, `dtl`,
`hadvordrs`/`vadvordrs`, `sgsmodel`, `c_s`, `Pr`, `bbc` (free-slip / no-slip / semi-slip),
`cnstcd`, `fcor`, `irdamp`/`zd`/`rdalpha`, `idiff`/`kdiff6`, warm-bubble `bhrad`/`bvrad`/`zc`, `iinit`.
Presets load sensible combinations; any change after that marks the run "Custom".

## Outputs

- **Live field plots:** v, u, w, speed, vertical and horizontal vorticity, pressure
  perturbation, θ′, angular momentum, eddy viscosity, tracer and ψ (2D: ζ, speed, u, v, p′,
  Okubo–Weiss, ψ, tracer), with streamlines, wind vectors and the vortex track
- **Time series:** max wind, min pressure, max up/downdraft, radius of max wind, energy, and more
- **Profiles:** radial and vertical profiles (r–z) or azimuthal means about the vortex center (2D)
- **NetCDF (.nc):** every saved frame (interval = `tapfrq`), CF-style, time as the unlimited
  record dimension. Every setting is stored as a `param_*` global attribute.
- **3D NetCDF (.nc)** (r–z model): the solution swept around the axis onto an x–y–z grid with
  Cartesian winds, for volume rendering, isosurfaces and 3D streamlines
- **CSV** time series, **PNG** of the current plot, and settings save/load as **JSON**

### Opening the .nc files

- **VisIt:** File → Open the .nc file; add a Pseudocolor plot. For the 3D file, make a vector
  expression `{u, v, w}` for Streamline plots, or use Volume / Contour on `speed` or `zvort`.
- **ParaView:** open with the *NetCDF CF Reader*, Apply, then Slice, Contour, Stream Tracer.
- **Panoply / ncview:** quick 2D looks.
- **Python:** `xarray.open_dataset("vortexlab_axi_....nc")`

## Limits

No moisture, microphysics or radiation; the r–z model cannot produce non-axisymmetric
features (use the 2D model for those); the 2D model has no vertical structure. When the
r–z vortex core shrinks to one or two grid points, the page warns that values near the
axis are no longer trustworthy: raise the eddy viscosity K or use a finer grid.

## Editing the code

The page is built from `src/` (`core.js` = numerics and NetCDF writer, `params.js` =
sliders and presets, `ui.js` = interface, `style.css`, `template.html`):

```
python3 build.py   # writes vortexlab.html
```

`core.js` has no browser dependencies, so it also runs under Node.js:
`const Core = require('./src/core.js'); const m = new Core.AxiModel(params); m.step();`
