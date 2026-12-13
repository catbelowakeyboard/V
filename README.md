# VortexLab 3D

A terminal program that simulates a tornado-like vortex in 3D on an NVIDIA GPU (CUDA),
with simplified [CM1](https://www2.mmm.ucar.edu/people/bryan/cm1/)-style settings. Ground
fog gets pulled into the vortex and lifted into a funnel. The output opens in
[VisIt](https://visit-dav.github.io/visit-website/) as a fog volume render.

It is made to look good and stay stable, not to forecast real weather.

## Build (Windows)

1. Install the [NVIDIA CUDA Toolkit](https://developer.nvidia.com/cuda-downloads).
2. Install [Build Tools for Visual Studio 2022](https://visualstudio.microsoft.com/downloads/)
   with **Desktop development with C++** (the CUDA compiler needs it on Windows).
3. Double-click **`build.bat`**. It builds `VL.exe` for the GPU in your computer and copies
   the cuFFT DLL next to it.

Linux / WSL: `make` (GPU) or `make cpu` (no GPU, runs on all CPU cores, much slower).

The GPU build has been compile-checked but not yet run on a real GPU; the CPU build of the
same code has been run and tested.

## Run

| Command | What it does |
|---|---|
| `VL.exe` | Interactive menu: pick a preset, change any setting by its number, `r` to run, `s` to save the settings as `namelist.input` |
| `VL.exe --namelist` | Runs from `namelist.input` in the current folder, no questions asked |
| `VL.exe --advanced` | Same as `--namelist` |
| `VL.exe --namelist myrun.input` | Runs from another namelist file |
| `--out DIR`, `--device N` | Output folder; which GPU to use |

If the namelist file doesn't exist, `VL.exe` writes a commented template you can edit.
`namelist.input` in this folder is an example. Press **Ctrl+C** to stop a run early; the
files written so far stay valid.

### Presets

- `tornado`: forced updraft with low swirl, one funnel (default)
- `multivortex`: high swirl, several sub-vortices around a wide core
- `translate`: a vortex carried along by a background wind
- `spindown`: a vortex decaying over the ground
- `thermal`: a rotating warm bubble

## Ground fog

- `fog_mode = 'patches'` (default): fog patches form at random spots on the ground, grow,
  fade, and new ones form elsewhere. The vortex winds them into spiral arms and lifts them.
  Set the number, size and lifetime with `fog_patches`, `fog_patch_size`, `fog_patch_life`.
- `fog_mode = 'layer'`: a constant thin fog layer everywhere.
- `fog_depth` sets how thick the fog is (at least the lowest grid level), `fog_time` how fast
  it builds up, and `fog_top` the height above which lifted fog evaporates (0 = never).

## Open sides

The box is open at the sides. In an edge zone (`edge`, a fraction of the domain width),
everything (wind, warm air, fog) is pulled back to the calm background within about 20 s,
so whatever leaves the box is gone and nothing comes back in from the other side. The
ground is solid (free-slip, no-slip, or with surface drag) and the top is a lid.

## Output

Each run writes these files next to each other:

- `vortexlab_<preset>_<date>.nc`: 3D NetCDF (dimensions time, z, y, x), one frame every
  `tapfrq` seconds. Fields: `fog`, `zvort` (vertical vorticity), `winterp`, `uinterp`,
  `vinterp` (winds), `wspd`, `prspert` (pressure drop), `thpert`, `kmh`. Every setting is
  stored as a `param_*` attribute. Pick fewer fields with `output_vars` to save space.
- `..._visit.py`: a VisIt script that shows the fog as a volume render on a dark sky.
- `..._open_in_visit.bat` (Windows): double-click it to open the run in VisIt with that script.
- `..._timeseries.csv`: max wind, max vorticity, min pressure, etc. over time.
- `..._namelist.input`: the exact settings, to run it again with `VL.exe --namelist`.

### In VisIt

- **Fog:** double-click `..._open_in_visit.bat`, or in VisIt use Controls > Command...,
  Load `..._visit.py`, Execute. Press Play to animate. To change the look, open the Volume
  plot's attributes and drag the opacity curve.
- **Slices:** Add > Pseudocolor > `zvort`, then Operators > Slicing > Slice (normal Z for a
  horizontal cut, X or Y for a vertical cut).
- **Streamlines:** make the vector expression `{uinterp, vinterp, winterp}` and add an
  IntegralCurve plot.

## How it works

Dry, Boussinesq, incompressible flow on a staggered (Arakawa C) grid like CM1's, with
3-stage Runge–Kutta time stepping, an adaptive time step (`cfl`, `dtmax`), 5th-order upwind
advection, 6th-order numerical diffusion, and constant or Smagorinsky eddy viscosity. Each
stage ends with a pressure solve: FFTs in x and y (cuFFT on the GPU) and a tridiagonal
solve in z, so `nx` and `ny` must be powers of 2. A steady buoyancy forcing drives the
updraft and background rotation `fcor` sets the swirl. It runs in single precision like CM1.

Source files:

- `src/vl.cu`: program, menu, output
- `src/model.h`: the model
- `src/params.h`: settings, presets, namelist reading and writing
- `src/ncwriter.h`: NetCDF writer
- `src/fft.h`: FFTs (cuFFT on the GPU, built-in on the CPU)
- `src/backend.h`: runs the same code on the GPU with CUDA or on the CPU with OpenMP
