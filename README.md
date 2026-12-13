# VortexLab 3D

A terminal program that simulates a tornado-like vortex in 3D on an NVIDIA GPU (CUDA),
with simplified [CM1](https://www2.mmm.ucar.edu/people/bryan/cm1/)-style settings. Ground
fog gets pulled into the vortex and lifted into a funnel. The output opens in
[VisIt](https://visit-dav.github.io/visit-website/) as a fog volume render.

It is made to look good and stay stable, not to forecast real weather.

## Build (Windows)

1. Install [Build Tools for Visual Studio 2022](https://visualstudio.microsoft.com/downloads/)
   with **Desktop development with C++** (the CUDA compiler needs it on Windows).
2. Double-click **`build.bat`**. It builds `VL.exe` for the GPU in your computer and copies
   the cuFFT DLL next to it. If the CUDA compiler isn't installed, it offers to download the
   parts it needs (about 270 MB, from NVIDIA) into a `cuda` folder here; no installer or admin
   rights needed. An installed [CUDA Toolkit](https://developer.nvidia.com/cuda-downloads)
   works too.

`build.bat dist` builds a `VL.exe` that runs on every NVIDIA GPU from the RTX 20 series on,
and packs it with the cuFFT DLL into `dist\VortexLab-<version>-windows-x64.zip`.

Linux / WSL: `make` (GPU) or `make cpu` (no GPU, runs on all CPU cores, much slower).

The GPU build has been tested on an RTX 5060 Ti (CUDA 13.5): a 20-minute tornado run on the
default 128 x 128 x 64 grid takes about 3 seconds (about 650 steps per second; a 256 x 256 x 128
grid runs at about 65). That is more than 25 times faster than the CPU build on 32 cores, and
both builds give the same results to within single-precision rounding.

## Run

| Command | What it does |
|---|---|
| `VL.exe` | Interactive menu: pick a preset, change any setting by its number, `r` to run, `s` to save the settings as `namelist.input` |
| `VL.exe --namelist` | Runs from `namelist.input` in the current folder, no questions asked |
| `VL.exe --advanced` | Same as `--namelist` |
| `VL.exe --namelist myrun.input` | Runs from another namelist file |
| `--out DIR`, `--device N` | Folder for the run folders (default `output`); which GPU to use |

If the namelist file doesn't exist, `VL.exe` writes a commented template you can edit.
`namelist.input` in this folder is an example. Press **Ctrl+C** to stop a run early; the
files written so far stay valid.

In a terminal, `VL.exe` shows a logo, grayscale menus (setting values in yellow) and a progress
bar. When its output goes to a file or a pipe, or the `NO_COLOR` environment variable is set, it
prints plain text instead. After a run it goes back to the menu with the same settings; `q` quits.

### Presets

- `tornado`: forced updraft with low swirl, one funnel (default)
- `multivortex`: high swirl, several sub-vortices around a wide core
- `translate`: a vortex carried along by a background wind; the domain follows it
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

## Follow domain

With `follow_domain = 'on'` the whole domain moves over the ground at the mean background
wind, `(usfc + utop) / 2` in x, like CM1's `imove`. A vortex carried by that wind then stays
in the middle of the box (and of the movie) instead of drifting out through the open side.
The ground, the surface drag and the fog patches still stay put on the ground, so the storm
moves over them. Winds in the output and the vortex track in the CSV are relative to the
ground. The `translate` preset turns it on.

## Output

Each run gets its own folder inside `output` (or the `--out` folder), named
`vortexlab_<preset>_<date>`, holding these files:

- `vortexlab_<preset>_<date>.nc`: 3D NetCDF (dimensions time, z, y, x), one frame every
  `tapfrq` seconds. By default it holds `fog`, `zvort` (vertical vorticity), `winterp`
  (vertical wind) and `wspd` (horizontal wind speed). Set `output_vars = 'all'` to also get
  `uinterp`, `vinterp` (winds), `prspert` (pressure drop), `thpert` and `kmh` (more than
  twice the file size), or list just the fields you want. Every setting is stored as a
  `param_*` attribute.
- `..._visit.py`: a VisIt script that shows the fog as a volume render on a dark sky.
- `..._open_in_visit.bat` (Windows): double-click it to open the run in VisIt with that script.
- `..._timeseries.csv`: max wind, max vorticity, min pressure, etc. over time.
- `..._namelist.input`: the exact settings, to run it again with `VL.exe --namelist`.
- `vortexlab_<preset>_<date>.mp4`: a movie of the fog, rendered as the run goes (see below).

### Movie

With `movie = 'on'` (the default), VL.exe renders the fog in 3D every `movie_frq` seconds of
the run (default 2 s) and saves it as a high-quality `.mp4` that plays 60 frames per second,
so a 20-minute run gives a 10-second movie (1920x1080 on the GPU, 640x360 on the CPU build). It
needs [ffmpeg](https://ffmpeg.org/download.html): on the PATH, or `ffmpeg.exe` next to
`VL.exe`. Without ffmpeg the run still works and just skips the movie. From the menu, VL.exe
asks after the run whether to keep the video.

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
solve in z. `nx` and `ny` can be any size; sizes made of small factors (2, 3, 5, 7, such as
96, 120 or 160) run fastest. A steady buoyancy forcing drives the
updraft and background rotation `fcor` sets the swirl. It runs in single precision like CM1.

Source files:

- `src/vl.cu`: program, menu, output
- `src/model.h`: the model
- `src/params.h`: settings, presets, namelist reading and writing
- `src/ncwriter.h`: NetCDF writer
- `src/fft.h`: FFTs (cuFFT on the GPU, built-in on the CPU)
- `src/backend.h`: runs the same code on the GPU with CUDA or on the CPU with OpenMP
