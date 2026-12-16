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
| `VL.exe --restart run_restart_020m00s.vlr --namelist` | Continues a run from its restart file, with the settings in `namelist.input` (set `timax` past the restart time). From the menu: **Continue a run from a restart file** |
| `--no-nc` | Skip the NetCDF (`.nc`) file; the time series, settings and movies are still written. Works with the menu too (`VL.exe --no-nc`) |
| `VL.exe --make-movie output\vortexlab_tornado_...` | Makes the movies for a finished run (one done with `movie = 'off'`, or to remake them after changing `movies` or `movie_frq` in its `_namelist.input`): the run is done again from its saved settings with movies on, and only the `.mp4` files are written into its folder. Same storm; small details can differ because the time steps land on the movie frames. From the menu: **Make the movies for a finished run** |
| `--cpu` | Runs on all CPU cores instead of the GPU (no GPU needed, much slower, 640x360 movies). Works with any of the above (`VL.exe --cpu --namelist`) |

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

## Terrain

`surface` switches all of it at once. With `surface = 'off'` a run has no trees or towns (so no
damage, debris, dust or power lines), whatever `trees` and `city` say, but those settings keep
their values: `surface = 'on'` (default) brings them back as they were. The ground in the
movies (`ground`) stays as it is. It can't change when continuing a run.

- `ground = 'grass'` (default): countryside under a stormy sky in the fog and damage movies,
  all generated from `seed`: farm fields with their own crops (wheat with tramlines, corn
  rows, plowed furrows, cut hay, pasture), hedgerows, roads and rivers and ponds. Roads come in
  three kinds: gravel tracks (wheel ruts), paved two-lane roads (shoulders, white edge lines,
  a double yellow center line that turns dashed in passing zones), and about one line in nine
  a divided highway (two lanes each way, a grass median, dashed lane lines); roads cross rivers
  on bridges. **Power lines** run along the paved country roads: wooden poles every 45 m with a
  crossarm and three sagging wires. A pole leans over when the wind at 9 m passes 1.25 times
  `tree_break` (each pole +-15%, with gusts) and goes down at 1.4 times that, pulling its wires
  down. With `power_flashes = 'yes'` (default `'no'`) the fog and damage movies show **power
  flashes**: blue-green arcs that light up the storm for a second or two where lines are hit (half
  the poles that go down, some that lean, and one in eight town buildings hit, for their lines and
  transformer). Each flickers through a few bursts and lasts at least four movie frames, so it shows
  whatever `movie_frq` is (`power-flashes` works as a name too). Up close it shows finer grass, soil and stones. Water counts as smooth
  ground in the surface drag. `'plain'`: just grass. `'grid'`: the old dark ground with a
  250 m grid.
- `trees = 'yes'` (default): a forest of conifers and broadleaf trees, one tree every ~7 m.
  - `tree_layout = 'patches'` (default): forest patches with open fields between them;
    `tree_cover` is the fraction of the ground in forest, `tree_patch_size` how big the
    patches are. `'everywhere'`: one forest over the whole ground.
  - `tree_height`: typical height (each tree 0.7 to 1.3 times it).
  - **Canopy drag** (`tree_drag`, Cd x leaf area density): the trees slow the wind in the
    lowest levels, so the vortex feels a rougher ground. Broken trees drag less.
  - **Leaves**: broadleaf crowns are clumps of foliage, conifers stacked tiers of branches, both
    with sky showing through the gaps.
  - **Trees knocked down**: a tree breaks when the wind at its top passes `tree_break` (each
    tree +-25%). With `tree_gusts = 'on'` (default) each tree also feels random gusts every
    second (most small, a few up to about 1.8 times the steady wind, as over a real forest),
    so the damage is patchy like real treefall. It falls in the direction the wind blew, so the damage path shows the pattern of
    the wind: the curved, converging treefall of a real tornado track.
  - **No damage at first**: for the first `damage_delay` seconds (60 by default) nothing breaks:
    no trees, buildings or power poles. The run starts with the vortex already at full strength,
    so this lets it settle before it does damage. The dust cloud starts right away. 0 turns the
    wait off.
  - **Damage stages**, as the wind rises past each tree's limit (`tree_break` +-25%):
    - from 0.7 times the limit, a broadleaf tree is **stripped** of its leaves (bare limbs and twigs);
    - at the limit it breaks: most are **uprooted** (they fall whole, with the root plate), some
      **snap** (a jagged stump stands, the top lies beside it; conifers snap more often), and
      some stay standing with their limbs torn off. Falling takes about 3 s in the movies;
    - from 1.5 times the limit, what still stands (stumps and limbless trunks) is **debarked**:
      pale, stripped wood, as in the most violent tornadoes.
    The damage movie counts the trees down and debarked.
  - **Debris**: each broken tree throws up `tree_debris` pieces (8 by default): leaves (light, slow to fall),
    bark, twigs and limbs (heavier, falling fast). A stripped tree throws leaves, a debarked one
    bark. The 3D wind carries them with inertia (heavy pieces lag the wind longer) and smooth
    turbulence, so they spread out along and across the path; they land, get picked up again
    by strong wind, and keep flying past the open sides (the ground goes on to the horizon).
  - **Dust cloud**: where the wind near the ground passes 0.65 times `tree_break` it lifts dirt and
    shredded material. The dust rides the model's 3D wind (so it swirls into the vortex and up its
    core), settles, and thins out within a minute or so, quickly above 250 m. The fog and damage
    movies show it as a see-through, billowing gray-brown cloud around the base of the vortex.
    It is only for the movies (it doesn't change the winds), and needs `trees` or `city` on.
  - Trees under the domain can break; the forest around it is scenery to the horizon.
  - The model's winds are smooth averages over a grid cell, so `tree_break` is a bit lower
    than real trees need (20 m/s by default; 38 m/s in `translate` and `spindown`, whose
    vortex is stronger). With `tree_gusts = 'off'` use about 0.6 times these.

## Towns

`city = 'yes'` adds towns, about one every `town_spacing` km (2.5), each of a random kind:
hamlets and villages of ranch houses, towns with a strip of shops and offices, and small
cities with a modern downtown: glass towers (the tallest around 200 m), offices with ribbon
windows, parking garages and parking lots full of cars, apartments, and big-box stores
toward the edge. Streets run on a grid turned at a random angle for each town.

- The buildings slow the wind: drag up to their height, and a rougher ground (z0 of about a
  tenth of their height) in the surface drag.
- A house loses its roof when the wind at its roof (with gusts, like the trees) passes
  `city_break` (each house +-25%), and is destroyed at 1.7 times that. Bigger buildings are
  stronger: offices and apartments 1.4 to 2 times, garages and towers 3 times. A torn-off
  roof shows the rooms below; a destroyed building is a heap of rubble with debris around.
- In the movies the damage happens over time: a roof peels off from the windward edge over
  3 s, and a building comes down over 4 s, throwing pieces as it goes.
- `city_debris` pieces (12 by default: light insulation and shingles, boards, heavy beams) fly from each destroyed
  building, a third of that from a torn-off roof.
- Towns have curbs, sidewalks, planting strips with street trees, lane lines, crosswalks and
  stop bars; highways run through them.
- The time series has `buildings_hit` (roof off or worse) and `buildings_destroyed`; the
  damage movie shows them too.

## Restart files

Every run writes a restart file at the end, also when stopped with Ctrl+C:
`..._restart_020m00s.vlr` (the time is in the name). With `rstfrq` set it also writes one
every `rstfrq` seconds. A restart file holds everything about the run at that moment: the
winds and fog, the fog patches, the trees and debris, the buildings and power poles, the dust cloud, and the swath.
Restart files made by older versions of VortexLab can't be read (the format changed).

To continue a run, use **Continue a run from a restart file** in the menu (you can drag the
file into the window), set `timax` (the total run length, so past the restart time) and
change any other setting, or run `VL.exe --restart FILE.vlr --namelist [file]`. The grid (with `dz_bot`),
`follow_domain`, `seed`, `ground`, the tree layout and the towns can't change. The continued run gets its own
folder, and its time carries on from the restart time. Continuing gives the same result as
running straight through.

## Open sides

The sides of the box are truly open (`sides = 'open'`, the default): there is no wrap-around
and no damping zone. Air the storm pushes out leaves through the sides, and air flows in to
replace it; the wind normal to a side, the temperature and the fog have zero gradient across
it, and the total inflow and outflow are kept in balance, since the ground and the lid are
solid. The pressure is solved with no flow through the sides' faces (a cosine transform, done
with one real 2D FFT of the same size). So an updraft draws air in at low levels and
lets it out aloft, as in an open atmosphere, instead of the box filling with sinking air, and
a vortex that drifts out of the box simply leaves. The last grid column and row hold the
boundary values, so the domain is one grid cell smaller than `L` in each direction. Open sides
take about 1.3-1.4x the run time of wrap-around sides (300 x 300 x 100: 86 s instead of 63 s
for 12 minutes on an RTX 5060 Ti).

`sides = 'wrap'` gives the earlier behavior: periodic sides, where what leaves one side comes
back in the other, with an edge zone (`edge`, a fraction of the domain width, 0.1 by default)
where the storm's disturbance is removed before it can wrap around. The ground is solid
(free-slip, no-slip, or with surface drag) and the top is a lid.

## Inflow turbulence

With open sides, the air flowing in is a copy of the air at the edge, so it comes in smooth,
and the starting noise (`pert`) is carried out within a few minutes. `turb_amp` keeps the
inflow turbulent (the cell perturbation method of Munoz-Esparza et al.): the temperature is
pushed by random amounts, up to +-`turb_amp` over each `turb_time`, in blocks of
`turb_block` grid cells (8, as tall as wide) in a strip 3 blocks wide along each side, up to
half the domain depth. Air crossing the strip picks up the temperature differences and turns
them into eddies on its way in. Only the temperature is pushed, so no extra wind has to be
cleaned up by the pressure solve, and blocks of 8 cells are large enough that the
numerical diffusion doesn't remove them at once. A good size is about U^2 / 200 K for an
inflow of U m/s (0.5 K for 10 m/s, 2 K for 20 m/s); `turb_time` is about the time the inflow
takes to cross one block (20 s by default). Use it with `sgs = 'smag'`. The random values come
from the `seed`, the block and the time, so a run repeats exactly and a continued run (restart)
matches one that ran straight through. With wrap-around sides the strip starts where the edge
zone ends. `turb_amp = 0` (the default) turns it off.

With `preset = 'tornado'`, `sgs = 'smag'` and `turb_amp = 1`, the vertical wind 100 m up near
the sides varies by about 1.2 m/s after 10 minutes (0.08 m/s without), and still by 0.65 m/s
just inside the strip (0.13 m/s without), where the air carries the eddies on toward the vortex.

## Vertical grid

The levels are thin at the ground and get thicker with height, like CM1's stretched grid,
so the funnel and the surface winds get fine levels without spending them aloft. `dz_bot`
is the lowest level's thickness; the levels grow evenly to the top, where they are at most
twice the even spacing `H / nz`, so the top doesn't get blocky. `dz_bot = 0` (default)
picks 0.4 x `H / nz` (12.5 m for the default 64 levels over 2 km; the top level is then
50 m). `dz_bot = H / nz` gives even levels. The run summary shows the spacing at the
ground and at the top.

## Surface drag

With `bbc = 'semi'` (default) the ground drag follows the log law: `z0` is the ground's
roughness length (0.03 m, short grass, by default), and the drag coefficient comes from it
and the height of the lowest level, so it stays right when you change the grid. Forest
floor counts as rougher ground (and still has the canopy drag on top), broken trees in
between. `z0 = 0` uses the fixed coefficient `cd` instead.

## Shear line

A forced updraft only spins up a vortex if there is spin around for it to gather and stretch.
`fcor` gives it a little everywhere. A shear line gives it a strip of strong spin instead, the
way landspouts and other non-supercell tornadoes form along wind-shift lines: with
`shear_dv = 10`, the background wind blows 5 m/s from the north west of the line through the
middle of the domain and 5 m/s from the south east of it. Positive values spin cyclonically
(counterclockwise), negative ones anticyclonically. `shear_width` is how wide the change is
(0.3 km), and `shear_depth` how deep the line reaches before fading out (1 km; 0 = the whole
depth). With wrap-around sides, the wind turns back across the sides, inside the edge zone.

With `preset = 'tornado'`, `fcor = 0` and `shear_dv = 10`, the updraft alone makes no vortex
(1.2 m/s at the ground), but with the line it spins up to about 20 m/s in 15 minutes. A
background x-wind (`usfc`, `utop`) carries the line across the domain; `follow_domain = 'on'`
keeps it near the middle.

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
- `..._timeseries.csv`: max wind, max vorticity, min pressure, etc. over time, and the vortex center (`center_x_km`, `center_y_km`: the strongest compact vortex near the ground, followed from row to row).
- `..._namelist.input`: the exact settings, to run it again with `VL.exe --namelist`.
- `..._restart_<m>m<ss>s.vlr`: restart files, to continue the run (see above).
- The time series also counts the trees knocked down and the debris in the air.
- `vortexlab_<preset>_<date>.mp4`, `..._vort.mp4`, `..._sfcvort.mp4`, `..._sfcwind.mp4`, `..._swath.mp4`, `..._damage.mp4`: movies
  rendered as the run goes (see below).

### Movies

With `movie = 'on'` (the default), VL.exe takes a movie frame every `movie_frq` seconds of the
run (default 2 s) and saves high-quality `.mp4` files that play 60 frames per second, so a
20-minute run gives 10-second movies. `movies` picks which ones (default: `all`):

| `movies` | File | What it shows |
|---|---|---|
| `fog` | `.mp4` | The ground fog in 3D |
| `vort` | `_vort.mp4` | Vertical vorticity in 3D: red cyclonic, blue anticyclonic |
| `sfcvort` | `_sfcvort.mp4` | Surface vorticity painted on the ground in 3D, the vortex above it in white |
| `sfcwind` | `_sfcwind.mp4` | Surface wind speed on the ground in 3D, the vortex above it |
| `swath` | `_swath.mp4` | The max wind swath on the ground in 3D (the whole track with `follow_domain`), the vortex above it |
| `damage` | `_damage.mp4` | Up close, no fog: the trees, the damage path and flying debris; the camera follows the vortex (a faint white column), found again at every frame: the strongest compact vortex near the ground, and the same one from frame to frame. Needs `trees = 'yes'` |

The movies are 1920x1080 on the GPU and 640x360 on the CPU build, all in the same 3D view
(the damage movie from closer). The fog movie shows the grass, the trees and the debris too.
"Surface" is the lowest model level. Winds use the storm-scale wind color table of the
Idealized viewer (0-100 kt). `movie_zeta` sets the vorticity that gets the full red or blue
(default 1 /s); the 3D views show vorticity above 15% of it. With `follow_domain` on, the swath
is kept over the ground, so it shows the whole track behind the storm.

The movies need [ffmpeg](https://ffmpeg.org/download.html): on the PATH, or `ffmpeg.exe` next
to `VL.exe`. Without ffmpeg the run still works and just skips them. From the menu, VL.exe asks
after the run whether to keep the videos.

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
solve in z on the stretched levels. `nx` and `ny` can be any size; sizes made of small factors (2, 3, 5, 7, such as
96, 120 or 160) run fastest. A steady buoyancy forcing drives the
updraft and background rotation `fcor` sets the swirl. It runs in single precision like CM1.

Source files:

- `src/vl.cu`: program, menu, output
- `src/model.h`: the model
- `src/params.h`: settings, presets, namelist reading and writing
- `src/ncwriter.h`: NetCDF writer
- `src/fft.h`: FFTs (cuFFT on the GPU, built-in on the CPU)
- `src/backend.h`: runs the same code on the GPU with CUDA or on the CPU with OpenMP
