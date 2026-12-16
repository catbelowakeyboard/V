// ============================================================================
// Model settings: one table drives the interactive menu, the namelist file
// reader/writer and the NetCDF global attributes.
// ============================================================================
#pragma once
#include <cstdarg>
#include <string>
#include <vector>
#include <map>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cctype>
#include <cstdlib>

struct Params {
  std::string preset = "tornado";
  // grid & domain
  double nx = 128, ny = 128, nz = 64, L = 3, H = 2, dz_bot = 0, timax = 20;
  // numerics
  double adv = 0, cfl = 0.8, dtmax = 3, kdiff6 = 0.04;
  // turbulence & surface
  double sgs = 0, kconst = 10, cs = 0.18, pr = 1, bbc = 2, cd = 0.01, z0 = 0.03;
  // environment
  double fcor = 0.006, n2 = 0, usfc = 0, utop = 0, follow_domain = 0, irdamp = 0, zd = 1.6, rdalpha = 0.003;
  double shear_dv = 0, shear_width = 0.3, shear_depth = 1;   // horizontal shear line
  // updraft forcing
  double forcing = 1, fB = 0.5, frad = 0.4, fzc = 1.2, fdep = 1.6;
  // initial vortex
  double vtype = 0, vmax = 40, rmax = 0.3;
  // warm bubble & noise
  double bub_dt = 0, bub_rh = 1, bub_rv = 1, bub_zc = 1, pert = 0.3, seed = 1;
  // inflow turbulence
  double turb_amp = 0, turb_block = 8, turb_time = 20;
  // ground fog
  double sides = 0, edge = 0.1;
  double fog_mode = 1, fog_patches = 8, fog_patch_size = 0.2, fog_patch_life = 180;
  double fog_depth = 0.03, fog_time = 60, fog_top = 1.2;
  // terrain (surface: the master switch for all of it, see withSurface())
  double surface = 1, ground = 0, trees = 1, tree_layout = 0, tree_cover = 0.5, tree_patch_size = 0.4, tree_height = 18;
  double damage_delay = 60, tree_break = 20, tree_gusts = 1, tree_drag = 0.04, tree_debris = 8;
  double city = 0, town_spacing = 2.5, city_break = 22, city_debris = 12, power_flashes = 0;
  // output
  double tapfrq = 30, rstfrq = 0, movie = 1, movie_frq = 2, movie_zeta = 1;
  std::string movies = "all";   // which movies to make (movieList(); "all" = every one)
  std::string output_vars = "fog zvort winterp wspd";   // "all" writes every field (more than twice the size)
};

enum PType { P_REAL, P_INT, P_CHOICE };
typedef double Params::*PPtr;
struct ParamDef {
  const char* key; const char* group; const char* label; const char* cm1; const char* unit;
  PType type; PPtr ptr; double lo, hi;
  std::vector<std::pair<std::string, std::string>> opts;   // P_CHOICE: (namelist value, description)
};

inline const std::vector<ParamDef>& paramDefs() {
  static const std::vector<ParamDef> d = {
    { "nx", "Grid & domain", "Grid points in x", "nx", "", P_INT, &Params::nx, 8, 2048, {} },
    { "ny", "Grid & domain", "Grid points in y", "ny", "", P_INT, &Params::ny, 8, 2048, {} },
    { "nz", "Grid & domain", "Grid points in height", "nz", "", P_INT, &Params::nz, 4, 1024, {} },
    { "L", "Grid & domain", "Domain width in x (dy = dx, so y width = L*ny/nx)", "nx*dx", "km", P_REAL, &Params::L, 0.1, 500, {} },
    { "sides", "Grid & domain", "Sides of the domain: open (flow leaves and enters freely) or wrap (what leaves one side comes back in the other)", "", "", P_CHOICE, &Params::sides, 0, 1,
      { { "open", "Open: outflow leaves, inflow comes in" }, { "wrap", "Wrap around (periodic)" } } },
    { "edge", "Grid & domain", "Wrap sides only: width of the edge zone where the storm's flow fades out before it wraps around (fraction of domain width; 0 = none)", "", "", P_REAL, &Params::edge, 0, 0.45, {} },
    { "H", "Grid & domain", "Domain depth", "nz*dz", "km", P_REAL, &Params::H, 0.1, 50, {} },
    { "dz_bot", "Grid & domain", "Lowest level thickness; levels grow to the top (0 = auto: 0.4 x H/nz; H/nz = even)", "str_bot", "m", P_REAL, &Params::dz_bot, 0, 10000, {} },
    { "timax", "Grid & domain", "Run length", "timax", "min", P_REAL, &Params::timax, 0.01, 100000, {} },

    { "adv", "Numerics", "Advection scheme", "hadvordrs/vadvordrs", "", P_CHOICE, &Params::adv, 0, 3,
      { { "5", "5th-order upwind (CM1 default)" }, { "3", "3rd-order upwind" }, { "2", "2nd-order centered" }, { "1", "1st-order upwind" } } },
    { "cfl", "Numerics", "Target CFL number (adaptive time step)", "adapt_dt/cflmax", "", P_REAL, &Params::cfl, 0.05, 1.5, {} },
    { "dtmax", "Numerics", "Max time step", "dtl", "s", P_REAL, &Params::dtmax, 0.001, 100, {} },
    { "kdiff6", "Numerics", "6th-order numerical diffusion (nondimensional)", "kdiff6", "", P_REAL, &Params::kdiff6, 0, 0.24, {} },

    { "sgs", "Turbulence & surface", "Subgrid turbulence", "sgsmodel", "", P_CHOICE, &Params::sgs, 0, 1,
      { { "const", "Constant eddy viscosity" }, { "smag", "Smagorinsky" } } },
    { "kconst", "Turbulence & surface", "Eddy viscosity K (background for Smagorinsky)", "kdiff2/l_h", "m2/s", P_REAL, &Params::kconst, 0, 2000, {} },
    { "cs", "Turbulence & surface", "Smagorinsky constant", "c_s", "", P_REAL, &Params::cs, 0.01, 1, {} },
    { "pr", "Turbulence & surface", "Turbulent Prandtl number", "Pr", "", P_REAL, &Params::pr, 0.1, 10, {} },
    { "bbc", "Turbulence & surface", "Lower boundary", "bbc", "", P_CHOICE, &Params::bbc, 0, 2,
      { { "free", "Free-slip (CM1 bbc=1)" }, { "noslip", "No-slip (CM1 bbc=2)" }, { "semi", "Semi-slip with surface drag (CM1 bbc=3)" } } },
    { "z0", "Turbulence & surface", "Ground roughness length for the surface drag (semi-slip; log law). 0 = use cd", "z0", "m", P_REAL, &Params::z0, 0, 5, {} },
    { "cd", "Turbulence & surface", "Surface drag coefficient when z0 = 0 (semi-slip)", "cnstcd", "", P_REAL, &Params::cd, 0, 0.5, {} },

    { "fcor", "Environment", "Background rotation f = 2*Omega", "fcor", "1/s", P_REAL, &Params::fcor, 0, 1, {} },
    { "n2", "Environment", "Static stability N^2", "isnd", "1/s2", P_REAL, &Params::n2, 0, 0.01, {} },
    { "usfc", "Environment", "Background x-wind at the ground", "iwnd", "m/s", P_REAL, &Params::usfc, -100, 100, {} },
    { "utop", "Environment", "Background x-wind at the top", "iwnd", "m/s", P_REAL, &Params::utop, -100, 100, {} },
    { "follow_domain", "Environment", "Domain follows the storm: the grid moves with the mean background wind", "imove", "", P_CHOICE, &Params::follow_domain, 0, 1,
      { { "off", "Off: the domain stays put" }, { "on", "On: the domain moves at (usfc + utop) / 2 in x, so a vortex carried by the wind stays in view" } } },
    { "shear_dv", "Environment", "Shear line: north-south line through the middle where the y-wind changes by this much (west of it -dv/2, east +dv/2; > 0 spins cyclonic, 0 = off)", "", "m/s", P_REAL, &Params::shear_dv, -100, 100, {} },
    { "shear_width", "Environment", "Shear line width (the wind change is spread over about this)", "", "km", P_REAL, &Params::shear_width, 0.01, 100, {} },
    { "shear_depth", "Environment", "Shear line depth (fades out above; 0 = the whole depth)", "", "km", P_REAL, &Params::shear_depth, 0, 50, {} },
    { "irdamp", "Environment", "Rayleigh damping layer", "irdamp", "", P_CHOICE, &Params::irdamp, 0, 1,
      { { "off", "Off (irdamp=0)" }, { "on", "On (irdamp=1)" } } },
    { "zd", "Environment", "Damping starts at height", "zd", "km", P_REAL, &Params::zd, 0, 50, {} },
    { "rdalpha", "Environment", "Damping rate", "rdalpha", "1/s", P_REAL, &Params::rdalpha, 0, 1, {} },

    { "forcing", "Updraft forcing (Fiedler-type)", "Steady buoyancy forcing", "", "", P_CHOICE, &Params::forcing, 0, 1,
      { { "off", "Off" }, { "on", "On" } } },
    { "fB", "Updraft forcing (Fiedler-type)", "Peak buoyancy", "", "m/s2", P_REAL, &Params::fB, 0, 10, {} },
    { "frad", "Updraft forcing (Fiedler-type)", "Forcing radius", "", "km", P_REAL, &Params::frad, 0.001, 100, {} },
    { "fzc", "Updraft forcing (Fiedler-type)", "Height of the forcing's middle (it spans fzc - fdep/2 to fzc + fdep/2)", "", "km", P_REAL, &Params::fzc, 0, 50, {} },
    { "fdep", "Updraft forcing (Fiedler-type)", "How deep the forcing is (bottom to top)", "", "km", P_REAL, &Params::fdep, 0.001, 50, {} },

    { "vtype", "Initial vortex", "Vortex profile", "iinit", "", P_CHOICE, &Params::vtype, 0, 2,
      { { "none", "None" }, { "rankine", "Rankine" }, { "lamb", "Lamb-Oseen" } } },
    { "vmax", "Initial vortex", "Max tangential wind", "", "m/s", P_REAL, &Params::vmax, 0, 300, {} },
    { "rmax", "Initial vortex", "Radius of max wind", "", "km", P_REAL, &Params::rmax, 0.001, 100, {} },

    { "bub_dt", "Warm bubble & noise", "Bubble potential temperature excess (0 = off)", "init3d", "K", P_REAL, &Params::bub_dt, 0, 50, {} },
    { "bub_rh", "Warm bubble & noise", "Bubble horizontal radius", "bhrad", "km", P_REAL, &Params::bub_rh, 0.001, 100, {} },
    { "bub_rv", "Warm bubble & noise", "Bubble vertical radius", "bvrad", "km", P_REAL, &Params::bub_rv, 0.001, 50, {} },
    { "bub_zc", "Warm bubble & noise", "Bubble center height", "zc", "km", P_REAL, &Params::bub_zc, 0, 50, {} },
    { "pert", "Warm bubble & noise", "Random theta noise (breaks symmetry)", "irandp/ptpert", "K", P_REAL, &Params::pert, 0, 10, {} },
    { "seed", "Warm bubble & noise", "Random seed", "", "", P_INT, &Params::seed, 1, 1e9, {} },

    { "turb_amp", "Inflow turbulence", "Random theta pushes in blocks along the sides, renewed every turb_time, so the air flowing in turns turbulent (0 = off; about 0.5 K for 10 m/s inflow, 2 K for 20 m/s; works best with sgs = 'smag')", "", "K", P_REAL, &Params::turb_amp, 0, 10, {} },
    { "turb_block", "Inflow turbulence", "Block size in grid cells (as tall as wide); the strip along each side is 3 blocks wide and reaches half the domain depth", "", "", P_INT, &Params::turb_block, 2, 64, {} },
    { "turb_time", "Inflow turbulence", "New random values this often: about the time the inflow takes to cross one block", "", "s", P_REAL, &Params::turb_time, 1, 100000, {} },

    { "fog_mode", "Ground fog", "Fog on the ground", "", "", P_CHOICE, &Params::fog_mode, 0, 1,
      { { "layer", "Constant layer everywhere" }, { "patches", "Random patches that appear, drift and fade" } } },
    { "fog_patches", "Ground fog", "Number of fog patches at a time (patches mode)", "", "", P_INT, &Params::fog_patches, 1, 200, {} },
    { "fog_patch_size", "Ground fog", "Typical patch radius (patches mode)", "", "km", P_REAL, &Params::fog_patch_size, 0.01, 50, {} },
    { "fog_patch_life", "Ground fog", "Typical patch lifetime; unfed fog also burns off on this time scale (patches mode)", "", "s", P_REAL, &Params::fog_patch_life, 5, 100000, {} },
    { "fog_depth", "Ground fog", "Depth of the fog (at least the lowest grid level)", "", "km", P_REAL, &Params::fog_depth, 0.001, 5, {} },
    { "fog_time", "Ground fog", "Time for the fog to build up where it forms (smaller = thicker)", "", "s", P_REAL, &Params::fog_time, 1, 100000, {} },
    { "fog_top", "Ground fog", "Lifted fog evaporates above this height (0 = never)", "", "km", P_REAL, &Params::fog_top, 0, 50, {} },

    { "surface", "Terrain", "All the terrain at once: off leaves out the trees and towns (and their damage, debris, dust and power lines) but keeps their settings for when it is on again", "", "", P_CHOICE, &Params::surface, 0, 1,
      { { "off", "No trees or towns, whatever the settings below say" }, { "on", "Trees and towns as the settings below say" } } },
    { "ground", "Terrain", "Ground surface in the fog movie", "", "", P_CHOICE, &Params::ground, 0, 2,
      { { "grass", "Countryside under a stormy sky: farm fields, roads, rivers and ponds" }, { "grid", "Dark ground with a 250 m grid" },
        { "plain", "Plain grass under a stormy sky" } } },
    { "trees", "Terrain", "Trees: slow the wind near the ground, break in strong wind (debris, damage path)", "", "", P_CHOICE, &Params::trees, 0, 1,
      { { "no", "No trees" }, { "yes", "Trees" } } },
    { "tree_layout", "Terrain", "Where the trees are", "", "", P_CHOICE, &Params::tree_layout, 0, 1,
      { { "patches", "Forest patches with open fields between them" }, { "everywhere", "One forest over the whole ground" } } },
    { "tree_cover", "Terrain", "Fraction of the ground covered by forest (patches)", "", "", P_REAL, &Params::tree_cover, 0.02, 1, {} },
    { "tree_patch_size", "Terrain", "Typical size of a forest patch (patches)", "", "km", P_REAL, &Params::tree_patch_size, 0.05, 50, {} },
    { "tree_height", "Terrain", "Typical tree height", "", "m", P_REAL, &Params::tree_height, 3, 60, {} },
    { "damage_delay", "Terrain", "No damage (trees, buildings, power poles) for this long after the start, while the vortex settles (0 = from the start)", "", "s", P_REAL, &Params::damage_delay, 0, 1e7, {} },
    { "tree_break", "Terrain", "Wind at the tree top that breaks a typical tree (each tree +-25%)", "", "m/s", P_REAL, &Params::tree_break, 1, 200, {} },
    { "tree_gusts", "Terrain", "Trees also break on random gusts (up to ~1.8 x the wind), not only on the steady wind", "", "", P_CHOICE, &Params::tree_gusts, 0, 1,
      { { "off", "Steady wind only" }, { "on", "Gusts" } } },
    { "tree_drag", "Terrain", "Canopy drag on the wind, Cd x leaf area density (0 = none)", "", "1/m", P_REAL, &Params::tree_drag, 0, 1, {} },
    { "tree_debris", "Terrain", "Debris pieces thrown up by each broken tree (0 = none)", "", "", P_INT, &Params::tree_debris, 0, 200, {} },
    { "city", "Terrain", "Towns: houses and buildings that slow the wind, lose their roofs or get destroyed (debris)", "", "", P_CHOICE, &Params::city, 0, 1,
      { { "no", "No towns" }, { "yes", "Towns of all kinds, from hamlets to small cities" } } },
    { "town_spacing", "Terrain", "Typical distance between towns", "", "km", P_REAL, &Params::town_spacing, 0.8, 50, {} },
    { "city_break", "Terrain", "Wind at the roof that tears the roof off a typical house (destroyed at 1.7 x; bigger buildings are stronger)", "", "m/s", P_REAL, &Params::city_break, 1, 300, {} },
    { "city_debris", "Terrain", "Debris pieces from each destroyed building (a torn-off roof throws a third)", "", "", P_INT, &Params::city_debris, 0, 400, {} },
    { "power_flashes", "Terrain", "Power flashes in the fog and damage movies: blue-green arcs light up the storm where power lines are hit", "", "", P_CHOICE, &Params::power_flashes, 0, 1,
      { { "no", "No flashes" }, { "yes", "Flashes where poles lean or fall and where town buildings are hit" } } },

    { "tapfrq", "Output", "Output interval (saved 3D frames)", "tapfrq", "s", P_REAL, &Params::tapfrq, 0.001, 1e7, {} },
    { "rstfrq", "Output", "Restart file interval (0 = only at the end of the run)", "rstfrq", "s", P_REAL, &Params::rstfrq, 0, 1e7, {} },
    { "movie", "Output", "Make .mp4 movies as the run goes (needs ffmpeg); which ones: movies", "", "", P_CHOICE, &Params::movie, 0, 1,
      { { "off", "Off" }, { "on", "On" } } },
    { "movie_frq", "Output", "Movie frame interval (the movies play 60 frames per second)", "", "s", P_REAL, &Params::movie_frq, 0.01, 1e7, {} },
    { "movie_zeta", "Output", "Vorticity movies: full red / blue at this vorticity", "", "1/s", P_REAL, &Params::movie_zeta, 0.001, 100, {} },
  };
  return d;
}
// The settings a run uses: surface = 'off' leaves out the trees and towns. Only the run sees this copy;
// the settings themselves (menu, namelist, restart file) keep trees and city as they are.
inline Params withSurface(Params p) { if (p.surface < 0.5) { p.trees = 0; p.city = 0; } return p; }
inline const ParamDef* findParam(const std::string& key) {
  for (auto& p : paramDefs()) { std::string a = p.key, b = key; std::transform(a.begin(), a.end(), a.begin(), ::tolower); std::transform(b.begin(), b.end(), b.begin(), ::tolower); std::replace(b.begin(), b.end(), '-', '_'); if (a == b) return &p; }
  return nullptr;
}

// ------------------------------------------------------------------ presets ----
struct PresetInfo { const char* key; const char* label; };
inline const std::vector<PresetInfo>& presetList() {
  static const std::vector<PresetInfo> v = {
    { "tornado", "Tornado-like vortex (forced updraft, low swirl)" },
    { "multivortex", "Multiple-vortex breakdown (high swirl, fine grid)" },
    { "translate", "Translating vortex in a background wind" },
    { "spindown", "Vortex spin-down over the ground" },
    { "thermal", "Rotating warm bubble (dry thermal)" },
  };
  return v;
}
inline bool applyPreset(Params& p, const std::string& name) {
  Params b;   // defaults = tornado
  b.preset = name;
  if (name == "tornado") {
  } else if (name == "multivortex") {
    b.fcor = 0.03; b.fB = 0.8; b.frad = 0.7; b.kconst = 4; b.pert = 1; b.timax = 15; b.tapfrq = 20;
  } else if (name == "translate") {
    b.forcing = 0; b.fcor = 0; b.vtype = 2; b.vmax = 40; b.rmax = 0.3; b.L = 4; b.usfc = 8; b.utop = 8; b.follow_domain = 1; b.cd = 0.02; b.z0 = 0.1; b.timax = 10; b.tapfrq = 15; b.tree_break = 38; b.city_break = 40;
  } else if (name == "spindown") {
    b.forcing = 0; b.fcor = 0; b.vtype = 2; b.vmax = 40; b.rmax = 0.3; b.L = 4; b.cd = 0.02; b.z0 = 0.1; b.timax = 10; b.tapfrq = 15; b.tree_break = 38; b.city_break = 40;
  } else if (name == "thermal") {
    b.forcing = 0; b.fcor = 0.005; b.L = 8; b.H = 8; b.fog_top = 6; b.bub_dt = 4; b.bub_rh = 2; b.bub_rv = 1; b.bub_zc = 1.2; b.bbc = 0; b.sgs = 1;
    b.kconst = 5; b.irdamp = 1; b.zd = 6.5; b.dtmax = 5; b.timax = 20;
  } else return false;
  p = b; return true;
}

// ------------------------------------------------------------ formatting ----
inline std::string fmtVal(const ParamDef& d, const Params& p) {
  const double v = p.*(d.ptr);
  char buf[64];
  if (d.type == P_CHOICE) { int i = (int)v; return (i >= 0 && i < (int)d.opts.size()) ? d.opts[i].first : "?"; }
  if (d.type == P_INT) { snprintf(buf, sizeof buf, "%.0f", v); return buf; }
  snprintf(buf, sizeof buf, "%g", v); return buf;
}

// Set a value from text. Returns an error message, or "" on success.
inline std::string setParam(Params& p, const ParamDef& d, std::string val) {
  while (!val.empty() && (val.back() == ' ' || val.back() == '\'' || val.back() == '"')) val.pop_back();
  while (!val.empty() && (val[0] == ' ' || val[0] == '\'' || val[0] == '"')) val.erase(0, 1);
  if (d.type == P_CHOICE) {
    std::string v = val; std::transform(v.begin(), v.end(), v.begin(), ::tolower);
    for (size_t i = 0; i < d.opts.size(); i++) if (v == d.opts[i].first) { p.*(d.ptr) = (double)i; return ""; }
    std::string e = std::string(d.key) + " must be one of:"; for (auto& o : d.opts) e += " '" + o.first + "'"; return e;
  }
  char* end = nullptr; std::string v = val;
  for (auto& c : v) if (c == 'd' || c == 'D') c = 'e';   // Fortran-style 1.0d-3
  const double x = strtod(v.c_str(), &end);
  if (v.empty() || (end && *end && *end != ' ')) return std::string(d.key) + ": '" + val + "' is not a number";
  if ((d.type == P_INT) && x != std::floor(x)) return std::string(d.key) + " must be a whole number";
  if (x < d.lo || x > d.hi) { char b[160]; snprintf(b, sizeof b, "%s must be between %g and %g", d.key, d.lo, d.hi); return b; }
  p.*(d.ptr) = x; return "";
}

// ------------------------------------------------------------ grid info ----
struct GridInfo { long cells; double dx, dz, ly, gpuMB; };
inline GridInfo gridInfo(const Params& p) {
  GridInfo g; g.cells = (long)p.nx * (long)p.ny * (long)p.nz;
  g.dx = p.L * 1000 / p.nx; g.dz = p.dz_bot > 0 ? p.dz_bot : 0.4 * p.H * 1000 / p.nz; g.ly = p.L * p.ny / p.nx;   // dz: the lowest level
  g.gpuMB = g.cells * 160.0 / 1e6;   // ~40 single-precision 3D arrays incl. one output buffer
  return g;
}

// ------------------------------------------------------- output variables ----
struct OutVar { const char* key; const char* nc; const char* longname; const char* units; };
inline const std::vector<OutVar>& outVars() {
  static const std::vector<OutVar> v = {
    { "zeta", "zvort", "vertical vorticity", "s-1" },
    { "w", "winterp", "vertical velocity (cell center)", "m s-1" },
    { "spd", "wspd", "horizontal wind speed", "m s-1" },
    { "u", "uinterp", "x-component of velocity (cell center)", "m s-1" },
    { "v", "vinterp", "y-component of velocity (cell center)", "m s-1" },
    { "p", "prspert", "pressure perturbation from the horizontal mean", "hPa" },
    { "th", "thpert", "potential temperature perturbation (incl. forcing)", "K" },
    { "fog", "fog", "ground fog density (0 = clear, 1 = thick)", "1" },
    { "K", "kmh", "eddy viscosity", "m2 s-1" },
  };
  return v;
}
// Which variables to write, from a list like "zvort, winterp" or "all". Returns indices or an error.
inline std::vector<int> parseOutVars(const std::string& s, std::string& err) {
  std::vector<int> r; err.clear();
  std::string t = s; for (auto& c : t) if (c == ',' || c == ';') c = ' ';
  std::istringstream is(t); std::string w;
  while (is >> w) {
    std::string lw = w; std::transform(lw.begin(), lw.end(), lw.begin(), ::tolower);
    if (lw == "all") { r.clear(); for (int i = 0; i < (int)outVars().size(); i++) r.push_back(i); return r; }
    int f = -1; for (int i = 0; i < (int)outVars().size(); i++) if (lw == outVars()[i].nc) f = i;
    if (f < 0) { err = "unknown output variable '" + w + "' (choose from: all"; for (auto& o : outVars()) err += std::string(", ") + o.nc; err += ")"; return r; }
    if (std::find(r.begin(), r.end(), f) == r.end()) r.push_back(f);
  }
  if (r.empty()) err = "output_vars lists no variables";
  return r;
}

// The movies: name, file suffix, what it shows
struct MovieInfo { const char* key; const char* suffix; const char* label; };
inline const std::vector<MovieInfo>& movieList() {
  static const std::vector<MovieInfo> v = {
    { "fog", "", "the ground fog in 3D" },
    { "vort", "_vort", "vertical vorticity in 3D (red cyclonic, blue anticyclonic)" },
    { "sfcvort", "_sfcvort", "surface vorticity on the ground in 3D, the vortex above it" },
    { "sfcwind", "_sfcwind", "surface wind speed on the ground in 3D, the vortex above it" },
    { "swath", "_swath", "the max wind swath on the ground in 3D, the vortex above it" },
    { "damage", "_damage", "trees, the damage path and flying debris up close (no fog), the vortex as a faint column" },
  };
  return v;
}
// Which movies to make, from a list like "fog sfcwind" or "all". Returns indices into movieList() or an error.
inline std::vector<int> parseMovies(const std::string& s, std::string& err) {
  std::vector<int> r; err.clear();
  std::string t = s; for (auto& c : t) if (c == ',' || c == ';') c = ' ';
  std::istringstream is(t); std::string w;
  while (is >> w) {
    std::string lw = w; std::transform(lw.begin(), lw.end(), lw.begin(), ::tolower);
    if (lw == "all") { r.clear(); for (int i = 0; i < (int)movieList().size(); i++) r.push_back(i); return r; }
    int f = -1; for (int i = 0; i < (int)movieList().size(); i++) if (lw == movieList()[i].key) f = i;
    if (f < 0) { err = "unknown movie '" + w + "' (choose from: all"; for (auto& m : movieList()) err += std::string(", ") + m.key; err += ")"; return r; }
    if (std::find(r.begin(), r.end(), f) == r.end()) r.push_back(f);
  }
  if (r.empty()) err = "movies lists no movies (use movie = 'off' for none)";
  return r;
}

// --------------------------------------------------------------- namelist ----
// Fortran-style:   &vortexlab  key = value,  ...  /     ('!' starts a comment)
inline bool parseNamelist(const std::string& txt, Params& p, std::string& err, std::vector<std::string>& warnings);
inline bool readNamelist(const std::string& file, Params& p, std::string& err, std::vector<std::string>& warnings) {
  std::ifstream f(file); if (!f) { err = "cannot open " + file; return false; }
  std::stringstream ss; ss << f.rdbuf(); return parseNamelist(ss.str(), p, err, warnings);
}
inline bool parseNamelist(const std::string& txt, Params& p, std::string& err, std::vector<std::string>& warnings) {
  // split into key = value items on commas / newlines outside quotes, dropping comments
  std::vector<std::pair<std::string, std::string>> items; std::vector<int> lines;
  std::string cur; bool inq = false; char q = 0; int line = 1, itemLine = 1;
  auto flush = [&]() {
    std::string s = cur; cur.clear();
    size_t a = s.find_first_not_of(" \t\r"); if (a == std::string::npos) return; s = s.substr(a);
    while (!s.empty() && (s.back() == ' ' || s.back() == '\t' || s.back() == '\r')) s.pop_back();
    if (s[0] == '&' || s == "/") return;
    if (s[0] == '&') return;
    const size_t eq = s.find('=');
    if (eq == std::string::npos) { warnings.push_back("line " + std::to_string(itemLine) + ": ignored '" + s + "'"); return; }
    std::string k = s.substr(0, eq), v = s.substr(eq + 1);
    while (!k.empty() && (k.back() == ' ' || k.back() == '\t')) k.pop_back();
    items.push_back({ k, v }); lines.push_back(itemLine);
  };
  for (size_t i = 0; i < txt.size(); i++) {
    const char c = txt[i];
    if (inq) { cur += c; if (c == q) inq = false; if (c == '\n') line++; continue; }
    if (c == '\'' || c == '"') { inq = true; q = c; cur += c; continue; }
    if (c == '!') { while (i < txt.size() && txt[i] != '\n') i++; flush(); line++; itemLine = line; continue; }
    if (c == '\n') { flush(); line++; itemLine = line; continue; }
    if (c == ',') { flush(); itemLine = line; continue; }
    if (c == '&') { // group name: skip the word
      flush(); while (i + 1 < txt.size() && !isspace((unsigned char)txt[i + 1])) i++; continue; }
    if (c == '/' && cur.find_first_not_of(" \t") == std::string::npos) { flush(); continue; }
    cur += c;
  }
  flush();
  // preset first, then everything else overrides it
  for (size_t i = 0; i < items.size(); i++) {
    std::string k = items[i].first; std::transform(k.begin(), k.end(), k.begin(), ::tolower);
    if (k == "preset") {
      std::string v = items[i].second; v.erase(std::remove(v.begin(), v.end(), '\''), v.end()); v.erase(std::remove(v.begin(), v.end(), '"'), v.end());
      v.erase(std::remove(v.begin(), v.end(), ' '), v.end());
      if (v == "custom") { p.preset = "custom"; continue; }
      if (!applyPreset(p, v)) { err = "line " + std::to_string(lines[i]) + ": unknown preset '" + v + "' (tornado, multivortex, translate, spindown, thermal, custom)"; return false; }
    }
  }
  for (size_t i = 0; i < items.size(); i++) {
    std::string k = items[i].first; std::transform(k.begin(), k.end(), k.begin(), ::tolower);
    if (k == "preset") continue;
    if (k == "output_vars") {
      std::string v = items[i].second; v.erase(std::remove(v.begin(), v.end(), '\''), v.end()); v.erase(std::remove(v.begin(), v.end(), '"'), v.end());
      v.erase(0, v.find_first_not_of(" \t")); v.erase(v.find_last_not_of(" \t") + 1);
      std::string e; parseOutVars(v, e); if (!e.empty()) { err = "line " + std::to_string(lines[i]) + ": " + e; return false; }
      p.output_vars = v; continue;
    }
    if (k == "movies") {
      std::string v = items[i].second; v.erase(std::remove(v.begin(), v.end(), '\''), v.end()); v.erase(std::remove(v.begin(), v.end(), '"'), v.end());
      v.erase(0, v.find_first_not_of(" \t")); v.erase(v.find_last_not_of(" \t") + 1);
      std::string e; parseMovies(v, e); if (!e.empty()) { err = "line " + std::to_string(lines[i]) + ": " + e; return false; }
      p.movies = v; continue;
    }
    const ParamDef* d = findParam(k);
    if (!d) { warnings.push_back("line " + std::to_string(lines[i]) + ": unknown setting '" + items[i].first + "' ignored"); continue; }
    const std::string e = setParam(p, *d, items[i].second);
    if (!e.empty()) { err = "line " + std::to_string(lines[i]) + ": " + e; return false; }
  }
  return true;
}

// printf onto the end of a string
inline void appendf(std::string& s, const char* fmt, ...) {
  char b[2048]; va_list a; va_start(a, fmt); vsnprintf(b, sizeof b, fmt, a); va_end(a); s += b;
}
inline std::string namelistString(const Params& p) {
  std::string out;
  appendf(out, "! VortexLab 3D settings (Fortran namelist style, like CM1's namelist.input).\n");
  appendf(out, "! Run with:   VL.exe --namelist        (or --advanced)\n");
  appendf(out, "! '!' starts a comment. 'preset' is applied first; every value below overrides it.\n");
  appendf(out, "! Presets: tornado, multivortex, translate, spindown, thermal, custom\n\n");
  appendf(out, " &vortexlab\n");
  appendf(out, "  %-12s = '%s',\n", "preset", p.preset.c_str());
  const char* group = "";
  for (auto& d : paramDefs()) {
    if (strcmp(group, d.group) != 0) { group = d.group; appendf(out, "\n ! ---- %s ----\n", group); }
    std::string v = fmtVal(d, p); if (d.type == P_CHOICE) v = "'" + v + "'";
    std::string c = d.label; if (*d.unit) c += std::string(" [") + d.unit + "]";
    if (d.type == P_CHOICE) { c += ":"; for (auto& o : d.opts) c += " " + o.first; }
    if (*d.cm1) c += std::string("  (CM1: ") + d.cm1 + ")";
    appendf(out, "  %-12s = %-14s ! %s\n", d.key, (v + ",").c_str(), c.c_str());
  }
  appendf(out, "  %-12s = %-14s ! which 3D fields to write: all, or a list of fog zvort winterp wspd uinterp vinterp prspert thpert kmh\n",
          "output_vars", ("'" + p.output_vars + "',").c_str());
  appendf(out, "  %-12s = %-14s ! which movies to make: all, or a list of fog vort sfcvort sfcwind swath damage\n",
          "movies", ("'" + p.movies + "',").c_str());
  appendf(out, " /\n");
  return out;
}
inline bool writeNamelist(const std::string& file, const Params& p) {
  FILE* f = fopen(file.c_str(), "w"); if (!f) return false;
  const std::string s = namelistString(p); const bool ok = fwrite(s.data(), 1, s.size(), f) == s.size();
  return fclose(f) == 0 && ok;
}
