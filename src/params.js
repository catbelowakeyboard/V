// ============================================================================
// Parameter schemas (what shows up as sliders / dropdowns) and presets.
// `cm1` is the closest CM1 namelist / init3d name, shown as a hint.
// `reset: true` means changing it re-initializes the run.
// ============================================================================
// Text under the grid sliders: spacing, size and a warning for slow grids
function axiGridInfo(p) {
  const dr = p.R * 1000 / p.nr, dz = p.H * 1000 / p.nz, cells = p.nr * p.nz;
  return { text: `${p.nr} × ${p.nz} = ${cells.toLocaleString()} points · dr = ${dr.toFixed(1)} m · dz = ${dz.toFixed(1)} m` + (cells > 20000 ? ' · large grid: slow' : ''), warn: cells > 20000 };
}
function xyzGridInfo(p) {
  const dx = p.L * 1000 / p.nx, dz = p.H * 1000 / p.nz, cells = p.nx * p.ny * p.nz, mb = cells * 8 * 30 / 1e6;
  const ly = p.L * p.ny / p.nx;
  return { text: `${p.nx} × ${p.ny} × ${p.nz} = ${cells.toLocaleString()} cells · dx = dy = ${dx.toFixed(1)} m · dz = ${dz.toFixed(1)} m · domain ${p.L.toFixed(2)} × ${ly.toFixed(2)} km · ≈ ${mb.toFixed(0)} MB` +
    (cells > 150000 ? ' · large grid: expect a slow run' : ''), warn: cells > 150000 };
}

const SCHEMA = {
  axi: [
    { group: 'Setup', items: [
      { id: 'preset', label: 'Preset', type: 'select', reset: true, options: [
        ['tornado', 'Tornado-like vortex (forced updraft, low swirl)'],
        ['twocell', 'Two-celled vortex (forced updraft, high swirl)'],
        ['spindown', 'Vortex spin-down over the ground (corner flow)'],
        ['thermal', 'Rotating warm bubble (dry thermal)'],
        ['meso', 'Mesocyclone-scale (steady convective forcing)'],
        ['custom', 'Custom'],
      ] },
      { id: 'nr', label: 'Grid points in radius', cm1: 'nx', type: 'steps', values: [32, 64, 128, 256], reset: true },
      { id: 'nz', label: 'Grid points in height', cm1: 'nz', type: 'steps', values: [16, 32, 64, 128], reset: true, info: axiGridInfo },
      { id: 'R', label: 'Domain radius', cm1: 'nx·dx', type: 'log', min: 0.5, max: 50, unit: 'km', reset: true },
      { id: 'H', label: 'Domain depth', cm1: 'nz·dz', type: 'log', min: 0.5, max: 20, unit: 'km', reset: true },
      { id: 'timax', label: 'Run length', cm1: 'timax', type: 'log', min: 1, max: 240, unit: 'min' },
    ] },
    { group: 'Numerics', items: [
      { id: 'adv', label: 'Advection scheme', cm1: 'hadvordrs / vadvordrs', type: 'select',
        options: [['5', '5th-order upwind (CM1 default)'], ['3', '3rd-order upwind'], ['2', '2nd-order centered'], ['1', '1st-order upwind']] },
      { id: 'cfl', label: 'Target CFL number', cm1: 'adapt_dt / cflmax', type: 'range', min: 0.1, max: 1.2, step: 0.05 },
      { id: 'dtmax', label: 'Max time step', cm1: 'dtl', type: 'log', min: 0.05, max: 20, unit: 's' },
      { id: 'kdiff6', label: '6th-order numerical diffusion (nondimensional)', cm1: 'idiff=1, difforder=6, kdiff6', type: 'range', min: 0, max: 0.24, step: 0.005 },
    ] },
    { group: 'Turbulence & surface', items: [
      { id: 'sgs', label: 'Subgrid turbulence', cm1: 'sgsmodel', type: 'select',
        options: [['const', 'Constant eddy viscosity'], ['smag', 'Smagorinsky']] },
      { id: 'kconst', label: 'Eddy viscosity K (background for Smagorinsky)', cm1: 'kdiff2 / l_h', type: 'log', min: 0.5, max: 200, unit: 'm²/s' },
      { id: 'cs', label: 'Smagorinsky constant', cm1: 'c_s', type: 'range', min: 0.05, max: 0.35, step: 0.01, show: (p) => p.sgs === 'smag' },
      { id: 'pr', label: 'Turbulent Prandtl number', cm1: 'Pr', type: 'range', min: 0.3, max: 3, step: 0.05 },
      { id: 'bbc', label: 'Lower boundary', cm1: 'bbc', type: 'select',
        options: [['free', 'Free-slip (1)'], ['noslip', 'No-slip (2)'], ['semi', 'Semi-slip, surface drag (3)']] },
      { id: 'cd', label: 'Surface drag coefficient', cm1: 'cnstcd', type: 'log', min: 0.0005, max: 0.05, show: (p) => p.bbc === 'semi' },
    ] },
    { group: 'Environment', items: [
      { id: 'fcor', label: 'Background rotation f = 2Ω', cm1: 'fcor', type: 'range', min: 0, max: 0.03, step: 0.0005, unit: 's⁻¹' },
      { id: 'n2', label: 'Static stability N²', cm1: 'isnd (const N)', type: 'range', min: 0, max: 0.0004, step: 0.00001, unit: 's⁻²' },
      { id: 'irdamp', label: 'Rayleigh damping layer', cm1: 'irdamp', type: 'select', options: [['off', 'Off (0)'], ['on', 'On (1)']] },
      { id: 'zd', label: 'Damping starts at height', cm1: 'zd', type: 'range', min: 0.2, max: 20, step: 0.1, unit: 'km', show: (p) => p.irdamp === 'on' },
      { id: 'rdalpha', label: 'Damping rate', cm1: 'rdalpha', type: 'log', min: 0.0003, max: 0.03, unit: 's⁻¹', show: (p) => p.irdamp === 'on' },
    ] },
    { group: 'Updraft forcing (Fiedler-type)', items: [
      { id: 'forcing', label: 'Steady buoyancy forcing', type: 'select', options: [['off', 'Off'], ['on', 'On']] },
      { id: 'fB', label: 'Peak buoyancy', type: 'range', min: 0, max: 1, step: 0.01, unit: 'm/s²', show: (p) => p.forcing === 'on' },
      { id: 'frad', label: 'Forcing radius', type: 'log', min: 0.05, max: 20, unit: 'km', show: (p) => p.forcing === 'on' },
      { id: 'fzc', label: 'Forcing center height', type: 'range', min: 0.1, max: 15, step: 0.05, unit: 'km', show: (p) => p.forcing === 'on' },
      { id: 'fdep', label: 'Forcing depth', type: 'range', min: 0.1, max: 15, step: 0.05, unit: 'km', show: (p) => p.forcing === 'on' },
    ] },
    { group: 'Initial vortex', items: [
      { id: 'vtype', label: 'Vortex profile', cm1: 'iinit', type: 'select', reset: true,
        options: [['none', 'None'], ['rankine', 'Rankine'], ['lamb', 'Lamb–Oseen']] },
      { id: 'vmax', label: 'Max tangential wind', type: 'range', min: 0, max: 120, step: 1, unit: 'm/s', reset: true, show: (p) => p.vtype !== 'none' },
      { id: 'rmax', label: 'Radius of max wind', type: 'log', min: 0.02, max: 20, unit: 'km', reset: true, show: (p) => p.vtype !== 'none' },
    ] },
    { group: 'Warm bubble', items: [
      { id: 'bub_dt', label: 'Bubble Δθ (0 = off)', cm1: 'init3d (bubble)', type: 'range', min: 0, max: 8, step: 0.1, unit: 'K', reset: true },
      { id: 'bub_rh', label: 'Horizontal radius', cm1: 'bhrad', type: 'log', min: 0.05, max: 20, unit: 'km', reset: true, show: (p) => p.bub_dt > 0 },
      { id: 'bub_rv', label: 'Vertical radius', cm1: 'bvrad', type: 'log', min: 0.05, max: 10, unit: 'km', reset: true, show: (p) => p.bub_dt > 0 },
      { id: 'bub_zc', label: 'Center height', cm1: 'zc', type: 'range', min: 0, max: 15, step: 0.05, unit: 'km', reset: true, show: (p) => p.bub_dt > 0 },
    ] },
    { group: 'Output', items: [
      { id: 'tapfrq', label: 'Output interval (saved frames)', cm1: 'tapfrq', type: 'log', min: 1, max: 3600, unit: 's' },
    ] },
  ],
  xyz: [
    { group: 'Setup', items: [
      { id: 'preset', label: 'Preset', type: 'select', reset: true, options: [
        ['tornado3', 'Tornado-like vortex (forced updraft, low swirl)'],
        ['multi3', 'Multiple-vortex breakdown (high swirl, 64×64 grid, slower)'],
        ['translate3', 'Translating vortex in a background wind'],
        ['spindown3', 'Vortex spin-down over the ground'],
        ['thermal3', 'Rotating warm bubble (dry thermal)'],
        ['custom', 'Custom'],
      ] },
      { id: 'nx', label: 'Grid points in x', cm1: 'nx', type: 'steps', values: [16, 32, 64, 128], reset: true },
      { id: 'ny', label: 'Grid points in y', cm1: 'ny', type: 'steps', values: [16, 32, 64, 128], reset: true },
      { id: 'nz', label: 'Grid points in height', cm1: 'nz', type: 'steps', values: [16, 32, 64], reset: true, info: xyzGridInfo },
      { id: 'L', label: 'Domain width in x (periodic)', cm1: 'nx·dx', type: 'log', min: 0.5, max: 50, unit: 'km', reset: true },
      { id: 'H', label: 'Domain depth', cm1: 'nz·dz', type: 'log', min: 0.5, max: 20, unit: 'km', reset: true },
      { id: 'timax', label: 'Run length', cm1: 'timax', type: 'log', min: 1, max: 240, unit: 'min' },
    ] },
    { group: 'Numerics', items: [
      { id: 'adv', label: 'Advection scheme', cm1: 'hadvordrs / vadvordrs', type: 'select',
        options: [['5', '5th-order upwind (CM1 default)'], ['3', '3rd-order upwind'], ['2', '2nd-order centered'], ['1', '1st-order upwind']] },
      { id: 'cfl', label: 'Target CFL number', cm1: 'adapt_dt / cflmax', type: 'range', min: 0.1, max: 1.2, step: 0.05 },
      { id: 'dtmax', label: 'Max time step', cm1: 'dtl', type: 'log', min: 0.05, max: 20, unit: 's' },
      { id: 'kdiff6', label: '6th-order numerical diffusion (nondimensional)', cm1: 'idiff=1, difforder=6, kdiff6', type: 'range', min: 0, max: 0.24, step: 0.005 },
    ] },
    { group: 'Turbulence & surface', items: [
      { id: 'sgs', label: 'Subgrid turbulence', cm1: 'sgsmodel', type: 'select',
        options: [['const', 'Constant eddy viscosity'], ['smag', 'Smagorinsky']] },
      { id: 'kconst', label: 'Eddy viscosity K (background for Smagorinsky)', cm1: 'kdiff2 / l_h', type: 'log', min: 0.5, max: 200, unit: 'm²/s' },
      { id: 'cs', label: 'Smagorinsky constant', cm1: 'c_s', type: 'range', min: 0.05, max: 0.35, step: 0.01, show: (p) => p.sgs === 'smag' },
      { id: 'pr', label: 'Turbulent Prandtl number', cm1: 'Pr', type: 'range', min: 0.3, max: 3, step: 0.05 },
      { id: 'bbc', label: 'Lower boundary', cm1: 'bbc', type: 'select',
        options: [['free', 'Free-slip (1)'], ['noslip', 'No-slip (2)'], ['semi', 'Semi-slip, surface drag (3)']] },
      { id: 'cd', label: 'Surface drag coefficient', cm1: 'cnstcd', type: 'log', min: 0.0005, max: 0.05, show: (p) => p.bbc === 'semi' },
    ] },
    { group: 'Environment', items: [
      { id: 'fcor', label: 'Background rotation f = 2Ω', cm1: 'fcor', type: 'range', min: 0, max: 0.06, step: 0.0005, unit: 's⁻¹' },
      { id: 'n2', label: 'Static stability N²', cm1: 'isnd (const N)', type: 'range', min: 0, max: 0.0004, step: 0.00001, unit: 's⁻²' },
      { id: 'usfc', label: 'Background x-wind at the ground', cm1: 'iwnd (u profile)', type: 'range', min: -20, max: 20, step: 0.5, unit: 'm/s', reset: true },
      { id: 'utop', label: 'Background x-wind at the top', cm1: 'iwnd (u profile)', type: 'range', min: -30, max: 30, step: 0.5, unit: 'm/s', reset: true },
      { id: 'irdamp', label: 'Rayleigh damping layer', cm1: 'irdamp', type: 'select', options: [['off', 'Off (0)'], ['on', 'On (1)']] },
      { id: 'zd', label: 'Damping starts at height', cm1: 'zd', type: 'range', min: 0.2, max: 20, step: 0.1, unit: 'km', show: (p) => p.irdamp === 'on' },
      { id: 'rdalpha', label: 'Damping rate', cm1: 'rdalpha', type: 'log', min: 0.0003, max: 0.03, unit: 's⁻¹', show: (p) => p.irdamp === 'on' },
    ] },
    { group: 'Updraft forcing (Fiedler-type)', items: [
      { id: 'forcing', label: 'Steady buoyancy forcing', type: 'select', options: [['off', 'Off'], ['on', 'On']] },
      { id: 'fB', label: 'Peak buoyancy', type: 'range', min: 0, max: 1, step: 0.01, unit: 'm/s²', show: (p) => p.forcing === 'on' },
      { id: 'frad', label: 'Forcing radius', type: 'log', min: 0.05, max: 20, unit: 'km', show: (p) => p.forcing === 'on' },
      { id: 'fzc', label: 'Forcing center height', type: 'range', min: 0.1, max: 15, step: 0.05, unit: 'km', show: (p) => p.forcing === 'on' },
      { id: 'fdep', label: 'Forcing depth', type: 'range', min: 0.1, max: 15, step: 0.05, unit: 'km', show: (p) => p.forcing === 'on' },
    ] },
    { group: 'Initial vortex', items: [
      { id: 'vtype', label: 'Vortex profile', cm1: 'iinit', type: 'select', reset: true,
        options: [['none', 'None'], ['rankine', 'Rankine'], ['lamb', 'Lamb–Oseen']] },
      { id: 'vmax', label: 'Max tangential wind', type: 'range', min: 0, max: 120, step: 1, unit: 'm/s', reset: true, show: (p) => p.vtype !== 'none' },
      { id: 'rmax', label: 'Radius of max wind', type: 'log', min: 0.02, max: 20, unit: 'km', reset: true, show: (p) => p.vtype !== 'none' },
    ] },
    { group: 'Warm bubble & noise', items: [
      { id: 'bub_dt', label: 'Bubble Δθ (0 = off)', cm1: 'init3d (bubble)', type: 'range', min: 0, max: 8, step: 0.1, unit: 'K', reset: true },
      { id: 'bub_rh', label: 'Horizontal radius', cm1: 'bhrad', type: 'log', min: 0.05, max: 20, unit: 'km', reset: true, show: (p) => p.bub_dt > 0 },
      { id: 'bub_rv', label: 'Vertical radius', cm1: 'bvrad', type: 'log', min: 0.05, max: 10, unit: 'km', reset: true, show: (p) => p.bub_dt > 0 },
      { id: 'bub_zc', label: 'Center height', cm1: 'zc', type: 'range', min: 0, max: 15, step: 0.05, unit: 'km', reset: true, show: (p) => p.bub_dt > 0 },
      { id: 'pert', label: 'Random θ noise (breaks symmetry)', cm1: 'irandp / ptpert', type: 'range', min: 0, max: 2, step: 0.05, unit: 'K', reset: true },
      { id: 'seed', label: 'Random seed', type: 'range', min: 1, max: 99, step: 1, reset: true },
    ] },
    { group: 'Output', items: [
      { id: 'tapfrq', label: 'Output interval (saved frames)', cm1: 'tapfrq', type: 'log', min: 1, max: 3600, unit: 's' },
    ] },
  ],
};

const AXI_BASE = { preset: 'tornado', nr: 128, nz: 64, R: 2, H: 2, timax: 30, adv: '5', cfl: 0.8, dtmax: 2, kdiff6: 0.04,
  sgs: 'const', kconst: 15, cs: 0.18, pr: 1, bbc: 'semi', cd: 0.01, fcor: 0.006, n2: 0, irdamp: 'off', zd: 1.6, rdalpha: 0.003,
  forcing: 'on', fB: 0.5, frad: 0.4, fzc: 1.2, fdep: 1.6, vtype: 'none', vmax: 40, rmax: 0.3,
  bub_dt: 0, bub_rh: 1, bub_rv: 1, bub_zc: 1, tapfrq: 30 };
const XYZ_BASE = { preset: 'tornado3', nx: 32, ny: 32, nz: 32, L: 3, H: 2, timax: 20, adv: '5', cfl: 0.8, dtmax: 3, kdiff6: 0.04,
  sgs: 'const', kconst: 15, cs: 0.18, pr: 1, bbc: 'semi', cd: 0.01, fcor: 0.006, n2: 0, usfc: 0, utop: 0, irdamp: 'off', zd: 1.6, rdalpha: 0.003,
  forcing: 'on', fB: 0.5, frad: 0.4, fzc: 1.2, fdep: 1.6, vtype: 'none', vmax: 40, rmax: 0.3,
  bub_dt: 0, bub_rh: 1, bub_rv: 1, bub_zc: 1, pert: 0.1, seed: 1, tapfrq: 30 };

const PRESETS = {
  axi: {
    tornado: {},
    twocell: { fcor: 0.02, fB: 0.8 },
    spindown: { forcing: 'off', fcor: 0, vtype: 'lamb', vmax: 40, rmax: 0.3, R: 3, H: 2, cd: 0.02, timax: 15, tapfrq: 15 },
    thermal: { forcing: 'off', fcor: 0.005, R: 8, H: 8, bub_dt: 4, bub_rh: 2, bub_rv: 1, bub_zc: 1.2,
      bbc: 'free', sgs: 'smag', kconst: 5, irdamp: 'on', zd: 6.5, dtmax: 5, timax: 20, tapfrq: 30 },
    meso: { fB: 0.06, frad: 3, fzc: 5, fdep: 8, fcor: 0.002, R: 20, H: 12, cd: 0.005, sgs: 'smag', kconst: 20, dtmax: 5, timax: 60, tapfrq: 60 },
  },
  xyz: {
    tornado3: {},
    multi3: { nx: 64, ny: 64, nz: 32, fcor: 0.03, fB: 0.8, frad: 0.7, kconst: 4, pert: 1, timax: 15, tapfrq: 20 },
    translate3: { forcing: 'off', fcor: 0, vtype: 'lamb', vmax: 40, rmax: 0.3, L: 4, usfc: 8, utop: 8, cd: 0.02, timax: 10, tapfrq: 15 },
    spindown3: { forcing: 'off', fcor: 0, vtype: 'lamb', vmax: 40, rmax: 0.3, L: 4, cd: 0.02, timax: 10, tapfrq: 15 },
    thermal3: { forcing: 'off', fcor: 0.005, L: 8, H: 8, bub_dt: 4, bub_rh: 2, bub_rv: 1, bub_zc: 1.2, bbc: 'free', sgs: 'smag', kconst: 5,
      irdamp: 'on', zd: 6.5, dtmax: 5, timax: 20 },
  },
};
function presetParams(kind, name) {
  const base = kind === 'axi' ? AXI_BASE : XYZ_BASE;
  return Object.assign({}, base, PRESETS[kind][name] || {}, { preset: name });
}
