// ============================================================================
// Parameter schemas (what shows up as sliders / dropdowns) and presets.
// `cm1` is the closest CM1 namelist / init3d name, shown as a hint.
// `reset: true` means changing it re-initializes the run.
// ============================================================================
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
      { id: 'grid', label: 'Grid points (radius × height)', cm1: 'nx, nz', type: 'select', reset: true,
        options: [['64x32', '64 × 32 (fast)'], ['96x48', '96 × 48'], ['128x64', '128 × 64'], ['192x96', '192 × 96 (slow)']] },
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
  plane: [
    { group: 'Setup', items: [
      { id: 'preset', label: 'Preset', type: 'select', reset: true, options: [
        ['multivortex', 'Multiple-vortex breakdown (thin ring, tornado scale)'],
        ['eyewall', 'Polygonal eyewall (hurricane scale)'],
        ['merger', 'Two-vortex merger'],
        ['betadrift', 'β-drift of a tropical cyclone'],
        ['shearzone', 'Shear-zone rollup (gust front / QLCS misovortices)'],
        ['turb', 'Decaying 2D turbulence'],
        ['custom', 'Custom'],
      ] },
      { id: 'N', label: 'Grid points (N × N)', cm1: 'nx = ny', type: 'select', reset: true,
        options: [['64', '64 × 64 (fast)'], ['128', '128 × 128'], ['256', '256 × 256 (slow)']] },
      { id: 'L', label: 'Domain size', cm1: 'nx·dx', type: 'log', min: 0.5, max: 4000, unit: 'km', reset: true },
      { id: 'timax', label: 'Run length', cm1: 'timax', type: 'log', min: 0.5, max: 5000, unit: 'min' },
    ] },
    { group: 'Initial condition', items: [
      { id: 'init', label: 'Initial condition', cm1: 'iinit', type: 'select', reset: true, options: [
        ['ring', 'Vorticity ring / Rankine vortex'], ['single', 'Single Lamb–Oseen vortex'], ['two', 'Two vortices'],
        ['shear', 'Shear zone'], ['turb', 'Random turbulence'] ] },
      { id: 'vmax', label: 'Max wind (shear zone: half velocity jump)', type: 'range', min: 1, max: 120, step: 1, unit: 'm/s', reset: true },
      { id: 'rmax', label: 'Radius of max wind (shear zone: half-width)', type: 'log', min: 0.01, max: 500, unit: 'km', reset: true, show: (p) => p.init !== 'turb' },
      { id: 'inner', label: 'Ring inner/outer radius (0 = Rankine)', type: 'range', min: 0, max: 0.95, step: 0.01, reset: true, show: (p) => p.init === 'ring' },
      { id: 'core', label: 'Core/ring vorticity ratio (0 = hollow)', type: 'range', min: 0, max: 1, step: 0.01, reset: true, show: (p) => p.init === 'ring' },
      { id: 'm', label: 'Perturbation wavenumber (0 = noise only)', type: 'range', min: 0, max: 12, step: 1, reset: true, show: (p) => ['ring', 'single', 'shear'].includes(p.init) },
      { id: 'amp', label: 'Perturbation amplitude', type: 'range', min: 0, max: 20, step: 0.5, unit: '%', reset: true, show: (p) => ['ring', 'single', 'shear'].includes(p.init) },
      { id: 'sep', label: 'Separation (× radius of max wind)', type: 'range', min: 1.5, max: 8, step: 0.1, reset: true, show: (p) => p.init === 'two' },
      { id: 'ratio2', label: 'Strength of 2nd vortex (− = opposite spin)', type: 'range', min: -1, max: 1, step: 0.05, reset: true, show: (p) => p.init === 'two' },
      { id: 'k0', label: 'Peak wavenumber of eddies', type: 'range', min: 2, max: 24, step: 1, reset: true, show: (p) => p.init === 'turb' },
      { id: 'ushear', label: 'Background sinusoidal shear flow', type: 'range', min: 0, max: 30, step: 0.5, unit: 'm/s', reset: true },
      { id: 'seed', label: 'Random seed', type: 'range', min: 1, max: 99, step: 1, reset: true },
    ] },
    { group: 'Numerics', items: [
      { id: 'adv', label: 'Advection scheme', cm1: 'hadvordrs', type: 'select',
        options: [['arakawa', 'Arakawa Jacobian (energy/enstrophy conserving)'], ['5', '5th-order upwind (CM1 default)'], ['3', '3rd-order upwind'], ['2', '2nd-order centered']] },
      { id: 'cfl', label: 'Target CFL number', cm1: 'adapt_dt / cflmax', type: 'range', min: 0.1, max: 1.2, step: 0.05 },
      { id: 'dtmax', label: 'Max time step', cm1: 'dtl', type: 'log', min: 0.05, max: 1200, unit: 's' },
    ] },
    { group: 'Diffusion & friction', items: [
      { id: 'nu', label: 'Viscosity ν', cm1: 'kdiff2', type: 'log', min: 0.01, max: 5000, unit: 'm²/s' },
      { id: 'kdiff6', label: '6th-order hyperdiffusion (nondimensional)', cm1: 'idiff=1, difforder=6, kdiff6', type: 'range', min: 0, max: 0.2, step: 0.005 },
      { id: 'drag', label: 'Linear surface drag', cm1: '(Ekman friction)', type: 'range', min: 0, max: 0.002, step: 0.00001, unit: 's⁻¹' },
    ] },
    { group: 'Environment', items: [
      { id: 'beta', label: 'β = df/dy', cm1: 'betaplane', type: 'range', min: 0, max: 5, step: 0.05, unit: '10⁻¹¹ m⁻¹s⁻¹' },
      { id: 'fcor', label: 'Coriolis f (affects pressure only)', cm1: 'fcor', type: 'range', min: 0, max: 0.0002, step: 0.000005, unit: 's⁻¹' },
    ] },
    { group: 'Output', items: [
      { id: 'tapfrq', label: 'Output interval (saved frames)', cm1: 'tapfrq', type: 'log', min: 0.5, max: 7200, unit: 's' },
    ] },
  ],
};

const AXI_BASE = { preset: 'tornado', grid: '96x48', R: 2, H: 2, timax: 30, adv: '5', cfl: 0.8, dtmax: 2, kdiff6: 0.04,
  sgs: 'const', kconst: 15, cs: 0.18, pr: 1, bbc: 'semi', cd: 0.01, fcor: 0.006, n2: 0, irdamp: 'off', zd: 1.6, rdalpha: 0.003,
  forcing: 'on', fB: 0.5, frad: 0.4, fzc: 1.2, fdep: 1.6, vtype: 'none', vmax: 40, rmax: 0.3,
  bub_dt: 0, bub_rh: 1, bub_rv: 1, bub_zc: 1, tapfrq: 30 };
const PLANE_BASE = { preset: 'multivortex', N: '128', L: 2, timax: 3, init: 'ring', vmax: 50, rmax: 0.25, inner: 0.7, core: 0,
  m: 4, amp: 2, sep: 3, ratio2: 1, k0: 8, ushear: 0, seed: 1, adv: 'arakawa', cfl: 0.8, dtmax: 5, nu: 0.5, kdiff6: 0.02,
  drag: 0, beta: 0, fcor: 0, tapfrq: 5 };

const PRESETS = {
  axi: {
    tornado: {},
    twocell: { fcor: 0.02, fB: 0.8 },
    spindown: { forcing: 'off', fcor: 0, vtype: 'lamb', vmax: 40, rmax: 0.3, R: 3, H: 2, cd: 0.02, timax: 15, tapfrq: 15 },
    thermal: { forcing: 'off', fcor: 0.005, R: 8, H: 8, bub_dt: 4, bub_rh: 2, bub_rv: 1, bub_zc: 1.2,
      bbc: 'free', sgs: 'smag', kconst: 5, irdamp: 'on', zd: 6.5, dtmax: 5, timax: 20, tapfrq: 30 },
    meso: { fB: 0.06, frad: 3, fzc: 5, fdep: 8, fcor: 0.002, R: 20, H: 12, cd: 0.005, sgs: 'smag', kconst: 20, dtmax: 5, timax: 60, tapfrq: 60 },
  },
  plane: {
    multivortex: {},
    eyewall: { L: 300, vmax: 50, rmax: 40, inner: 0.75, core: 0.1, m: 0, amp: 3, nu: 30, kdiff6: 0.02, dtmax: 120, timax: 720, tapfrq: 600 },
    merger: { init: 'two', L: 4, vmax: 40, rmax: 0.2, sep: 3, ratio2: 1, timax: 5, tapfrq: 5 },
    betadrift: { init: 'single', L: 2000, vmax: 40, rmax: 100, m: 0, amp: 0, beta: 2, fcor: 0.00005, nu: 200, dtmax: 600, timax: 4320, tapfrq: 3600 },
    shearzone: { init: 'shear', L: 4, vmax: 15, rmax: 0.1, m: 6, amp: 2, timax: 5, tapfrq: 5 },
    turb: { init: 'turb', L: 10, vmax: 10, k0: 8, nu: 0.5, kdiff6: 0.05, timax: 30, tapfrq: 30 },
  },
};
function presetParams(kind, name) {
  const base = kind === 'axi' ? AXI_BASE : PLANE_BASE;
  return Object.assign({}, base, PRESETS[kind][name] || {}, { preset: name });
}
