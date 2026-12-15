#%%
"""MMS critical velocities, flux ratios and critical scales (burst mode).

Conventions (per species s):
  alpha   angle between E and B
  E_par   E . b_hat (signed)          E_perp = E - E_par b_hat
  v_D     |E_perp| / B  = |E| sin(alpha) / B
  v_A     B / sqrt(mu0 n m)
  v_th    sqrt(2 T / m), with T in JOULES (no extra k_B), T = trace(T)/3
  u       |bulk velocity| in the chosen frame; u_par, u_perp relative to b_hat

Crossover speeds:
  v_D                               direct acceleration vs drift
  v_KS = (2 v_D v_A^2)^(1/3)        kinetic flux   = Poynting flux
  v_KH = sqrt(5/2) v_th             kinetic flux   = enthalpy flux
  v_HS = 4 v_D v_A^2 / (5 v_th^2)   enthalpy flux  = Poynting flux
"""
import numpy as np
import matplotlib.pyplot as plt

try:                                   # pyspedas >= 2
    from pyspedas import get_data, store_data, options, tplot, tplot_names
except ImportError:                    # older installs
    from pytplot import get_data, store_data, options, tplot, tplot_names

# %% ---------------------------------------------------------------- settings
EVENTS = {   # name: (trange, probe)
    'tail_idr':      (['2017-07-11/22:31:00', '2017-07-11/22:36:00'], 3),
    'tail_edr':      (['2017-07-11/22:33:50', '2017-07-11/22:34:15'], 3),
    'dayside_edr':   (['2015-10-16/13:07:01', '2015-10-16/13:07:04'], 2),
    'dayside_long':  (['2015-10-16/13:00:01', '2015-10-16/13:10:04'], 2),
    'aug2017':       (['2017-08-10/12:18:00', '2017-08-10/12:19:00'], 3),
    'generator':     (['2017-06-17/20:24:05', '2017-06-17/20:24:10'], 3),
    'e_only':        (['2016-12-09/09:03:54', '2016-12-09/09:03:55'], 3),
    'flux_rope':     (['2022-03-06/06:01:00', '2022-03-06/06:02:00'], 1),
    'low_shear':     (['2015-09-08/11:01:19', '2015-09-08/11:01:22'], 3),
}
EVENT = 'tail_edr'

# Velocity of the structure in GSE (km/s). None = spacecraft frame.
FRAME_VELOCITY_KMS = None

# |E_par| below this is treated as unresolved. Adjust to the EDP errors.
E_PAR_FLOOR = 1.0e-3        # V/m  (= 1 mV/m)
# Where |E_perp| is below this, v_D is noise: it is set to NaN. 0 disables.
E_PERP_FLOOR = 1.0e-3       # V/m
# True: v_D = |E|/|B| as in the original script (use to compare with the poster).
# False: v_D = |E_perp|/|B|.
VD_FROM_TOTAL_E = False

# Field used to turn a speed into a length or time:
#   'total'    |E|   : l_D = displacement along E
#   'parallel' |E_par|: lengths along B; unresolved samples are masked
E_REF = 'total'


# %% --------------------------------------------------------------- constants
e   = 1.602176634e-19       # C
me  = 9.1093837e-31         # kg
mi  = 1.67262192e-27        # kg (protons)
mu0 = 1.25663706e-6         # H/m
eps0 = 8.8541878e-12        # F/m

SPECIES = {'i': dict(fpi='dis', m=mi, q=+e, name='ions'),
           'e': dict(fpi='des', m=me, q=-e, name='electrons')}


# %% ----------------------------------------------------------------- loading
def _get(name):
    d = get_data(name)
    if d is None:
        raise RuntimeError(f'No data for {name}: check trange, probe and download.')
    return np.asarray(d.times, float), np.asarray(d.y, float)


def load_event(trange, probe, no_update=False):
    """Download/load burst data and return {key: (time_s, values_in_SI)}."""
    from pyspedas.projects.mms import fgm, edp, fpi
    kw = dict(probe=probe, data_rate='brst', trange=trange,
              time_clip=True, no_update=no_update)
    fgm(**kw)
    edp(**kw)
    fpi(center_measurement=True, **kw)     # FPI stamps at centre of accumulation

    p = f'mms{probe}_'
    def take(name, factor):
        t, y = _get(p + name)
        return t, factor * y

    raw = {'B': take('fgm_b_gse_brst_l2', 1e-9),        # nT   -> T
           'E': take('edp_dce_gse_brst_l2', 1e-3)}      # mV/m -> V/m
    raw['B'] = (raw['B'][0], raw['B'][1][:, :3])        # drop |B| column
    for s, sp in SPECIES.items():
        f = sp['fpi']
        raw['n' + s] = take(f'{f}_numberdensity_brst', 1e6)     # cm^-3 -> m^-3
        raw['u' + s] = take(f'{f}_bulkv_gse_brst', 1e3)         # km/s  -> m/s
        raw['P' + s] = take(f'{f}_prestensor_gse_brst', 1e-9)   # nPa   -> Pa
        raw['T' + s] = take(f'{f}_temptensor_gse_brst', e)      # eV    -> J
    return raw


# %% -------------------------------------------------------------- time base
def bin_average(t_new, dt, t, y):
    """Mean of y in [t_new - dt/2, t_new + dt/2). NaN where a bin is empty."""
    y2 = y.reshape(len(t), -1)
    good = np.isfinite(y2)
    zero = np.zeros((1, y2.shape[1]))
    csum = np.vstack([zero, np.cumsum(np.where(good, y2, 0.0), axis=0)])
    cnt = np.vstack([zero, np.cumsum(good, axis=0)])
    i0 = np.searchsorted(t, t_new - dt / 2)
    i1 = np.searchsorted(t, t_new + dt / 2)
    with np.errstate(invalid='ignore', divide='ignore'):
        out = (csum[i1] - csum[i0]) / (cnt[i1] - cnt[i0])
    return out.reshape((len(t_new),) + y.shape[1:])


def interp_nogap(t_new, t, y):
    """Linear interpolation that returns NaN outside the data and across gaps."""
    y2 = y.reshape(len(t), -1)
    out = np.column_stack([np.interp(t_new, t, col, left=np.nan, right=np.nan)
                           for col in y2.T])
    j = np.clip(np.searchsorted(t, t_new), 1, len(t) - 1)
    out[(t[j] - t[j - 1]) > 2.0 * np.median(np.diff(t))] = np.nan
    return out.reshape((len(t_new),) + y.shape[1:])


TIME_BASE = 'ne'          # 'ne' = DES, 'ni' = DIS, 'B' = FGM

def common_time_base(raw, key=None):
    """Put everything on the cadence of raw[key].

    Faster data are AVERAGED into each interval (avoids aliasing); slower data
    are interpolated, which adds no independent information.
    """
    t = raw[key or TIME_BASE][0]
    dt = np.median(np.diff(t))
    d = {'t': t}
    for name, (tk, yk) in raw.items():
        if len(tk) == len(t) and np.allclose(tk, t, atol=dt / 4):
            d[name] = yk
        elif np.median(np.diff(tk)) < 0.75 * dt:
            d[name] = bin_average(t, dt, tk, yk)
        else:
            d[name] = interp_nogap(t, tk, yk)
    return d

def change_frame(d, v_frame_kms):
    """Non-relativistic transform: E' = E + V x B, u' = u - V, B unchanged."""
    if v_frame_kms is None:
        return d
    V = 1e3 * np.asarray(v_frame_kms, float)
    d = dict(d)
    d['E'] = d['E'] + np.cross(V, d['B'])
    for s in SPECIES:
        d['u' + s] = d['u' + s] - V
    return d


# %% ----------------------------------------------------------------- physics
def norm(a):
    return np.linalg.norm(a, axis=-1)


def dot(a, b):
    return np.sum(a * b, axis=-1)


def field_quantities(E, B):
    Bmag, Emag = norm(B), norm(E)
    bhat = B / Bmag[:, None]
    Epar = dot(E, bhat)
    Eperp = E - Epar[:, None] * bhat
    with np.errstate(invalid='ignore', divide='ignore'):
        cos_a = np.abs(Epar) / Emag
    Evd = Emag if VD_FROM_TOTAL_E else norm(Eperp)
    vD = np.where(Evd >= E_PERP_FLOOR, Evd / Bmag, np.nan)
    return dict(Bmag=Bmag, Emag=Emag, bhat=bhat, Epar=Epar, Eperp=Eperp,
                vD=vD,
                S=np.cross(E, B) / mu0,                     # W/m^2
                cos_alpha=cos_a,
                sin_alpha=norm(Eperp) / Emag,
                Epar_ok=np.abs(Epar) > E_PAR_FLOOR)


def critical_speeds(vD, vA, vth):
    return dict(D=vD,
                KS=np.cbrt(2 * vD * vA**2),
                KH=np.sqrt(5 / 2) * vth,
                HS=4 * vD * vA**2 / (5 * vth**2))


def species_quantities(d, f, s):
    m, q = SPECIES[s]['m'], SPECIES[s]['q']
    n, u, P = d['n' + s], d['u' + s], d['P' + s]
    T = np.trace(d['T' + s], axis1=1, axis2=2) / 3          # J
    p = np.trace(P, axis1=1, axis2=2) / 3                   # Pa
    umag = norm(u)
    upar = dot(u, f['bhat'])
    uperp = norm(u - upar[:, None] * f['bhat'])
    vA = f['Bmag'] / np.sqrt(mu0 * n * m)
    vth = np.sqrt(2 * T / m)
    v = critical_speeds(f['vD'], vA, vth)

    with np.errstate(invalid='ignore', divide='ignore'):
        ratios = {
            # measured speed over crossover speed
            'K/S': (umag / v['KS'])**3,
            'K/H': (umag / v['KH'])**2,
            'H/S': umag / v['HS'],
            # separate channels: direct (parallel) vs drift. This treats all of
            # u_par as due to E_par; pre-existing field-aligned flow also counts.
            'KE/KD': (np.abs(upar) / f['vD'])**3,
            'HE/HD': np.abs(upar) / f['vD'],
            # field-only proxy (u replaced by v_D): testable against measured
            'K/S_proxy': (f['vD'] / v['KS'])**3,
            'H/S_proxy': f['vD'] / v['HS'],
            'K/H_proxy': (f['vD'] / v['KH'])**2,
        }
        tan_theta = np.abs(upar) / uperp          # actual particle-flux direction
        uperp_over_vD = uperp / f['vD']           # is E x B a good stand-in?

    # Fluxes straight from the moments (W/m^2)
    Kvec = 0.5 * m * (n * umag**2)[:, None] * u
    Hvec = 2.5 * (p[:, None] * u)                              # isotropic
    Hfull = (0.5 * np.trace(P, axis1=1, axis2=2)[:, None] * u
             + np.einsum('tij,tj->ti', P, u))                  # full tensor

    # Work by E on this species (W/m^3)
    J = (q * n)[:, None] * u
    Jpar = dot(J, f['bhat'])

    return dict(n=n, T=T, p=p, u=umag, upar=upar, uperp=uperp, vA=vA, vth=vth,
                beta=vth**2 / vA**2, v=v, ratios=ratios,
                tan_theta=tan_theta, uperp_over_vD=uperp_over_vD,
                K=Kvec, H=Hvec, H_full=Hfull, J=J,
                JE=dot(J, d['E']),
                JE_par=Jpar * f['Epar'],
                JE_perp=dot(J, d['E']) - Jpar * f['Epar'])


def critical_scales(sp, f, s, e_ref=E_REF):
    """l_X = m v_X^2 / (2 q E),  tau_X = m v_X / (q E)."""
    m = SPECIES[s]['m']
    if e_ref == 'total':
        E = f['Emag']
    elif e_ref == 'parallel':
        E = np.where(f['Epar_ok'], np.abs(f['Epar']), np.nan)
    else:
        raise ValueError("e_ref must be 'total' or 'parallel'")
    with np.errstate(invalid='ignore', divide='ignore'):
        l = {k: m * v**2 / (2 * e * E) for k, v in sp['v'].items()}
        tau = {k: m * v / (e * E) for k, v in sp['v'].items()}
        wp = np.sqrt(sp['n'] * e**2 / (eps0 * m))
        tau['E'] = 1 / (np.sqrt(2) * wp)
        tau['M'] = tau['E'] * f['Bmag'] / (f['Emag'] * np.sqrt(eps0 * mu0))
    return l, tau


def analyze(d):
    f = field_quantities(d['E'], d['B'])
    sp = {s: species_quantities(d, f, s) for s in SPECIES}
    for s in SPECIES:
        sp[s]['l'], sp[s]['tau'] = critical_scales(sp[s], f, s)
    J = sp['i']['J'] + sp['e']['J']
    ue = d['ue']
    total = dict(J=J, JE=dot(J, d['E']),
                 JEprime=dot(J, d['E'] + np.cross(ue, d['B'])))   # electron frame
    return f, sp, total


# %% ----------------------------------------------------------- tplot variables
# Your color convention: each crossover keeps one color everywhere.
COLORS = {'KS': 'b', 'D': 'r', 'HS': 'g', 'KH': 'purple', 'E': 'c', 'M': 'y'}
LEGEND_SIZE = 12
META = {}        # name -> (color, legend label, y title, log axis)


def put(name, t, y, color, label, ytitle, ylog=False):
    """Store one line as a tplot variable with its style."""
    store_data(name, data={'x': t, 'y': y})
    META[name] = (color, label, ytitle, ylog)
    options(name, 'color', [color])
    options(name, 'legend_names', [label])
    options(name, 'ytitle', ytitle)
    options(name, 'ylog', ylog)
    options(name, 'legend_size', LEGEND_SIZE)


def combine(new_name, members, colors=None, labels=None, ytitle=None, ylog=None):
    """Overlay existing variables in one panel, keeping their colors.

    combine('mine', ['l_KS_e', 'l_D_e', 'l_KS_i'], colors=['b', 'r', 'k'])
    tplot(['mine', 'JdotE'])
    """
    d0 = get_data(members[0])
    y = np.column_stack([get_data(m).y for m in members])
    store_data(new_name, data={'x': d0.times, 'y': y})
    options(new_name, 'color', list(colors or [META[m][0] for m in members]))
    options(new_name, 'legend_names', list(labels or [META[m][1] for m in members]))
    options(new_name, 'ytitle', ytitle or META[members[0]][2])
    options(new_name, 'ylog', META[members[0]][3] if ylog is None else ylog)
    options(new_name, 'legend_size', LEGEND_SIZE)


def store_tplot(t, f, sp, total):
    """Create every single-line variable, then the grouped panels."""
    # fields and J.E
    put('Emag_mVm', t, 1e3 * f['Emag'], 'k', '|E|', 'E (mV/m)')
    put('Epar_mVm', t, 1e3 * f['Epar'], 'b', r'$E_{\parallel}$', 'E (mV/m)')
    combine('E_fields', ['Emag_mVm', 'Epar_mVm'])
    for name, y, color, label in (
            ('JdotE', total['JE'], 'k', r'$J\cdot E$'),
            ('JdotEprime', total['JEprime'], 'b', r"$J\cdot E'$")):
        put(name, t, 1e9 * y, color, label, 'nW/m^3')
        put(f'|{name}|', t, 1e9 * np.abs(y), color, f'|{label}|', 'nW/m^3')

    for s in SPECIES:
        q = sp[s]
        # speeds (km/s)
        put(f'u_{s}', t, 1e-3 * q['u'], 'k', rf'$u_{s}$', 'km/s', True)
        put(f'upar_{s}', t, 1e-3 * np.abs(q['upar']), 'gray',
            rf'$|u_{{\parallel {s}}}|$', 'km/s', True)
        for k, v in q['v'].items():
            put(f'v_{k}_{s}', t, 1e-3 * v, COLORS[k], rf'$v_{{{k}{s}}}$', 'km/s', True)
        # lengths (m), times (s), frequencies (1/s)
        for k, v in q['l'].items():
            put(f'l_{k}_{s}', t, v, COLORS[k], rf'$\ell_{{{k}{s}}}$',
                'Length Scale (m)', True)
        for k, v in q['tau'].items():
            lab = rf'$\tau_{{{k}}}$' if k in 'EM' else rf'$\tau_{{{k}{s}}}$'
            put(f'tau_{k}_{s}', t, v, COLORS[k], lab, 'Time Scale (s)', True)
        for k in ('KS', 'D'):
            put(f'omega_{k}_{s}', t, 1 / q['tau'][k], COLORS[k],
                rf'$\omega_{{{k}{s}}}$', 'Frequency (1/s)', True)
        # flux ratios, colored by the crossover they belong to
        for k, v in q['ratios'].items():
            key = ('D' if k in ('KE/KD', 'HE/HD')
                   else k.replace('_proxy', '').replace('/', ''))
            put(f"ratio_{k.replace('/', '')}_{s}", t, v, COLORS[key],
                f'{k} ({s})', 'flux ratio', True)
        put(f'tan_theta_{s}', t, q['tan_theta'], 'k', rf'$\tan\theta_{s}$',
            'u_par/u_perp', True)
        # work by E on this species
        put(f'JEpar_{s}', t, 1e9 * q['JE_par'], 'b',
            rf'$J_{{\parallel {s}}}E_{{\parallel}}$', 'nW/m^3')
        put(f'JEperp_{s}', t, 1e9 * q['JE_perp'], 'r',
            rf'$J_{{\perp {s}}}E_{{\perp}}$', 'nW/m^3')

        # ---- grouped panels: le/li, te/ti, ve/vi, etc. ----
        combine(f'l{s}', [f'l_{k}_{s}' for k in ('KS', 'HS', 'D', 'KH')])
        combine(f'l{s}_simple', [f'l_{k}_{s}' for k in ('KS', 'D')])
        combine(f't{s}', [f'tau_{k}_{s}' for k in ('KS', 'HS', 'D', 'KH', 'E', 'M')])
        combine(f't{s}_simple', [f'tau_{k}_{s}' for k in ('KS', 'HS', 'D', 'KH')])
        combine(f'v{s}', [f'u_{s}', f'upar_{s}'] +
                [f'v_{k}_{s}' for k in ('KS', 'HS', 'D', 'KH')])
        combine(f'ratio_{s}', [f'ratio_{k}_{s}' for k in ('KS', 'KH', 'HS', 'KEKD')])
        combine(f'proxy_{s}', [f'ratio_{k}_proxy_{s}' for k in ('KS', 'KH', 'HS')])
        combine(f'JE_{s}', [f'JEpar_{s}', f'JEperp_{s}'])

    # ions and electrons together: e = blue/cyan, i = red/orange
    for new, stem in (('l_ei', 'l'), ('tau_ei', 'tau')):
        combine(new, [f'{stem}_KS_e', f'{stem}_D_e', f'{stem}_KS_i', f'{stem}_D_i'],
                colors=['b', 'c', 'r', 'orange'])
    put('uperp_vD_i', t, sp['i']['uperp_over_vD'], 'r', 'ions', 'u_perp / v_D', True)
    put('uperp_vD_e', t, sp['e']['uperp_over_vD'], 'b', 'electrons', 'u_perp / v_D', True)
    combine('uperp_vD', ['uperp_vD_e', 'uperp_vD_i'])


# %% -------------------------------------------------------------- regime map
def plot_regime_map(t, f, sp):
    """Field-only map: x = v_D / v_A, y = v_D / v_th, coloured by time."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.8), sharex=True, sharey=True,
                           constrained_layout=True)
    pts = {}
    for s in SPECIES:
        pts[s] = (f['vD'] / sp[s]['vA'], f['vD'] / sp[s]['vth'])
    allv = np.concatenate([np.r_[pts[s][0], pts[s][1]] for s in SPECIES])
    allv = allv[np.isfinite(allv) & (allv > 0)]
    lo, hi = min(allv.min() / 2, 0.3), max(allv.max() * 2, 5)
    xx = np.array([lo, hi])
    for a, s in zip(ax, 'ie'):
        sc = a.scatter(*pts[s], c=t - t[0], s=6, cmap='viridis')
        a.axvline(np.sqrt(2), color=COLORS['KS'], lw=1)         # K_D = S
        a.axhline(np.sqrt(5 / 2), color=COLORS['KH'], lw=1)     # K_D = H_D
        a.plot(xx, xx / np.sqrt(4 / 5), color=COLORS['HS'], lw=1)   # H_D = S
        a.set(xscale='log', yscale='log', xlim=(lo, hi), ylim=(lo, hi),
              title=SPECIES[s]['name'], xlabel=r'$v_D / v_A$')
        a.grid(alpha=0.2)
    ax[0].set_ylabel(r'$v_D / v_{th}$')
    for k, lab in (('KS', r'$K_D = S$'), ('KH', r'$K_D = H_D$'), ('HS', r'$H_D = S$')):
        ax[1].plot([], [], color=COLORS[k], lw=1, label=lab)
    ax[1].legend(frameon=False, loc='lower right', fontsize=9)
    fig.colorbar(sc, ax=ax, label='seconds from start')
    return fig


def summarize(f, sp):
    """Fraction of finite samples above each threshold."""
    frac = lambda r: np.mean(r[np.isfinite(r)] > 1) if np.isfinite(r).any() else np.nan
    print(f"E_par resolved in {100 * np.mean(f['Epar_ok']):.0f}% of samples")
    print(f"v_D above noise floor in {100 * np.mean(np.isfinite(f['vD'])):.0f}% of samples")
    print(f"{'ratio > 1':>12} {'ions':>7} {'elec':>7}")
    for k in sp['i']['ratios']:
        print(f"{k:>12} {100 * frac(sp['i']['ratios'][k]):6.1f}% "
              f"{100 * frac(sp['e']['ratios'][k]):6.1f}%")


# %% --------------------------------------------------------------------- run
if __name__ == '__main__':
    trange, probe = EVENTS[EVENT]
    raw = load_event(trange, probe)
    d = change_frame(common_time_base(raw), FRAME_VELOCITY_KMS)
    f, sp, total = analyze(d)
    store_tplot(d['t'], f, sp, total)
    summarize(f, sp)
    B_name = f'mms{probe}_fgm_b_gse_brst_l2'
    options(B_name, 'ytitle', 'B GSE (nT)')
    options(B_name, 'legend_names', ['Bx', 'By', 'Bz', '|B|'])
    options(B_name, 'color', ['b', 'g', 'r', 'k'])
    options(B_name, 'legend_size', LEGEND_SIZE)

# %% ------------------------------------------------------------ your plots
# Run this cell on its own as often as you like. tplot_names() lists everything.
# if __name__ == '__main__':
    # tplot([B_name, 'le_simple', '|JdotE|'])
    # tplot([B_name, 'le', 'li'])
    # tplot([B_name, 've', 'vi'])
    # tplot([B_name, 'ratio_e', 'ratio_i', 'uperp_vD'])
    #
    # combine('mine', ['v_KS_e', 'u_e'])
    # tplot([B_name, 'mine'])
    #
    # plot_regime_map(d['t'], f, sp); plt.show()
#%%
for s in 'ie':
    combine(f'speed_{s}', [f'u_{s}'] + [f'v_{k}_{s}' for k in ('D', 'KS', 'KH', 'HS')])
options([B_name, 'speed_i', 'speed_e'], 'thick', 1)
tplot([B_name, 'speed_i', 'speed_e'],xsize=10,ysize=10)
#%%
for s in 'ie':
    put(f'v_A_{s}',  d['t'], 1e-3 * sp[s]['vA'],  'c',      rf'$v_{{A{s}}}$',  'km/s', True)
    put(f'v_th_{s}', d['t'], 1e-3 * sp[s]['vth'], 'orange', rf'$v_{{th{s}}}$', 'km/s', True)
    combine(f'speed_{s}', [f'u_{s}'] + [f'v_{k}_{s}' for k in ('D', 'KS', 'KH','HS')]
                          + [f'v_A_{s}', f'v_th_{s}'])

options([B_name, 'speed_i', 'speed_e'], 'thick', 0.8)
tplot([B_name, 'speed_i', 'speed_e','|JdotE|'], xsize=10, ysize=10)
#%%

from pyspedas import databar

for s, species in (('i', 'ions'), ('e', 'electrons')):
    name = f'all_ratios_{s}'
    combine(name,
            [f'ratio_{k}_{s}' for k in ('KS', 'KH', 'HS')],
            colors=['b', 'purple', 'g', 'r', 'orange'],
            labels=['K/S', 'K/H', 'H/S', 'KE/KD', 'HE/HD'],
            ytitle=f'{species}\nflux ratio')
    databar(name, 1, color='k', dash=True)    # crossover line
options([B_name, 'all_ratios_i', 'all_ratios_e'],'thick',1.2)
# options([B_name, 'all_ratios_i', 'all_ratios_e'],'grid',True)
tplot([B_name, 'all_ratios_i', 'all_ratios_e'], xsize=12, ysize=10)
# %%
import numpy as np
from pyspedas import store_data, options, tplot, tplot_options

qe, mu0, eps0 = 1.602176634e-19, 1.25663706e-6, 8.8541878e-12
MASS = {'i': 1.67262192e-27, 'e': 9.1093837e-31}

def critical_scales(E, B, n, T, m, e_ref='total', floor=1e-3):
    """E (N,3) V/m, B (N,3) T, n (N,) m^-3, T (N,) joules (trace/3).
    Returns lengths in m and times in s."""
    Bmag = np.linalg.norm(B, axis=1)
    Emag = np.linalg.norm(E, axis=1)
    Epar = np.sum(E * B, axis=1) / Bmag
    Eperp = np.sqrt(np.maximum(Emag**2 - Epar**2, 0))

    # field used for acceleration and for drift; NaN below the noise floor
    Eacc = Emag if e_ref == 'total' else np.abs(Epar)
    Eacc = np.where(Eacc > floor, Eacc, np.nan)
    vD = np.where(Eperp > floor, Eperp, np.nan) / Bmag

    vA = Bmag / np.sqrt(mu0 * n * m)
    vth = np.sqrt(2 * T / m)
    wp = np.sqrt(n * qe**2 / (eps0 * m))

    v = {'KS': np.cbrt(2 * vD * vA**2),
         'D':  vD,
         'HS': 4 * vD * vA**2 / (5 * vth**2),
         'KH': np.sqrt(5 / 2) * vth,
         'E':  qe * Eacc / (np.sqrt(2) * wp * m),
         'M':  vA / np.sqrt(2)}
    tau = {k: m * u / (qe * Eacc) for k, u in v.items()}
    ell = {k: 0.5 * v[k] * tau[k] for k in v}
    return ell, tau


# ---- run on the arrays from the main script (d, sp, B_name) ----
COL = {'KS': 'b', 'D': 'r', 'HS': 'g', 'KH': 'purple', 'E': 'c', 'M': 'y'}
panels = []
for s in ('i', 'e'):
    ell, tau = critical_scales(d['E'], d['B'], sp[s]['n'],
                               0.5 * MASS[s] * sp[s]['vth']**2, MASS[s])
    for q, data, sym, unit in (('l', ell, r'\ell', 'm'), ('tau', tau, r'\tau', 's')):
        name = f'crit_{q}_{s}'
        store_data(name, data={'x': d['t'],
                               'y': np.column_stack([data[k] for k in COL])})
        options(name, 'color', list(COL.values()))
        options(name, 'legend_names', [rf'${sym}_{{{k}{s}}}$' for k in COL])
        options(name, 'ytitle', f'{s}: {unit}')
        options(name, 'ylog', True)
        panels.append(name)

tplot_options('grid', True)
tplot([B_name, 'crit_l_i', 'crit_l_e', 'crit_tau_i', 'crit_tau_e','|JdotE|'], xsize=12, ysize=14)

#%%
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize, SymLogNorm

def agyrotropy(P, B):
    """sqrt(Q) of Swisdak (2016). P (N,3,3) pressure tensor, B (N,3); same coords."""
    b = B / np.linalg.norm(B, axis=1)[:, None]
    Ppar = np.einsum('ni,nij,nj->n', b, P, b)
    I1 = np.trace(P, axis1=1, axis2=2)
    I2 = (P[:, 0, 0]*P[:, 1, 1] + P[:, 0, 0]*P[:, 2, 2] + P[:, 1, 1]*P[:, 2, 2]
          - P[:, 0, 1]**2 - P[:, 0, 2]**2 - P[:, 1, 2]**2)
    Q = 1 - 4 * I2 / ((I1 - Ppar) * (I1 + 3 * Ppar))
    return np.sqrt(np.clip(Q, 0, 1))

def color_values(kind, s):
    """Values, colormap, norm and colorbar label for one species."""
    if kind == 'sqrtQ':
        c, cmap, label = agyrotropy(d['P' + s], d['B']), 'viridis', rf'$\sqrt{{Q_{s}}}$'
        norm = Normalize(0, np.nanpercentile(c, 99))
    elif kind == 'Bmag':
        c, cmap, label = 1e9 * np.linalg.norm(d['B'], axis=1), 'viridis', '|B| (nT)'
        norm = LogNorm(np.nanmin(c), np.nanmax(c))
    elif kind == 'JEprime':
        c, cmap, label = 1e9 * total['JEprime'], 'RdBu_r', r"$J\cdot E'$ (nW/m$^3$)"
        v = np.nanpercentile(np.abs(c), 99)
        norm = SymLogNorm(linthresh=v / 30, vmin=-v, vmax=v)
    elif kind == 'time':
        c, cmap, label = d['t'] - d['t'][0], 'viridis', 'seconds from start'
        norm = Normalize(0, c.max())
    else:
        raise ValueError(kind)
    return c, cmap, norm, label

def flux_plane(ratios, c, cmap, norm, ax, title, lo, hi, proxy=False):
    """x = H/S, y = K/S. The diagonal is K/H = 1.

    Solid: boundary of the largest flux. Dashed: the same equality where the
    third flux is larger than both.
    """
    ax.plot([lo, 1], [1, 1], color='b', lw=1.5, label=r'$K = S$')
    ax.plot([1, 1], [lo, 1], color='g', lw=1.5, label=r'$H = S$')
    ax.plot([1, hi], [1, hi], color='purple', lw=1.5, label=r'$K = H$')
    # continuations past the point where all three are equal
    ax.plot([1, hi], [1, 1], color='b', lw=1.2, ls='--', alpha=0.3)
    ax.plot([1, 1], [1, hi], color='g', lw=1.2, ls='--',alpha=0.3)
    ax.plot([lo, 1], [lo, 1], color='purple', lw=1.2, ls='--',alpha=0.3)
    for xt, yt, txt in ((0.03, 0.04, 'S largest'), (0.97, 0.04, 'H largest'),
                        (0.03, 0.95, 'K largest')):
        ax.text(xt, yt, txt, transform=ax.transAxes, va='bottom' if yt < 0.5 else 'top',
                ha='left' if xt < 0.5 else 'right')
    if proxy:   # field-only prediction (u replaced by v_D)
        ax.scatter(ratios['H/S_proxy'], ratios['K/S_proxy'], s=8, color='0.75',
                   label=r'$v_D$ proxy', zorder=2)
    key = np.abs(c) if cmap == 'RdBu_r' else c
    order = np.argsort(np.nan_to_num(key))           # largest values drawn on top
    sc = ax.scatter(ratios['H/S'][order], ratios['K/S'][order], c=c[order], s=12,
                    cmap=cmap, norm=norm, edgecolors='0.4', linewidths=0.2, zorder=3)
    ax.set(xscale='log', yscale='log', xlim=(lo, hi), ylim=(lo, hi),
           xlabel='H / S', title=title)
    ax.set_aspect('equal')
    ax.grid(alpha=0.2)
    return sc

# ---- run on the arrays from the main script (d, sp, total) ----
COLOR_BY = 'sqrtQ'        # 'sqrtQ', 'Bmag', 'JEprime' or 'time'
SHOW_PROXY = False

keys = ['H/S', 'K/S'] + (['H/S_proxy', 'K/S_proxy'] if SHOW_PROXY else [])
allr = np.concatenate([sp[s]['ratios'][k] for s in 'ie' for k in keys])
allr = allr[np.isfinite(allr) & (allr > 0)]
lo, hi = min(allr.min() / 2, 0.1), max(allr.max() * 2, 10)

fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), sharey=True, constrained_layout=True)
for ax, s, name in zip(axes, 'ie', ('ions', 'electrons')):
    c, cmap, norm, label = color_values(COLOR_BY, s)
    sc = flux_plane(sp[s]['ratios'], c, cmap, norm, ax, name, lo, hi, SHOW_PROXY)
    fig.colorbar(sc, ax=ax, label=label, shrink=0.8)
axes[0].set_ylabel('K / S')
fig.legend(*axes[0].get_legend_handles_labels(), loc='outside lower center',
           ncol=4, frameon=False)
plt.show()

#%%
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

Bn = 1e9 * np.linalg.norm(d['B'], axis=1)                 # nT, used for color
norm = LogNorm(np.nanmin(Bn), np.nanmax(Bn))
x = 1e-3 * f['vD']                                        # km/s
ys = {s: 1e-3 * np.abs(sp[s]['upar']) for s in 'ie'}

def limits(v):
    v = v[np.isfinite(v) & (v > 0)]
    return np.percentile(v, 0.5) / 2, v.max() * 2

xlim = limits(x)
ylim = limits(np.concatenate([ys['i'], ys['e']]))
xx = np.array(xlim)

fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), sharex=True, sharey=True,
                         constrained_layout=True)
for ax, s, name in zip(axes, 'ie', ('ions', 'electrons')):
    # lines of constant ratio: |u_par| = r * v_D, with H_E/H_D = r, K_E/K_D = r^3
    for r, ls, lw in ((0.1, ':', 1), (1, '-', 1.8), (10, '--', 1)):
        ax.plot(xx, r * xx, color='k', ls=ls, lw=lw,
                label=rf'$H_E/H_D={r:g}$,  $K_E/K_D={r**3:g}$')
    sc = ax.scatter(x, ys[s], c=Bn, s=12, cmap='viridis', norm=norm,
                    edgecolors='0.4', linewidths=0.2, zorder=3)
    ax.set(xscale='log', yscale='log', xlim=xlim, ylim=ylim,
           xlabel=r'$v_D$ (km/s)', title=name)
    ax.grid(alpha=0.2)
axes[0].set_ylabel(r'$|u_\parallel|$ (km/s)')
fig.legend(*axes[0].get_legend_handles_labels(), loc='outside lower center',
           ncol=3, frameon=False)
fig.colorbar(sc, ax=axes, label='|B| (nT)', shrink=0.8)
plt.show()

# %%

