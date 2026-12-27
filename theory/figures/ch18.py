"""Figures of chapter 18 (baselines)."""

from pathlib import Path

import numpy as np
from matplotlib.patches import Arc
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

from pygnsslab import io
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.lambda_ar import bootstrap_success_rate, lambda_search
from pygnsslab.positioning.observables import select_signals

C, OMEGA, GM = 299792458.0, 7.2921151467e-5, 3.986004418e14
DATA = Path(__file__).resolve().parents[2] / "tests" / "data"


def orbit_error():
    """Two nearly parallel lines of sight see the same orbit error."""
    fig, ax = plt.subplots(figsize=(7.0, 4.1))
    ax.axis("off")
    ax.set_xlim(-0.4, 10.4)
    ax.set_ylim(-0.9, 6.9)
    ax.set_aspect("equal")
    x = np.linspace(-0.4, 10.4, 100)
    ax.plot(x, 0.35 - 0.012 * (x - 5) ** 2, color=INK, lw=1.2)
    base, rover = np.array([2.2, 0.26]), np.array([4.4, 0.34])
    sat, calc = np.array([7.4, 6.1]), np.array([8.6, 5.6])
    for p, name in ((base, "base"), (rover, "rover")):
        ax.plot(*np.stack([p, sat]).T, color=BLUE, lw=1.6)
        ax.plot(*np.stack([p, calc]).T, color=GREY, lw=1.1, ls="--")
        ax.plot(*p, "o", color=INK, ms=6)
        ax.text(p[0], p[1] - 0.5, name, ha="center")
    ax.annotate("", rover - [0.12, -0.02], base + [0.12, 0.02], arrowprops=dict(arrowstyle="->", color=GREEN, lw=2))
    ax.text(3.3, 0.5, r"$\mathbf{b}$", color=GREEN, ha="center")
    ax.plot(*sat, "s", color=BLUE, ms=9)
    ax.plot(*calc, "s", color=GREY, ms=9, mfc="white")
    ax.text(sat[0] - 0.25, sat[1] + 0.3, "satellite, real position", color=BLUE, ha="right")
    ax.text(calc[0] + 0.3, calc[1] + 0.25, "calculated\nposition", color=GREY, va="center")
    ax.annotate("", calc - [0.14, -0.06], sat + [0.14, -0.06], arrowprops=dict(arrowstyle="->", color=RED, lw=1.8))
    ax.text(7.75, 5.35, r"$\mathbf{e}$", color=RED)
    ang = np.degrees([np.arctan2(*(base - sat)[::-1]), np.arctan2(*(rover - sat)[::-1])])
    ax.add_patch(Arc(sat, 5.2, 5.2, theta1=min(ang), theta2=max(ang), color=ORANGE, lw=1.6))
    ax.text(4.55, 3.55, r"angle $\approx b/\rho$", color=ORANGE, ha="right")
    save(fig, "ch18-orbit-error")


def real_rtk():
    """Single-epoch positions of ZIM2 relative to ZIMM, computed as in the text."""
    rover = io.read_rinex_obs(DATA / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz")
    base = io.read_rinex_obs(DATA / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
    eph = BroadcastEphemeris(io.read_rinex_nav(DATA / "brdc1000.24n.gz"))
    x_base = np.array([4331296.7974, 567556.2244, 4633134.1571])
    x_true = np.array([4331299.6073, 567537.6690, 4633133.9367])
    a, b = (select_signals(o, "G", ("1", "2"), require_phase=True) for o in (rover, base))
    common = [s for s in a.sats if s in b.sats]
    ia, ib = ([list(o.sats).index(s) for s in common] for o in (a, b))
    lam = C / a.freq[0]

    def ranges(x, sats, t, code):
        _, clock = eph.state(sats, t, -code / C)
        pos, clock = eph.state(sats, t, -code / C - clock)
        turn = OMEGA * np.linalg.norm(pos - x, axis=1) / C
        pos = np.stack([pos[:, 0] * np.cos(turn) + pos[:, 1] * np.sin(turn),
                        pos[:, 1] * np.cos(turn) - pos[:, 0] * np.sin(turn), pos[:, 2]], axis=1)
        rho = np.linalg.norm(pos - x, axis=1)
        return rho - C * clock, (pos - x) / rho[:, None]

    flt, fix = [], []
    for k in range(rover.n_epochs):
        code = [o.code[k, i] for o, i in ((a, ia), (b, ib))]
        phase = [o.phase[k, i] for o, i in ((a, ia), (b, ib))]
        good = np.isfinite(np.hstack(code + phase)).all(axis=1)
        sats, x = np.array(common)[good], x_base.copy()
        sd = np.hstack([code[0] - code[1], phase[0] - phase[1]])[good]
        rho_b, u_b = ranges(x_base, sats, rover.epochs[k], code[1][good, 0])
        up = u_b @ x_base / np.linalg.norm(x_base)
        keep = up > np.sin(np.radians(10))
        n, ref = keep.sum(), np.argmax(up[keep])
        D = np.delete(np.eye(n), ref, axis=0)
        D[:, ref] = -1.0
        V = np.linalg.inv(D @ np.diag(2 * (1 + 1 / up[keep] ** 2)) @ D.T)
        W = np.kron(np.diag([1 / 0.3 ** 2] * 2 + [1 / 0.003 ** 2] * 2), V)
        Aa = np.vstack([np.zeros((2 * n - 2, 2 * n - 2)), np.kron(np.diag(lam), np.eye(n - 1))])
        for _ in range(3):
            rho_r, u = ranges(x, sats, rover.epochs[k], code[0][good, 0])
            y = (D @ (sd - (rho_r - rho_b)[:, None])[keep]).T.ravel()
            A = np.hstack([np.vstack([-D @ u[keep]] * 4), Aa])
            Q = np.linalg.inv(A.T @ W @ A)
            est = Q @ A.T @ W @ y
            x = x + est[:3]
        z, _ = lambda_search(est[3:], Q[3:, 3:])
        flt.append(x)
        fix.append(x - Q[:3, 3:] @ np.linalg.solve(Q[3:, 3:], est[3:] - z[0]))
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(x_true))
    flt, fix = (1e3 * ecef_to_enu(np.array(v) - x_true, lat, lon) for v in (flt, fix))
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.7))
    for ax, v, color, lim, name in ((axes[0], flt, ORANGE, 750, "float"), (axes[1], fix, BLUE, 7.5, "fixed")):
        ax.plot(v[:, 0], v[:, 1], ".", color=color, ms=4)
        ax.axhline(0, color=GREY, lw=0.8)
        ax.axvline(0, color=GREY, lw=0.8)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_xticks(np.array([-2, -1, 0, 1, 2]) * lim / 2.5)
        ax.set_yticks(np.array([-2, -1, 0, 1, 2]) * lim / 2.5)
        ax.set_aspect("equal")
        ax.set_xlabel("east [mm]")
        ax.text(-0.95 * lim, 0.86 * lim, name, color=color, fontweight="bold")
    axes[0].set_ylabel("north [mm]")
    fig.subplots_adjust(wspace=0.3)
    save(fig, "ch18-real-rtk")
    print("float rms", np.sqrt((flt ** 2).mean(axis=0)), "fixed mean", fix.mean(axis=0), "std", fix.std(axis=0), "max", abs(fix).max(axis=0))


SYSTEMS = {"G": ((6, 5, 26560e3, 55, 0.7), (1575.42e6, 1227.60e6)), "E": ((3, 8, 29600e3, 56, 0.3), (1575.42e6, 1176.45e6))}


def satellites(t, planes, per, a, inc, phase):
    n, inc = np.sqrt(GM / a ** 3), np.radians(inc)
    node = np.repeat(np.arange(planes) * 2 * np.pi / planes, per)
    arg = np.tile(np.arange(per) * 2 * np.pi / per, planes) + phase * node + n * t
    node = node - OMEGA * t
    return a * np.stack([np.cos(node) * np.cos(arg) - np.sin(node) * np.sin(arg) * np.cos(inc),
                         np.sin(node) * np.cos(arg) + np.cos(node) * np.sin(arg) * np.cos(inc), np.sin(arg) * np.sin(inc)], axis=1)


def time_to_fix(systems, sigma_i, t0, dt=30.0, tau=300.0, target=0.999):
    """Minutes until the ambiguities of a moving rover reach a bootstrapped success rate (covariances only)."""
    la, lo = np.radians(47.0), np.radians(8.0)
    up = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    east = np.array([-np.sin(lo), np.cos(lo), 0.0])
    F, x0 = np.stack([east, np.cross(up, east), up]), 6371e3 * up
    cons = [SYSTEMS[s] for s in systems]
    count = [c[0][0] * c[0][1] for c in cons]
    ns, nc = sum(count), 2 * len(cons)
    zwd, ion, amb = 3 + nc, 4 + nc, 4 + nc + ns
    N = amb + 2 * ns
    lam = np.concatenate([np.repeat([[C / f for f in c[1]]], m, 0) for c, m in zip(cons, count)])
    mu, sy = (lam / lam[:, :1]) ** 2, np.repeat(np.arange(len(cons)), count)
    P = np.zeros((N, N))
    P[zwd, zwd] = 0.1 ** 2
    known = np.zeros(ns, bool)
    for k in range(241):
        d = np.concatenate([satellites(t0 + k * dt, *c[0]) for c in cons]) - x0
        u = (d / np.linalg.norm(d, axis=1)[:, None]) @ F.T
        ok = np.where(u[:, 2] > np.sin(np.radians(10)))[0]
        if k:
            phi, j = np.exp(-dt / tau), np.arange(ion, amb)
            P[j] *= phi
            P[:, j] *= phi
            P[j, j] += (1 - phi ** 2) * sigma_i ** 2
            P[zwd, zwd] += 1e-8 * dt
        for i in range(zwd):
            P[i], P[:, i] = 0.0, 0.0
            P[i, i] = 1e4 if i < 3 else 1e6
        for g in range(ns):
            if g not in ok or not known[g]:
                for q, v in ((ion + g, sigma_i ** 2), (amb + 2 * g, 3600.0), (amb + 2 * g + 1, 3600.0)):
                    P[q], P[:, q] = 0.0, 0.0
                    P[q, q] = v
        known[:] = False
        known[ok] = True
        H, R, m = [], [], np.arange(ok.size)
        for kind, sigma in ((0, 0.3), (1, 0.003)):
            for f in (0, 1):
                h = np.zeros((ok.size, N))
                h[:, :3], h[m, 3 + 2 * sy[ok] + f], h[:, zwd] = -u[ok], 1.0, 1 / u[ok, 2]
                h[m, ion + ok] = (1 - 2 * kind) * mu[ok, f]
                if kind:
                    h[m, amb + 2 * ok + f] = 1.0
                H.append(h)
                R.append(sigma ** 2 * 2 * (1 + 1 / u[ok, 2] ** 2))
        H, R = np.vstack(H), np.concatenate(R)
        K = np.linalg.solve(H @ P @ H.T + np.diag(R), H @ P).T
        P = P - K @ H @ P
        P = 0.5 * (P + P.T)
        rows = []
        for s in range(len(cons)):
            g = ok[sy[ok] == s]
            ref = g[np.argmax(u[g, 2])]
            for f in (0, 1):
                for q in g[g != ref]:
                    r = np.zeros(N)
                    r[amb + 2 * q + f], r[amb + 2 * ref + f] = 1 / lam[q, f], -1 / lam[ref, f]
                    rows.append(r)
        M = np.array(rows)
        if bootstrap_success_rate(M @ P @ M.T) >= target:
            return k * dt / 60
    return 120.0


def fixing_time():
    lengths = np.array([1, 2, 4, 7, 12, 20, 35, 60])
    fig, ax = plt.subplots()
    starts = [3000, 14000, 20000, 34500, 47000, 61000, 75000]
    for systems, ppm, color, ls, label, dy in (("G", 3, ORANGE, "-", "GPS, 3 ppm", 0.8), ("G", 1, ORANGE, "--", "GPS, 1 ppm", -2.4),
                                               ("GE", 3, BLUE, "-", "GPS and Galileo, 3 ppm", 0.9), ("GE", 1, BLUE, "--", "GPS and Galileo, 1 ppm", -2.0)):
        t = np.array([np.median([time_to_fix(systems, ppm * 1e-3 * b, s) for s in starts]) for b in lengths])
        ax.plot(lengths, t, ls=ls, color=color, marker="o", ms=3.5)
        print(label, dict(zip(lengths.tolist(), t.tolist())))
        ax.text(65, t[-1], label, color=color, va="center")
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_xlim(0.9, 62)
    ax.set_ylim(-0.5, None)
    ax.set_xlabel("length of the baseline [km]")
    ax.set_ylabel("time to a success rate of 99.9 % [min]")
    save(fig, "ch18-time-to-fix")


if __name__ == "__main__":
    orbit_error()
    real_rtk()
    fixing_time()
