"""Figures of chapter 19 (integer ambiguities in PPP)."""

from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

from pygnsslab import io, pipeline
from pygnsslab.positioning.lambda_ar import bootstrap_success_rate
from pygnsslab.positioning.ppp import PPPConfig

C, OMEGA, GM = 299792458.0, 7.2921151467e-5, 3.986004418e14
DATA = Path(__file__).resolve().parents[2] / "tests" / "data"
SYSTEMS = {"G": ((6, 5, 26560e3, 55, 0.7), (1575.42e6, 1227.60e6)), "E": ((3, 8, 29600e3, 56, 0.3), (1575.42e6, 1176.45e6))}


def fractions():
    """Fractional parts of wide and narrow lanes of a real PPP session with and without the satellite phase biases."""
    files = [DATA / f"COD0OPSFIN_20241000000_{n}" for n in ("ORB_sample.SP3.gz", "CLK_sample.CLK.gz")]
    osb = DATA / "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz"
    sol = pipeline.ppp_files(
        io.read_rinex_obs(DATA / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), *files, DATA / "igs20_sample.atx.gz", osb,
        DATA / "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz", config=PPPConfig(systems="G", mode="static", ambiguity_resolution=True, record_arcs=True),
        attitude=DATA / "COD0OPSFIN_20241000000_ATT_sample.OBX.gz", satellite_antex=DATA / "igs20_2309_satellites_sample.atx.gz")
    arcs, bias = sol.extra["arcs"], io.read_bias(osb)
    f1, f2 = 1575.42e6, 1227.60e6
    a1, a2 = f1 ** 2 / (f1 ** 2 - f2 ** 2), -f2 ** 2 / (f1 ** 2 - f2 ** 2)
    lam_w, lam_n, beta_wl = C / (f1 - f2), C / (f1 + f2), C * f2 / (f1 ** 2 - f2 ** 2)
    use = np.where(arcs["mw_span"] >= 600)[0]
    beta = np.array([[bias.phase_osb(arcs["satellite"][i], arcs["signals"][i][k]) for k in (1, 3)] for i in use])
    ref = np.argmax(arcs["mw_span"][use])
    diff = lambda v: np.delete(v - v[ref], ref)  # noqa: E731
    wide = diff(arcs["mw_mean"][use])
    n_wl = np.round(wide)
    narrow = (diff(arcs["float"][use]) - beta_wl * n_wl) / lam_n
    wide_raw = wide + diff((f1 * beta[:, 0] - f2 * beta[:, 1]) / (f1 - f2)) / lam_w
    narrow_raw = narrow + diff(a1 * beta[:, 0] + a2 * beta[:, 1]) / lam_n
    frac = lambda v: v - np.round(v)  # noqa: E731
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.1), sharey=True)
    for ax, raw, good, name in ((axes[0], wide_raw, wide, "wide lane"), (axes[1], narrow_raw, narrow, "narrow lane")):
        k = np.arange(1, raw.size + 1)
        ax.axhline(0, color=INK, lw=0.8)
        ax.vlines(k, frac(raw), frac(good), color="#d5dbe1", lw=1.0)
        ax.plot(k, frac(raw), "o", mfc="white", mec=ORANGE, ms=5.5)
        ax.plot(k, frac(good), "o", color=BLUE, ms=5.5)
        ax.set_ylim(-0.55, 0.62)
        ax.set_xlabel(f"{name}: number of the arc")
        ax.set_xticks([1, 4, 8, 12, 16])
    axes[0].set_ylabel("distance from an integer [cycles]")
    axes[0].text(0.6, 0.55, "without phase biases", color=ORANGE)
    axes[1].text(0.6, 0.55, "with phase biases", color=BLUE)
    save(fig, "ch19-fractions")
    print("wide", np.abs(frac(wide)).max(), np.abs(frac(wide_raw)).max(), "narrow", np.abs(frac(narrow)).max(), np.abs(frac(narrow_raw)).max(), raw.size)


def lanes():
    """Running mean of a simulated Melbourne-Wuebbena series of a pair of satellites."""
    rng = np.random.default_rng(6)
    t = np.arange(0, 3601, 30.0)
    phi = np.exp(-30 / 300)
    fig, ax = plt.subplots()
    for sigma, colour, name, y in ((0.12, BLUE, "high satellites", 0.10), (0.35, ORANGE, "low satellites", -0.20)):
        e = np.zeros(t.size)
        e[0] = rng.normal() * sigma
        for k in range(1, t.size):
            e[k] = phi * e[k - 1] + np.sqrt(1 - phi ** 2) * sigma * rng.normal()
        values = e + 0.7 * sigma * rng.normal(size=t.size)
        mean = np.cumsum(values) / np.arange(1, t.size + 1)
        ax.plot(t / 60, values, ".", color=colour, ms=3, alpha=0.5)
        ax.plot(t / 60, mean, color=colour)
        ax.text(60.5, mean[-1] + (0.09 if colour == BLUE else -0.09), name, color=colour, va="center")
    for v in (-0.5, 0.5):
        ax.axhline(v, color=GREY, ls="--", lw=1)
    ax.text(47, 0.53, "decision limit", color=GREY, va="bottom")
    ax.set_xlim(0, 60)
    ax.set_ylim(-1.1, 1.1)
    ax.set_xlabel("time [min]")
    ax.set_ylabel("error [wide-lane cycles]")
    save(fig, "ch19-wide-lane")


def satellites(t, planes, per, a, inc, phase):
    n, inc = np.sqrt(GM / a ** 3), np.radians(inc)
    node = np.repeat(np.arange(planes) * 2 * np.pi / planes, per)
    arg = np.tile(np.arange(per) * 2 * np.pi / per, planes) + phase * node + n * t
    node = node - OMEGA * t
    return a * np.stack([np.cos(node) * np.cos(arg) - np.sin(node) * np.sin(arg) * np.cos(inc),
                         np.sin(node) * np.cos(arg) + np.cos(node) * np.sin(arg) * np.cos(inc), np.sin(arg) * np.sin(inc)], axis=1)


def success(systems, sigma_i, t0, minutes=40, dt=30.0, tau=300.0):
    """Bootstrapped success rate of all ambiguities of a kinematic uncombined PPP, epoch by epoch (covariances only)."""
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
    known, out = np.zeros(ns, bool), []
    # only satellites that stay above the mask, so that new ones do not disturb the picture
    keep = np.ones(ns, bool)
    for k in range(0, int(minutes * 2) + 1, 4):
        d = np.concatenate([satellites(t0 + k * dt, *c[0]) for c in cons]) - x0
        keep &= (d / np.linalg.norm(d, axis=1)[:, None]) @ up > np.sin(np.radians(10))
    for k in range(int(minutes * 2) + 1):
        d = np.concatenate([satellites(t0 + k * dt, *c[0]) for c in cons]) - x0
        u = (d / np.linalg.norm(d, axis=1)[:, None]) @ F.T
        ok = np.where(keep)[0]
        if k:
            phi, j = np.exp(-dt / tau), np.arange(ion, amb)
            P[j] *= phi
            P[:, j] *= phi
            P[j, j] += (1 - phi ** 2) * sigma_i ** 2
            P[zwd, zwd] += 1e-8 * dt
        for i in range(zwd):
            P[i], P[:, i] = 0.0, 0.0
            P[i, i] = 1e4 if i < 3 else 1e6
        for g in np.where(~known)[0]:
            for q, v in ((ion + g, sigma_i ** 2), (amb + 2 * g, 3600.0), (amb + 2 * g + 1, 3600.0)):
                P[q], P[:, q] = 0.0, 0.0
                P[q, q] = v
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
                R.append(sigma ** 2 * (1 + 1 / u[ok, 2] ** 2))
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
        out.append(bootstrap_success_rate(M @ P @ M.T))
    return np.array(out)


def success_over_time():
    starts = [3000, 14000, 20000, 34500, 47000, 61000, 75000]
    fig, ax = plt.subplots()
    t = np.arange(81) / 2
    cases = (("G", 30.0, ORANGE, "-", "GPS", (15.5, 0.62)), ("GE", 30.0, BLUE, "-", "GPS and\nGalileo", (4.6, 0.30)),
             ("GE", 0.05, BLUE, "--", "ionosphere\nknown to 5 cm", (0.56, 0.30)), ("GE", 0.02, BLUE, ":", "to 2 cm", (0.56, 0.86)))
    for systems, sigma, colour, ls, name, (x, y) in cases:
        p = np.median([success(systems, sigma, s) for s in starts], axis=0)
        ax.semilogx(t + 0.5, p, color=colour, ls=ls)
        ax.text(x, y, name, color=colour, va="center")
        print(name.replace("\n", " "), "time to 0.99:", t[np.argmax(p > 0.99)] if (p > 0.99).any() else None, "to 0.999:", t[np.argmax(p > 0.999)] if (p > 0.999).any() else None)
    ax.set_xlabel("observation time [min]")
    ax.set_ylabel("success rate of all ambiguities")
    ax.set_xticks([0.5, 1, 2, 5, 10, 20, 40], ["1 epoch", "1", "2", "5", "10", "20", "40"])
    ax.minorticks_off()
    ax.set_xlim(0.5, 40)
    ax.set_ylim(0, 1.03)
    save(fig, "ch19-success")


if __name__ == "__main__":
    fractions()
    lanes()
    success_over_time()
