"""Figures of chapter 23.  Two of them use the sample data of the repository."""

import os
from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

DATA = os.path.join(Path(__file__).parents[2], "tests", "data", "")
Q = 40.3082e16 * (1 / 1227.60e6**2 - 1 / 1575.42e6**2)


def profile():
    h = np.linspace(0, 12000, 2401)
    t = 288.15 - 0.0065 * h
    e = 1200.0 * np.exp(-h / 2100.0)
    rho = 1e3 * e / (461.522 * t)
    tm = np.trapezoid(e / t, h) / np.trapezoid(e / t**2, h)
    hm = (288.15 - tm) / 0.0065
    fig, (ax, b) = plt.subplots(1, 2, figsize=(7.4, 3.6), sharey=True)
    ax.fill_betweenx(h / 1000, 0, rho, color=BLUE, alpha=0.18, lw=0)
    ax.plot(rho, h / 1000, color=BLUE)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.set_xlabel("water vapour [g/m³]")
    ax.set_ylabel("height [km]")
    ax.text(2.7, 3.6, f"area: {np.trapezoid(rho, h) / 1000:.1f} kg/m²\n= {np.trapezoid(rho, h) / 1000:.1f} mm of water", color=BLUE)
    b.plot(t, h / 1000, color=ORANGE)
    b.plot([tm, tm], [0, hm / 1000], color=INK, lw=1.0, ls="--")
    b.plot(tm, hm / 1000, "o", color=INK, ms=6)
    b.text(tm + 1.5, hm / 1000 + 0.35, rf"$T_m$ = {tm:.0f} K", color=INK)
    b.text(236, 8.4, "temperature", color="#b36b08")
    b.set_xlabel("temperature [K]")
    b.set_xlim(220, 292)
    fig.tight_layout()
    save(fig, "ch23-profile")


def levelling():
    from pygnsslab import io
    from pygnsslab.positioning.observables import select_signals

    obs = io.read_rinex_obs(DATA + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
    sig = select_signals(obs, "G", require_phase=True)
    j = list(sig.sats).index("G07")
    code = (sig.code[:, j, 1] - sig.code[:, j, 0]) / Q
    phase = (sig.phase[:, j, 0] - sig.phase[:, j, 1]) / Q
    phase = phase + np.nanmean(code - phase)
    t = np.arange(code.size) / 120.0
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    ax.plot(t, code, ".", color=GREY, ms=4)
    ax.plot(t, phase, color=BLUE)
    ax.text(0.08, 56, "code", color="#5d6872")
    ax.text(0.9, 29.5, "phase, shifted to the mean of the code", color=BLUE)
    ax.set_xlim(0, 3)
    ax.set_xlabel("time [h]")
    ax.set_ylabel("electron content + biases [TECU]")
    fig.tight_layout()
    save(fig, "ch23-levelling")


def calibration():
    from pygnsslab import io, pipeline
    from pygnsslab.models.vmf3 import VMF3Grid
    from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

    cod = DATA + "COD0OPSFIN_20241000000_"
    prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", DATA + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                                  cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", DATA + "igs20_2309_satellites_sample.atx.gz")
    vmf3 = VMF3Grid.read([DATA + "V3GR_20240409.H00_sample.gz", DATA + "V3GR_20240409.H06_sample.gz"], DATA + "orography_ell_1x1_sample.txt.gz")
    obs = io.read_rinex_obs(DATA + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
    uc = ppp_uc(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, attitude=prod.attitude, troposphere=vmf3,
                config=UCPPPConfig(systems="G", mode="static", frequencies=2, iono_noise=0.05))
    s = uc.residuals["ionosphere"][180:240] * 1575.42e6**2 / 40.3082e16
    el = uc.residuals["elevation"][180:240]
    f = 1 / np.sqrt(1 - (6371 / (6371 + 506.7) * np.sin(0.9782 * (np.pi / 2 - el)))**2)
    ok = np.isfinite(s) & (el > np.radians(20))
    v, b = np.linalg.lstsq(np.column_stack([f[ok], np.ones(ok.sum())]), s[ok], rcond=None)[0]
    fig, ax = plt.subplots(figsize=(7.0, 3.7))
    x = np.array([0, 2.05])
    ax.plot(x, b + v * x, color=RED, lw=1.4)
    ax.plot(np.where(ok, f, np.nan), np.where(ok, s, np.nan), color=BLUE, lw=2.6)
    ax.plot(0, b, "o", color=RED, ms=7, clip_on=False, zorder=5)
    ax.annotate(f"receiver bias {b:.0f} TECU", xy=(0.02, b), xytext=(0.12, b - 9), color=RED, arrowprops=dict(arrowstyle="-", color=RED, lw=0.8))
    ax.text(0.05, 53, f"slope of the line:\nvertical content {v:.0f} TECU", color=RED)
    ax.text(1.35, 36, "satellites (one line each)", color=BLUE)
    ax.set_xlim(0, 2.05)
    ax.set_ylim(0, 65)
    ax.set_xlabel("mapping function F (1: zenith, 1.97: elevation 20°)")
    ax.set_ylabel("slant content + bias [TECU]")
    fig.tight_layout()
    save(fig, "ch23-calibration")


def rate():
    rng = np.random.default_rng(11)
    m = np.arange(0, 180.01, 0.5)
    tec = 20 + 5 * np.sin(2 * np.pi * m / 360) + np.cumsum(np.where((m > 60) & (m <= 120), 0.3 * rng.standard_normal(m.size), 0.0))
    rot = np.diff(tec + np.sqrt(2) * 0.0007 / Q * rng.standard_normal(m.size)) / 0.5
    roti = [np.std(rot[i:i + 10]) for i in range(0, rot.size, 10)]
    fig, axes = plt.subplots(3, 1, figsize=(7.0, 5.0), sharex=True)
    axes[0].plot(m, tec, color=BLUE)
    axes[0].set_ylabel("TEC [TECU]")
    axes[1].plot(m[1:], rot, color=GREY, lw=1.0)
    axes[1].set_ylabel("ROT\n[TECU/min]")
    axes[2].step(np.arange(0, 185, 5), np.append(roti, roti[-1]), where="post", color=GREEN)
    axes[2].axhline(0.5, color=RED, ls="--", lw=1.0)
    axes[2].text(178, 0.54, "0.5", color=RED, ha="right", fontsize=9)
    axes[2].set_ylabel("ROTI\n[TECU/min]")
    axes[2].set_ylim(0, 1.0)
    axes[2].set_xlabel("time [min]")
    axes[2].set_xlim(0, 180)
    axes[2].set_xticks(range(0, 181, 30))
    fig.align_ylabels()
    fig.tight_layout()
    save(fig, "ch23-roti")


profile()
levelling()
calibration()
rate()
