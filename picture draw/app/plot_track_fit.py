#!/usr/bin/env python3
"""画单条径迹的拟合结果：数据点、拟合线、±1σ/±2σ 带、pull 条。

读 points.root（class 的输出）和 track_fit.root（拟合输出），挑一个事件里
指定 trackID 的径迹，画两联图：

  上：x - z 散点 + 拟合直线 x = A z + B + 置信带
  下：每个电子的 pull (x - 拟合值)/σ

用法：
    python3 "picture draw/app/plot_track_fit.py" points.root track_fit.root \
        --event 12 --track 1 -o track_fit_example.png
"""

from __future__ import annotations

import argparse
import math

import numpy as np
import ROOT


def read_points(path: str, event: int, track: int):
    f = ROOT.TFile(path)          # 必须留住引用，否则树指针失效
    tree = f.Get("points")
    xs, zs, ys = [], [], []
    for i in range(tree.GetEntries()):
        tree.GetEntry(i)
        if tree.event != event or tree.trackID != track:
            continue
        xs.append(tree.x)
        zs.append(tree.z)
        ys.append(tree.ysrc)
    return f, np.array(xs), np.array(zs), np.array(ys)


def read_fit(path: str, event: int, track: int):
    f = ROOT.TFile(path)
    tree = f.Get("tracks")
    for i in range(tree.GetEntries()):
        tree.GetEntry(i)
        if tree.event != event or tree.trackID != track:
            continue
        row = {name: float(getattr(tree, name)) for name in
               ("A", "B", "sigmaA", "sigmaB", "covAB", "chi2", "ndf",
                "chi2ndf", "pvalue", "bkg", "n")}
        return f, row
    raise SystemExit(f"tracks 树里没有 event={event} trackID={track}")


def main() -> int:
    ap = argparse.ArgumentParser(description="画单条径迹的拟合结果")
    ap.add_argument("points", help="class 的输出 points.root")
    ap.add_argument("fit", help="track fit 的输出 track_fit.root")
    ap.add_argument("-o", "--out", default="track_fit_example.png")
    ap.add_argument("--event", type=int, default=12)
    ap.add_argument("--track", type=int, default=1)
    ap.add_argument("--sigma-read", type=float, default=0.08,
                    help="读出分辨率 [mm]，默认 80 um")
    ap.add_argument("--diffusion", type=float, default=85.0,
                    help="横向扩散系数 [um/sqrt(cm)]，默认 85")
    ap.add_argument("--chip-y", type=float, default=-20.0,
                    help="芯片平面 y [mm]，默认 -20")
    ap.add_argument("--title", default="")
    args = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fp, x, z, ysrc = read_points(args.points, args.event, args.track)
    ff, fit = read_fit(args.fit, args.event, args.track)   # noqa: F841

    # 每个点的误差：读出 80 um + 漂移扩散 D*sqrt(L)，L 要先从 mm 换成 cm
    drift = np.abs(ysrc - args.chip_y)
    sigma = np.sqrt(args.sigma_read ** 2
                    + (args.diffusion * 1e-3) ** 2 * (drift / 10.0))

    A, B = fit["A"], fit["B"]
    # 残差尺度：x 和 z 都有测量误差，残差方差是 sigma^2 * (1 + A^2)
    sigma_r = sigma * math.sqrt(1.0 + A * A)
    zbar = z.mean()
    var_line = (fit["sigmaA"] * (z - zbar)) ** 2 + fit["sigmaB"] ** 2 \
        + 2 * fit["covAB"] * (z - zbar)
    var_line = np.clip(var_line, 0, None)
    band1 = np.sqrt(sigma_r ** 2 + var_line)
    band2 = 2 * band1

    resid = x - (A * z + B)
    pull = resid / sigma_r

    order = np.argsort(z)
    zz = z[order]
    xx = x[order]
    c1 = band1[order]
    c2 = band2[order]
    fitz = np.linspace(z.min(), z.max(), 200)
    fitx = A * fitz + B

    fig, (ax, axp) = plt.subplots(
        2, 1, figsize=(9, 10), gridspec_kw={"height_ratios": [3, 1]})

    ax.fill_between(fitz, A * fitz + B - 2 * np.interp(fitz, zz, c2),
                    A * fitz + B + 2 * np.interp(fitz, zz, c2),
                    color="#f0c9a8", alpha=0.55, lw=0, label="±2σ band")
    ax.fill_between(fitz, A * fitz + B - np.interp(fitz, zz, c1),
                    A * fitz + B + np.interp(fitz, zz, c1),
                    color="#f6b26b", alpha=0.55, lw=0, label="±1σ band")
    ax.plot(fitz, A * fitz + B - 2 * np.interp(fitz, zz, c2), "--",
            color="#e69138", lw=1.0, label="±2σ lines")
    ax.plot(fitz, A * fitz + B + 2 * np.interp(fitz, zz, c2), "--",
            color="#e69138", lw=1.0)
    ax.plot(fitz, A * fitz + B - np.interp(fitz, zz, c1), "-",
            color="#e69138", lw=1.2, label="±1σ lines")
    ax.plot(fitz, A * fitz + B + np.interp(fitz, zz, c1), "-",
            color="#e69138", lw=1.2)
    ax.plot(fitx, fitz, "-", color="#cc0000", lw=2.2, label="fit  x = A z + B")
    ax.plot(xx, zz, "o", ms=3.2, color="#404040", alpha=0.75, label="electrons")

    ax.set_xlabel("x [mm]")
    ax.set_ylabel("z [mm]")
    ax.set_title(args.title or
                 f"event {args.event}, trackID {args.track}: "
                 "fit with ±1σ / ±2σ bands", fontsize=13)
    ax.legend(fontsize=8.5, loc="upper left", ncol=1, frameon=False, markerscale=3)
    ax.grid(alpha=0.25)

    axp.axhspan(-1, 1, color="#f6b26b", alpha=0.35)
    axp.axhspan(-2, -1, color="#fde5cf", alpha=0.6)
    axp.axhspan(1, 2, color="#fde5cf", alpha=0.6)
    for yy, ls in [(1, "-"), (-1, "-"), (2, "--"), (-2, "--"), (3, ":"), (-3, ":")]:
        axp.axhline(yy, color="#e69138", lw=0.9, ls=ls)
    axp.axhline(0, color="#cc0000", lw=1.0)
    axp.plot(zz, pull[order], "o", ms=3.2, color="#404040", alpha=0.75)
    axp.set_ylim(-4.5, 4.5)
    axp.set_xlabel("z [mm]  (same horizontal axis as the main plot)")
    axp.set_ylabel("pull")
    axp.set_title("pull of each electron: vertical axis in units of σ",
                  fontsize=10)
    axp.grid(alpha=0.25)

    inside1 = np.mean(np.abs(pull) < 1)
    inside2 = np.mean(np.abs(pull) < 2)
    inside3 = np.mean(np.abs(pull) < 3)
    fig.text(0.5, 0.035,
             f"n = {len(x)}    A = {A:.6f} ± {fit['sigmaA']:.2e}    "
             f"B = {B:.4f} ± {fit['sigmaB']:.4f} mm    "
             f"chi2/ndf = {fit['chi2ndf']:.3f} (ndf={int(fit['ndf'])})    "
             f"p = {fit['pvalue']:.3f}",
             ha="center", fontsize=9.5)
    fig.text(0.5, 0.012,
             f"pull mean = {pull.mean():+.3f}    pull RMS = {pull.std():.3f}    "
             f"within 1σ: {100 * inside1:.1f}%    within 2σ: {100 * inside2:.1f}%"
             f"    within 3σ: {100 * inside3:.1f}%    "
             f"(residual scale: sigma*sqrt(1+A^2))",
             ha="center", fontsize=9.5)

    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(args.out, dpi=130)
    print(f"[OK] {args.out}  n={len(x)}  A={A:.6f}±{fit['sigmaA']:.2e}  "
          f"chi2/ndf={fit['chi2ndf']:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
