# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "matplotlib", "pillow"]
# ///
"""Render the uniform / robust / natural weighting animation as a GIF for slides.

A NumPy version of uv-explorer/src/weightsim.js that reads the same settings,
so it also serves as an independent check on the web page's simulation.

Usage: uv run make_weighting_gif.py [output.gif]
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from make_gif import BG, CELL, FPS, HERE, HOT, INK, N, P, SOFT, colour_map, make_counts, make_sky, save_gif

W = json.loads((HERE / "uv-explorer/src/weighting.json").read_text())
R = W["robust"]
# Uniform, then robust from min to max, then natural.
STOPS = ["uniform", *(R["min"] + k * R["step"] for k in range(round((R["max"] - R["min"]) / R["step"]) + 1)), "natural"]


def random(seed):
    """mulberry32, matching the page's generator so both use identical noise."""
    m32 = 0xFFFFFFFF
    a = seed
    while True:
        a = (a + 0x6D2B79F5) & m32
        t = ((a ^ (a >> 15)) * (1 | a)) & m32
        t = ((t + (((t ^ (t >> 7)) * (61 | t)) & m32)) & m32) ^ t
        yield (t ^ (t >> 14)) / 4294967296


@lru_cache(1)
def model():
    """Sky, visibilities per cell, and noisy cell-averaged visibilities."""
    sky, counts = make_sky(W["sky"]), make_counts()
    vis, rnd = np.fft.fft2(sky), random(W["noise"]["seed"])
    # Averaging n visibilities cuts a cell's noise by sqrt(n). Conjugate cells share it.
    for y, x in np.argwhere(counts > 0):
        cy, cx = -y % N, -x % N
        if cy * N + cx < y * N + x:
            continue
        amp = W["noise"]["sigma"] / np.sqrt(2 * counts[y, x]) * np.sqrt(-2 * np.log(1 - next(rnd)))
        noise = amp * np.exp(2j * np.pi * next(rnd))
        vis[y, x] += noise
        vis[cy, cx] += noise.conjugate()
    return sky, counts, vis


def weights_for(stop, n):
    """Total weight of each uv cell holding n visibilities."""
    if stop == "natural":
        return n.copy()
    if stop == "uniform":
        return (n > 0).astype(float)
    # Briggs (1995): f^2 = (5 * 10^-R)^2 / (sum n^2 / sum n)
    return n / (1 + n * (5 * 10.0**-stop) ** 2 / ((n**2).sum() / n.sum()))


def fit_beam(beam):
    """Elliptical Gaussian fitted to the connected main lobe; returns a, b, c, FWHM."""
    h, m = W["beamFit"]["halfPx"], N // 2
    y, x = np.mgrid[-h : h + 1, -h : h + 1]
    patch = beam[m - h : m + h + 1, m - h : m + h + 1]
    # The 3x3 core always counts: a very narrow beam has too few pixels above the level.
    core = np.maximum(abs(x), abs(y)) <= 1
    above, lobe = (patch > W["beamFit"]["level"]) | core, core
    while True:  # grow from the peak until nothing new is added
        pad = np.pad(lobe, 1)
        grown = above & (lobe | pad[2:, 1:-1] | pad[:-2, 1:-1] | pad[1:-1, 2:] | pad[1:-1, :-2])
        if (grown == lobe).all():
            break
        lobe = grown
    x, y = x[lobe], y[lobe]
    a, b, c = np.linalg.lstsq(np.c_[x * x, x * y, y * y], -np.log(patch[lobe]), rcond=None)[0]
    return a, b, c, 2 * np.sqrt(np.log(2)) / (a * c - b * b / 4) ** 0.25


@lru_cache(None)
def observe(stop):
    """Weights, beam, dirty image, CLEANed image and summary numbers for one stop."""
    _, n, vis = model()
    w = weights_for(stop, n)
    total, on = w.sum(), n > 0
    raw = np.fft.ifft2(w).real * N * N / total  # beam with its peak at pixel 0
    dirty = np.fft.ifft2(w * vis).real * N * N / total
    rms = W["noise"]["sigma"] * np.sqrt((w[on] ** 2 / n[on]).sum()) / total
    beam = np.fft.fftshift(raw)
    a, b, c, fwhm = fit_beam(beam)
    yy, xx = np.mgrid[:N, :N] - N // 2
    sidelobe = abs(beam[np.hypot(xx, yy) >= 1.5 * fwhm]).max()
    # Hogbom CLEAN: tiling the beam lets a slice stand in for a wrapped shift.
    tiled, res, comps, k = np.tile(raw, (2, 2)), dirty.copy(), np.zeros((N, N)), W["clean"]
    for iters in range(k["maxIter"] + 1):
        y, x = divmod(int(np.argmax(abs(res))), N)
        if iters == k["maxIter"] or abs(res[y, x]) < k["thresholdSigma"] * rms:
            break
        g = k["gain"] * res[y, x]
        comps[y, x] += g
        res -= g * tiled[N - y : 2 * N - y, N - x : 2 * N - x]
    gauss = np.fft.ifftshift(np.exp(-(a * xx**2 + b * xx * yy + c * yy**2)))
    image = np.fft.ifft2(np.fft.fft2(comps) * np.fft.fft2(gauss)).real + res
    return dict(w=w, beam=beam, dirty=dirty, image=image, fwhm=fwhm, rms=rms, sidelobe=sidelobe, iters=iters)


def stop_at(t):
    ts = [k["t"] for k in W["timeline"]]
    i = max(1, int(np.searchsorted(ts, t)))
    a, b = W["timeline"][i - 1], W["timeline"][i]
    f = (t - a["t"]) / (b["t"] - a["t"])
    return int(np.floor(a["stop"] + (b["stop"] - a["stop"]) * f * f * (3 - 2 * f) + 0.5))


def render(index):
    stop = STOPS[index]
    o, sky = observe(stop), model()[0]
    if isinstance(stop, str):
        kind = stop
    else:
        kind = "nearNatural" if stop >= 1.5 else "nearUniform" if stop <= -1 else "robust"
    head, text = W["captions"][kind]
    stretch = lambda d: np.sign(d) * np.clip(abs(d), 0, 1) ** P["gamma"]
    d, z, half = W["display"], P["beamZoomPx"] // 2, 100
    with np.errstate(divide="ignore"):
        grey = 0.24 + 0.7 * np.clip(1 + np.log10(o["w"] / o["w"].max()) / d["weightDecades"], 0, 1)
    uv = np.fft.fftshift(np.where(o["w"] > 0, grey, 0.106))
    crop = lambda a, w: a[N // 2 - w : N // 2 + w, N // 2 - w : N // 2 + w]
    pix, cell = P["fovDeg"] * 60 / N, CELL / 1000
    offset = ("Offset (arcmin)", "Offset (arcmin)")
    panels = [
        ("Sky", "simulated galaxy", stretch(sky / d["skyMax"]), pix, 20, offset),
        ("uv weights", "brighter = counts more", crop(uv, half), cell, 4, ("u (kλ)", "v (kλ)")),
        ("Dirty beam", f"centre, {N // (2 * z)}× zoom", stretch(crop(o["beam"], z)), pix, 5, offset),
        ("Cleaned image", "same noisy data", stretch(o["image"] / d["imageMax"]), pix, 20, offset),
    ]
    fig = plt.figure(figsize=(7.2, 8.8), dpi=100, facecolor=BG)
    w, hgt = 0.395, 0.395 * 7.2 / 8.8
    for i, (title, note, data, step, tick, names) in enumerate(panels):
        x, y = 0.09 + (i % 2) * 0.485, 0.500 - (i // 2) * 0.41
        ax = fig.add_axes([x, y, w, hgt])
        m = len(data) // 2  # zero sits at the centre of pixel m, hence the half-pixel shifts
        extent = [v * step for v in (-m - 0.5, m - 0.5, -m + 0.5, m + 0.5)]
        ax.imshow(data, cmap="gray" if i == 1 else colour_map(), vmin=0 if i == 1 else -1, vmax=1, interpolation="bilinear", extent=extent)
        ax.set_xticks([-tick, 0, tick])
        ax.set_yticks([-tick, 0, tick])
        ax.tick_params(colors=SOFT, labelsize=9.5, length=4, pad=2)
        ax.set_xlabel(names[0], color=SOFT, fontsize=10, labelpad=1)
        ax.set_ylabel(names[1], color=SOFT, fontsize=10, labelpad=-3)
        for spine in ax.spines.values():
            spine.set_color("#6d6c69")
        fig.text(x, y + hgt + 0.007, title, color=INK, fontsize=12, weight="bold")
        fig.text(x + w, y + hgt + 0.007, note, color=SOFT, fontsize=10, ha="right")
        if i in (0, 3):
            for fx, fy in W["faint"]:
                ax.add_patch(plt.Circle((fx * pix, -fy * pix), 10 * pix, fill=False, ec=INK, lw=0.9, ls="--"))
    name = stop.capitalize() if isinstance(stop, str) else f"Robust {round(stop, 1) + 0:+.1f}".replace("-", "−").replace("+0.0", "0.0")
    fig.text(0.03, 0.959, head, color=INK, fontsize=18, weight="bold")
    first, rest = text.split(". ", 1)
    fig.text(0.03, 0.912, f"{first}.\n{rest}", color=SOFT, fontsize=10.5, linespacing=1.4)
    fig.text(0.03, 0.876, name, color=HOT, fontsize=12, weight="bold")
    noise = o["rms"] / observe("natural")["rms"]
    fig.text(0.97, 0.876, f"beam width {o['fwhm'] * pix * 60:.0f}″    noise {noise:.2f}× natural", color=INK, fontsize=11, ha="right")
    fig.text(0.5, 0.015, "Simulated. Image in flux per beam, fixed scale. Dashed rings: two faint sources.", color=SOFT, fontsize=9.5, ha="center")
    fig.canvas.draw()
    out = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    return out


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "weighting_animation.gif"
    shown = [stop_at(t) for t in np.arange(0, W["timeline"][-1]["t"], 1 / FPS)]
    # Each stop looks the same whenever it appears, so render it only once.
    with ProcessPoolExecutor(4) as pool:
        frames = dict(zip(set(shown), pool.map(render, set(shown), chunksize=4)))
    save_gif([frames[i] for i in shown], out)


if __name__ == "__main__":
    main()
