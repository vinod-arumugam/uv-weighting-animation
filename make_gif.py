# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "matplotlib", "pillow"]
# ///
"""Render the four-panel uv-coverage animation as a GIF for slides.

A NumPy version of uv-explorer/src/uvsim.js that reads the same params.json,
so it also serves as an independent check on the web page's simulation.

Usage: uv run make_gif.py [output.gif]
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

HERE = Path(__file__).resolve().parent
P = json.loads((HERE / "uv-explorer/src/params.json").read_text())
N = P["n"]
CELL = 1 / np.radians(P["fovDeg"])  # one uv cell, in wavelengths
FPS = 10
BG, INK, SOFT, HOT = "#111113", "#f1f0ec", "#b5b4ae", "#ee7a4a"


def colour_map():
    """Blue for negative, dark at zero, orange for positive."""
    c = P["colours"]
    return LinearSegmentedColormap.from_list("div", c["negative"][::-1] + c["positive"][1:], 512)


def make_sky(s=P["sky"]):
    """Inclined exponential disc with spiral arms, a bulge and compact sources."""
    dy, dx = np.mgrid[:N, :N] - N / 2
    pa = np.radians(s["paDeg"])
    a = dx * np.cos(pa) + dy * np.sin(pa)
    b = (-dx * np.sin(pa) + dy * np.cos(pa)) / np.cos(np.radians(s["inclDeg"]))
    r, th = np.hypot(a, b), np.arctan2(b, a)
    wind = np.log((r + 1) / 5) / np.tan(np.radians(s["armPitchDeg"]))
    sky = s["discPeak"] * np.exp(-r / s["scalePx"]) * (1 + s["armContrast"] * np.cos(2 * (th - wind)))
    sky += s["bulgePeak"] * np.exp(-(r**2) / (2 * s["bulgeSigmaPx"] ** 2))
    for px, py, peak in s["points"]:
        sky += peak * np.exp(-((dx - px) ** 2 + (dy - py) ** 2) / (2 * s["pointSigmaPx"] ** 2))
    return sky


def make_counts():
    """Grid the Earth-rotation tracks (FFT order): visibilities per uv cell."""
    a = P["array"]
    k, i = np.divmod(np.arange(a["arms"] * a["perArm"]), a["perArm"])
    r = a["rMinLambda"] * (a["rMaxLambda"] / a["rMinLambda"]) ** (i / (a["perArm"] - 1))
    th = np.radians(k * 360 / a["arms"] + i * a["twistDeg"])
    p, q = np.triu_indices(len(r), 1)
    east = (r * np.cos(th))[q] - (r * np.cos(th))[p]
    north = (r * np.sin(th))[q] - (r * np.sin(th))[p]
    lat, dec = np.radians(a["latDeg"]), np.radians(a["decDeg"])
    x, y, z = (c[:, None] for c in (-north * np.sin(lat), east, north * np.cos(lat)))
    h = np.radians(np.linspace(-0.5, 0.5, a["steps"]) * a["hours"] * 15)
    u = x * np.sin(h) + y * np.cos(h)
    v = -x * np.sin(dec) * np.cos(h) + y * np.sin(dec) * np.sin(h) + z * np.cos(dec)
    iu, iv = (np.floor(w / CELL + 0.5).astype(int).ravel() for w in (u, v))
    ok = np.maximum(abs(iu), abs(iv)) < N / 2
    iu, iv = iu[ok], iv[ok]
    counts = np.zeros((N, N))
    np.add.at(counts, (iv, iu), 1)
    np.add.at(counts, (-iv, -iu), 1)  # real sky: V(-u,-v) = conj V(u,v)
    counts[0, 0] = 0  # zero spacing is never measured
    return counts


def make_coverage():
    """True where at least one baseline samples a cell."""
    return make_counts() > 0


@lru_cache(1)
def model():
    sky, cov = make_sky(), make_coverage()
    f = np.fft.fftfreq(N, 1 / N) * CELL
    return sky, cov, np.hypot(*np.meshgrid(f, f)), np.fft.fft2(sky)


def observe(lo, hi):
    """Dirty image, centred peak-1 beam and mask for lo <= |uv| <= hi."""
    _, cov, radius, vis = model()
    mask = cov & (radius >= lo) & (radius <= hi)
    image = np.fft.ifft2(vis * mask).real
    beam = np.fft.fftshift(np.fft.ifft2(mask).real) * N * N / max(mask.sum(), 1)
    return image, beam, mask


def state_at(t):
    """Eased progress of the short and long cuts at time t."""
    ts = [k["t"] for k in P["timeline"]]
    i = max(1, int(np.searchsorted(ts, t)))
    a, b = P["timeline"][i - 1], P["timeline"][i]
    f = (t - a["t"]) / (b["t"] - a["t"])
    f = f * f * (3 - 2 * f)
    return a["s"] + (b["s"] - a["s"]) * f, a["l"] + (b["l"] - a["l"]) * f


def limits(s, l):
    m = P["limits"]
    return m["shortMax"] * s * s, m["longMax"] * (m["longMin"] / m["longMax"]) ** l


def angle(wavelengths):
    a = np.degrees(1 / wavelengths) * 60
    return f"{a * 60:.0f}″" if a < 2 else f"{a:.1f}′" if a < 10 else f"{a:.0f}′"


def render(t):
    sky, cov, radius, _ = model()
    s, l = state_at(t)
    lo, hi = limits(s, l)
    image, beam, mask = observe(lo, hi)
    phase = ("both" if l > 0.05 else "short") if s > 0.08 else ("long" if l > 0.05 else "full")
    head, text = P["captions"][phase]
    cmap = colour_map()
    stretch = lambda d: np.sign(d) * np.clip(abs(d), 0, 1) ** P["gamma"]

    fig = plt.figure(figsize=(7.2, 8.6), dpi=100, facecolor=BG)
    z, half = P["beamZoomPx"] // 2, 100
    uv = np.fft.fftshift(np.where(mask, 0.88, np.where(cov, 0.23, 0.106)))
    crop = lambda d, w: d[N // 2 - w : N // 2 + w, N // 2 - w : N // 2 + w]
    pix, cell = P["fovDeg"] * 60 / N, CELL / 1000  # arcmin per pixel, kλ per uv cell
    offset = ("Offset (arcmin)", "Offset (arcmin)")
    # title, note, data, axis units per pixel, tick values, axis names
    panels = [
        ("Sky", "simulated galaxy", stretch(sky), pix, 20, offset),
        ("uv coverage", "", crop(uv, half), cell, 4, ("u (kλ)", "v (kλ)")),
        ("Dirty beam", f"centre, {N // (2 * z)}× zoom", stretch(crop(beam, z)), pix, 5, offset),
        ("Dirty image", "what you recover", stretch(image), pix, 20, offset),
    ]
    w, hgt = 0.395, 0.395 * 7.2 / 8.6
    for i, (title, note, data, step, tick, names) in enumerate(panels):
        x, y = 0.09 + (i % 2) * 0.485, 0.520 - (i // 2) * 0.42
        ax = fig.add_axes([x, y, w, hgt])
        grey = i == 1
        # Zero sits at the centre of pixel m, hence the half-pixel shifts.
        m = len(data) // 2
        extent = [v * step for v in (-m - 0.5, m - 0.5, -m + 0.5, m + 0.5)]
        ax.imshow(data, cmap="gray" if grey else cmap, vmin=0 if grey else -1, vmax=1, interpolation="bilinear", extent=extent)
        ax.set_xticks([-tick, 0, tick])
        ax.set_yticks([-tick, 0, tick])
        ax.tick_params(colors=SOFT, labelsize=9.5, length=4, pad=2)
        ax.set_xlabel(names[0], color=SOFT, fontsize=10, labelpad=1)
        ax.set_ylabel(names[1], color=SOFT, fontsize=10, labelpad=-3)
        for spine in ax.spines.values():
            spine.set_color("#6d6c69")
        fig.text(x, y + hgt + 0.007, title, color=INK, fontsize=12, weight="bold")
        fig.text(x + w, y + hgt + 0.007, note, color=SOFT, fontsize=10, ha="right")
        if grey:
            for r, on in ((lo, s > 0), (hi, l > 0)):
                if on:
                    ax.add_patch(plt.Circle((0, 0), r / 1000, fill=False, ec=HOT, lw=1.5))
    fig.text(0.03, 0.957, head, color=INK, fontsize=18, weight="bold")
    fig.text(0.03, 0.927, text, color=SOFT, fontsize=10.5)
    used = radius[mask]
    fig.text(0.03, 0.895, f"Baselines {used.min():,.0f}–{used.max():,.0f} λ", color=INK, fontsize=11)
    fig.text(0.97, 0.895, f"finest detail ≈ {angle(used.max())}    largest structure ≈ {angle(used.min())}", color=INK, fontsize=11, ha="right")
    fig.text(0.5, 0.017, "Simulated, noise-free, no CLEAN. Orange: positive, blue: negative.", color=SOFT, fontsize=9.5, ha="center")
    fig.canvas.draw()
    out = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    return out


def save_gif(frames, out):
    # One palette for all frames, so colours do not flicker: the image colour map
    # in even steps (avoids banding), then greys for the uv panel and the text.
    ramp = colour_map()(np.linspace(0, 1, 216))[:, :3] * 255
    greys = np.linspace((17, 17, 19), (241, 240, 236), 40)
    palette = Image.new("P", (1, 1))
    palette.putpalette(np.concatenate([ramp, greys]).round().astype(np.uint8).tobytes())
    gif = [Image.fromarray(f).quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    gif[0].save(out, save_all=True, append_images=gif[1:], duration=1000 // FPS, loop=0, optimize=False)
    print(f"{out.name}: {len(gif)} frames, {out.stat().st_size / 1e6:.1f} MB")


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "uv_coverage_animation.gif"
    times = np.arange(0, P["timeline"][-1]["t"], 1 / FPS)
    with ProcessPoolExecutor(4) as pool:
        frames = list(pool.map(render, times, chunksize=8))
    save_gif(frames, out)


if __name__ == "__main__":
    main()
