# Uniform, robust and natural weighting

An interactive teaching page that shows how visibility weighting trades noise against resolution in a radio interferometer image.

**[Open the animation](https://vinod-arumugam.github.io/uv-weighting-animation/weighting_interactive.html)**

It runs in the browser with nothing to install. To use it offline, download `weighting_interactive.html` and double-click it. `weighting_animation.gif` is a 21-second loop for slides.

## What it shows

The same noisy visibilities are imaged and CLEANed with different weights. Drag the **Weighting** slider from uniform, through robust −1 to +2 in steps of 0.5, to natural.

| Weighting | Weight of a uv cell | Beam width | Noise | What you see |
|---|---|---|---|---|
| Uniform | The same for every sampled cell | 33″ | 2.43× | The pair splits, but faint emission sinks into the noise |
| Robust +0.5 | In between | 51″ | 1.14× | Clearly narrower beam for a small rise in noise |
| Natural | Number of visibilities in it | 70″ | 1.00× | Faint emission stands out, but the close pair blends |

These numbers belong to this invented array. Other arrays will differ.

- **Dirty image / Cleaned image** switches the last panel, to show what CLEAN removes.
- The curve plots noise against beam width for every weighting. Click it to jump to a point.
- Dashed rings mark two faint sources, detected at about 5σ with natural weighting but only 2σ with uniform.

## A sequence for class

1. Pause and select **Natural**. Switch between the dirty and cleaned images.
2. Ask what happens to the beam if the crowded centre of the uv plane is turned down, then select **Uniform**.
3. Compare the close pair and the ringed sources under each scheme.
4. Drag the slider back and ask which robust value they would choose, and for what science.

## How it works

- Robust weights follow Briggs (1995): w = n / (1 + n f²), where n is the number of visibilities in the cell and f² = (5 × 10^−R)² / (Σn² / Σn).
- Each visibility has the same random noise, so a cell averaging n of them has noise lower by √n. The noise is identical for every weighting.
- CLEAN is Högbom's method: gain 0.1, stopping at 3σ, then restored with a Gaussian fitted to the main lobe.
- The image is in flux per beam. A wider beam collects more extended emission, which is partly why the disc looks brighter with natural weighting.
- The galaxy and the 24-antenna array are invented. They don't represent a real source or telescope.

## Files

| Path | Purpose |
|---|---|
| `weighting_interactive.html` | The finished page, self-contained |
| `weighting_animation.gif` | GIF version for slides |
| `uv-explorer/` | Source of the page (React and Vite). Its `index.html` is blank if opened directly |
| `uv-explorer/src/weighting.json` | Settings: galaxy, noise, robust range, CLEAN, timing and captions |
| `uv-explorer/src/params.json` | Settings: array, field size and colours |
| `make_weighting_gif.py` | Makes the GIF, using a separate NumPy simulation |
| `make_gif.py` | Shared functions that `make_weighting_gif.py` needs |

## Making changes

Edit the settings, then rebuild.

**Page** (needs Node.js 22.13 or later):

```bash
cd uv-explorer
npm install
npm run build
cp dist/index.html ../weighting_interactive.html
```

**GIF** (needs [uv](https://docs.astral.sh/uv/)), run from the top folder:

```bash
uv run make_weighting_gif.py
```

## Credits

Built with the help of Claude.
