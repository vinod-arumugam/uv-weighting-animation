// Imaging weights and CLEAN: the same visibilities, weighted three ways.
import W from './weighting.json'
import { P, fft2, freq, makeCounts, makeSky } from './uvsim.js'

export { W }
const N = P.n, NN = N * N

// Slider stops, left to right: uniform, robust from min to max, natural.
const steps = Math.round((W.robust.max - W.robust.min) / W.robust.step)
export const STOPS = ['uniform', ...Array.from({ length: steps + 1 }, (_, k) => W.robust.min + k * W.robust.step), 'natural']
export const LAST = STOPS.length - 1

/** Small seeded generator (mulberry32), easy to repeat exactly in Python. */
function random(seed) {
  let a = seed
  return () => {
    a = (a + 0x6d2b79f5) | 0
    let t = Math.imul(a ^ (a >>> 15), 1 | a)
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
}

/** Total weight of each uv cell, given how many visibilities fell in it. */
export function weightsFor(stop, counts) {
  if (stop === 'natural') return Float64Array.from(counts)
  if (stop === 'uniform') return Float64Array.from(counts, (c) => (c > 0 ? 1 : 0))
  // Briggs (1995): w = n / (1 + n f^2), with f^2 = (5 * 10^-R)^2 / (sum n^2 / sum n).
  let sum = 0, sq = 0
  for (const c of counts) { sum += c; sq += c * c }
  const f2 = (5 * 10 ** -stop) ** 2 / (sq / sum)
  return Float64Array.from(counts, (c) => c / (1 + c * f2))
}

/** Fit an elliptical Gaussian to the main lobe: ln B = -(a x^2 + b xy + c y^2). */
function fitBeam(beam) {
  const { level, halfPx: H } = W.beamFit, m = N / 2
  const at = (x, y) => beam[(y + m) * N + x + m]
  // Flood fill from the peak, so sidelobes above the level are not included. The
  // 3x3 core always counts: a very narrow beam has too few pixels above the level.
  const seen = new Set(['0,0']), todo = [[0, 0]], M = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
  while (todo.length) {
    const [x, y] = todo.pop(), f = [x * x, x * y, y * y, -Math.log(at(x, y))]
    for (let r = 0; r < 3; r++) for (let c = 0; c < 4; c++) M[r][c] += f[r] * f[c] // normal equations
    for (const [i, j] of [[x + 1, y], [x - 1, y], [x, y + 1], [x, y - 1]]) {
      const key = `${i},${j}`
      if (Math.max(Math.abs(i), Math.abs(j)) <= H && !seen.has(key) && (at(i, j) > level || Math.max(Math.abs(i), Math.abs(j)) <= 1)) { seen.add(key); todo.push([i, j]) }
    }
  }
  // Gauss-Jordan elimination of the 3x3 system.
  for (let p = 0; p < 3; p++) for (let r = 0; r < 3; r++) if (r !== p) {
    const k = M[r][p] / M[p][p]
    for (let c = p; c < 4; c++) M[r][c] -= k * M[p][c]
  }
  const [a, b, c] = M.map((row, i) => row[3] / row[i])
  // Geometric-mean width: the determinant is the product of the two axes.
  const fwhm = 2 * Math.sqrt(Math.LN2) / (a * c - (b * b) / 4) ** 0.25
  return { a, b, c, fwhm }
}

/** Subtract g x the beam centred on (px, py) and return the next peak, in one pass. */
function subtract(res, tiled, g, px, py) {
  const oy = (N + N / 2 - py) % N, ox = (N + N / 2 - px) % N
  let best = 0, k = 0
  for (let y = 0; y < N; y++) {
    const row = y * N, brow = (y + oy) * 2 * N + ox
    for (let x = 0; x < N; x++) {
      const v = res[row + x] - g * tiled[brow + x], a = Math.abs(v)
      res[row + x] = v
      if (a > best) { best = a; k = row + x }
    }
  }
  return k
}

export function createWeightSim() {
  const sky = makeSky(W.sky), counts = makeCounts()
  const vr = Float64Array.from(sky), vi = new Float64Array(NN)
  fft2(vr, vi, -1)
  // Averaging n visibilities cuts a cell's noise by sqrt(n). Conjugate cells share it.
  const rnd = random(W.noise.seed), sigma = W.noise.sigma
  for (let i = 0; i < NN; i++) {
    const j = ((N - Math.floor(i / N)) % N) * N + ((N - (i % N)) % N)
    if (!counts[i] || j < i) continue
    const amp = (sigma / Math.sqrt(2 * counts[i])) * Math.sqrt(-2 * Math.log(1 - rnd())), ph = 2 * Math.PI * rnd()
    const nr = amp * Math.cos(ph), ni = amp * Math.sin(ph)
    vr[i] += nr; vi[i] += ni; vr[j] += nr; vi[j] -= ni
  }

  /** Weights, centred peak-1 dirty beam, dirty image and thermal noise for one stop. */
  function observe(stop) {
    const w = weightsFor(stop, counts), re = new Float64Array(NN), im = new Float64Array(NN)
    let sum = 0, varSum = 0
    for (let i = 0; i < NN; i++) if (w[i]) {
      sum += w[i]; varSum += (w[i] * w[i]) / counts[i]
      // Image and beam are real, so one FFT returns both (real and imaginary parts).
      re[i] = w[i] * vr[i]; im[i] = w[i] * (vi[i] + 1)
    }
    fft2(re, im, 1)
    const dirty = new Float64Array(NN), beam = new Float64Array(NN)
    for (let i = 0; i < NN; i++) {
      dirty[i] = re[i] / sum
      beam[((Math.floor(i / N) + N / 2) % N) * N + ((i % N + N / 2) % N)] = im[i] / sum
    }
    const fit = fitBeam(beam)
    let sidelobe = 0
    for (let i = 0; i < NN; i++)
      if (Math.hypot(i % N - N / 2, Math.floor(i / N) - N / 2) >= 1.5 * fit.fwhm) sidelobe = Math.max(sidelobe, Math.abs(beam[i]))
    return { w, wMax: w.reduce((a, b) => Math.max(a, b)), beam, dirty, fit, rms: (sigma * Math.sqrt(varSum)) / sum, sidelobe }
  }

  /** Hogbom CLEAN. A generator, so the page can spread the work over many frames. */
  function* clean({ beam, dirty, fit, rms }) {
    const { gain, thresholdSigma, maxIter } = W.clean
    const res = Float64Array.from(dirty), model = new Float64Array(NN)
    // The FFT image wraps at its edges. Tiling the beam 2x2 turns every wrapped
    // shift into a plain offset, which keeps the inner loop fast.
    const T = 2 * N, tiled = new Float64Array(T * T)
    for (let y = 0; y < T; y++) for (let x = 0; x < T; x++) tiled[y * T + x] = beam[(y % N) * N + (x % N)]
    const peakOf = () => { let k = 0, m = 0; for (let i = 0; i < NN; i++) { const v = Math.abs(res[i]); if (v > m) { m = v; k = i } } return k }
    let k = peakOf(), iter = 0
    for (; iter < maxIter && Math.abs(res[k]) >= thresholdSigma * rms; iter++) {
      const g = gain * res[k], py = Math.floor(k / N), px = k % N
      model[k] += g
      k = subtract(res, tiled, g, px, py)
      if (iter % 60 === 59) yield
    }
    // Restore: components convolved with the fitted Gaussian, plus what is left.
    // The Gaussian is real and symmetric, so its transform is real too.
    const gr = new Float64Array(NN), gi = new Float64Array(NN), mi = new Float64Array(NN)
    for (let i = 0; i < NN; i++) {
      const x = freq(i % N), y = freq(Math.floor(i / N))
      gr[i] = Math.exp(-(fit.a * x * x + fit.b * x * y + fit.c * y * y))
    }
    fft2(gr, gi, -1); fft2(model, mi, -1)
    for (let i = 0; i < NN; i++) {
      const r = model[i] * gr[i] - mi[i] * gi[i]
      mi[i] = model[i] * gi[i] + mi[i] * gr[i]; model[i] = r
    }
    fft2(model, mi, 1)
    return { image: Float32Array.from(model, (v, i) => v / NN + res[i]), iter }
  }
  return { sky, counts, observe, clean }
}

const ease = (x) => x * x * (3 - 2 * x)
export const LENGTH = W.timeline.at(-1).t
export function stopAt(t) {
  const K = W.timeline, i = Math.max(1, K.findIndex((k) => k.t >= t)), a = K[i - 1], b = K[i]
  return Math.round(a.stop + (b.stop - a.stop) * ease((t - a.t) / (b.t - a.t)))
}
/** Which caption fits: robust values near either end behave much like that end. */
export const kindOf = (stop) => (typeof stop === 'string' ? stop : stop >= 1.5 ? 'nearNatural' : stop <= -1 ? 'nearUniform' : 'robust')
