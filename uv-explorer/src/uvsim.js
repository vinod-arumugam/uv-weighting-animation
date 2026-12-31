// Interferometer toy model: sky -> visibilities -> uv mask -> dirty image.
import P from './params.json'

export { P }
const N = P.n
const RAD = Math.PI / 180
export const CELL = 1 / (P.fovDeg * RAD) // size of one uv cell, in wavelengths
export const ARCMIN = 60 / RAD // radians -> arcminutes

// Signed frequency of FFT bin i (0..N/2-1, then -N/2..-1).
export const freq = (i) => (i < N / 2 ? i : i - N)

/** In-place radix-2 FFT of one line of length N. sign -1 = forward, +1 = inverse. */
function fftLine(re, im, off, stride, sign) {
  // Bit-reversal reordering, so the butterflies below can work in place.
  for (let i = 1, j = 0; i < N; i++) {
    let bit = N >> 1
    for (; j & bit; bit >>= 1) j ^= bit
    j ^= bit
    if (i < j) {
      const a = off + i * stride, b = off + j * stride
      let t = re[a]; re[a] = re[b]; re[b] = t
      t = im[a]; im[a] = im[b]; im[b] = t
    }
  }
  for (let len = 2; len <= N; len *= 2) {
    const half = len / 2
    for (let k = 0; k < half; k++) {
      const ang = (sign * 2 * Math.PI * k) / len
      const wr = Math.cos(ang), wi = Math.sin(ang)
      for (let i = k; i < N; i += len) {
        const a = off + i * stride, b = a + half * stride
        const xr = re[b] * wr - im[b] * wi, xi = re[b] * wi + im[b] * wr
        re[b] = re[a] - xr; im[b] = im[a] - xi
        re[a] += xr; im[a] += xi
      }
    }
  }
}

export function fft2(re, im, sign) {
  for (let y = 0; y < N; y++) fftLine(re, im, y * N, 1, sign)
  for (let x = 0; x < N; x++) fftLine(re, im, x, N, sign)
}

/** Simulated galaxy: inclined exponential disc, two spiral arms, bulge, compact sources. */
export function makeSky(s = P.sky) {
  const out = new Float64Array(N * N)
  const c = Math.cos(s.paDeg * RAD), d = Math.sin(s.paDeg * RAD)
  const ci = Math.cos(s.inclDeg * RAD), tp = Math.tan(s.armPitchDeg * RAD)
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    const dx = x - N / 2, dy = y - N / 2
    // Rotate to the disc axes, then stretch the minor axis to undo the inclination.
    const a = dx * c + dy * d, b = (-dx * d + dy * c) / ci
    const r = Math.hypot(a, b), th = Math.atan2(b, a)
    const arms = 1 + s.armContrast * Math.cos(2 * (th - Math.log((r + 1) / 5) / tp))
    let v = s.discPeak * Math.exp(-r / s.scalePx) * arms
    v += s.bulgePeak * Math.exp(-(r * r) / (2 * s.bulgeSigmaPx ** 2))
    for (const [px, py, peak] of s.points)
      v += peak * Math.exp(-((dx - px) ** 2 + (dy - py) ** 2) / (2 * s.pointSigmaPx ** 2))
    out[y * N + x] = v
  }
  return out
}

/** Grid the Earth-rotation tracks of the invented array: visibilities per uv cell. */
export function makeCounts() {
  const A = P.array, ants = []
  for (let k = 0; k < A.arms; k++) for (let i = 0; i < A.perArm; i++) {
    const r = A.rMinLambda * (A.rMaxLambda / A.rMinLambda) ** (i / (A.perArm - 1))
    const th = ((k * 360) / A.arms + i * A.twistDeg) * RAD
    ants.push([r * Math.cos(th), r * Math.sin(th)]) // east, north
  }
  const counts = new Float64Array(N * N)
  const sL = Math.sin(A.latDeg * RAD), cL = Math.cos(A.latDeg * RAD)
  const sD = Math.sin(A.decDeg * RAD), cD = Math.cos(A.decDeg * RAD)
  for (let p = 0; p < ants.length; p++) for (let q = p + 1; q < ants.length; q++) {
    const E = ants[q][0] - ants[p][0], No = ants[q][1] - ants[p][1]
    const X = -No * sL, Y = E, Z = No * cL // equatorial baseline components
    for (let t = 0; t < A.steps; t++) {
      const H = ((t / (A.steps - 1) - 0.5) * A.hours * 15) * RAD
      const u = X * Math.sin(H) + Y * Math.cos(H)
      const v = -X * sD * Math.cos(H) + Y * sD * Math.sin(H) + Z * cD
      const iu = Math.floor(u / CELL + 0.5), iv = Math.floor(v / CELL + 0.5)
      if (Math.max(Math.abs(iu), Math.abs(iv)) >= N / 2) continue
      // The sky is real, so V(-u,-v) = conj V(u,v): each sample fills two cells.
      counts[((iv + N) % N) * N + ((iu + N) % N)]++
      counts[((N - iv) % N) * N + ((N - iu) % N)]++
    }
  }
  counts[0] = 0 // zero spacing: two dishes can never sit on the same spot
  return counts
}

/** 1 where at least one baseline samples a cell. */
export const makeCoverage = () => Uint8Array.from(makeCounts(), (c) => (c > 0 ? 1 : 0))

export function createSim() {
  const sky = makeSky(), cov = makeCoverage()
  const vr = Float64Array.from(sky), vi = new Float64Array(N * N)
  fft2(vr, vi, -1)
  const radius = new Float64Array(N * N) // baseline length of each cell, in wavelengths
  let shortest = Infinity, longest = 0
  for (let i = 0; i < N * N; i++) {
    radius[i] = Math.hypot(freq(i % N), freq(Math.floor(i / N))) * CELL
    if (cov[i]) { shortest = Math.min(shortest, radius[i]); longest = Math.max(longest, radius[i]) }
  }
  const re = new Float64Array(N * N), im = new Float64Array(N * N)

  /** Dirty image and beam using only baselines with lo <= |uv| <= hi. */
  function observe(lo, hi) {
    let count = 0
    for (let i = 0; i < N * N; i++) {
      const m = cov[i] && radius[i] >= lo && radius[i] <= hi ? 1 : 0
      count += m
      // Image and beam are both real, so one inverse FFT of (mask*V + i*mask)
      // returns the image in the real part and the beam in the imaginary part.
      re[i] = m * vr[i]
      im[i] = m * (vi[i] + 1)
    }
    fft2(re, im, 1)
    const image = new Float64Array(N * N), beam = new Float64Array(N * N)
    for (let i = 0; i < N * N; i++) {
      image[i] = re[i] / (N * N)
      // Beam peaks at pixel 0; shift it to the centre and scale the peak to 1.
      const x = (i % N + N / 2) % N, y = (Math.floor(i / N) + N / 2) % N
      beam[y * N + x] = im[i] / Math.max(count, 1)
    }
    return { image, beam, count }
  }
  return { sky, cov, radius, shortest, longest, observe }
}

const ease = (x) => x * x * (3 - 2 * x)
/** Slider progress (0..1) -> baseline limits. Quadratic / geometric so change looks even. */
export const shortAt = (s) => P.limits.shortMax * s * s
export const longAt = (l) => P.limits.longMax * (P.limits.longMin / P.limits.longMax) ** l
export const DURATION = P.timeline.at(-1).t

export function stateAt(t) {
  const K = P.timeline
  const i = Math.max(1, K.findIndex((k) => k.t >= t))
  const a = K[i - 1], b = K[i], f = ease((t - a.t) / (b.t - a.t))
  return { s: a.s + (b.s - a.s) * f, l: a.l + (b.l - a.l) * f }
}
export const phaseOf = (s, l) => (s > 0.08 ? (l > 0.05 ? 'both' : 'short') : l > 0.05 ? 'long' : 'full')

/** 0..255 lookup for each sign: dark grey at zero, blue below, orange above. */
const ramp = (stops) => {
  const rgb = stops.map((h) => [1, 3, 5].map((k) => parseInt(h.slice(k, k + 2), 16)))
  return Array.from({ length: 256 }, (_, i) => {
    const x = (i / 255) * (rgb.length - 1), k = Math.min(Math.floor(x), rgb.length - 2)
    return rgb[k].map((c, j) => Math.round(c + (rgb[k + 1][j] - c) * (x - k)))
  })
}
const POS = ramp(P.colours.positive), NEG = ramp(P.colours.negative)
export const colour = (v) =>
  (v < 0 ? NEG : POS)[Math.round(255 * Math.min(1, Math.abs(v)) ** P.gamma)]
