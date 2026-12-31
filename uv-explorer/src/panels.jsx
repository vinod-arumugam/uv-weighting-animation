// Image panels with axes, shared by both pages.
import { CELL, P } from './uvsim.js'

const N = P.n
export const HALF = 100 // uv panel shows +/- this many cells

/** Paint a square crop of an N x N array, centred, one canvas pixel per cell. */
export function paint(canvas, size, rgbAt) {
  const ctx = canvas.getContext('2d'), img = ctx.createImageData(size, size), o = (N - size) / 2
  for (let y = 0; y < size; y++) for (let x = 0; x < size; x++) {
    const c = rgbAt(x + o, y + o), k = 4 * (y * size + x)
    img.data[k] = c[0]; img.data[k + 1] = c[1]; img.data[k + 2] = c[2]; img.data[k + 3] = 255
  }
  ctx.putImageData(img, 0, 0)
}

export const angle = (arcmin) => (arcmin < 2 ? `${Math.round(arcmin * 60)}″` : `${arcmin.toFixed(arcmin < 10 ? 1 : 0)}′`)

export const PIX = (P.fovDeg * 60) / N // arcminutes per image pixel
const OFFSET = { step: PIX, x: 'Offset (arcmin)', y: 'Offset (arcmin)' }
export const SKY_AXES = { ...OFFSET, ticks: [-20, 0, 20] }
export const BEAM_AXES = { ...OFFSET, ticks: [-5, 0, 5] }
export const UV_AXES = { step: CELL / 1000, x: 'u (kλ)', y: 'v (kλ)', ticks: [-4, 0, 4] }

export function Panel({ title, note, size, axes, canvasRef, children }) {
  // Zero sits at the centre of pixel size/2, hence the half-pixel shift.
  const at = (v) => `${((v / axes.step + size / 2 + 0.5) / size) * 100}%`
  const text = (v) => String(v).replace('-', '−')
  return (
    <figure>
      <figcaption><b>{title}</b> <span>{note || '\u00a0'}</span></figcaption>
      <div className="frame">
        <span className="yname">{axes.y}</span>
        <div className="yticks" aria-hidden="true">{axes.ticks.map((v) => <span key={v} style={{ bottom: `calc(${at(v)} - ${100 / size}%)` }}>{text(v)}</span>)}</div>
        <div className="plot"><canvas ref={canvasRef} width={size} height={size} role="img" aria-label={note ? `${title}: ${note}` : title} />{children}</div>
        <div className="xticks" aria-hidden="true">{axes.ticks.map((v) => <span key={v} style={{ left: at(v) }}>{text(v)}</span>)}</div>
        <span className="xname">{axes.x}</span>
      </div>
    </figure>
  )
}
