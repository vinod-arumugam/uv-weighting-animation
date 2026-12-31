import { useEffect, useMemo, useRef, useState } from 'react'
import { P, colour } from './uvsim.js'
import { LAST, LENGTH, STOPS, W, createWeightSim, kindOf, stopAt } from './weightsim.js'
import { BEAM_AXES, HALF, PIX, Panel, SKY_AXES, UV_AXES, paint } from './panels.jsx'

const N = P.n
const HALFWAY = STOPS.findIndex((s) => Math.abs(s - 0.5) < 0.01) // the robust button uses R = 0.5
const nameOf = (s) => (typeof s === 'string' ? s[0].toUpperCase() + s.slice(1) : `Robust ${s < -0.01 ? '−' : s > 0.01 ? '+' : ''}${Math.abs(s).toFixed(1)}`)

/** Rings around the two faint sources. */
const Faint = () => (
  <svg viewBox={`-0.5 -0.5 ${N} ${N}`} aria-hidden="true">
    {W.faint.map(([x, y]) => <circle key={x} className="faint" cx={x + N / 2} cy={y + N / 2} r="10" />)}
  </svg>
)

/** Noise against beam size for every stop, with the current one marked. */
function Tradeoff({ stats, index, onPick }) {
  const X = (v) => 44 + ((v - 25) / 50) * 290, Y = (v) => 150 - ((v - 0.8) / 1.8) * 136
  const pt = (s) => [X(s.size), Y(s.noise)]
  const [cx, cy] = pt(stats[index])
  const pick = (e) => {
    const box = e.currentTarget.getBoundingClientRect(), k = 344 / box.width
    const x = (e.clientX - box.left) * k, y = (e.clientY - box.top) * k
    const d = stats.map((s) => Math.hypot(pt(s)[0] - x, pt(s)[1] - y))
    onPick(d.indexOf(Math.min(...d)))
  }
  return (
    <svg id="tradeoff" className="tradeoff" viewBox="0 0 344 190" onClick={pick} role="img"
      aria-label="Curve of noise against beam size. Natural weighting has the lowest noise and widest beam, uniform the highest noise and narrowest beam.">
      {[1, 1.5, 2, 2.5].map((v) => <g key={v}><path className="rule" d={`M44 ${Y(v)}H334`} /><text x="38" y={Y(v) + 4} textAnchor="end">{v}×</text></g>)}
      {[30, 40, 50, 60, 70].map((v) => <text key={v} x={X(v)} y="167" textAnchor="middle">{v}″</text>)}
      <text x="189" y="185" textAnchor="middle">Beam width</text>
      <polyline points={stats.map((s) => pt(s).join()).join(' ')} />
      {stats.map((s, i) => <circle key={i} className="stop" cx={pt(s)[0]} cy={pt(s)[1]} r="3" />)}
      <text className="name" x={X(stats[LAST].size)} y={Y(1) - 12} textAnchor="middle">Natural</text>
      <text className="name" x={X(stats[0].size) + 14} y={Y(stats[0].noise) + 4}>Uniform</text>
      <circle className="dot" cx={cx} cy={cy} r="6" />
    </svg>
  )
}

export default function Weighting({ saved }) {
  const sim = useMemo(createWeightSim, [])
  // Beams are quick, so make them all now. CLEAN is slow and runs in the background.
  const obs = useMemo(() => STOPS.map((s) => sim.observe(s)), [sim])
  const stats = useMemo(() => obs.map((o) => ({ size: o.fit.fwhm * PIX * 60, noise: o.rms / obs[LAST].rms, sidelobe: o.sidelobe })), [obs])
  const cleaned = useRef([]), wanted = useRef(0)
  const [done, setDone] = useState(0)
  const still = window.matchMedia('(prefers-reduced-motion: reduce)').matches
  const [t, setT] = useState(saved.t ?? 0)
  const [manual, setManual] = useState(saved.manual == null ? null : Math.min(saved.manual, LAST)) // slider stop once the viewer takes over
  const [playing, setPlaying] = useState(saved.playing ?? !still)
  const [view, setView] = useState(saved.view ?? 'clean')
  const sky = useRef(), uv = useRef(), beam = useRef(), image = useRef()

  const index = manual ?? stopAt(t)
  const o = obs[index], now = stats[index]
  const ready = view === 'dirty' || !!cleaned.current[index]
  const [head, text] = W.captions[kindOf(STOPS[index])]
  wanted.current = index

  useEffect(() => { window.claude?.hot?.snapshot(() => ({ t, manual, playing, view })) }, [t, manual, playing, view])

  // CLEAN every stop in short slices, always putting the one on screen first.
  useEffect(() => {
    const jobs = new Map()
    let id
    const slice = () => {
      const has = (i) => cleaned.current[i]
      let i = wanted.current
      while (i <= LAST && has(i)) i++
      if (i > LAST) i = STOPS.findIndex((_, j) => !has(j))
      if (i < 0) return
      if (!jobs.has(i)) jobs.set(i, sim.clean(obs[i]))
      const end = performance.now() + 10
      let step
      do step = jobs.get(i).next(); while (!step.done && performance.now() < end)
      if (step.done) { cleaned.current[i] = step.value.image; jobs.delete(i); setDone((d) => d + 1) }
      id = setTimeout(slice, 0)
    }
    id = setTimeout(slice, 0)
    return () => clearTimeout(id)
  }, [sim, obs])

  useEffect(() => {
    if (!playing) return
    let last = performance.now(), id
    const tick = (time) => {
      const dt = Math.min(time - last, 100) / 1000
      last = time
      // Wait for CLEAN to catch up rather than show the wrong image.
      setT((v) => { const next = (v + dt) % LENGTH; return view === 'dirty' || cleaned.current[stopAt(next)] ? next : v })
      id = requestAnimationFrame(tick)
    }
    id = requestAnimationFrame(tick)
    return () => cancelAnimationFrame(id)
  }, [playing, view])
  // While playback waits, ask for the stop it is about to need.
  if (playing) wanted.current = stopAt((t + 0.1) % LENGTH)

  useEffect(() => paint(sky.current, N, (x, y) => colour(sim.sky[y * N + x] / W.display.skyMax)), [sim])
  useEffect(() => {
    paint(beam.current, P.beamZoomPx, (x, y) => colour(o.beam[y * N + x]))
    paint(uv.current, 2 * HALF, (x, y) => {
      const w = o.w[((y + N / 2) % N) * N + ((x + N / 2) % N)] // display order -> FFT order
      if (!w) return [27, 27, 29]
      const g = 62 + 178 * Math.max(0, 1 + Math.log10(w / o.wMax) / W.display.weightDecades)
      return [g, g, g - 4]
    })
  }, [o])
  useEffect(() => {
    const data = view === 'dirty' ? o.dirty : cleaned.current[index]
    if (data) paint(image.current, N, (x, y) => colour(data[y * N + x] / W.display.imageMax))
  }, [o, index, view, ready])

  const take = (i) => { setPlaying(false); setManual(i) }
  const toggle = () => { if (!playing) setManual(null); setPlaying(!playing) }
  const busy = done < STOPS.length

  return (
    <main>
      <header><h1>What visibility weighting does to your image</h1></header>
      <section className="grid">
        <Panel title="Sky" note="simulated galaxy" size={N} axes={SKY_AXES} canvasRef={sky}><Faint /></Panel>
        <Panel title="uv weights" note="brighter = counts more" size={2 * HALF} axes={UV_AXES} canvasRef={uv} />
        <Panel title="Dirty beam" note={`centre, ${N / P.beamZoomPx}× zoom`} size={P.beamZoomPx} axes={BEAM_AXES} canvasRef={beam} />
        <Panel title={view === 'dirty' ? 'Dirty image' : 'Cleaned image'} note={ready ? 'same noisy data' : 'cleaning…'} size={N} axes={SKY_AXES} canvasRef={image}><Faint /></Panel>
        <div className="bar">
          <i style={{ background: `linear-gradient(90deg, ${Array.from({ length: 41 }, (_, k) => `rgb(${colour(Math.sign(k - 20) * ((k - 20) / 20) ** 2)})`)})` }} />
          <p><span>−1</span><span>−0.25</span><span>0</span><span>0.25</span><span>1</span></p>
          <p className="unit">Fraction of full scale. The image is in flux per beam, on one fixed scale. Rings mark two faint sources.</p>
        </div>
      </section>
      <section className="side">
        <div className="caption tall"><h2>{head}</h2><p>{text}</p></div>
        <div className="play">
          <button id="play" onClick={toggle}>{playing ? 'Pause' : 'Play'}</button>
          <input id="time" type="range" aria-label="Animation time" min="0" max={LENGTH - 0.01} step="0.01" value={t}
            onChange={(e) => { setPlaying(false); setManual(null); setT(+e.target.value) }} />
        </div>
        <label htmlFor="weight"><span>Weighting</span><output>{nameOf(STOPS[index])}</output></label>
        <input id="weight" type="range" min="0" max={LAST} step="1" value={index} aria-valuetext={nameOf(STOPS[index])} onChange={(e) => take(+e.target.value)} />
        <div className="scale" aria-hidden="true">
          {STOPS.map((s, i) => <span key={s} style={{ left: `calc(8px + (100% - 16px) * ${i / LAST})` }}>{s === 'uniform' ? 'Uni' : s === 'natural' ? 'Nat' : String(s).replace('-', '−')}</span>)}
        </div>
        <div className="choice" role="group" aria-label="Weighting presets">
          {[['Uniform', 0], ['Robust +0.5', HALFWAY], ['Natural', LAST]].map(([name, i]) => <button key={name} aria-pressed={index === i} onClick={() => take(i)}>{name}</button>)}
        </div>
        <div className="choice" role="group" aria-label="Image shown">
          {[['Dirty image', 'dirty'], ['Cleaned image', 'clean']].map(([name, v]) => <button key={v} aria-pressed={view === v} onClick={() => setView(v)}>{name}</button>)}
        </div>
        <dl className="three">
          <div><dt>Beam width</dt><dd>{Math.round(now.size)}″</dd></div>
          <div><dt>Noise</dt><dd>{now.noise.toFixed(2)}×</dd></div>
          <div><dt>Sidelobes</dt><dd>{Math.round(now.sidelobe * 100)}%</dd></div>
        </dl>
        <h3>Noise, relative to natural</h3>
        <Tradeoff stats={stats} index={index} onPick={take} />
        <p className="foot">Simulated data: an invented 24-antenna array tracking for 12 hours over a 1° field. {busy ? `Cleaning ${done} of ${STOPS.length} images…` : ''}</p>
      </section>
    </main>
  )
}
