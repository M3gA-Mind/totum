import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// The numbers of the program: electrons 4.5 eV below the top of a flat barrier 9 eV high, so
// 4.5 eV short of leaving the metal. Atoms stand 2 angstrom above the surface.
const HBAR = 1.054571817e-34
const ELECTRON = 9.1093837015e-31
const EV = 1.602176634e-19
const HEIGHT = 9
const ENERGY = 4.5
const ATOM = 2
const DECAY = Math.sqrt(2 * ELECTRON * (HEIGHT - ENERGY) * EV) / HBAR / 1e10 // per angstrom

/** The chance to pass the barrier, solved exactly for steep sides, as `wells.tunnelling_chance`. */
function chance(gap: number): number {
  const growth = Math.exp(DECAY * gap)
  const half = (growth - 1 / growth) / 2
  return 1 / (1 + (HEIGHT ** 2 * half ** 2) / (4 * ENERGY * (HEIGHT - ENERGY)))
}

// The program's surface: nine places, with an atom on the third and the seventh.
const SURFACE = [0, 0, 1, 0, 0, 0, 1, 0, 0]

/** How high the surface stands at a share of the way across, in angstrom: rounded atoms. */
function bump(across: number): number {
  const place = across * SURFACE.length
  const site = Math.floor(place)
  if (!SURFACE[site]) return 0
  return ATOM * Math.sin(Math.PI * (place - site)) ** 2
}

const oneIn = (p: number) =>
  `1 in ${Math.round(1 / p).toLocaleString("en", { maximumSignificantDigits: 2 })}`

/** A needle scanning over two atoms, and the current that tells where they are. */
export default function Tunnelling() {
  const [needle, setNeedle] = useState(5)

  const canvas = useCanvas(({ pen, width, height }) => {
    const top = height * 0.08
    const ground = height * 0.6
    const perAngstrom = (ground - height * 0.22) / 8
    const plot = { top: height * 0.75, bottom: height * 0.96 }
    // Chances from 1 in 10 down to 1 in 10 million, ten times smaller at each step.
    const yOf = (p: number) =>
      plot.top + ((-1 - Math.log10(p)) / 6) * (plot.bottom - plot.top)
    const trace: number[] = []
    let falling: { x: number; from: number; to: number; age: number }[] = []
    let last = 0

    function draw(across: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // The surface, with its two atoms.
      pen.fillStyle = INK.blue
      pen.beginPath()
      pen.moveTo(0, height * 0.66)
      for (let x = 0; x <= width; x += 2)
        pen.lineTo(x, ground - bump(x / width) * perAngstrom)
      pen.lineTo(width, height * 0.66)
      pen.fill()
      // The needle, hanging from the scanner.
      const tipX = across * width
      const tipY = ground - needle * perAngstrom
      pen.fillStyle = INK.muted
      pen.fillRect(0, top - 3, width, 3)
      pen.fillStyle = INK.pale
      pen.beginPath()
      pen.moveTo(tipX - 14, top)
      pen.lineTo(tipX + 14, top)
      pen.lineTo(tipX, tipY)
      pen.fill()
      const gap = needle - bump(across)
      pen.fillStyle = INK.muted
      pen.fillText(`gap ${gap.toFixed(1)} Å`, tipX + 10, tipY + 4)
      // Electrons that made it across.
      pen.fillStyle = INK.amber
      for (const e of falling) {
        const y = e.from + (e.age / 0.4) * (e.to - e.from)
        pen.fillRect(e.x - 1.5, y - 1.5, 3, 3)
      }
      // The current so far, on lines ten times apart.
      pen.strokeStyle = INK.faint
      pen.lineWidth = 1
      for (let power = 2; power <= 6; power += 2) {
        pen.beginPath()
        pen.moveTo(0, yOf(10 ** -power))
        pen.lineTo(width, yOf(10 ** -power))
        pen.stroke()
        pen.fillStyle = INK.muted
        pen.fillText(`1 in 10${"⁰¹²³⁴⁵⁶⁷⁸"[power]}`, 4, yOf(10 ** -power) - 3)
      }
      pen.fillText("chance to cross, along the scan", 4, plot.top - 6)
      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.beginPath()
      trace.forEach((p, x) => pen.lineTo(x, yOf(p)))
      pen.stroke()
    }

    if (stillOnly()) {
      for (let x = 0; x < width; x++)
        trace.push(chance(needle - bump(x / width)))
      return draw(SURFACE.indexOf(1) / SURFACE.length + 0.5 / SURFACE.length)
    }
    // Across in eight seconds, then again from the left.
    return animate((seconds) => {
      const across = (seconds / 8) % 1
      const dt = Math.min(seconds - last, 0.1)
      last = seconds
      if (trace.length > across * width + 1) trace.length = 0
      while (trace.length <= across * width)
        trace.push(chance(needle - bump(trace.length / width)))
      // Each electron that crosses is drawn, at a rate that is the chance times 2500 a second.
      const crossing = chance(needle - bump(across)) * 2500 * dt
      const from = ground - needle * perAngstrom
      const to = ground - bump(across) * perAngstrom
      for (let i = 0; i < Math.floor(crossing) + 1; i++)
        if (Math.random() < Math.min(1, crossing - i))
          falling.push({ x: across * width, from, to, age: 0 })
      falling = falling.filter((e) => (e.age += dt) < 0.4)
      draw(across)
    })
  }, needle)

  const over = chance(needle - ATOM)
  const beside = chance(needle)
  return (
    <Stage
      canvas={canvas}
      label={`A needle ${needle.toFixed(1)} angstrom above a surface scans over two atoms. Over an atom ${oneIn(over)} electrons cross the gap, beside one ${oneIn(beside)}.`}
      controls={
        <Slider
          label="Needle height"
          value={needle}
          min={4}
          max={8}
          step={0.1}
          onChange={setNeedle}
          shown={`${needle.toFixed(1)} Å`}
        />
      }
      readout={`over an atom ${oneIn(over)} cross, beside it ${oneIn(beside)}`}
    />
  )
}
