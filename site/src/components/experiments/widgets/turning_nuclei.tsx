import { useRef, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// The paper's worked example (Rabi and others, Phys. Rev. 55, 526, 1939), as in the program: a
// nucleus of 1 nuclear magneton and spin 1/2, a wave of 10 gauss tuned to 1000 gauss, at 1 km/s.
const MAGNETON = 5.0507837461e-27
const PLANCK = 6.62607015e-34
const TUNED = 1000 // gauss
const WAVE = 10 // gauss
const SPEED = 1000 // metres a second
/** How often the nuclei circle in this field, in hertz: two magnetons times the field over h. */
const circling = (gauss: number) => (2 * MAGNETON * gauss * 1e-4) / PLANCK
const DRIVE = (2 * MAGNETON * WAVE * 1e-4) / (2 * (PLANCK / (2 * Math.PI)))
const PULSE = Math.PI / DRIVE // the wave is just long enough to turn a nucleus over

/** The chance that the wave turns a nucleus over, if the field is this many gauss (Rabi). */
function flipped(gauss: number): number {
  const off = 2 * Math.PI * (circling(gauss) - circling(TUNED))
  const whole = Math.hypot(DRIVE, off)
  return (DRIVE / whole) ** 2 * Math.sin((whole * PULSE) / 2) ** 2
}

/** A molecule in the beam. `counts` is false for those sent before the field last changed. */
type Molecule = {
  x: number
  turns: boolean | null
  spin: number
  counts: boolean
}

/** A beam of molecules through two magnets, and a radio wave that turns their nuclei over. */
export default function TurningNuclei() {
  const [gauss, setGauss] = useState(994)
  const field = useRef(gauss)
  const fresh = useRef(false)
  const [counted, setCounted] = useState({ reached: 0, all: 0 })

  const canvas = useCanvas(({ pen, width, height }) => {
    const axis = height * 0.36
    const bend = height * 0.14
    const at = { a: 0.1, a1: 0.32, c: 0.38, c1: 0.62, b: 0.68, b1: 0.9 }
    const plot = {
      left: 40,
      right: width - 12,
      top: height * 0.7,
      bottom: height * 0.93,
    }
    const xOf = (g: number) =>
      plot.left + ((g - 985) / 30) * (plot.right - plot.left)
    const yOf = (share: number) =>
      plot.bottom - share * (plot.bottom - plot.top)
    let molecules: Molecule[] = []
    let recent: boolean[] = []
    let last = 0
    let owed = 0

    /** Where a molecule flies: bent out by magnet A, and back in by B unless it was turned. */
    function heightAt(x: number, turns: boolean | null): number {
      const arch = Math.sin(
        Math.PI * Math.min(1, Math.max(0, (x - 0.04) / 0.92))
      )
      const past = Math.max(0, (x - at.b) / (at.b1 - at.b))
      return (
        axis -
        bend * arch -
        (turns ? bend * (past < 1 ? past * past : 2 * past - 1) : 0)
      )
    }

    function draw() {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.faint
      for (const [from, to] of [
        [at.a, at.a1],
        [at.b, at.b1],
      ]) {
        pen.fillRect(from * width, axis - bend * 1.9, (to - from) * width, 10)
        pen.fillRect(from * width, axis + bend * 0.6, (to - from) * width, 10)
      }
      pen.fillRect(at.c * width, axis - bend * 1.9, (at.c1 - at.c) * width, 4)
      pen.fillRect(
        at.c * width,
        axis + bend * 0.6 + 6,
        (at.c1 - at.c) * width,
        4
      )
      pen.strokeStyle = INK.violet
      pen.beginPath()
      for (let x = at.c * width; x <= at.c1 * width; x += 2)
        pen.lineTo(x, axis - bend * 1.6 + 4 * Math.sin(x / 3))
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.fillText("A", at.a * width, axis - bend * 1.9 - 6)
      pen.fillText("B", at.b * width, axis - bend * 1.9 - 6)
      pen.fillText(
        `wave, ${(PULSE * SPEED * 100).toFixed(1)} cm`,
        at.c * width,
        axis - bend * 1.9 - 6
      )
      pen.textAlign = "right"
      pen.fillText("detector", width - 6, axis + 26)
      pen.textAlign = "left"
      pen.fillStyle = INK.pale
      pen.fillRect(width * 0.97, axis - 8, 4, 16)
      // The two ways through: back to the detector, or thrown past it once turned over.
      pen.setLineDash([2, 4])
      for (const [turns, colour] of [
        [false, INK.green],
        [true, INK.rose],
      ] as const) {
        pen.strokeStyle = colour
        pen.beginPath()
        for (let x = turns ? at.c : 0.04; x <= 0.97; x += 0.01)
          pen.lineTo(x * width, heightAt(x, turns))
        pen.stroke()
      }
      pen.setLineDash([])
      for (const m of molecules) {
        const x = m.x * width
        const y = heightAt(m.x, m.turns)
        pen.fillStyle = m.spin > Math.PI / 2 ? INK.rose : INK.green
        pen.beginPath()
        pen.arc(x, y, 3, 0, 2 * Math.PI)
        pen.fill()
        pen.strokeStyle = pen.fillStyle
        pen.beginPath()
        pen.moveTo(x, y)
        pen.lineTo(x + 8 * Math.sin(m.spin), y - 8 * Math.cos(m.spin))
        pen.stroke()
      }
      // What reaches the detector, for every field.
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(plot.left, plot.bottom)
      pen.lineTo(plot.right, plot.bottom)
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.fillText("reaching the detector", plot.left, plot.top - 8)
      for (const g of [990, 1000, 1010])
        pen.fillText(`${g} G`, xOf(g) - 18, plot.bottom + 14)
      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.beginPath()
      for (let x = plot.left; x <= plot.right; x++) {
        const g = 985 + ((x - plot.left) / (plot.right - plot.left)) * 30
        pen.lineTo(x, yOf(1 - flipped(g)))
      }
      pen.stroke()
      pen.lineWidth = 1
      pen.strokeStyle = INK.amber
      pen.beginPath()
      pen.moveTo(xOf(field.current), plot.top - 4)
      pen.lineTo(xOf(field.current), plot.bottom)
      pen.stroke()
      if (recent.length) {
        const share = recent.filter(Boolean).length / recent.length
        pen.fillStyle = INK.amber
        pen.beginPath()
        pen.arc(xOf(field.current), yOf(share), 4, 0, 2 * Math.PI)
        pen.fill()
      }
    }

    if (stillOnly()) return draw()
    // Eight molecules a second, each crossing in two and a half.
    return animate((seconds) => {
      const dt = Math.min(seconds - last, 0.1)
      last = seconds
      if (fresh.current) {
        recent = []
        fresh.current = false
        for (const m of molecules) m.counts = m.turns === null
      }
      owed += dt * 8
      for (; owed >= 1; owed--)
        molecules.push({ x: 0.04, turns: null, spin: 0, counts: true })
      for (const m of molecules) {
        m.x += dt / 2.5
        if (m.turns === null && m.x > at.c)
          m.turns = Math.random() < flipped(field.current)
        const inWave = (m.x - at.c) / (at.c1 - at.c)
        if (m.turns && inWave > 0) m.spin = Math.PI * Math.min(1, inWave)
      }
      const done = molecules.filter((m) => m.x >= 0.97 && m.counts)
      if (done.length) {
        recent = [...recent, ...done.map((m) => !m.turns)].slice(-60)
        setCounted({
          reached: recent.filter(Boolean).length,
          all: recent.length,
        })
      }
      molecules = molecules.filter((m) => m.x < 0.97)
      draw()
    })
  }, 0)

  const share = 1 - flipped(gauss)
  return (
    <Stage
      canvas={canvas}
      label={`A beam of molecules in a field of ${gauss.toFixed(1)} gauss. The radio wave turns over ${Math.round((1 - share) * 100)}% of the nuclei, and those miss the detector.`}
      controls={
        <Slider
          label="Steady field"
          value={gauss}
          min={985}
          max={1015}
          step={0.5}
          onChange={(value) => {
            field.current = value
            fresh.current = true
            setCounted({ reached: 0, all: 0 })
            setGauss(value)
          }}
          shown={`${gauss.toFixed(1)} G`}
        />
      }
      readout={`nuclei circle at ${(circling(gauss) / 1e6).toFixed(3)} MHz, the wave at ${(circling(TUNED) / 1e6).toFixed(3)} · ${counted.all ? `${counted.reached} of the last ${counted.all} reached` : `${Math.round((1 - flipped(gauss)) * 100)}% reach`}`}
    />
  )
}
