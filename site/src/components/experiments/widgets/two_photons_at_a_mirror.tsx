import { useRef, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// The numbers of the program, from Hong, Ou, and Mandel, Phys. Rev. Lett. 59, 2044 (1987).
const BAND = 2 * Math.PI * 5e12 // the filters let "of order 5e12 Hz" pass
const PASSED = 1 / 1.95 // the mirror reflects 0.95 for each part that it lets pass
const REFLECTED = 1 - PASSED
const MEASURED = (2 * 16e-6) / 299792458 / 1e-15 // the dip was 16 um wide in mirror travel: fs

/** The chance that the two leave on different sides, if one comes `late` femtoseconds later. */
function apart(late: number): number {
  const alike = Math.exp(-((BAND * late * 1e-15) ** 2)) // the overlap of the two, squared
  const coins = PASSED ** 2 + REFLECTED ** 2
  return alike * (PASSED - REFLECTED) ** 2 + (1 - alike) * coins
}
const FAR = apart(1e4)

type Pair = { born: number; a: 0 | 1; b: 0 | 1 }

/** Pairs of photons that meet at a half-silvered mirror, and how often they part. */
export default function TwoPhotonsAtAMirror() {
  const [late, setLate] = useState(150)
  const [counted, setCounted] = useState({ apart: 0, all: 0 })
  const visits = useRef(new Map<number, { apart: number; all: number }>())

  const canvas = useCanvas(({ pen, width, height }) => {
    const wide = width >= 520
    const scene = wide
      ? { w: width * 0.5, h: height }
      : { w: width, h: height * 0.6 }
    const reach = Math.min(scene.w, scene.h) * 0.4
    const [cx, cy] = [scene.w / 2, scene.h / 2]
    const plot = wide
      ? { left: scene.w + 10, right: width - 12, top: 30, bottom: height - 40 }
      : { left: 12, right: width - 12, top: scene.h + 20, bottom: height - 22 }
    const xOf = (fs: number) =>
      plot.left + ((fs + 200) / 400) * (plot.right - plot.left)
    const yOf = (share: number) =>
      plot.bottom - (share / 1.1) * (plot.bottom - plot.top)
    // A packet is drawn with the width of the bell of `alike`: 1 / BAND, or 32 fs.
    const sigma = reach / 10
    const perFs = sigma / (1 / BAND / 1e-15)
    const speed = reach / 0.9 // pixels a second
    const shift = late * perFs
    const tally = { apart: 0, all: 0 }
    let pairs: Pair[] = []
    let next = 0

    /** A packet of light, `along` pixels past the mirror; in from the left (0) or from below
     * (1), and out to the right (0) or up (1). */
    function packet(along: number, from: 0 | 1, out: 0 | 1, colour: string) {
      const [dx, dy] = (along < 0 ? from : out) ? [0, -1] : [1, 0]
      const [x, y] = [cx + dx * along, cy + dy * along]
      pen.strokeStyle = colour
      pen.beginPath()
      for (let u = -2.5 * sigma; u <= 2.5 * sigma; u++) {
        const wave =
          (sigma / 2) *
          Math.exp(-(u * u) / (2 * sigma ** 2)) *
          Math.sin(u * 1.3)
        pen.lineTo(x + dx * u - dy * wave, y + dy * u + dx * wave)
      }
      pen.stroke()
    }

    function draw(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.save()
      pen.beginPath()
      pen.rect(0, 0, scene.w, scene.h)
      pen.clip()
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(cx - reach - 60, cy)
      pen.lineTo(cx + reach, cy)
      pen.moveTo(cx, cy + reach + 60)
      pen.lineTo(cx, cy - reach)
      pen.stroke()
      pen.lineWidth = 3
      pen.strokeStyle = INK.blue
      pen.beginPath()
      pen.moveTo(cx - 14, cy + 14)
      pen.lineTo(cx + 14, cy - 14)
      pen.stroke()
      pen.lineWidth = 1.5
      for (const pair of pairs) {
        const age = (seconds - pair.born) * speed - reach
        if (age < reach) packet(age, 0, pair.a, INK.violet)
        if (age - shift < reach) packet(age - shift, 1, pair.b, INK.rose)
      }
      // The two detectors, lit for a moment when a photon arrives.
      for (const side of [0, 1] as const) {
        const lit = pairs.some((p) =>
          [
            [p.a, 0],
            [p.b, shift],
          ].some(
            ([out, s]) =>
              out === side &&
              Math.abs((seconds - p.born) * speed - 2 * reach - s) < 10
          )
        )
        pen.fillStyle = lit ? INK.amber : INK.muted
        const [x, y] = side ? [cx, cy - reach] : [cx + reach, cy]
        pen.fillRect(x - 6, y - 6, 12, 12)
      }
      pen.restore()
      pen.fillStyle = INK.muted
      pen.fillText("half-silvered mirror", cx + 14, cy + 22)
      // How often the two click together, next to photons far apart.
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(plot.left, plot.bottom)
      pen.lineTo(plot.right, plot.bottom)
      pen.moveTo(plot.left, yOf(1))
      pen.lineTo(plot.right, yOf(1))
      pen.stroke()
      pen.fillText("pairs of clicks", plot.left, plot.top - 10)
      for (const fs of [-200, 0, 200])
        pen.fillText(
          `${fs} fs`,
          xOf(fs) - (fs > 0 ? 40 : fs < 0 ? 0 : 10),
          plot.bottom + 14
        )
      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.beginPath()
      for (let x = plot.left; x <= plot.right; x++)
        pen.lineTo(
          x,
          yOf(
            apart(((x - plot.left) / (plot.right - plot.left)) * 400 - 200) /
              FAR
          )
        )
      pen.stroke()
      pen.fillStyle = INK.amber
      pen.fillRect(
        xOf(-MEASURED / 2),
        yOf(0.5) - 1,
        xOf(MEASURED / 2) - xOf(-MEASURED / 2),
        2
      )
      const words = `measured width ${MEASURED.toFixed(0)} fs`
      const room =
        xOf(-MEASURED / 2) - plot.left > pen.measureText(words).width + 8
      pen.textAlign = room ? "right" : "center"
      if (room) pen.fillText(words, xOf(-MEASURED / 2) - 4, yOf(0.5) + 4)
      else pen.fillText(words, xOf(0), yOf(0.5) - 8)
      pen.textAlign = "left"
      pen.fillStyle = INK.pale
      for (const [fs, seen] of visits.current)
        if (seen.all >= 10) {
          pen.beginPath()
          pen.arc(
            xOf(fs),
            yOf(seen.apart / seen.all / FAR),
            2.5,
            0,
            2 * Math.PI
          )
          pen.fill()
        }
      pen.strokeStyle = INK.amber
      pen.lineWidth = 1
      pen.beginPath()
      pen.moveTo(xOf(late), plot.top)
      pen.lineTo(xOf(late), plot.bottom)
      pen.stroke()
    }

    if (stillOnly()) {
      // A hundred pairs at once, and one pair drawn on its way to the mirror.
      for (let i = 0; i < 100; i++) {
        tally.all++
        if (Math.random() < apart(late)) tally.apart++
      }
      visits.current.set(late, { ...tally })
      setCounted({ ...tally })
      pairs.push({ born: 0, a: 0, b: 0 })
      return draw((0.7 * reach) / speed)
    }
    return animate((seconds) => {
      if (seconds >= next) {
        next = seconds + 0.6
        const parted = Math.random() < apart(late)
        const a = Math.random() < 0.5 ? 0 : 1
        pairs.push({ born: seconds, a, b: parted ? ((1 - a) as 0 | 1) : a })
      }
      const done = pairs.filter(
        (p) => (seconds - p.born) * speed > 2 * reach + Math.max(0, shift) + 30
      )
      for (const p of done) {
        tally.all++
        if (p.a !== p.b) tally.apart++
        visits.current.set(late, { ...tally })
        setCounted({ ...tally })
      }
      pairs = pairs.filter((p) => !done.includes(p))
      draw(seconds)
    })
  }, late)

  const microns = (late * 1e-15 * 299792458) / 2 / 1e-6
  return (
    <Stage
      canvas={canvas}
      label={`Pairs of photons meet at a mirror, one ${late} femtoseconds after the other. They leave on different sides ${Math.round((apart(late) / FAR) * 50)}% of the time.`}
      controls={
        <Slider
          label="Delay"
          value={late}
          min={-200}
          max={200}
          step={5}
          onChange={(value) => {
            setCounted({ apart: 0, all: 0 })
            setLate(value)
          }}
          shown={`${late} fs`}
        />
      }
      readout={`mirror moved ${microns.toFixed(1)} µm · ${counted.apart} of ${counted.all} pairs left apart`}
    />
  )
}
