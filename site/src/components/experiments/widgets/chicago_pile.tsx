import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The late neutrons of uranium-235: half-life in seconds, and share of all neutrons (Keepin 1965,
// in `fission`).
const LATE = [
  [55.7, 0.00021],
  [22.7, 0.00142],
  [6.22, 0.00127],
  [2.3, 0.00257],
  [0.61, 0.00075],
  [0.23, 0.00027],
]
// What the program finds by following neutrons: a generation lasts 1.73 ms, and with every strip
// out each neutron gives rise to 1.00073. Fermi saw the neutrons double each minute (AECD-3269).
const GENERATION = 1.73e-3
const STRIPS_OUT = 1.00073
const SECONDS = 240
const TOP = 1000
const BOTTOM = 0.1

/** The neutrons each second, as a share of those at the start, run as the program runs them. */
function run(factor: number, late: boolean): number[] {
  const groups = late ? LATE : []
  const fade = groups.map(([half]) => GENERATION / (half / Math.LN2))
  const parts = groups.map(([, part]) => part)
  // The pile has been steady, so as many neutrons wait in nuclei as that takes.
  const waiting = parts.map((part, i) => part / fade[i])
  const atOnce = (1 - parts.reduce((a, b) => a + b, 0)) * factor
  const perSecond = Math.round(1 / GENERATION)
  let neutrons = 1
  const history = [1]
  for (let s = 0; s < SECONDS && neutrons < TOP && neutrons > BOTTOM; s++) {
    for (let g = 0; g < perSecond; g++) {
      let freed = 0
      for (let i = 0; i < waiting.length; i++) {
        const out = waiting[i] * fade[i]
        waiting[i] += neutrons * parts[i] * factor - out
        freed += out
      }
      neutrons = neutrons * atOnce + freed
    }
    history.push(neutrons)
  }
  return history
}

/** The neutrons in the pile, drawn as Fermi's pen drew them. */
export default function ChicagoPile() {
  const [factor, setFactor] = useState(STRIPS_OUT)
  const [late, setLate] = useState(true)
  const history = run(factor, late)
  const end = history.length - 1
  const last = history[end]
  const escaped = last >= TOP

  const canvas = useCanvas(({ pen, width, height }) => {
    const c = { left: 52, right: width - 16, top: 36, bottom: height - 34 }
    const x = (s: number) => c.left + (s / SECONDS) * (c.right - c.left)
    const span = Math.log10(TOP / BOTTOM)
    const y = (n: number) =>
      c.bottom -
      (Math.log10(Math.max(n, BOTTOM) / BOTTOM) / span) * (c.bottom - c.top)

    function draw(upTo: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.faint
      for (const n of [0.1, 1, 10, 100, 1000]) {
        pen.fillRect(c.left, y(n), c.right - c.left, 0.5)
        pen.fillStyle = INK.muted
        pen.textAlign = "right"
        pen.fillText(`×${n}`, c.left - 6, y(n) + 4)
        pen.fillStyle = INK.faint
      }
      pen.textAlign = "center"
      for (let s = 0; s <= SECONDS; s += 60) {
        pen.fillRect(x(s), c.top, 0.5, c.bottom - c.top)
        pen.fillStyle = INK.muted
        pen.textAlign = s === SECONDS ? "right" : "center"
        pen.fillText(s ? `${s / 60} min` : "0", x(s), c.bottom + 20)
        pen.fillStyle = INK.faint
      }
      // What Fermi saw with every strip out: twice as many each minute.
      pen.strokeStyle = INK.amber
      pen.setLineDash([4, 4])
      pen.lineWidth = 1
      pen.beginPath()
      pen.moveTo(x(0), y(1))
      pen.lineTo(x(SECONDS), y(2 ** (SECONDS / 60)))
      pen.stroke()
      pen.setLineDash([])
      pen.fillStyle = INK.amber
      pen.textAlign = "left"
      pen.fillText(
        "Fermi saw: twice each minute",
        x(12),
        y(2 ** (12 / 60)) + 20
      )
      pen.fillStyle = INK.muted
      pen.fillText("neutrons in the pile", c.left, 18)
      // The pen.
      const shown = Math.min(upTo, end)
      pen.strokeStyle = late ? INK.green : INK.rose
      pen.lineWidth = 2
      pen.beginPath()
      for (let s = 0; s <= shown; s++) {
        const before = history[Math.floor(s)]
        pen.lineTo(x(s), y(before))
      }
      const tip = history[Math.floor(shown)]
      pen.stroke()
      pen.fillStyle = INK.pale
      pen.beginPath()
      pen.arc(x(shown), y(tip), 3.5, 0, 2 * Math.PI)
      pen.fill()
      if (shown === end && escaped) {
        pen.fillStyle = INK.rose
        pen.textAlign = x(end) > width / 2 ? "right" : "left"
        pen.fillText(
          `off the chart after ${end} s`,
          x(end) + (x(end) > width / 2 ? -8 : 8),
          c.top + 14
        )
      }
    }

    if (stillOnly()) return draw(end)
    // Four minutes go by in eight seconds.
    return animate((seconds) => {
      const upTo = Math.floor(seconds * 30)
      draw(upTo)
      return upTo < end
    })
  }, `${factor} ${late}`)

  return (
    <Stage
      canvas={canvas}
      label={
        escaped
          ? `With each neutron giving ${factor.toFixed(5)}${late ? "" : " and no late neutrons"}, the neutrons run off the chart after ${end} seconds`
          : `With each neutron giving ${factor.toFixed(5)}${late ? "" : " and no late neutrons"}, the neutrons are ${last.toFixed(2)} times as many after ${end} seconds`
      }
      controls={
        <>
          <Slider
            label="Each neutron gives"
            value={factor}
            min={0.999}
            max={1.001}
            step={0.00001}
            onChange={setFactor}
            shown={factor.toFixed(5)}
          />
          <Button
            size="lg"
            variant={late ? "outline" : "default"}
            aria-pressed={!late}
            onClick={() => setLate(!late)}
          >
            {late ? "Take away late neutrons" : "Bring back late neutrons"}
          </Button>
          <button
            className="link text-sm"
            onClick={() => setFactor(STRIPS_OUT)}
          >
            All strips out
          </button>
        </>
      }
      readout={
        escaped
          ? `off the chart in ${end} s`
          : `×${last.toFixed(2)} after ${end} s`
      }
    />
  )
}
