import { useRef, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

const KILOTON = 4.184e12 // joules, by convention
const AIR = 1.25 // kg for each cubic metre, as in Taylor's paper
// The number in E = number * density * R^5 / t^2, from `blast_waves` for air (heat ratio 7/5).
const NUMBER = 0.8510718514
const FOUND = 24.8 // kilotons, from the glass on the ground (Selby et al. 2021), +- 2
const PER_SPLIT = 191e6 * 1.602176634e-19 // joules: what the program's chain frees on average
const LIGHT = 299792458

// Taylor's table 1: milliseconds after the explosion, and the radius of the ball in metres.
const PHOTOGRAPHS = [
  [0.1, 11.1],
  [0.24, 19.9],
  [0.38, 25.4],
  [0.52, 28.8],
  [0.66, 31.9],
  [0.8, 34.2],
  [0.94, 36.3],
  [1.08, 38.9],
  [1.22, 41.0],
  [1.36, 42.8],
  [1.5, 44.4],
  [1.65, 46.0],
  [1.79, 46.9],
  [1.93, 48.7],
  [3.26, 59.0],
  [3.53, 61.1],
  [3.8, 62.9],
  [4.07, 64.3],
  [4.34, 65.6],
  [4.61, 67.3],
  [15.0, 106.5],
  [25.0, 130.0],
  [34.0, 145.0],
  [53.0, 175.0],
  [62.0, 185.0],
] as const
// The first is too early for the formula, as Taylor says.
const LATE = PHOTOGRAPHS.slice(1)

/** The radius of the front in metres, after `ms` milliseconds, for this many kilotons. */
function radius(kilotons: number, ms: number): number {
  return ((kilotons * KILOTON * (ms / 1000) ** 2) / (NUMBER * AIR)) ** 0.2
}

// Taylor's way round: the energy each photograph needs, and the mean of their logarithms.
const TAYLOR = Math.exp(
  LATE.reduce(
    (sum, [ms, r]) =>
      sum + Math.log((NUMBER * AIR * r ** 5) / (ms / 1000) ** 2 / KILOTON),
    0
  ) / LATE.length
)

/** A ball of fire that grows for the energy chosen, beside the photographs of the real one. */
export default function TrinityTest() {
  const [kilotons, setKilotons] = useState(FOUND)
  const [round, setRound] = useState(0)
  const played = useRef(-1)
  const ahead =
    LATE.reduce((sum, [ms, r]) => sum + radius(kilotons, ms) / r - 1, 0) /
    LATE.length

  const canvas = useCanvas(({ pen, width, height }) => {
    const side = Math.min(height, width * 0.42)
    const ground = height * 0.86
    const metre = (side * 0.46) / 200
    const plot = {
      left: side + 44,
      right: width - 12,
      top: 16,
      bottom: height - 34,
    }
    const xOf = (ms: number) =>
      plot.left + ((Math.log10(ms) + 1) / 3) * (plot.right - plot.left)
    const yOf = (m: number) =>
      plot.bottom -
      (Math.log10(m / 10) / Math.log10(30)) * (plot.bottom - plot.top)

    function draw(ms: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // The ball, to scale, on the desert floor.
      const r = radius(kilotons, ms) * metre
      pen.save()
      pen.beginPath()
      pen.rect(0, 0, side, ground)
      pen.clip()
      const glow = pen.createRadialGradient(
        side / 2,
        ground,
        0,
        side / 2,
        ground,
        r
      )
      glow.addColorStop(0, INK.pale)
      glow.addColorStop(0.6, INK.amber)
      glow.addColorStop(1, INK.rose)
      pen.fillStyle = glow
      pen.beginPath()
      pen.arc(side / 2, ground, r, 0, 2 * Math.PI)
      pen.fill()
      // The last photograph taken by now, as a ring.
      const seen = PHOTOGRAPHS.filter(([t]) => t <= ms + 1e-9).at(-1)
      if (seen) {
        pen.strokeStyle = INK.pale
        pen.setLineDash([3, 3])
        pen.beginPath()
        pen.arc(side / 2, ground, seen[1] * metre, 0, 2 * Math.PI)
        pen.stroke()
        pen.setLineDash([])
      }
      pen.restore()
      pen.fillStyle = INK.muted
      pen.fillRect(8, ground, side - 16, 1)
      pen.fillRect(12, ground + 14, 100 * metre, 2)
      pen.fillText("100 m", 12, ground + 30)
      pen.fillText(`${ms < 10 ? ms.toFixed(2) : ms.toFixed(0)} ms`, 12, 18)
      pen.fillText(
        side > 180 ? "dashed: photographed" : "dashed: photo",
        12,
        34
      )
      // The plot: radius against time, each step ten times (or three) the one before.
      pen.strokeStyle = INK.faint
      pen.lineWidth = 1
      const roomy = plot.right - plot.left > 260
      for (const t of [0.1, 1, 10, 100]) {
        pen.beginPath()
        pen.moveTo(xOf(t), plot.top)
        pen.lineTo(xOf(t), plot.bottom)
        pen.stroke()
        if (t < 100 || roomy)
          pen.fillText(
            `${t} ms`,
            xOf(t) - (t === 100 ? 40 : 0),
            plot.bottom + 16
          )
      }
      for (const m of [10, 30, 100, 300]) {
        pen.beginPath()
        pen.moveTo(plot.left, yOf(m))
        pen.lineTo(plot.right, yOf(m))
        pen.stroke()
        pen.fillText(`${m} m`, side + 6, yOf(m) + 4)
      }
      for (const [t, m] of PHOTOGRAPHS) {
        pen.fillStyle = t <= ms ? INK.pale : INK.faint
        pen.beginPath()
        pen.arc(xOf(t), yOf(m), 3, 0, 2 * Math.PI)
        if (t === 0.1) {
          pen.strokeStyle = pen.fillStyle
          pen.stroke()
        } else pen.fill()
      }
      pen.strokeStyle = INK.amber
      pen.lineWidth = 2
      pen.beginPath()
      for (let t = 0.1; t <= ms; t *= 1.05)
        pen.lineTo(xOf(t), yOf(radius(kilotons, t)))
      pen.lineTo(xOf(ms), yOf(radius(kilotons, ms)))
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.fillText(
        roomy ? "dots: photographs (Taylor, table 1)" : "dots: photographs",
        plot.left + 6,
        plot.top + 12
      )
      pen.fillStyle = INK.amber
      pen.fillText(
        `line: formula, ${kilotons.toFixed(1)} kt`,
        plot.left + 6,
        plot.top + 28
      )
    }

    const end = 62
    if (stillOnly() || played.current === round) return draw(end)
    played.current = round
    // The clock runs ten times faster with each two seconds, from 0.1 ms to 62 ms.
    return animate((seconds) => {
      draw(Math.min(end, 0.1 * 10 ** (seconds / 2)))
      return 0.1 * 10 ** (seconds / 2) < end
    })
  }, `${kilotons} ${round}`)

  const splits = (kilotons * KILOTON) / PER_SPLIT
  const grams = ((kilotons * KILOTON) / LIGHT ** 2) * 1000
  const share = `${ahead >= 0 ? "+" : "−"}${Math.abs(ahead * 100).toFixed(0)}%`
  return (
    <Stage
      canvas={canvas}
      label={`A ball of fire grows for ${kilotons.toFixed(1)} kilotons. On average its front is ${share} from the photographs of the Trinity test.`}
      controls={
        <>
          <Slider
            label="Energy"
            value={kilotons}
            min={5}
            max={40}
            step={0.1}
            onChange={setKilotons}
            shown={`${kilotons.toFixed(1)} kt`}
          />
          <button className="link text-sm" onClick={() => setKilotons(FOUND)}>
            {FOUND} kt, found later (measured)
          </button>
          <button
            className="link text-sm"
            onClick={() => setKilotons(Math.round(TAYLOR * 10) / 10)}
          >
            {TAYLOR.toFixed(1)} kt, as Taylor read it
          </button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Run the clock again
          </button>
        </>
      }
      readout={`${splits.toPrecision(2)} nuclei split, ${grams.toFixed(2)} g of mass gone, front ${share} from the photographs`}
    />
  )
}
