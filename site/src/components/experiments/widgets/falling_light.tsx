import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The tower and the iron, as in the program. Clocks at the top of 22.5 m of the Earth run faster.
const PULL = 3.986004e14
const GROUND = 6378.1e3
const TOWER = 22.5
const C = 299792458
// The rate of a clock is sqrt(1 - 2GM / (c^2 r)). Their ratio, less one, is worked out so that
// it keeps its digits: 1 - 2GM / (c^2 r) is too near 1 to take one from the other directly.
const APART = (2 * PULL * TOWER) / (C ** 2 * GROUND * (GROUND + TOWER))
const NEAR = APART / (1 - (2 * PULL) / (C ** 2 * GROUND))
const GAIN = NEAR / (Math.sqrt(1 + NEAR) + 1)
// The line of iron-57: its state lives 98.3 ns (half-life), and the ray carries 14.4 keV.
const UNSHARP =
  (2 * 1.054571817e-34 * Math.LN2) / 98.3e-9 / (14.4e3 * 1.602176634e-19)
const DEEPEST = 0.3
// Pound and Snider (1965): down against up was 0.9990(126) times 4.905e-15, twice the change.
const MEASURED = { value: (0.999 * 4.905) / 2, error: (0.0126 * 4.905) / 2 }

const passes = (off: number) => 1 - DEEPEST / (1 + ((2 * off) / UNSHARP) ** 2)
const SIDE = UNSHARP / 4
const TRIAL = UNSHARP / 1000
const KNOWN = passes(SIDE + TRIAL) - passes(SIDE - TRIAL)
const SCALE = (TRIAL * (passes(SIDE + TRIAL) + passes(SIDE - TRIAL))) / KNOWN

type Way = "down" | "up" | "level"
const SHIFT: Record<Way, number> = { down: GAIN, up: -GAIN, level: 0 }
const [FEWEST, MOST] = [4, 11] // rays to each side, as powers of ten
const SPAN = 8 // change of pitch shown, in parts in 10^15

const SUPERSCRIPT = (power: number) =>
  [...`${power}`]
    .map((digit) => "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"["-0123456789".indexOf(digit)])
    .join("")

function gauss(): number {
  return (
    Math.sqrt(-2 * Math.log(1 - Math.random())) *
    Math.cos(2 * Math.PI * Math.random())
  )
}

/** Gamma rays sent down a tower, or up, or along the ground, and counted until the change shows. */
export default function FallingLight() {
  const [way, setWay] = useState<Way>("down")
  const [round, setRound] = useState(0)
  const [found, setFound] = useState("")

  const canvas = useCanvas(({ pen, width, height }) => {
    const panel = width < 480 ? 74 : 130
    const plot = { x: panel + 34, y: 14, w: width - panel - 56, h: height - 44 }
    const across = (power: number) =>
      plot.x + ((power - FEWEST) / (MOST - FEWEST)) * plot.w
    const up = (parts: number) =>
      plot.y +
      plot.h / 2 -
      (Math.max(-SPAN, Math.min(SPAN, parts)) / SPAN) * (plot.h / 2)
    const trace: [number, number, number][] = []
    let [towards, away, sent] = [0, 0, 0]

    function count(rays: number) {
      for (const sign of [1, -1]) {
        const expected = rays * passes(sign * SIDE + SHIFT[way])
        const counted = expected + Math.sqrt(expected) * gauss()
        if (sign > 0) towards += counted
        else away += counted
      }
      sent += rays
      const lopsided = (towards - away) / (towards + away)
      const spread = Math.sqrt((4 * towards * away) / (towards + away) ** 3)
      trace.push([
        Math.log10(sent),
        lopsided * SCALE * 1e15,
        spread * SCALE * 1e15,
      ])
    }

    function draw(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // The tower, its source of rays, and the iron that takes them in, with a counter behind.
      const tx = width < 480 ? 16 : panel / 2
      const [top, bottom] = [24, height - 30]
      const [from, to] =
        way === "level"
          ? [
              [14, bottom],
              [panel - 12, bottom],
            ]
          : way === "down"
            ? [
                [tx, top],
                [tx, bottom],
              ]
            : [
                [tx, bottom],
                [tx, top],
              ]
      if (way !== "level") {
        pen.strokeStyle = INK.faint
        pen.strokeRect(tx - 14, top - 8, 28, bottom - top + 16)
        pen.fillStyle = INK.muted
        pen.fillText("22.5 m", tx + 18, (top + bottom) / 2 - 40)
      }
      pen.strokeStyle = INK.violet
      for (let k = 0; k < 4; k++) {
        const t = (seconds * 0.6 + k / 4) % 1
        const [x, y] = [
          from[0] + (to[0] - from[0]) * t,
          from[1] + (to[1] - from[1]) * t,
        ]
        pen.beginPath()
        for (let s = -6; s <= 6; s++) {
          const wiggle = 3 * Math.sin(s * 1.6)
          if (way === "level") pen.lineTo(x + s, y - 10 + wiggle)
          else pen.lineTo(x + wiggle, y + s)
        }
        pen.stroke()
      }
      pen.fillStyle = INK.amber
      pen.fillRect(from[0] - 6, from[1] - 4, 12, 8)
      pen.fillStyle = INK.green
      pen.fillRect(to[0] - 8, to[1] - 4, 16, 8)
      pen.fillStyle = INK.muted
      if (way === "level") {
        pen.fillText("source", 6, bottom - 22)
        pen.textAlign = "right"
        pen.fillText("absorber", panel - 2, bottom + 22)
        pen.textAlign = "left"
      } else {
        pen.fillText("source", tx + 18, from[1] + 4)
        pen.fillText("absorber", tx + 18, to[1] + 4)
      }

      // What the counts give for the change of pitch, as more and more rays are counted.
      pen.textAlign = "right"
      for (const parts of [-5, 0, 5])
        pen.fillText(`${parts}`, plot.x - 6, up(parts) + 4)
      pen.textAlign = "center"
      for (let power = FEWEST; power <= MOST; power++)
        if (width > 480 || power % 2 === 0)
          pen.fillText(
            `10${SUPERSCRIPT(power)}`,
            across(power),
            plot.y + plot.h + 16
          )
      pen.textAlign = "left"
      pen.fillText(
        `change of pitch, in 10${SUPERSCRIPT(-15)}`,
        plot.x + 6,
        plot.y + 10
      )
      pen.textAlign = "right"
      pen.fillText("rays to each side", plot.x + plot.w, plot.y + plot.h - 6)
      pen.textAlign = "left"
      pen.setLineDash([4, 4])
      for (const parts of [GAIN * 1e15, 0, -GAIN * 1e15]) {
        pen.strokeStyle =
          Math.abs(parts - SHIFT[way] * 1e15) < 1e-9 ? INK.violet : INK.faint
        pen.beginPath()
        pen.moveTo(plot.x, up(parts))
        pen.lineTo(plot.x + plot.w, up(parts))
        pen.stroke()
      }
      pen.setLineDash([])
      pen.fillStyle = INK.violet
      const expected = SHIFT[way] * 1e15
      pen.fillText(
        "curved spacetime",
        across(7.5),
        up(expected) + (way === "up" ? -6 : 16)
      )
      if (trace.length) {
        pen.fillStyle = "rgba(127, 214, 179, 0.22)"
        pen.beginPath()
        trace.forEach(([x, mid, spread]) =>
          pen.lineTo(across(x), up(mid + spread))
        )
        trace
          .toReversed()
          .forEach(([x, mid, spread]) =>
            pen.lineTo(across(x), up(mid - spread))
          )
        pen.fill()
        pen.strokeStyle = INK.green
        pen.beginPath()
        trace.forEach(([x, mid]) => pen.lineTo(across(x), up(mid)))
        pen.stroke()
      }
      if (way !== "level") {
        const sign = way === "down" ? 1 : -1
        const x = plot.x + plot.w - 4
        pen.strokeStyle = INK.amber
        pen.beginPath()
        pen.moveTo(x, up(sign * (MEASURED.value - MEASURED.error)))
        pen.lineTo(x, up(sign * (MEASURED.value + MEASURED.error)))
        pen.stroke()
        pen.fillStyle = INK.amber
        pen.fillRect(x - 3, up(sign * MEASURED.value) - 3, 6, 6)
        pen.textAlign = "right"
        pen.fillText(
          "measured, 1965",
          x - 6,
          up(sign * MEASURED.value) + (way === "down" ? -6 : 16)
        )
        pen.textAlign = "left"
      }
    }

    const steps = 240
    const rays = (k: number) => 10 ** (FEWEST + ((MOST - FEWEST) * k) / steps)
    const report = () => {
      const [, mid, spread] = trace[trace.length - 1]
      setFound(`${mid.toFixed(3)} ± ${spread.toFixed(3)}`)
    }
    if (stillOnly()) {
      for (let k = 0; k <= steps; k++) count(rays(k) - sent)
      report()
      return draw(0)
    }
    count(rays(0))
    return animate((seconds) => {
      const k = Math.min(steps, Math.floor(seconds * 30))
      while (trace.length <= k) count(rays(trace.length) - sent)
      report()
      draw(seconds)
      return true
    })
  }, `${way} ${round}`)

  const names: Record<Way, string> = {
    down: "Send down",
    up: "Send up",
    level: "On the level",
  }
  return (
    <Stage
      canvas={canvas}
      label={`Gamma rays sent ${way === "level" ? "along the ground" : `${way} a 22.5 metre tower`}. The counts give a change of pitch of ${found} parts in 10^15; curved spacetime says ${(SHIFT[way] * 1e15).toFixed(2)}.`}
      controls={
        <>
          {(Object.keys(names) as Way[]).map((name) => (
            <Button
              key={name}
              variant={way === name ? "default" : "outline"}
              aria-pressed={way === name}
              onClick={() => setWay(name)}
            >
              {names[name]}
            </Button>
          ))}
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Count again
          </button>
        </>
      }
      readout={`counted ${found} · expected ${(SHIFT[way] * 1e15).toFixed(3)} (10${SUPERSCRIPT(-15)})`}
    />
  )
}
