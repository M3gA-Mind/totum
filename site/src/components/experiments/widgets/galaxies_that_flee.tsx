import { useRef, useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// Hubble's table 1, as printed: distance in millions of parsecs, and speed away from us in km/s
// (Proc. Natl. Acad. Sci. 15, 168, 1929). The motion of the Sun is left in, as in the program.
const TABLE =
  `0.032 170 0.034 290 0.214 -130 0.263 -70 0.275 -185 0.275 -220 0.45 200 0.5 290
  0.5 270 0.63 200 0.8 300 0.9 -30 0.9 650 0.9 150 0.9 500 1.0 920 1.1 450 1.1 500 1.4 500
  1.7 960 2.0 500 2.0 850 2.0 800 2.0 1090`
    .trim()
    .split(/\s+/)
    .map(Number)
const FAR = TABLE.filter((_, i) => i % 2 === 0)
const SPEED = TABLE.filter((_, i) => i % 2 === 1)
// The oldest light gives 67.4(5) km/s per million parsecs today (Planck, 2018), as `expansion` says.
const TODAY = 67.4

/** The straight line closest to the points: its slope, and its height at zero. */
function line(speeds: number[]): [number, number] {
  const x = FAR.reduce((a, b) => a + b) / FAR.length
  const y = speeds.reduce((a, b) => a + b) / speeds.length
  let [top, bottom] = [0, 0]
  FAR.forEach((far, i) => {
    top += (far - x) * (speeds[i] - y)
    bottom += (far - x) ** 2
  })
  return [top / bottom, y - (top / bottom) * x]
}

/** The same speeds, dealt out to the galaxies by chance. */
function deal(): number[] {
  const pool = [...SPEED]
  return FAR.map(
    () => pool.splice(Math.floor(Math.random() * pool.length), 1)[0]
  )
}

const HUBBLE = line(SPEED)[0]

/** Hubble's galaxies, and the same speeds dealt out by chance, again and again. */
export default function GalaxiesThatFlee() {
  const [dealing, setDealing] = useState(false)
  const [tally, setTally] = useState<{
    deals: number
    steepest: number
  } | null>(null)
  const shown = useRef(SPEED)
  const slopes = useRef<number[]>([])

  const canvas = useCanvas(({ pen, width, height }) => {
    const plot = { x: 48, y: 14, w: width - 60, h: height - 96 }
    const ruler = { x: 48, y: height - 34, w: width - 60 }
    const across = (far: number) => plot.x + (far / 2.2) * plot.w
    const up = (speed: number) =>
      plot.y + plot.h - ((speed + 300) / 1500) * plot.h
    const along = (slope: number) => ruler.x + ((slope + 400) / 1000) * ruler.w

    function draw(speeds: number[]) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.textAlign = "right"
      for (const speed of [0, 500, 1000])
        pen.fillText(`${speed}`, plot.x - 6, up(speed) + 4)
      pen.textAlign = "center"
      for (const far of [0, 1, 2])
        pen.fillText(`${far}`, across(far), plot.y + plot.h + 16)
      pen.textAlign = "left"
      pen.fillText("km/s away from us", plot.x + 4, plot.y + 4)
      pen.textAlign = "right"
      pen.fillText(
        "millions of parsecs away",
        plot.x + plot.w,
        plot.y + plot.h - 6
      )
      pen.textAlign = "left"
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(plot.x, up(0))
      pen.lineTo(plot.x + plot.w, up(0))
      pen.stroke()
      // Today's slope, and the line closest to these points.
      pen.setLineDash([4, 4])
      pen.strokeStyle = INK.muted
      pen.beginPath()
      pen.moveTo(across(0), up(0))
      pen.lineTo(across(2.2), up(TODAY * 2.2))
      pen.stroke()
      pen.setLineDash([])
      pen.fillText(`today: ${TODAY}`, across(2.2) - 64, up(TODAY * 2.2) + 16)
      const [slope, start] = line(speeds)
      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.beginPath()
      pen.moveTo(across(0), up(start))
      pen.lineTo(across(2.2), up(start + slope * 2.2))
      pen.stroke()
      pen.lineWidth = 1
      pen.fillStyle = INK.violet
      pen.fillText(
        `${slope.toFixed(0)} km/s per million parsecs`,
        plot.x + 4,
        plot.y + 22
      )
      pen.fillStyle = dealing ? INK.pale : INK.green
      speeds.forEach((speed, i) => {
        pen.beginPath()
        pen.arc(across(FAR[i]), up(speed), 3.5, 0, 2 * Math.PI)
        pen.fill()
      })
      // Every slope that chance has made so far, against Hubble's.
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(ruler.x, ruler.y)
      pen.lineTo(ruler.x + ruler.w, ruler.y)
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      for (const slope of [0, 200, 400])
        pen.fillText(`${slope}`, along(slope), ruler.y - 10)
      pen.textAlign = "left"
      pen.strokeStyle = "rgba(248, 234, 246, 0.35)"
      for (const chance of slopes.current) {
        pen.beginPath()
        pen.moveTo(along(chance), ruler.y - 6)
        pen.lineTo(along(chance), ruler.y + 6)
        pen.stroke()
      }
      pen.strokeStyle = INK.green
      pen.lineWidth = 2
      pen.beginPath()
      pen.moveTo(along(HUBBLE), ruler.y - 10)
      pen.lineTo(along(HUBBLE), ruler.y + 10)
      pen.stroke()
      pen.lineWidth = 1
      pen.fillStyle = INK.muted
      pen.fillText("slopes by chance", ruler.x, ruler.y + 22)
      pen.fillStyle = INK.green
      pen.textAlign = "right"
      pen.fillText(
        `Hubble's table: ${HUBBLE.toFixed(0)}`,
        along(HUBBLE) + 10,
        ruler.y + 22
      )
      pen.textAlign = "left"
    }

    function glide(to: number[], seconds: number) {
      const from = shown.current
      const t = Math.min(1, seconds / 0.45)
      const ease = 1 - (1 - t) ** 3
      draw(from.map((speed, i) => speed + (to[i] - speed) * ease))
      if (t === 1) shown.current = to
      return t < 1
    }

    const record = (speeds: number[]) => {
      slopes.current.push(line(speeds)[0])
      setTally({
        deals: slopes.current.length,
        steepest: Math.max(...slopes.current),
      })
      return speeds
    }
    if (stillOnly()) {
      if (dealing) for (let i = 0; i < 1000; i++) shown.current = record(deal())
      else shown.current = SPEED
      return draw(shown.current)
    }
    if (!dealing) return animate((seconds) => glide(SPEED, seconds))
    let next = record(deal())
    let since = 0
    return animate((seconds) => {
      if (seconds - since > 0.8) {
        shown.current = next
        next = record(deal())
        since = seconds
      }
      glide(next, seconds - since)
    })
  }, dealing)

  return (
    <Stage
      canvas={canvas}
      label={
        dealing
          ? `Hubble's speeds dealt out to the galaxies by chance. The steepest line of ${tally?.deals} deals rises by ${tally?.steepest.toFixed(0)}, less than his ${HUBBLE.toFixed(0)}.`
          : `Hubble's 24 galaxies: the further away, the faster they flee, by ${HUBBLE.toFixed(0)} km/s for each million parsecs.`
      }
      controls={
        <Button
          variant={dealing ? "default" : "outline"}
          aria-pressed={dealing}
          onClick={() => setDealing(!dealing)}
        >
          {dealing ? "Back to Hubble's table" : "Deal the speeds by chance"}
        </Button>
      }
      readout={
        tally === null
          ? `${HUBBLE.toFixed(0)} km/s per million parsecs`
          : `steepest of ${tally.deals} by chance: ${tally.steepest.toFixed(0)}`
      }
    />
  )
}
