import { useState } from "react"

import { animate, INK, Stage, stillOnly, tint, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The orbits and the Sun of `orbits`: half the longest width in au, and the eccentricity.
const PLANETS = {
  Mercury: [0.38709927, 0.20563593],
  Venus: [0.72333566, 0.00677672],
  Earth: [1.00000261, 0.01671123],
  Mars: [1.52371034, 0.0933941],
} as const
type Planet = keyof typeof PLANETS
const PULL = 1.3271244e20 // m^3 s^-2, the Sun's G M
const LIGHT = 299792458 // m/s
const AU = 149597870700 // m
const CENTURY = 36525 * 86400 // s
const YEARS = 1_000_000 // shown in one run
const RUN = 10 // seconds that a run takes

/** How far the orbit turns in a century, in arcseconds, by the textbook formula of Einstein. */
function turning(planet: Planet): number {
  const [half, e] = PLANETS[planet]
  const a = half * AU
  const lap = 2 * Math.PI * Math.sqrt(a ** 3 / PULL)
  const perLap = (6 * Math.PI * PULL) / (LIGHT ** 2 * a * (1 - e * e))
  return ((perLap * CENTURY) / lap) * (648000 / Math.PI)
}

/** A planet's orbit around the Sun, turning slowly as space is curved, over a million years. */
export default function OrbitOfMercury() {
  const [planet, setPlanet] = useState<Planet>("Mercury")
  const [round, setRound] = useState(0)
  const [years, setYears] = useState(0)
  const rate = turning(planet)
  const degrees = (centuries: number) => (rate * centuries) / 3600

  const canvas = useCanvas(({ pen, width, height }) => {
    const [, e] = PLANETS[planet]
    const sun = { x: width / 2, y: height / 2 }
    const a = (Math.min(width, height) / 2 - 18) / (1 + e)
    const traces: number[] = []

    function orbit(turn: number) {
      pen.beginPath()
      for (let i = 0; i <= 120; i++) {
        const angle = (2 * Math.PI * i) / 120
        const r = (a * (1 - e * e)) / (1 + e * Math.cos(angle))
        const x = sun.x + r * Math.cos(angle + turn)
        const y = sun.y - r * Math.sin(angle + turn)
        if (i) pen.lineTo(x, y)
        else pen.moveTo(x, y)
      }
      pen.stroke()
    }

    function axis(turn: number) {
      pen.beginPath()
      pen.moveTo(sun.x, sun.y)
      pen.lineTo(
        sun.x + a * (1 - e) * Math.cos(turn),
        sun.y - a * (1 - e) * Math.sin(turn)
      )
      pen.stroke()
    }

    function draw(seconds: number) {
      const turn = (degrees((YEARS * seconds) / RUN / 100) * Math.PI) / 180
      if (traces.length < seconds * 4) traces.push(turn)
      pen.clearRect(0, 0, width, height)
      pen.lineWidth = 1
      pen.strokeStyle = tint(INK.violet, 0.22)
      for (const old of traces) orbit(old)
      pen.strokeStyle = INK.violet
      pen.lineWidth = 1.5
      orbit(turn)
      axis(turn)
      pen.setLineDash([4, 5])
      pen.strokeStyle = INK.muted
      axis(0)
      pen.setLineDash([])
      // The planet itself, faster near the Sun (Kepler). One lap here is very many there.
      const mean = (2 * Math.PI * seconds) / 1.6
      let E = mean
      for (let i = 0; i < 6; i++)
        E -= (E - e * Math.sin(E) - mean) / (1 - e * Math.cos(E))
      const angle =
        2 *
        Math.atan2(
          Math.sqrt(1 + e) * Math.sin(E / 2),
          Math.sqrt(1 - e) * Math.cos(E / 2)
        )
      const r = a * (1 - e * Math.cos(E))
      pen.fillStyle = INK.pale
      pen.beginPath()
      pen.arc(
        sun.x + r * Math.cos(angle + turn),
        sun.y - r * Math.sin(angle + turn),
        4,
        0,
        2 * Math.PI
      )
      pen.fill()
      pen.fillStyle = INK.amber
      pen.beginPath()
      pen.arc(sun.x, sun.y, 7, 0, 2 * Math.PI)
      pen.fill()
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.fillText("- - Newton: it stays", 12, height - 34)
      pen.fillStyle = INK.violet
      pen.fillText(
        `— Einstein: ${((turn * 180) / Math.PI).toFixed(1)}°`,
        12,
        height - 16
      )
      pen.fillStyle = INK.muted
      pen.textAlign = "right"
      pen.fillText(
        `${Math.round((YEARS * seconds) / RUN).toLocaleString("en")} years`,
        width - 12,
        height - 16
      )
      pen.textAlign = "left"
    }

    if (stillOnly()) {
      for (let s = 0; s < RUN; s += 0.25)
        traces.push((degrees((YEARS * s) / RUN / 100) * Math.PI) / 180)
      draw(RUN)
      setYears(YEARS)
      return
    }
    return animate((seconds) => {
      const now = Math.min(seconds, RUN)
      draw(now)
      setYears(Math.round((YEARS * now) / RUN))
      return seconds < RUN
    })
  }, `${planet} ${round}`)

  return (
    <Stage
      canvas={canvas}
      label={`The orbit of ${planet}, which turns by ${rate.toFixed(2)} arcseconds a century: ${degrees(
        years / 100
      ).toFixed(0)} degrees in ${years.toLocaleString("en")} years`}
      controls={
        <>
          {(Object.keys(PLANETS) as Planet[]).map((name) => (
            <Button
              key={name}
              size="sm"
              variant={name === planet ? "default" : "outline"}
              aria-pressed={name === planet}
              onClick={() => setPlanet(name)}
            >
              {name}
            </Button>
          ))}
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Run again
          </button>
        </>
      }
      readout={`${rate.toFixed(2)}″ a century`}
    />
  )
}
