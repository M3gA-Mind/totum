import { useState } from "react"

import {
  animate,
  INK,
  Slider,
  Stage,
  stillOnly,
  tint,
  useCanvas,
} from "../stage"
import { Button } from "@/components/ui/button"

// As in the program: alpha particles (charge 2) at gold (charge 79). The Coulomb constant times
// the charge of an electron squared is 1.44 MeV fm, so straight at gold they stop at
// 1.44 * 2 * 79 / E fm: 45.5 fm at 5 MeV.
const COULOMB = 1.439964
const CHARGES = 2 * 79
// Thomson's atom spreads the charge over about 144 pm, as the program's theorem says.
const THOMSON = 144e3
// The foil of the program: gold of 19.3 g/cm^3, 400 nm thick, and 196.97 u to an atom.
const PER_CUBIC_FM = 19.3e3 / (196.96657 * 1.66053907e-27) / 1e45
const FOIL = 400e6
const SHOWN = 60
const FIRED = 400
const SPEED = 450 // fm of path a second, on screen

type Flight = { points: [number, number][]; back: boolean; born: number }

/**
 * One alpha particle, `miss` fm off the line through the centre, moved step by step under the
 * push of the charge (leapfrog). Lengths are in fm, and time in fm over the starting speed.
 */
function fly(
  miss: number,
  closest: number,
  spread: boolean,
  edge: [number, number]
): Omit<Flight, "born"> {
  let [x, y] = [-edge[0], miss]
  let [along, across] = [1, 0]
  const points: [number, number][] = [[x, y]]
  // The push per unit mass is closest / 2 / r^2, since the energy is half the mass times 1.
  const push = (r: number) =>
    spread ? (closest / 2) * (r / THOMSON ** 3) : closest / 2 / r ** 2
  while (
    Math.abs(x) <= edge[0] &&
    Math.abs(y) <= edge[1] &&
    points.length < 20000
  ) {
    const step = Math.min(3, Math.max(0.1, 0.02 * Math.hypot(x, y)))
    x += (along * step) / 2
    y += (across * step) / 2
    const r = Math.hypot(x, y)
    along += ((push(r) * x) / r) * step
    across += ((push(r) * y) / r) * step
    x += (along * step) / 2
    y += (across * step) / 2
    points.push([x, y])
  }
  return { points, back: along < 0 }
}

/** Alpha particles fired at one gold nucleus, and the few that come straight back. */
export default function RutherfordScattering() {
  const [energy, setEnergy] = useState(5)
  const [spread, setSpread] = useState(false)
  const [counts, setCounts] = useState({ fired: 0, back: 0 })
  const closest = (COULOMB * CHARGES) / energy
  const oneIn = 1 / (PER_CUBIC_FM * FOIL * Math.PI * (closest / 2) ** 2)

  const canvas = useCanvas(({ pen, width, height }) => {
    const scale = height / 360 // px per fm: the picture is 360 fm tall
    const edge: [number, number] = [
      width / 2 / scale + 10,
      height / 2 / scale + 10,
    ]
    const middle = [width / 2, height / 2]
    const flights: Flight[] = []
    let [fired, back] = [0, 0]

    function fire(born: number) {
      const miss = (Math.random() * 2 - 1) * 150
      const flight = { ...fly(miss, closest, spread, edge), born }
      flights.push(flight)
      if (flights.length > SHOWN) flights.shift()
      fired++
      if (flight.back) back++
      setCounts({ fired, back })
    }

    function draw(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.textAlign = "left"
      if (spread) {
        pen.fillStyle = tint(INK.rose, 0.1)
        pen.fillRect(0, 0, width, height)
        pen.fillStyle = INK.muted
        const across = Math.round(THOMSON / (2 * edge[0]))
        pen.fillText("all of this is inside Thomson's atom,", 12, 20)
        pen.fillText(`which is ${across} times as wide`, 12, 36)
      } else {
        pen.strokeStyle = INK.muted
        pen.setLineDash([3, 4])
        pen.beginPath()
        pen.arc(middle[0], middle[1], closest * scale, 0, 2 * Math.PI)
        pen.stroke()
        pen.setLineDash([])
        pen.fillStyle = INK.amber
        pen.beginPath()
        pen.arc(middle[0], middle[1], Math.max(3, 7 * scale), 0, 2 * Math.PI)
        pen.fill()
        pen.fillStyle = INK.muted
        const words = [
          "gold nucleus",
          `head-on, stops ${closest.toFixed(1)} fm away`,
        ]
        const ring = closest * scale
        // Beside the ring where there is room, and under it where there is not.
        const [x, y] =
          width >= 520
            ? [middle[0] + ring + 6, middle[1] - 4]
            : [middle[0], middle[1] + ring + 16]
        pen.textAlign = width >= 520 ? "left" : "center"
        words.forEach((line, k) => pen.fillText(line, x, y + 16 * k))
        pen.textAlign = "left"
      }
      pen.fillText("100 fm", 12, height - 18)
      pen.fillRect(12, height - 12, 100 * scale, 2)
      flights.forEach((flight, i) => {
        const age = seconds - flight.born
        const reach = Math.max(
          0,
          Math.min(flight.points.length, Math.floor(age * SPEED))
        )
        const fade = Math.max(0.15, 1 - (flights.length - i) / SHOWN)
        pen.globalAlpha = fade
        pen.strokeStyle = flight.back ? INK.rose : INK.green
        pen.lineWidth = flight.back ? 1.6 : 1
        pen.beginPath()
        for (let k = 0; k < reach; k += 2) {
          const [x, y] = flight.points[k]
          pen.lineTo(middle[0] + x * scale, middle[1] - y * scale)
        }
        pen.stroke()
        if (reach > 0 && reach < flight.points.length) {
          const [x, y] = flight.points[reach - 1]
          pen.fillStyle = INK.pale
          pen.fillRect(
            middle[0] + x * scale - 1.5,
            middle[1] - y * scale - 1.5,
            3,
            3
          )
        }
      })
      pen.globalAlpha = 1
    }

    if (stillOnly()) {
      for (let i = 0; i < SHOWN; i++) fire(0)
      return draw(1e6)
    }
    // One every eighth of a second, and the last ones are left to fly out.
    return animate((seconds) => {
      while (fired < Math.min(FIRED, seconds * 8)) fire(fired / 8)
      draw(seconds)
      return seconds < FIRED / 8 + 4
    })
  }, `${energy} ${spread}`)

  return (
    <Stage
      canvas={canvas}
      label={
        spread
          ? "With the charge spread through the whole atom, every alpha particle goes straight through"
          : `Alpha particles at ${energy} MeV fly past a gold nucleus. Most bend a little, and those aimed closest come back.`
      }
      controls={
        <>
          <Slider
            label="Energy"
            value={energy}
            min={2}
            max={10}
            step={0.5}
            onChange={setEnergy}
            shown={`${energy.toFixed(1)} MeV`}
          />
          <Button
            size="lg"
            variant={spread ? "default" : "outline"}
            aria-pressed={spread}
            onClick={() => setSpread(!spread)}
          >
            {spread ? "Gather the charge" : "Spread the charge out"}
          </Button>
        </>
      }
      readout={
        `${counts.back} of ${counts.fired} back` +
        (spread
          ? ""
          : ` · in a foil 400 nm thick, 1 in ${Number(oneIn.toPrecision(2)).toLocaleString("en")}`)
      }
    />
  )
}
