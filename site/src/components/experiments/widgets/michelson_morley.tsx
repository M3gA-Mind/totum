import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// As in the program: an arm of 11 m holds 2e7 waves of yellow light, and the Earth moves at
// 29.8 km/s on its orbit (`orbits`). In an ether, turning the instrument moves the stripes by
// (L / wavelength) (v / c)^2 cos 2θ: to and fro by 0.39 of a stripe in all, as `shift` says.
const WAVES = 20_000_000
const SPEED = 29784.65 / 299792458
const SWING = 2 * WAVES * SPEED ** 2

// Michelson and Morley, Am. J. Sci. 34, 333 (1887): the readings at 16 marks in one turn and the
// first mark again, in divisions, each the mean of six turns. The stripes were 50 divisions apart.
const DAYS = {
  "8 July, noon":
    "44.7 44.0 43.5 39.7 35.2 34.7 34.3 32.5 28.2 26.2 23.8 23.2 20.3 18.7 17.5 16.8 13.7",
  "9 July, noon":
    "57.4 57.3 58.2 59.2 58.7 60.2 60.8 62.0 61.5 63.3 65.8 67.3 69.7 70.7 73.0 70.2 72.2",
  "11 July, noon":
    "27.3 23.5 22.0 19.3 19.2 19.3 18.7 18.8 16.2 14.3 13.3 12.8 13.3 12.3 10.2 7.3 6.5",
  "8 July, evening":
    "61.2 63.3 63.3 68.2 67.7 69.3 70.3 69.8 69.0 71.3 71.3 70.5 71.2 71.2 70.5 72.5 75.7",
  "9 July, evening":
    "26.0 26.0 28.2 29.2 31.5 32.0 31.3 31.7 33.0 35.8 36.5 37.3 38.8 41.0 42.7 43.7 44.0",
  "12 July, evening":
    "66.8 66.5 66.0 64.3 62.2 61.0 61.3 59.7 58.2 55.7 53.7 54.7 55.0 58.2 58.5 57.0 56.0",
}
const NAMES = Object.keys(DAYS) as (keyof typeof DAYS)[]

/** Where the stripes stood at each mark, in stripes, with the steady drift taken out. */
function day(name: keyof typeof DAYS) {
  const numbers = DAYS[name].split(" ").map(Number)
  const drift = (numbers[16] - numbers[0]) / 16
  const steady = numbers.slice(0, 16).map((x, k) => x - drift * k)
  const mean = steady.reduce((a, b) => a + b) / 16
  const places = steady.map((x) => (x - mean) / 50)
  // As the program measures it: the wobble that goes to and fro twice in each turn.
  const [a, b] = [Math.cos, Math.sin].map(
    (wave) =>
      places.reduce((sum, y, k) => sum + y * wave((Math.PI * k) / 4), 0) / 8
  )
  return { places, swing: 2 * Math.hypot(a, b) }
}

/** The instrument turns on its pool of mercury, and the stripes move, or do not. */
export default function MichelsonMorley() {
  const [ether, setEther] = useState(true)
  const [which, setWhich] = useState(0)
  const name = NAMES[which]
  const seen = day(name)

  const canvas = useCanvas(({ pen, width, height }) => {
    const size = Math.min(height - 80, width * 0.36)
    const centre = { x: 12 + size / 2, y: 12 + size / 2 }
    const plot = {
      left: size + 54,
      right: width - 10,
      top: 20,
      bottom: height - 30,
    }
    const y = (stripes: number) =>
      (plot.top + plot.bottom) / 2 -
      (stripes / 0.3) * ((plot.bottom - plot.top) / 2)
    const x = (turn: number) => plot.left + turn * (plot.right - plot.left)
    const predicted = (turn: number) =>
      ether ? (SWING / 2) * Math.cos(4 * Math.PI * turn) : 0

    function draw(turn: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.textBaseline = "middle"

      // The instrument from above: two arms at right angles, turned by `turn` of a circle.
      const angle = 2 * Math.PI * turn
      const arm = size * 0.42
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.arc(centre.x, centre.y, size / 2, 0, 2 * Math.PI)
      pen.stroke()
      for (const [quarter, shade] of [
        [0, INK.amber],
        [1, INK.blue],
      ] as const) {
        const a = angle + (quarter * Math.PI) / 2
        pen.strokeStyle = shade
        pen.lineWidth = 2
        pen.beginPath()
        pen.moveTo(centre.x, centre.y)
        pen.lineTo(centre.x + arm * Math.cos(a), centre.y + arm * Math.sin(a))
        pen.stroke()
        pen.fillStyle = INK.pale
        pen.fillRect(
          centre.x + arm * Math.cos(a) - 3,
          centre.y + arm * Math.sin(a) - 3,
          6,
          6
        )
      }
      pen.lineWidth = 1
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      pen.fillText(
        ether ? "← ether wind, 30 km/s" : "no ether",
        centre.x,
        size + 22
      )

      // The eyepiece: stripes 24 px apart, moved as this world says.
      const eye = { top: size + 36, height: 16, left: 12, width: size }
      for (let px = 0; px < eye.width; px++) {
        const light =
          Math.cos(Math.PI * ((px - eye.width / 2) / 24 + predicted(turn))) ** 2
        pen.fillStyle = `rgba(255, 220, 140, ${0.06 + 0.8 * light})`
        pen.fillRect(eye.left + px, eye.top, 1, eye.height)
      }

      // The plot: where the stripes stand at each part of a turn.
      pen.fillStyle = INK.muted
      pen.strokeStyle = INK.faint
      for (const s of [-0.2, 0, 0.2]) {
        pen.beginPath()
        pen.moveTo(plot.left, y(s))
        pen.lineTo(plot.right, y(s))
        pen.stroke()
      }
      pen.textAlign = "right"
      pen.fillText("+0.2", plot.left - 4, y(0.2))
      pen.fillText("0", plot.left - 4, y(0))
      pen.fillText("−0.2", plot.left - 4, y(-0.2))
      pen.textAlign = "center"
      pen.fillText("one turn", (plot.left + plot.right) / 2, plot.bottom + 18)
      pen.textAlign = "left"
      pen.fillText("stripes moved", plot.left, plot.top - 10)

      if (turn < 1) {
        pen.strokeStyle = INK.muted
        pen.beginPath()
        pen.moveTo(x(turn), plot.top)
        pen.lineTo(x(turn), plot.bottom)
        pen.stroke()
      }
      pen.strokeStyle = ether ? INK.amber : INK.green
      pen.lineWidth = 2
      pen.beginPath()
      for (let t = 0; t <= turn; t += 0.004) pen.lineTo(x(t), y(predicted(t)))
      pen.stroke()
      pen.lineWidth = 1
      pen.fillStyle = INK.pale
      seen.places.forEach((place, k) => {
        if (k / 16 > turn) return
        pen.beginPath()
        pen.arc(x(k / 16), y(place), 3, 0, 2 * Math.PI)
        pen.fill()
      })
      pen.textAlign = "right"
      pen.fillText(`● measured, ${name}`, plot.right, plot.bottom - 8)
      pen.fillStyle = ether ? INK.amber : INK.green
      pen.fillText(
        ether ? "— with an ether" : "— with relativity",
        plot.right,
        plot.top + 8
      )
      pen.textAlign = "left"
    }

    if (stillOnly()) return draw(1)
    // One turn takes ten seconds, slow as the stone on its mercury.
    return animate((seconds) => {
      draw(Math.min(1, seconds / 10))
      return seconds < 10
    })
  }, `${ether} ${which}`)

  return (
    <Stage
      canvas={canvas}
      label={`The instrument turns once. ${
        ether
          ? "With an ether the stripes would swing to and fro by 0.39 of a stripe"
          : "With relativity they stay put"
      }. On ${name} they moved by ${seen.swing.toFixed(3)}`}
      controls={
        <>
          <Button
            size="lg"
            variant={ether ? "default" : "outline"}
            aria-pressed={ether}
            onClick={() => setEther(!ether)}
          >
            {ether ? "Take the ether away" : "Fill space with ether"}
          </Button>
          <button
            className="link text-sm"
            onClick={() => setWhich((which + 1) % NAMES.length)}
          >
            Another day
          </button>
        </>
      }
      readout={`moved ${seen.swing.toFixed(3)}, ether says ${SWING.toFixed(2)}`}
    />
  )
}
