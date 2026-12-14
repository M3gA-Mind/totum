import { useRef, useState } from "react"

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

// Tonomura and others, Phys. Rev. Lett. 56, 792 (1986); Osakabe and others, Phys. Rev. A 34, 815.
// Flux is counted in steps of h / 2e, which is what cold niobium holds. The phase between the way
// through the hole and the way around is e times the flux over h-bar, so the stripes in the hole
// move by flux / (h / e): half a stripe for each step.
const MOST = 10 // steps of flux on the slider; the warm magnet held about 9.2 (4.6 h / e)

/** How far the stripes in the hole move, as a share of their spacing. */
const shiftOf = (steps: number) => steps / 2

/** The image of the ring on the screen, with the stripes that electrons make around it. */
export default function HiddenMagnet() {
  const [steps, setSteps] = useState(1)
  const [cold, setCold] = useState(true)
  const shown = useRef(0)

  const canvas = useCanvas(({ pen, width, height }) => {
    const middle = { x: width / 2, y: height / 2 }
    const outer = Math.min(height * 0.36, width * 0.3)
    const inner = outer * 0.5
    const spacing = Math.max(18, width / 22)
    const from = shown.current
    const to = shiftOf(steps)

    function stripes(shift: number) {
      for (let x = 0; x < width; x++) {
        const light =
          Math.cos(Math.PI * ((x - middle.x) / spacing + shift)) ** 2
        pen.fillStyle = tint(INK.pale, 0.08 + 0.72 * light)
        pen.fillRect(x, 0, 1, height)
      }
    }

    function draw(shift: number, seconds: number) {
      pen.clearRect(0, 0, width, height)
      stripes(0)
      // Inside the hole the other way is behind by the phase, so its stripes move.
      pen.save()
      pen.beginPath()
      pen.arc(middle.x, middle.y, inner, 0, 2 * Math.PI)
      pen.clip()
      pen.clearRect(0, 0, width, height)
      stripes(shift)
      pen.restore()

      // The ring casts a shadow. Its field goes round inside it and never leaves.
      pen.fillStyle = INK.background
      pen.beginPath()
      pen.arc(middle.x, middle.y, outer, 0, 2 * Math.PI)
      pen.arc(middle.x, middle.y, inner, 0, 2 * Math.PI, true)
      pen.fill()
      const field = steps === 0 ? 0 : 0.35 + (0.5 * steps) / MOST
      pen.strokeStyle = tint(INK.amber, field)
      pen.lineWidth = 2
      pen.setLineDash([6, 8])
      pen.lineDashOffset = -seconds * 18
      pen.beginPath()
      pen.arc(middle.x, middle.y, (outer + inner) / 2, 0, 2 * Math.PI)
      pen.stroke()
      pen.setLineDash([])
      pen.lineWidth = 1
      pen.strokeStyle = cold ? INK.blue : INK.faint
      for (const r of [outer, inner]) {
        pen.beginPath()
        pen.arc(middle.x, middle.y, r, 0, 2 * Math.PI)
        pen.stroke()
      }

      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = tint(INK.background, 0.85)
      pen.fillRect(0, height - 24, width, 24)
      pen.fillStyle = INK.muted
      pen.textBaseline = "middle"
      pen.fillText("outside: no shift", 8, height - 12)
      pen.textAlign = "right"
      pen.fillText(
        `in the hole: moved ${(shift % 1).toFixed(2)}`,
        width - 8,
        height - 12
      )
      pen.textAlign = "left"
    }

    if (stillOnly()) {
      shown.current = to
      return draw(to, 0)
    }
    // The stripes slide to where the new flux puts them, and the field keeps going round.
    return animate((seconds) => {
      const share = Math.min(1, seconds / 0.7)
      const now = from + (to - from) * (1 - (1 - share) ** 3)
      shown.current = now
      draw(now, seconds)
      return seconds < 12
    })
  }, `${steps} ${cold}`)

  const shift = shiftOf(steps) % 1

  return (
    <Stage
      canvas={canvas}
      label={`A ring with ${steps.toFixed(cold ? 0 : 1)} ${steps === 1 ? "step" : "steps"} of flux inside. Outside it the stripes stay, and in its hole they are moved by ${shift.toFixed(2)} of a stripe`}
      controls={
        <>
          <Slider
            label="Flux"
            value={steps}
            min={0}
            max={MOST}
            step={cold ? 1 : 0.1}
            onChange={setSteps}
            shown={`${steps.toFixed(cold ? 0 : 1)} × h/2e`}
          />
          <Button
            size="lg"
            variant={cold ? "default" : "outline"}
            aria-pressed={cold}
            onClick={() => {
              if (!cold) setSteps(Math.round(steps))
              setCold(!cold)
            }}
          >
            {cold ? "Warm the ring" : "Cool the ring"}
          </Button>
        </>
      }
      readout={
        cold
          ? `cold niobium: ${shift === 0 ? "no shift" : "half a stripe"}`
          : `warm: shifted by ${shift.toFixed(2)}`
      }
    />
  )
}
