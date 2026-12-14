import { useRef, useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The Sun, as in `orbits`, and the angle at its edge, 4 G M / (c^2 R), in arcseconds.
const PULL = 1.3271244e20
const RADIUS = 6.957e8
const C = 299792458
const EINSTEIN = ((4 * PULL) / (C ** 2 * RADIUS)) * (648000 / Math.PI)
const FORECASTS = { nothing: 0, Newton: EINSTEIN / 2, Einstein: EINSTEIN }
type Rule = keyof typeof FORECASTS

// The seven stars on the plates from Sobral: distance from the middle of the Sun in its radii,
// how far each seemed to move outwards in arcseconds, and its probable error (Bauer, Science 51,
// 581, 1920). A standard error is 1.48 probable ones, as in the program.
const STARS = [
  [1.99, 1.02, 0.02],
  [2.04, 0.97, 0.05],
  [2.35, 0.84, 0.03],
  [3.27, 0.54, 0.05],
  [4.34, 0.56, 0.04],
  [5.19, 0.32, 0.05],
  [5.38, 0.2, 0.06],
]
// Where round the Sun each star stood is not in the program; these directions are only for show.
// The far ones lie near the level, so that all fit on a wide, low strip.
const DIRECTIONS = [1.2, 4.4, 2.2, 5.6, 3.5, 0.25, 3.0]
// The angle at the edge from the Sobral plates (Dyson, Eddington, and Davidson, 1920).
const SOBRAL = { value: 1.98, error: 0.18 }
// On the sky the shifts are a thousandth of the Sun's radius. Drawn this many times larger.
const ENLARGE = 300
// Seen from the Earth, the radius of the Sun is about 950 arcseconds.
const SUN_ON_THE_SKY = 950

/** The plates of 1919, against what each of three rules forecasts. */
export default function EclipseOf1919() {
  const [rule, setRule] = useState<Rule>("Einstein")
  const shown = useRef(0)

  const canvas = useCanvas(({ pen, width, height }) => {
    const wide = width >= 560
    const sky = wide
      ? { x: 0, y: 0, w: Math.min(height, width * 0.45), h: height }
      : { x: 0, y: 0, w: width, h: height * 0.42 }
    const plot = wide
      ? { x: sky.w + 36, y: 18, w: width - sky.w - 52, h: height - 52 }
      : { x: 36, y: sky.h + 14, w: width - 50, h: height - sky.h - 46 }
    const sun = Math.min(sky.w / 12.4, sky.h / 5.8)
    const cx = sky.x + sky.w / 2
    const cy = sky.y + sky.h / 2
    const across = (far: number) => plot.x + ((far - 0.7) / 5.3) * plot.w
    const up = (shift: number) => plot.y + plot.h - (shift / 2.4) * plot.h

    function draw(edge: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // The covered Sun, its glow, and the stars beside it, pushed outwards.
      const glow = pen.createRadialGradient(cx, cy, sun, cx, cy, sun * 2.6)
      glow.addColorStop(0, "rgba(248, 234, 246, 0.55)")
      glow.addColorStop(1, "rgba(248, 234, 246, 0)")
      pen.fillStyle = glow
      pen.fillRect(sky.x, sky.y, sky.w, sky.h)
      pen.fillStyle = "#000"
      pen.beginPath()
      pen.arc(cx, cy, sun, 0, 2 * Math.PI)
      pen.fill()
      STARS.forEach(([far], i) => {
        const [dx, dy] = [Math.cos(DIRECTIONS[i]), Math.sin(DIRECTIONS[i])]
        const moved = far + ((edge / far) * ENLARGE) / SUN_ON_THE_SKY
        pen.strokeStyle = INK.faint
        pen.beginPath()
        pen.moveTo(cx + dx * far * sun, cy + dy * far * sun)
        pen.lineTo(cx + dx * moved * sun, cy + dy * moved * sun)
        pen.stroke()
        pen.fillStyle = INK.faint
        pen.beginPath()
        pen.arc(cx + dx * far * sun, cy + dy * far * sun, 2.5, 0, 2 * Math.PI)
        pen.fill()
        pen.fillStyle = INK.pale
        pen.beginPath()
        pen.arc(
          cx + dx * moved * sun,
          cy + dy * moved * sun,
          2.5,
          0,
          2 * Math.PI
        )
        pen.fill()
      })
      pen.fillStyle = INK.muted
      pen.fillText(
        `shifts drawn ${ENLARGE} times larger`,
        sky.x + 8,
        sky.y + 18
      )

      // Shift against distance: the forecast, and what the plates gave.
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(plot.x, plot.y)
      pen.lineTo(plot.x, plot.y + plot.h)
      pen.lineTo(plot.x + plot.w, plot.y + plot.h)
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.textAlign = "right"
      for (const shift of [0, 1, 2])
        pen.fillText(`${shift}″`, plot.x - 6, up(shift) + 4)
      pen.textAlign = "center"
      for (const far of [1, 2, 3, 4, 5, 6])
        pen.fillText(`${far}`, across(far), plot.y + plot.h + 15)
      pen.textAlign = "right"
      pen.fillText(
        "distance from the Sun, in its radii",
        plot.x + plot.w,
        plot.y + 8
      )
      pen.textAlign = "left"

      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.beginPath()
      for (let far = 1; far <= 6; far += 0.05)
        pen.lineTo(across(far), up(edge / far))
      pen.stroke()
      pen.lineWidth = 1

      pen.strokeStyle = INK.green
      pen.fillStyle = INK.green
      for (const [far, shift, probable] of STARS) {
        const error = 1.48 * probable
        pen.beginPath()
        pen.moveTo(across(far), up(shift - error))
        pen.lineTo(across(far), up(shift + error))
        pen.stroke()
        pen.beginPath()
        pen.arc(across(far), up(shift), 3, 0, 2 * Math.PI)
        pen.fill()
      }
      pen.strokeStyle = INK.amber
      pen.fillStyle = INK.amber
      const edgeX = across(1)
      pen.beginPath()
      pen.moveTo(edgeX, up(SOBRAL.value - SOBRAL.error))
      pen.lineTo(edgeX, up(SOBRAL.value + SOBRAL.error))
      pen.stroke()
      pen.fillRect(edgeX - 3, up(SOBRAL.value) - 3, 6, 6)
      pen.fillText("Sobral, measured", edgeX + 8, up(SOBRAL.value) + 4)
      pen.fillStyle = INK.green
      pen.fillText("seven stars, measured", across(2.4) + 8, up(1.02))
      pen.fillStyle = INK.violet
      pen.fillText(
        `forecast: ${edge.toFixed(2)}″ at the edge`,
        across(2.6),
        up(1.55)
      )
    }

    const from = shown.current
    const to = FORECASTS[rule]
    if (stillOnly()) {
      shown.current = to
      return draw(to)
    }
    return animate((seconds) => {
      const t = Math.min(1, seconds / 1.2)
      shown.current = from + (to - from) * (1 - (1 - t) ** 3)
      draw(shown.current)
      return t < 1
    })
  }, rule)

  const names: Record<Rule, string> = {
    nothing: "Light feels nothing",
    Newton: "Newton",
    Einstein: "Einstein",
  }
  return (
    <Stage
      canvas={canvas}
      label={`Stars beside the covered Sun, moved outwards as ${names[rule]} forecasts: ${FORECASTS[rule].toFixed(2)} arcseconds at its edge. The seven measured stars lie ${rule === "Einstein" ? "near that curve" : "well above it"}.`}
      controls={(Object.keys(names) as Rule[]).map((name) => (
        <Button
          key={name}
          variant={rule === name ? "default" : "outline"}
          aria-pressed={rule === name}
          onClick={() => setRule(name)}
        >
          {names[name]}
        </Button>
      ))}
      readout={`${FORECASTS[rule].toFixed(2)}″ forecast · 1.98 ± 0.18″ measured`}
    />
  )
}
