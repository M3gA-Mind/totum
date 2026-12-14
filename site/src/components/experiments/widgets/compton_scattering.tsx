import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// Compton's runs, in units of 0.1 nm: X-rays from molybdenum, and gamma rays from radium
// (Phys. Rev. 21, 483, 1923). For each angle in degrees, the wavelength that he measured after.
type Light = { name: string; before: number; seen: Record<number, number> }
const LIGHTS: Record<"x" | "gamma", Light> = {
  x: { name: "X-rays", before: 0.708, seen: { 90: 0.73 } },
  gamma: {
    name: "Gamma rays",
    before: 0.022,
    seen: { 45: 0.03, 90: 0.043, 135: 0.068 },
  },
}
const HC = 12.3984198 // keV times 0.1 nm: the energy of light from its wavelength.
const REST = 510.99895 // The energy of an electron at rest, in keV (CODATA).
const STEP = 0.0242631 // h / mc, in 0.1 nm: how much longer light gets at 90 degrees.
const OPENING = 10 // Degrees on each side of the detector, as in the program.
const SHOTS = 3000

/** The angle of one shot, in radians, and the wavelength that it leaves with. */
function shoot(before: number): [number, number] {
  const energy = HC / before
  for (;;) {
    const level = 2 * Math.random() - 1 // The cosine of the angle, any one as likely.
    const ratio = 1 / (1 + (energy / REST) * (1 - level))
    // How often light leaves at this angle (Klein and Nishina), with 1 for straight on.
    if (
      Math.random() <
      (ratio ** 2 * (ratio + 1 / ratio - (1 - level ** 2))) / 2
    )
      return [Math.acos(level), before / ratio]
  }
}

type Shot = {
  born: number
  angle: number
  side: number
  after: number
  spread: number
}

/** Light that bounces off electrons, and a detector at one angle that measures what arrives. */
export default function ComptonScattering() {
  const [hard, setHard] = useState(true)
  const [angle, setAngle] = useState(90)
  const [caught, setCaught] = useState({ mean: 0, number: 0 })
  const light = hard ? LIGHTS.gamma : LIGHTS.x
  const formula = light.before + STEP * (1 - Math.cos((angle * Math.PI) / 180))
  const seen = light.seen[angle]

  const canvas = useCanvas(({ pen, width, height }) => {
    const cx = width * 0.5
    const cy = height * 0.52
    const ring = Math.min(cx - 24, height * 0.42)
    const wave = Math.max(5, ring / 18) // Drawn length of the incoming wave.
    const flying: Shot[] = []
    const hits: Shot[] = []
    const inside = (a: number) =>
      Math.abs((a * 180) / Math.PI - angle) <= OPENING
    let fired = 0
    let sum = 0
    let number = 0

    function fire(count: number, now: number) {
      for (let k = 0; k < count; k++) {
        const [a, after] = shoot(light.before)
        const shot = {
          born: now,
          angle: a,
          side: Math.random() < 0.5 ? 1 : -1,
          after,
          spread: Math.random() * 8,
        }
        if (flying.length < 40) flying.push(shot)
        else land(shot)
      }
      fired += count
    }

    function land(shot: Shot) {
      hits.push(shot)
      if (shot.side > 0 && inside(shot.angle)) {
        sum += shot.after
        number++
      }
    }

    /** Blue for light as it came in, and redder as its wavelength grows, up to three times. */
    function colour(after: number) {
      const shift = Math.min(1, (after / light.before - 1) / 2)
      return `hsl(${220 - 220 * shift}, 90%, 72%)`
    }

    /** A short wave along a direction, as long as its wavelength says. */
    function packet(
      x: number,
      y: number,
      dx: number,
      dy: number,
      after: number
    ) {
      const length = (wave * after) / light.before
      pen.strokeStyle = colour(after)
      pen.lineWidth = 1.5
      pen.beginPath()
      for (let t = -2 * length; t <= 0; t += 1) {
        const side = Math.sin((2 * Math.PI * t) / length) * 4
        pen.lineTo(x + dx * t - dy * side, y + dy * t + dx * side)
      }
      pen.stroke()
    }

    function draw(now: number) {
      pen.clearRect(0, 0, width, height)
      // Where the light has gone so far, as ticks around the ring, in the colour it left with.
      pen.globalAlpha = 0.5
      for (const hit of hits) {
        pen.fillStyle = colour(hit.after)
        const r = ring + 4 + hit.spread
        pen.fillRect(
          cx + r * Math.cos(hit.angle) - 1,
          cy - hit.side * r * Math.sin(hit.angle) - 1,
          2,
          2
        )
      }
      pen.globalAlpha = 1
      // The beam, coming in from the left.
      pen.fillStyle = INK.faint
      pen.fillRect(0, cy - 0.5, cx, 1)
      // The detector.
      const a = (angle * Math.PI) / 180
      const o = (OPENING * Math.PI) / 180
      pen.strokeStyle = INK.amber
      pen.lineWidth = 5
      pen.beginPath()
      pen.arc(cx, cy, ring + 18, -a - o, -a + o)
      pen.stroke()
      // The light on its way: in from the left, then out at its angle.
      for (const shot of flying) {
        const t = now - shot.born
        if (t < 0.5) packet(cx - (1 - t / 0.5) * cx, cy, 1, 0, light.before)
        else {
          const r = ((t - 0.5) / 0.6) * ring
          const dx = Math.cos(shot.angle)
          const dy = -shot.side * Math.sin(shot.angle)
          packet(cx + dx * r, cy + dy * r, dx, dy, shot.after)
        }
      }
      pen.fillStyle = INK.violet
      pen.beginPath()
      pen.arc(cx, cy, 5, 0, 2 * Math.PI)
      pen.fill()
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.textAlign = "left"
      pen.fillText(`${light.before} Å in`, 8, cy - 14)
      pen.fillText("electron", cx + 10, cy + 18)
      pen.fillText("redder: a longer wavelength", 8, height - 10)
      pen.textAlign = "right"
      pen.fillText(`detector at ${angle}°`, width - 8, height - 10)
      setCaught({ mean: number ? sum / number : 0, number })
    }

    if (stillOnly()) {
      fire(SHOTS, -10)
      flying.splice(0).forEach(land)
      return draw(0)
    }
    return animate((now) => {
      while (flying.length && now - flying[0].born > 1.1) land(flying.shift()!)
      const due = Math.min(SHOTS, Math.floor(2 * now + 12 * now ** 2.5))
      if (due > fired) fire(due - fired, now)
      draw(now)
      return fired < SHOTS || flying.length > 0
    })
  }, `${hard} ${angle}`)

  const measured = caught.number
    ? `${caught.mean.toFixed(4)} Å from ${caught.number} caught`
    : "waiting for light"
  return (
    <Stage
      canvas={canvas}
      label={`${light.name} of ${light.before} Å bounce off electrons. At ${angle} degrees they come out at ${formula.toFixed(4)} Å by the formula${seen ? `, and Compton measured ${seen} Å` : ""}`}
      controls={
        <>
          <Slider
            label="Detector"
            value={angle}
            min={0}
            max={180}
            step={5}
            onChange={setAngle}
            shown={`${angle}°`}
          />
          <Button
            size="lg"
            variant={hard ? "outline" : "default"}
            aria-pressed={!hard}
            onClick={() => setHard(!hard)}
          >
            {hard ? "Use X-rays" : "Use gamma rays"}
          </Button>
        </>
      }
      readout={
        <>
          {measured}
          <br />
          formula {formula.toFixed(4)} Å{seen ? `, Compton saw ${seen} Å` : ""}
        </>
      }
    />
  )
}
