import { useState } from "react"

import {
  animate,
  NIGHT,
  Slider,
  Stage,
  stillOnly,
  tint,
  useCanvas,
} from "../stage"
import { Button } from "@/components/ui/button"

// Distances are in units of G M / c^2, as in the program. The disc of gas goes from the last
// orbit of a still hole, 6, out to 20.
const INNER = 6
const OUTER = 20
const SHADOW = Math.sqrt(27) // light that passes closer is caught
const AIM = 0.05 // how far apart the rays that are followed pass

// The rings that were seen, and what the stars round each hole foretold, in millionths of an
// arcsecond with one standard error: the table that the program prints. Sources: Event Horizon
// Telescope, ApJL 930, L12 (2022) and ApJL 875, L1 (2019); GRAVITY, A&A 647, A59 (2021).
const HOLES = {
  "Our galaxy": { seen: [51.8, 2.3], told: [53.3, 0.9] },
  M87: { seen: [42.0, 3.0], told: [37.9, 9.9] },
} as const
type Hole = keyof typeof HOLES

type Point = { near: number; cosine: number; first: boolean }

/**
 * Light sent in from far away with each aim, followed until it leaves or reaches the edge. Its
 * nearness 1/r goes round as u'' = 3u^2 - u, which is what the curved path of light obeys.
 */
const rays: Point[][] = (() => {
  const all: Point[][] = []
  const step = 0.01
  for (let n = 1; n * AIM <= 26; n++) {
    let u = 0
    let pace = 1 / (n * AIM)
    let angle = 0
    const path: Point[] = []
    const speed = (u: number) => 3 * u * u - u
    while (u >= 0 && u <= 0.5 && angle < 4 * Math.PI) {
      path.push({ near: u, cosine: Math.cos(angle), first: angle < Math.PI })
      // One step of Runge and Kutta.
      const k1 = [pace, speed(u)]
      const k2 = [pace + (step / 2) * k1[1], speed(u + (step / 2) * k1[0])]
      const k3 = [pace + (step / 2) * k2[1], speed(u + (step / 2) * k2[0])]
      const k4 = [pace + step * k3[1], speed(u + step * k3[0])]
      u += (step / 6) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
      pace += (step / 6) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
      angle += step
    }
    path.push({ near: u, cosine: Math.cos(angle), first: angle < Math.PI })
    all.push(path)
  }
  return all
})()

/** How far out a ray is when it has gone round this far, in its first half turn or the next. */
function meets(ray: Point[], cosine: number, first: boolean): number | null {
  for (let i = 1; i < ray.length; i++) {
    const a = ray[i - 1]
    const b = ray[i]
    if (b.first !== first) continue
    if (
      Math.min(a.cosine, b.cosine) <= cosine &&
      cosine <= Math.max(a.cosine, b.cosine)
    ) {
      const near =
        a.near +
        ((b.near - a.near) * (cosine - a.cosine)) / (b.cosine - a.cosine || 1)
      return near > 0 ? 1 / near : null
    }
  }
  return null
}

/** The light that arrives at a point of the picture, as `look` in the program works it out. */
function look(right: number, up: number, seen: number): number {
  const tilt = Math.sin(seen)
  const aim = Math.hypot(right, up)
  const ray =
    rays[Math.min(Math.max(Math.round(aim / AIM), 1), rays.length) - 1]
  const lean = (up * tilt) / aim
  const cosine = -lean / Math.sqrt(Math.cos(seen) ** 2 + lean ** 2)
  for (const [first, wanted] of [
    [true, cosine],
    [false, -cosine],
  ] as const) {
    const distance = meets(ray, wanted, first)
    if (distance && INNER < distance && distance < OUTER) {
      // The disc shines as in `accretion`; gas coming towards us looks brighter, and light loses
      // energy on its way out.
      const glow = (1 - Math.sqrt(INNER / distance)) / distance ** 3
      const changed =
        Math.sqrt(1 - 3 / distance) / (1 + (right * tilt) / distance ** 1.5)
      return glow * changed ** 4
    }
  }
  return 0
}

/** The shade of a point of the picture, from black through amber to white. */
function shade(light: number): string {
  const t = Math.sqrt(Math.sqrt(light)) // the eye sees equal ratios as equal steps
  const mix = (a: number[], b: number[], s: number) =>
    a.map((x, i) => Math.round(x + (b[i] - x) * s)).join(", ")
  const dark = [30, 16, 39]
  const amber = [255, 176, 112]
  const pale = [248, 234, 246]
  return `rgb(${t < 0.85 ? mix(dark, amber, t / 0.85) : mix(amber, pale, (t - 0.85) / 0.15)})`
}

/** A thin disc of gas around a still black hole, drawn by following light backwards. */
export default function PictureOfABlackHole() {
  const [degrees, setDegrees] = useState(80)
  const [hole, setHole] = useState<Hole>("Our galaxy")
  const { seen, told } = HOLES[hole]

  const canvas = useCanvas(({ pen, width, height }) => {
    const angle = (degrees * Math.PI) / 180
    const tall = Math.max(12, 21 * Math.cos(angle) + 3)
    const scale = Math.min(width / 46, height / (2 * tall))
    const middle = { x: width / 2, y: height / 2 }
    const cell = 2
    const rows = Math.ceil(height / cell)
    const columns = Math.ceil(width / cell)
    const lights: number[][] = []
    let brightest = 0
    let done = 0

    function render(until: number) {
      for (; done < until; done++) {
        const up = (middle.y - (done + 0.5) * cell) / scale
        const row: number[] = []
        for (let c = 0; c < columns; c++) {
          const right = ((c + 0.5) * cell - middle.x) / scale
          const light = look(right, up, angle)
          brightest = Math.max(brightest, light)
          row.push(light)
        }
        lights.push(row)
      }
    }

    function paint(from: number, to: number) {
      for (let r = from; r < to; r++)
        lights[r].forEach((light, c) => {
          if (!light) return
          pen.fillStyle = shade(light / brightest)
          pen.fillRect(c * cell, r * cell, cell, cell)
        })
    }

    // The rows are drawn as they are worked out, and all again once the brightest is known.
    function draw() {
      // The sky is dark in either theme, so this picture is drawn at night.
      pen.fillStyle = NIGHT.background
      pen.fillRect(0, 0, width, height)
      paint(0, rows)
      // The ring that was seen, in units of G M / c^2: its width over the one foretold, times
      // the width of the shadow. One standard error each way.
      const ratio = seen[0] / told[0]
      const spread = Math.hypot(seen[1] / seen[0], told[1] / told[0])
      const ring = SHADOW * ratio * scale
      pen.strokeStyle = tint(NIGHT.green, 0.35)
      pen.lineWidth = Math.max(1.5, 2 * ring * spread)
      pen.beginPath()
      pen.arc(middle.x, middle.y, ring, 0, 2 * Math.PI)
      pen.stroke()
      pen.lineWidth = 1
      pen.setLineDash([3, 4])
      pen.strokeStyle = NIGHT.pale
      pen.beginPath()
      pen.arc(middle.x, middle.y, SHADOW * scale, 0, 2 * Math.PI)
      pen.stroke()
      pen.setLineDash([])
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = NIGHT.muted
      pen.fillText("- - edge of the shadow, in theory", 12, height - 34)
      pen.fillStyle = NIGHT.green
      pen.fillText(
        `— ring measured round ${hole === "M87" ? "M87" : "ours"}`,
        12,
        height - 16
      )
    }

    if (stillOnly()) {
      render(rows)
      return draw()
    }
    return animate((seconds) => {
      const from = done
      render(Math.min(rows, Math.ceil((rows * seconds) / 1.2)))
      if (done < rows) return paint(from, done)
      draw()
      return false
    })
  }, `${degrees} ${hole}`)

  return (
    <Stage
      canvas={canvas}
      label={`A thin disc of gas round a black hole, tilted ${degrees} degrees from face on: a bright arc on the side that comes towards us, and the far side of the disc bent up over a dark shadow. A ring marks the size measured round ${hole === "M87" ? "M87" : "the hole in our galaxy"}.`}
      controls={
        <>
          <Slider
            label="Tilt"
            value={degrees}
            min={10}
            max={88}
            step={2}
            onChange={setDegrees}
            shown={`${degrees}°`}
          />
          {(Object.keys(HOLES) as Hole[]).map((name) => (
            <Button
              key={name}
              size="sm"
              variant={name === hole ? "default" : "outline"}
              aria-pressed={name === hole}
              onClick={() => setHole(name)}
            >
              {name}
            </Button>
          ))}
        </>
      }
      readout={`seen ${seen[0].toFixed(1)} ± ${seen[1].toFixed(1)} µas · foretold ${told[0].toFixed(1)} ± ${told[1].toFixed(1)}`}
    />
  )
}
