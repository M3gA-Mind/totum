import { useRef, useState } from "react"

import { Button } from "@/components/ui/button"
import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"

// Cavendish's instrument, as in the program (Phil. Trans. R. Soc. 88, 469, 1798).
const INCH = 0.0254
const GRAIN = 64.79891e-6
const LEAD = 2_439_000 * GRAIN
const SMALL = 11_262 * GRAIN
const MOVING = SMALL + 398 * GRAIN // the arm is slow to move, like 398 grains more on each ball
const ARM = 36.65 * INCH
const POINTER = 38.3 * INCH
const APART = 8.85 * INCH
const AIM = 0.9779 * (0.9983 + 0.0139 + 0.0077) // his corrections to the pull
const GRAVITY = 6.6743e-11 // as known today: the instrument is built with it
const WIRE = MOVING * (Math.PI / 423) ** 2 // stiff enough for a swing of 7 minutes
const PULL = GRAVITY * LEAD * SMALL * AIM
const DIVISION = INCH / 20 // at the pointer
const toDivisions = (x: number) => (x * POINTER) / ARM / DIVISION
// The densities in the last column of his table, water being 1.
const HIS = [
  5.5, 5.61, 4.88, 5.07, 5.26, 5.55, 5.36, 5.29, 5.58, 5.65, 5.57, 5.53, 5.62,
  5.29, 5.44, 5.34, 5.79, 5.1, 5.27, 5.39, 5.42, 5.47, 5.63, 5.34, 5.46, 5.3,
  5.75, 5.68, 5.85,
]
const TODAY = 5.513

/** Gravity and the Earth's density from what the pointer shows, as the program reads it. */
function weigh(moved: number, swing: number) {
  const aside = (moved / 2) * DIVISION * (ARM / POINTER)
  const strength =
    (MOVING * (Math.PI / swing) ** 2 * aside) /
    AIM /
    ((LEAD * SMALL) / APART ** 2)
  const surface = 39.14 * INCH * Math.PI ** 2 // a seconds pendulum in London
  const radius = (41_800_000 * 12 * INCH) / 2
  return {
    strength,
    density: surface / (strength * (4 / 3) * Math.PI * radius) / 1000,
  }
}

type Arm = {
  x: number
  v: number
  t: number
  side: number
  /** When the lead was last moved, and where the arm has turned back since. */
  since: number
  turns: [number, number][]
  /** The density of the Earth that the last reading gave. */
  density?: number
  history: [number, number][]
}

/** Swings the arm for `seconds`, with the lead on `side`; calls `turn` where it turns back. */
function swing(
  arm: Arm,
  seconds: number,
  turn: (t: number, x: number) => void
) {
  for (let i = 0; i < seconds; i++) {
    const lead = (arm.side * PULL) / (APART - arm.side * arm.x) ** 2
    const v =
      arm.v + ((lead - WIRE * arm.x - (MOVING / 7200) * arm.v) / MOVING) * 1
    if (arm.v * v < 0 || (arm.v !== 0 && v === 0)) turn(arm.t, arm.x)
    arm.v = v
    arm.x += v
    arm.t += 1
    if (arm.t % 5 === 0) arm.history.push([arm.t, toDivisions(arm.x)])
  }
}

function resting(side: number): number {
  let x = 0
  for (let i = 0; i < 50; i++)
    x = (side * PULL) / (APART - side * x) ** 2 / WIRE
  return x
}

/** A torsion balance, and the lead balls that turn it. */
export default function WeighingTheEarth() {
  const [side, setSide] = useState(-1)
  const [found, setFound] = useState<{ moved: number; swing: number } | null>(
    null
  )
  const [waiting, setWaiting] = useState(false)
  const arm = useRef<Arm>({
    x: resting(-1),
    v: 0,
    t: 0,
    side: -1,
    since: -Infinity,
    turns: [],
    history: [
      [-2400, toDivisions(resting(-1))],
      [0, toDivisions(resting(-1))],
    ],
  })
  const rest = useRef(resting(-1))

  const canvas = useCanvas(({ pen, width, height }) => {
    const state = arm.current
    if (state.side !== side)
      [state.side, state.since, state.turns] = [side, state.t, []]
    const turns = state.turns
    const top = height * 0.72
    const box = Math.min(top, width * 0.4)
    const plot = {
      left: box + 40,
      right: width - 12,
      top: 16,
      bottom: top - 22,
    }
    const line = { left: 12, right: width - 12, y: height * 0.88 }
    const dOf = (d: number) =>
      line.left + ((d - 4.8) / 1.15) * (line.right - line.left)

    function onTurn(t: number, x: number) {
      if (turns.length >= 3) return
      turns.push([t, x])
      if (turns.length < 3) return
      const [[t0, a], [, b], [t2, c]] = turns
      const middle = (a + 2 * b + c) / 4
      const found = {
        moved: Math.abs(toDivisions(middle - rest.current)),
        swing: (t2 - t0) / 2,
      }
      setFound(found)
      rest.current = middle
      state.density = weigh(found.moved, found.swing).density
      setWaiting(false)
    }

    function draw() {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // From above: the arm on its wire, turned twenty times more than it really is.
      const [cx, cy, reach] = [box / 2, top / 2, box * 0.34]
      const turn = (state.x / ARM) * 20
      pen.strokeStyle = INK.faint
      pen.strokeRect(6, 6, box - 12, top - 12)
      pen.fillStyle = INK.muted
      pen.fillText(
        box > 180 ? "from above, turns × 20" : "turns × 20",
        12,
        top - 14
      )
      // Not to scale: the lead stands further off, so that the larger turning fits.
      const off = reach * 0.45
      pen.fillStyle = "#8f8a9e"
      for (const s of [1, -1]) {
        pen.beginPath()
        pen.arc(
          cx + s * reach,
          cy - s * side * off,
          reach * 0.16,
          0,
          2 * Math.PI
        )
        pen.fill()
      }
      const [ex, ey] = [reach * Math.cos(turn), reach * Math.sin(turn)]
      pen.strokeStyle = INK.pale
      pen.lineWidth = 2
      pen.beginPath()
      pen.moveTo(cx - ex, cy + ey)
      pen.lineTo(cx + ex, cy - ey)
      pen.stroke()
      pen.fillStyle = INK.amber
      for (const s of [1, -1]) {
        pen.beginPath()
        pen.arc(
          cx + s * ex,
          cy - s * ey,
          Math.max(3, reach * 0.04),
          0,
          2 * Math.PI
        )
        pen.fill()
      }
      // The pointer, over the last forty minutes.
      const now = state.t
      const tOf = (t: number) =>
        plot.right - ((now - t) / 2400) * (plot.right - plot.left)
      const yOf = (d: number) =>
        (plot.top + plot.bottom) / 2 - (d / 10) * ((plot.bottom - plot.top) / 2)
      pen.lineWidth = 1
      pen.strokeStyle = INK.faint
      pen.fillStyle = INK.muted
      for (const d of [-10, -5, 0, 5, 10]) {
        pen.beginPath()
        pen.moveTo(plot.left, yOf(d))
        pen.lineTo(plot.right, yOf(d))
        pen.stroke()
        pen.fillText(`${d}`, box + 14, yOf(d) + 4)
      }
      pen.fillText("pointer, in 1/20 inch", plot.left, plot.bottom + 16)
      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.save()
      pen.beginPath()
      pen.rect(plot.left, 0, plot.right - plot.left, top)
      pen.clip()
      pen.beginPath()
      for (const [t, d] of state.history)
        if (now - t <= 5000) pen.lineTo(tOf(t), yOf(d))
      pen.stroke()
      pen.restore()
      pen.fillStyle = INK.green
      for (const [t, x] of turns) {
        pen.beginPath()
        pen.arc(tOf(t), yOf(toDivisions(x)), 4, 0, 2 * Math.PI)
        pen.fill()
      }
      // His 29 results, and what today's value is.
      pen.fillStyle = INK.muted
      pen.fillText(
        "his 29 densities of the Earth (measured)",
        line.left,
        line.y - 16
      )
      pen.fillRect(line.left, line.y, line.right - line.left, 1)
      pen.fillStyle = INK.pale
      for (const d of HIS) {
        pen.beginPath()
        pen.arc(dOf(d), line.y, 2.5, 0, 2 * Math.PI)
        pen.fill()
      }
      pen.fillStyle = INK.green
      pen.fillRect(dOf(TODAY) - 1, line.y - 6, 2, 12)
      pen.fillText(`today ${TODAY}`, dOf(TODAY) - 30, line.y + 22)
      pen.fillStyle = INK.muted
      pen.fillText("5 × water", dOf(5) - 6, line.y + 22)
      if (state.density) {
        pen.fillStyle = INK.amber
        pen.beginPath()
        pen.arc(dOf(state.density), line.y - 8, 4, 0, 2 * Math.PI)
        pen.fill()
        pen.fillText("this arm", dOf(state.density) + 7, line.y - 4)
      }
    }

    const left = state.since + 2400 - state.t
    if (!(left > 0) || stillOnly()) {
      if (left > 0) swing(state, left, onTurn)
      return draw()
    }
    // Two minutes of the arm in each second, for twenty minutes.
    let last = 0
    return animate((seconds) => {
      const step = Math.round(Math.min(seconds - last, 0.1) * 120)
      swing(state, Math.min(step, state.since + 2400 - state.t), onTurn)
      last = seconds
      draw()
      return state.t < state.since + 2400
    })
  }, side)

  const result = found && weigh(found.moved, found.swing)
  return (
    <Stage
      canvas={canvas}
      label={
        result
          ? `The arm swung to a new resting place ${found.moved.toFixed(1)} divisions away, which gives the Earth ${result.density.toFixed(2)} times the density of water`
          : "A torsion balance at rest, with the heavy lead balls on one side of the small ones"
      }
      controls={
        <Button
          size="lg"
          variant="outline"
          disabled={waiting}
          onClick={() => {
            setWaiting(true)
            setSide(-side)
          }}
        >
          {waiting ? "Wait for three turns" : "Swing the lead round"}
        </Button>
      }
      readout={
        result
          ? `moved ${found.moved.toFixed(2)} divisions (his: 5.5 to 6.3), one swing ${(found.swing / 60).toFixed(2)} min, so G = ${result.strength.toExponential(3)}, the Earth ${result.density.toFixed(2)} × water`
          : "His arm moved 5.5 to 6.3 divisions"
      }
    />
  )
}
