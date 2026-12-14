import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// The pendulum of the program: 1 m long, under standard gravity.
const LENGTH = 1
const GRAVITY = 9.80665
const SIMPLE = 2 * Math.PI * Math.sqrt(LENGTH / GRAVITY)
const STEP = 0.0005 // s, far finer than a frame

/** The true period, for a swing of any size below half a turn (Gauss, as in `oscillations`). */
function period(swing: number): number {
  let high = 1
  let low = Math.cos(swing / 2)
  for (let i = 0; i < 8; i++)
    [high, low] = [(high + low) / 2, Math.sqrt(high * low)]
  return SIMPLE / ((high + low) / 2)
}

/** Two pendulums let go together: one moved step by step under gravity, one by the simple formula. */
export default function Pendulum() {
  const [swing, setSwing] = useState(1)
  const [round, setRound] = useState(0)
  const real = period(swing)

  const canvas = useCanvas(({ pen, width, height }) => {
    // As large as fits: a swing above level reaches over the pivot.
    const over = Math.max(0, -Math.cos(swing))
    const arm = Math.min(
      (height - 56) / (1 + over),
      (width / 2 - 16) / Math.sin(Math.min(swing, Math.PI / 2))
    )
    const pivot = { x: width / 2, y: 24 + arm * over }
    // The angle and how fast it turns, moved by leapfrog steps as the program does.
    let angle = swing
    let turning = 0
    let now = 0

    function advance(until: number) {
      while (now + STEP <= until) {
        const middle = angle + (turning * STEP) / 2
        turning -= (GRAVITY / LENGTH) * Math.sin(middle) * STEP
        angle = middle + (turning * STEP) / 2
        now += STEP
      }
    }

    function bob(at: number, colour: string, filled: boolean) {
      const x = pivot.x + arm * Math.sin(at)
      const y = pivot.y + arm * Math.cos(at)
      pen.strokeStyle = colour
      pen.lineWidth = 1.5
      pen.beginPath()
      pen.moveTo(pivot.x, pivot.y)
      pen.lineTo(x, y)
      pen.stroke()
      pen.beginPath()
      pen.arc(x, y, 9, 0, 2 * Math.PI)
      if (filled) {
        pen.fillStyle = colour
        pen.fill()
      } else pen.stroke()
    }

    function draw() {
      pen.clearRect(0, 0, width, height)
      pen.strokeStyle = INK.faint
      pen.lineWidth = 1
      pen.beginPath()
      pen.arc(pivot.x, pivot.y, arm, Math.PI / 2 - swing, Math.PI / 2 + swing)
      pen.stroke()
      bob(swing * Math.cos((2 * Math.PI * now) / SIMPLE), INK.violet, false)
      bob(angle, INK.amber, true)
      pen.fillStyle = INK.pale
      pen.beginPath()
      pen.arc(pivot.x, pivot.y, 3, 0, 2 * Math.PI)
      pen.fill()
      pen.font = "12px system-ui, sans-serif"
      pen.textBaseline = "middle"
      pen.fillStyle = INK.amber
      pen.fillText("● moved step by step", 12, height - 34)
      pen.fillStyle = INK.violet
      pen.fillText("○ the simple formula", 12, height - 16)
      pen.fillStyle = INK.muted
      pen.textAlign = "right"
      pen.fillText(`${now.toFixed(1)} s`, width - 12, height - 16)
      pen.textAlign = "left"
    }

    if (stillOnly()) {
      advance(10)
      return draw()
    }
    return animate((seconds) => {
      advance(seconds)
      draw()
    })
  }, `${swing} ${round}`)

  return (
    <Stage
      canvas={canvas}
      label={`A pendulum let go at ${swing.toFixed(2)} radians, beside one that follows the simple formula. ${
        real / SIMPLE > 1.01
          ? "The real one swings more slowly, and they part."
          : "The two swing together."
      }`}
      controls={
        <>
          <Slider
            label="Let go at"
            value={swing}
            min={0.05}
            max={2.5}
            step={0.05}
            onChange={setSwing}
            shown={`${swing.toFixed(2)} rad`}
          />
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Let go again
          </button>
        </>
      }
      readout={`${real.toFixed(3)} s per swing · formula ${SIMPLE.toFixed(3)} s`}
    />
  )
}
