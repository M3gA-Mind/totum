import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The axes of the program, in radians: two for each side. With these, entangled pairs give
// 2 sqrt(2), and no plan made in advance gives more than 2 (Hensen et al., Nature 526, 682, 2015).
const FIRST = [0, Math.PI / 2]
const SECOND = [Math.PI / 4, (3 * Math.PI) / 4]
const PAIRS = 8000 // 2000 for each pair of axes, as in the program.
const FLIGHT = 0.7 // Seconds that a pair takes to reach the detectors.

type Pair = { born: number; a: number; b: number; one: number; two: number }

/** One pair, measured along `a` on one side and `b` on the other: +1 for up, -1 for down. */
function measure(a: number, b: number, planned: boolean): [number, number] {
  if (planned) {
    // Each pair carries a hidden direction, and every answer follows from it: a plan.
    const hidden = Math.random() * 2 * Math.PI
    const one = Math.cos(a - hidden) >= 0 ? 1 : -1
    return [one, Math.cos(b - hidden) >= 0 ? -1 : 1]
  }
  // The singlet: each side alone is up or down by a coin, and the two agree with chance
  // sin^2((a - b) / 2), so that their mean product is -cos(a - b).
  const one = Math.random() < 0.5 ? 1 : -1
  const same = Math.random() < Math.sin((a - b) / 2) ** 2
  return [one, same ? one : -one]
}

/** Pairs of spins measured far apart, and the sum that tells a plan from entanglement. */
export default function BellTest() {
  const [planned, setPlanned] = useState(false)
  const [round, setRound] = useState(0)
  const [sum, setSum] = useState({ value: 0, pairs: 0 })

  const canvas = useCanvas(({ pen, width, height }) => {
    const sums = [0, 0, 0, 0]
    const counts = [0, 0, 0, 0]
    const flying: Pair[] = []
    const last = [
      { axis: FIRST[0], result: 0, at: -1 },
      { axis: SECOND[0], result: 0, at: -1 },
    ]
    let total = 0
    const mid = height * 0.28
    const reach = Math.min(width * 0.38, 260)
    const left = width / 2 - reach
    const right = width / 2 + reach
    const big = Math.min(28, width / 14)

    function chsh() {
      const e = sums.map((s, i) => (counts[i] ? s / counts[i] : 0))
      return Math.abs(e[0] - e[1] + e[2] + e[3])
    }

    function fire(number: number, now: number) {
      for (let k = 0; k < number; k++) {
        const i = Math.random() < 0.5 ? 0 : 1
        const j = Math.random() < 0.5 ? 0 : 1
        const [one, two] = measure(FIRST[i], SECOND[j], planned)
        sums[2 * i + j] += one * two
        counts[2 * i + j]++
        if (flying.length < 24)
          flying.push({ born: now, a: FIRST[i], b: SECOND[j], one, two })
      }
      total += number
    }

    function detector(x: number, side: 0 | 1, now: number) {
      const { axis, result, at } = last[side]
      const glow = at < 0 ? 0 : Math.max(0, 1 - (now - at) * 3)
      pen.beginPath()
      pen.arc(x, mid, big, 0, 2 * Math.PI)
      pen.fillStyle = INK.background
      pen.fill()
      if (glow > 0) {
        pen.globalAlpha = glow * 0.5
        pen.fillStyle = result > 0 ? INK.green : INK.rose
        pen.fill()
        pen.globalAlpha = 1
      }
      pen.strokeStyle = INK.muted
      pen.lineWidth = 1.5
      pen.stroke()
      // The axis it measures along, drawn from straight up.
      const dx = Math.sin(axis) * big * 0.8
      const dy = -Math.cos(axis) * big * 0.8
      pen.strokeStyle = INK.pale
      pen.lineWidth = 2
      pen.beginPath()
      pen.moveTo(x - dx, mid - dy)
      pen.lineTo(x + dx, mid + dy)
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      pen.font = "12px ui-monospace, monospace"
      pen.fillText(`${Math.round((axis * 180) / Math.PI)}°`, x, mid + big + 18)
    }

    /** Writes small text centred on `x`, kept inside the canvas. */
    function note(text: string, x: number, y: number) {
      const half = pen.measureText(text).width / 2
      pen.textAlign = "center"
      pen.fillText(text, Math.max(8 + half, Math.min(width - 8 - half, x)), y)
    }

    function averages() {
      const top = height * 0.58
      pen.font = "12px ui-monospace, monospace"
      FIRST.forEach((a, i) =>
        SECOND.forEach((b, j) => {
          const k = 2 * i + j
          const x = width * (0.125 + 0.25 * k)
          const deg = (v: number) => Math.round((v * 180) / Math.PI)
          pen.fillStyle = INK.muted
          note(`${deg(a)}° ${deg(b)}°`, x, top)
          pen.fillStyle = INK.pale
          const e = counts[k] ? sums[k] / counts[k] : 0
          note(`${e < 0 ? "−" : ""}${Math.abs(e).toFixed(2)}`, x, top + 18)
          // The sum takes the second away, and adds the other three.
          pen.fillStyle = INK.muted
          if (k) note(k === 1 ? "−" : "+", x - width * 0.125, top + 18)
        })
      )
    }

    function gauge(value: number) {
      const top = height * 0.8
      const x0 = 24
      const span = width - 48
      const at = (v: number) => x0 + (Math.min(v, 3) / 3) * span
      pen.fillStyle = INK.faint
      pen.fillRect(x0, top, span, 6)
      pen.fillStyle = planned ? INK.amber : INK.violet
      pen.fillRect(x0, top, at(value) - x0, 6)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      for (const mark of [2, 2 * Math.SQRT2])
        pen.fillRect(at(mark) - 0.5, top - 8, 1, 22)
      note("best plan: 2", at(2), top - 14)
      note("quantum: 2.83", at(2 * Math.SQRT2), top + 30)
      pen.textAlign = "left"
      pen.fillText("size of the sum", x0, top - 14)
    }

    function draw(now: number) {
      pen.clearRect(0, 0, width, height)
      // The source in the middle, and pairs on their way out.
      pen.fillStyle = INK.violet
      pen.beginPath()
      pen.arc(width / 2, mid, 6, 0, 2 * Math.PI)
      pen.fill()
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      note("source", width / 2, mid + big + 18)
      while (flying.length && now - flying[0].born > FLIGHT) {
        const pair = flying.shift()!
        last[0] = { axis: pair.a, result: pair.one, at: now }
        last[1] = { axis: pair.b, result: pair.two, at: now }
      }
      pen.fillStyle = INK.pale
      for (const pair of flying) {
        const d = ((now - pair.born) / FLIGHT) * reach
        pen.fillRect(width / 2 - d - 1.5, mid - 1.5, 3, 3)
        pen.fillRect(width / 2 + d - 1.5, mid - 1.5, 3, 3)
      }
      detector(left, 0, now)
      detector(right, 1, now)
      const value = chsh()
      averages()
      gauge(value)
      setSum({ value, pairs: total })
    }

    if (stillOnly()) {
      fire(PAIRS, 0)
      return draw(0)
    }
    // A pair at a time at first, then ever faster.
    return animate((now) => {
      const due = Math.min(PAIRS, 1 + Math.floor(3 * now + 10 * now ** 3))
      if (due > total) fire(due - total, now)
      draw(now)
      return total < PAIRS || flying.length > 0
    })
  }, `${planned} ${round}`)

  return (
    <Stage
      canvas={canvas}
      label={
        planned
          ? `Pairs that carry a plan: the sum of the four averages stops at ${sum.value.toFixed(2)}, not above 2`
          : `Entangled pairs: the sum of the four averages reaches ${sum.value.toFixed(2)}, above the limit of 2`
      }
      controls={
        <>
          <Button
            size="lg"
            variant={planned ? "default" : "outline"}
            aria-pressed={planned}
            onClick={() => setPlanned(!planned)}
          >
            {planned ? "Use entangled pairs" : "Give each pair a plan"}
          </Button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Measure again
          </button>
        </>
      }
      readout={`sum ${sum.value.toFixed(2)} from ${sum.pairs.toLocaleString("en")} ${sum.pairs === 1 ? "pair" : "pairs"}`}
    />
  )
}
