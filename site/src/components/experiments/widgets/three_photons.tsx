import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The four questions, and the product of the three answers that quantum mechanics is sure of.
const QUESTIONS = ["xyy", "yxy", "yyx", "xxx"]
const EXPECTED = [-1, -1, -1, 1]
// How often real photons answered so: Pan and others, Nature 403, 515 (2000), figure 3. The 85%
// is for the first three questions together.
const MEASURED = [0.85, 0.85, 0.85, 0.87]
const TRIPLES = 4000

type Plan = Record<string, number>[]

/** Every plan that settles all six answers beforehand and is right as often as a plan can be. */
const BEST: Plan[] = (() => {
  const plans: Plan[] = []
  for (let bits = 0; bits < 64; bits++) {
    const plan: Plan = [0, 1, 2].map((k) => ({
      x: bits & (1 << (2 * k)) ? -1 : 1,
      y: bits & (1 << (2 * k + 1)) ? -1 : 1,
    }))
    const right = QUESTIONS.filter(
      (q, i) =>
        [...q].reduce((p, letter, k) => p * plan[k][letter], 1) === EXPECTED[i]
    ).length
    if (right === 3) plans.push(plan)
  }
  return plans
})()

const either = () => (Math.random() < 0.5 ? 1 : -1)

type Triple = { question: number; answers: number[] }

/** Three photons asked x or y, and whether their answers could have been planned. */
export default function ThreePhotons() {
  const [clean, setClean] = useState(0.7)
  const [planned, setPlanned] = useState(false)
  const [shares, setShares] = useState([0, 0, 0, 0])

  const canvas = useCanvas(({ pen, width, height }) => {
    const right = [0, 0, 0, 0]
    const asked = [0, 0, 0, 0]
    let last: Triple | undefined
    let lastAt = 0

    function ask(): Triple {
      const question = Math.floor(Math.random() * 4)
      const letters = [...QUESTIONS[question]]
      let answers: number[]
      if (planned) {
        const plan = BEST[Math.floor(Math.random() * BEST.length)]
        answers = letters.map((letter, k) => plan[k][letter])
      } else {
        // Perfect in a share of cases, and pure noise in the others: the product is as quantum
        // mechanics says with a chance of (1 + clean) / 2. Each answer alone is a coin toss.
        const product =
          Math.random() < (1 + clean) / 2
            ? EXPECTED[question]
            : -EXPECTED[question]
        const [a, b] = [either(), either()]
        answers = [a, b, product * a * b]
      }
      asked[question]++
      if (answers[0] * answers[1] * answers[2] === EXPECTED[question])
        right[question]++
      return { question, answers }
    }

    const source = [Math.max(20, width * 0.08), height * 0.2]
    const detectors = [0.07, 0.2, 0.33].map((y) => [width * 0.34, height * y])
    const track = { x: 44, w: width - 44 - 16 }
    const rowY = (i: number) => height * 0.5 + i * height * 0.115

    function draw(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.textBaseline = "middle"
      const t = Math.min(1, (seconds - lastAt) / 0.35)
      pen.strokeStyle = INK.faint
      for (const [x, y] of detectors) {
        pen.beginPath()
        pen.moveTo(source[0], source[1])
        pen.lineTo(x, y)
        pen.stroke()
      }
      pen.fillStyle = INK.violet
      pen.beginPath()
      pen.arc(source[0], source[1], 5, 0, 2 * Math.PI)
      pen.fill()
      if (last) {
        const letters = [...QUESTIONS[last.question]]
        detectors.forEach(([x, y], k) => {
          pen.fillStyle = INK.pale
          if (t < 1)
            pen.fillRect(
              source[0] + (x - source[0]) * t - 2,
              source[1] + (y - source[1]) * t - 2,
              4,
              4
            )
          pen.fillStyle = INK.muted
          pen.textAlign = "center"
          pen.fillText(letters[k], x, y)
          pen.strokeStyle = INK.muted
          pen.strokeRect(x - 9, y - 9, 18, 18)
          if (t === 1) {
            pen.fillStyle = last!.answers[k] > 0 ? INK.green : INK.rose
            pen.textAlign = "left"
            pen.fillText(last!.answers[k] > 0 ? "+1" : "−1", x + 16, y)
          }
        })
        if (t === 1) {
          const product = last.answers[0] * last.answers[1] * last.answers[2]
          const good = product === EXPECTED[last.question]
          pen.fillStyle = good ? INK.pale : INK.amber
          pen.textAlign = "left"
          const words = `${product > 0 ? "+1" : "−1"}, ${good ? "as quantum says" : "not as quantum says"}`
          pen.fillText(`product ${words}`, detectors[0][0] + 52, height * 0.2)
        }
      }

      pen.fillStyle = INK.muted
      pen.textAlign = "left"
      pen.fillText(
        "how often the product is as quantum says",
        track.x,
        rowY(0) - 26
      )
      const found = asked.map((n, i) => (n ? right[i] / n : 0))
      // A plan right for xxx is wrong for one of the others, so its share there is at most the
      // sum of the shares wrong for the others.
      const most = Math.min(
        1,
        [0, 1, 2].reduce((sum, i) => sum + (asked[i] ? 1 - found[i] : 1), 0)
      )
      QUESTIONS.forEach((question, i) => {
        const y = rowY(i)
        pen.fillStyle = INK.muted
        pen.textAlign = "left"
        pen.fillText(question, 12, y)
        pen.fillStyle = INK.faint
        pen.fillRect(track.x, y - 5, track.w, 10)
        pen.fillStyle = i === 3 ? INK.violet : INK.blue
        pen.fillRect(track.x, y - 5, found[i] * track.w, 10)
        pen.fillStyle = INK.pale
        pen.fillRect(track.x + MEASURED[i] * track.w - 1, y - 9, 2, 18)
      })
      const x = track.x + most * track.w
      pen.strokeStyle = INK.amber
      pen.lineWidth = 2
      pen.beginPath()
      pen.moveTo(x, rowY(3) - 11)
      pen.lineTo(x, rowY(3) + 11)
      pen.stroke()
      pen.lineWidth = 1
      pen.fillStyle = INK.amber
      pen.textAlign = x > width / 2 ? "right" : "left"
      pen.fillText("plans, at most", x + (x > width / 2 ? -6 : 6), rowY(3) + 20)
      pen.fillStyle = INK.pale
      pen.textAlign = "right"
      pen.fillText("white: measured, 2000", width - 16, 14)
      setShares(found)
    }

    if (stillOnly()) {
      for (let i = 0; i < TRIPLES; i++) last = ask()
      lastAt = -1
      return draw(0)
    }
    let made = 0
    return animate((seconds) => {
      // One every half second at first, then ever more.
      const due = seconds < 5 ? seconds * 2 : 10 + (seconds - 5) ** 2 * 30
      if (made < Math.min(TRIPLES, due)) {
        for (; made < Math.min(TRIPLES, due); made++) last = ask()
        lastAt = made < 12 ? seconds : seconds - 1
      }
      draw(seconds)
      return made < TRIPLES || seconds - lastAt < 1
    })
  }, `${clean} ${planned}`)

  const bound = Math.min(
    1,
    shares.slice(0, 3).reduce((sum, s) => sum + 1 - s, 0)
  )
  const percent = (share: number) => `${Math.round(share * 100)}%`
  return (
    <Stage
      canvas={canvas}
      label={`${planned ? "Photons that carry the best plans" : `Photons whose state is ${percent(clean)} free of noise`} give the product that quantum mechanics says in ${shares.map(percent).join(", ")} of cases for xyy, yxy, yyx, and xxx. Plans could be right for xxx in at most ${percent(bound)}.`}
      controls={
        <>
          {!planned && (
            <Slider
              label="Free of noise"
              value={clean}
              min={0}
              max={1}
              step={0.05}
              onChange={setClean}
              shown={percent(clean)}
            />
          )}
          <Button
            size="lg"
            variant={planned ? "default" : "outline"}
            aria-pressed={planned}
            onClick={() => setPlanned(!planned)}
          >
            {planned ? "Back to photons" : "Give them a plan"}
          </Button>
        </>
      }
      readout={`xxx: ${percent(shares[3])} as quantum says, plans at most ${percent(bound)}`}
    />
  )
}
