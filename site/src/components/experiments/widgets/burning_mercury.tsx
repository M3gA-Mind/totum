import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// Pressures over heated red flakes, in mm of mercury (Taylor and Hulett, J. Phys. Chem. 17, 565,
// 1913). A third is oxygen. The line through those at 400 and 480 degrees gives the balance at any
// temperature, as in the program.
const balancePoint = (total: number) => ((2 * total) / 3) ** 2 * (total / 3)
const line = (celsius: number) => 1 / (celsius + 273.15)
const SLOPE =
  Math.log(balancePoint(1581) / balancePoint(231)) / (line(480) - line(400))
const balanceAt = (celsius: number) =>
  balancePoint(231) * Math.exp(SLOPE * (line(celsius) - line(400)))

// The bell of the program: 5000 molecules of air, 0.2095 of them oxygen, over mercury whose
// vapour pushes at 673 mm near its boiling point (CRC Handbook). Harder heated, the flakes lie
// alone in a retort, and their vapour of 300 mm is led away.
const MOLECULES = 5000
const OXYGEN = Math.round(MOLECULES * 0.2095)
const ROUNDS = 4000
const STAGES = {
  bell: { celsius: 350, vapour: 673, flakes: 0, oxygen: OXYGEN },
  retort: { celsius: 480, vapour: 300, flakes: 2000, oxygen: 0 },
}
// Lavoisier's bell held 50 cubic inches of air, and 42 to 43 were left (Elements of Chemistry).
const LEFT_SEEN = [42 / 50, 43 / 50]

/** Mercury kept hot under a bell of air, and its red flakes heated harder. */
export default function BurningMercury() {
  const [harder, setHarder] = useState(false)
  const [round, setRound] = useState(0)
  const [now, setNow] = useState({ oxygen: 0, flakes: 0 })
  const stage = harder ? STAGES.retort : STAGES.bell

  const canvas = useCanvas(({ pen, width, height }) => {
    const ready =
      balanceAt(stage.celsius) / stage.vapour ** 2 / (760 / MOLECULES)
    let { flakes, oxygen } = stage
    const history = [oxygen]
    const floor = height - 40
    const jar = { left: 16, right: width * 0.5, top: 34 }
    const pool = floor - 16
    // Each dot stands for ten molecules.
    const dots = Array.from(
      { length: harder ? 100 : MOLECULES / 10 },
      (_, i) => ({
        x: jar.left + 12 + Math.random() * (jar.right - jar.left - 24),
        y: jar.top + 22 + Math.random() * (pool - jar.top - 30),
        oxygen: harder || i < OXYGEN / 10,
      })
    )
    const chart = {
      left: width * 0.58,
      right: width - 16,
      top: 44,
      bottom: floor,
    }

    function happen() {
      const fallsApart = flakes ? ready : 0
      if (Math.random() * (oxygen + fallsApart) < oxygen) {
        flakes += 2
        oxygen -= 1
      } else if (flakes) {
        flakes -= 2
        oxygen += 1
      }
      history.push(oxygen)
    }

    function draw() {
      pen.clearRect(0, 0, width, height)
      const { left, right, top } = jar
      const middle = (left + right) / 2
      // The heat beneath, the mercury, the flakes on it, and the bell.
      pen.fillStyle = INK.amber
      pen.globalAlpha = harder ? 0.7 : 0.35
      pen.fillRect(left + 10, floor + 6, right - left - 20, 4)
      pen.globalAlpha = 1
      pen.fillStyle = "#8f8a9c"
      pen.fillRect(left, pool, right - left, floor - pool)
      pen.fillStyle = INK.rose
      for (let i = 0; i < flakes / 10; i++)
        pen.fillRect(
          left + 4 + ((i * 37) % (right - left - 10)),
          pool - 3 - ((i * 7) % 3) * 2,
          4,
          3
        )
      pen.strokeStyle = INK.muted
      pen.lineWidth = 1.5
      pen.beginPath()
      pen.moveTo(left, floor)
      pen.lineTo(left, top + (right - left) / 2)
      pen.arc(middle, top + (right - left) / 2, (right - left) / 2, Math.PI, 0)
      pen.lineTo(right, floor)
      pen.stroke()
      let shown = Math.round(oxygen / 10)
      for (const dot of dots) {
        if (!dot.oxygen) {
          pen.fillStyle = INK.faint
        } else if (shown-- > 0) {
          pen.fillStyle = INK.green
        } else continue
        dot.x += (Math.random() - 0.5) * 1.2
        dot.y += (Math.random() - 0.5) * 1.2
        const r = (right - left) / 2
        const off = Math.hypot(dot.x - middle, Math.min(0, dot.y - top - r))
        if (
          off > r - 6 ||
          dot.y > pool - 8 ||
          dot.x < left + 6 ||
          dot.x > right - 6
        ) {
          dot.x += (middle - dot.x) * 0.05
          dot.y += (pool - 40 - dot.y) * 0.05
        }
        pen.fillRect(dot.x - 1.5, dot.y - 1.5, 3, 3)
      }
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      pen.fillText(`${stage.celsius} °C`, middle, height - 12)
      // What the dots are.
      pen.textAlign = "left"
      pen.fillStyle = INK.green
      pen.fillRect(left, 14, 6, 6)
      pen.fillStyle = INK.rose
      pen.fillRect(left + 70, 14, 6, 6)
      pen.fillStyle = INK.muted
      pen.fillText("oxygen", left + 10, 21)
      pen.fillText("red flakes", left + 80, 21)

      // How much air is left, or how much oxygen came back, round by round.
      const c = chart
      const [low, high] = harder ? [0, 1100] : [0.75, 1]
      const value = (o: number) =>
        harder ? o : (MOLECULES - OXYGEN + o) / MOLECULES
      const y = (v: number) =>
        c.bottom - ((v - low) / (high - low)) * (c.bottom - c.top)
      const x = (i: number) => c.left + (i / ROUNDS) * (c.right - c.left)
      pen.fillStyle = INK.faint
      pen.fillRect(c.left, c.bottom, c.right - c.left, 1)
      pen.fillRect(c.left, c.top, 1, c.bottom - c.top)
      if (!harder) {
        pen.globalAlpha = 0.35
        pen.fillStyle = INK.amber
        pen.fillRect(
          c.left,
          y(LEFT_SEEN[1]),
          c.right - c.left,
          y(LEFT_SEEN[0]) - y(LEFT_SEEN[1])
        )
        pen.globalAlpha = 1
      }
      pen.strokeStyle = INK.green
      pen.lineWidth = 2
      pen.beginPath()
      history.forEach((o, i) => pen.lineTo(x(i), y(value(o))))
      pen.stroke()
      pen.textAlign = "left"
      pen.fillStyle = INK.muted
      pen.fillText(
        harder ? "oxygen given back" : "air left in the bell",
        c.left,
        20
      )
      pen.fillText(
        harder ? "1000" : "100%",
        c.left + 6,
        y(harder ? 1000 : 1) + 16
      )
      pen.fillText(harder ? "0" : "75%", c.left + 6, c.bottom - 6)
      pen.textAlign = "right"
      if (!harder) {
        pen.fillStyle = INK.amber
        pen.fillText("Lavoisier saw", c.right, y(LEFT_SEEN[1]) - 6)
      }
      setNow({ oxygen, flakes })
    }

    if (stillOnly()) {
      while (history.length <= ROUNDS) happen()
      return draw()
    }
    return animate((seconds) => {
      const due = Math.min(ROUNDS, Math.floor((seconds / 6) * ROUNDS))
      while (history.length <= due) happen()
      draw()
      // The molecules keep moving for a while after the last round.
      return seconds < 10
    })
  }, `${harder} ${round}`)

  const share = ((now.oxygen / MOLECULES) * 100).toFixed(1)
  return (
    <Stage
      canvas={canvas}
      label={
        harder
          ? `Red flakes heated to 480 °C fall apart: ${now.oxygen} molecules of oxygen are back, and ${now.flakes} flakes are left`
          : `Mercury at 350 °C under a bell of air: oxygen is ${share}% of the air, and ${now.flakes} red flakes have formed`
      }
      controls={
        <>
          <Button
            size="lg"
            variant={harder ? "default" : "outline"}
            aria-pressed={harder}
            onClick={() => setHarder(!harder)}
          >
            {harder ? "Back to the bell" : "Heat the flakes harder"}
          </Button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Start again
          </button>
        </>
      }
      readout={
        harder
          ? `${now.oxygen} oxygen from ${2000 - now.flakes} flakes`
          : `oxygen ${share}% of the air`
      }
    />
  )
}
