import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The five ways to shake that were sent, with the dip measured for each: Bouwmeester and others,
// Nature 390, 575 (1997), as the program has them. What is left of the clicks for the opposite way
// is (1 - dip) / (1 + dip).
const KINDS = [
  { name: "+45°", angle: 45, dip: 0.63 },
  { name: "−45°", angle: -45, dip: 0.64 },
  { name: "0°", angle: 0, dip: 0.66 },
  { name: "90°", angle: 90, dip: 0.61 },
  { name: "circular", angle: NaN, dip: 0.57 },
]
const EVENTS = 4000
const FLIGHT = 0.7

type Event = { born: number; both: boolean; right: boolean }

/** A way to shake, drawn as a line for light that shakes along it and a circle for circular. */
function shake(
  pen: CanvasRenderingContext2D,
  x: number,
  y: number,
  angle: number,
  size: number
) {
  pen.beginPath()
  if (Number.isNaN(angle)) {
    pen.arc(x, y, size * 0.7, 0.3, 2 * Math.PI - 0.3)
    pen.moveTo(x + size * 0.7, y - 4)
    pen.lineTo(x + size * 0.7 + 3, y + 1)
  } else {
    const [dx, dy] = [
      Math.cos((angle * Math.PI) / 180) * size,
      -Math.sin((angle * Math.PI) / 180) * size,
    ]
    pen.moveTo(x - dx, y - dy)
    pen.lineTo(x + dx, y + dy)
  }
  pen.stroke()
}

/** Teleportation: photon 3 comes out shaking as photon 1 did, if 1 and 2 meet at the mirror. */
export default function Teleportation() {
  const [kind, setKind] = useState(0)
  const [late, setLate] = useState(false)
  const [counts, setCounts] = useState({ events: 0, right: 0, wrong: 0 })
  const { name, angle, dip } = KINDS[kind]
  const measured = (1 - dip) / (1 + dip)

  const canvas = useCanvas(({ pen, width, height }) => {
    const mirror = [width * 0.26, height * 0.38]
    const pair = [width * 0.26, height * 0.84]
    const one = [Math.max(18, width * 0.05), mirror[1]]
    const clicks = [
      [mirror[0] + width * 0.15, mirror[1]],
      [mirror[0], height * 0.1],
    ]
    const split = [width * 0.6, pair[1]]
    const asSent = [split[0] + width * 0.15, split[1]]
    const opposite = [split[0], height * 0.6]
    const bars = {
      x: width < 420 ? width * 0.5 : Math.max(width * 0.55, clicks[0][0] + 44),
      y: height * 0.1,
    }
    const barWidth = width - bars.x - 16
    const events: Event[] = []
    const tally = { events: 0, right: 0, wrong: 0 }

    function happen(born: number) {
      // Photons that meet leave on different sides in a quarter of cases, and then photon 3
      // surely shakes as photon 1 did. Photons that miss each other do so in half, either way.
      const both = Math.random() < (late ? 0.5 : 0.25)
      events.push({ born, both, right: !late || Math.random() < 0.5 })
    }

    function dot(from: number[], to: number[], share: number, colour: string) {
      pen.fillStyle = colour
      const s = Math.min(1, Math.max(0, share))
      pen.fillRect(
        from[0] + (to[0] - from[0]) * s - 2,
        from[1] + (to[1] - from[1]) * s - 2,
        4,
        4
      )
    }

    function draw(seconds: number) {
      // Count what has arrived.
      while (events.length && seconds - events[0].born > 2 * FLIGHT) {
        const event = events.shift()!
        tally.events++
        if (event.both) tally[event.right ? "right" : "wrong"]++
      }
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.strokeStyle = INK.faint
      pen.lineWidth = 1
      for (const [a, b] of [
        [one, mirror],
        [pair, mirror],
        [mirror, clicks[0]],
        [mirror, clicks[1]],
        [pair, split],
        [split, asSent],
        [split, opposite],
      ]) {
        pen.beginPath()
        pen.moveTo(a[0], a[1])
        pen.lineTo(b[0], b[1])
        pen.stroke()
      }
      // The half-silvered mirror, and the splitter that sorts photon 3 by how it shakes.
      pen.strokeStyle = INK.blue
      pen.lineWidth = 2
      for (const [x, y] of [mirror, split]) {
        pen.beginPath()
        pen.moveTo(x - 10, y + 10)
        pen.lineTo(x + 10, y - 10)
        pen.stroke()
      }
      pen.lineWidth = 1.5
      pen.strokeStyle = INK.amber
      shake(pen, one[0], one[1] - 18, angle, 8)
      pen.strokeStyle = INK.green
      shake(pen, asSent[0], asSent[1] - 18, angle, 8)

      const recent = events.filter(
        (e) => seconds - e.born > FLIGHT && seconds - e.born < FLIGHT + 0.25
      )
      const lit = recent.some((e) => e.both)
      const detectors: [number[], string, boolean][] = [
        [clicks[0], INK.pale, lit],
        [clicks[1], INK.pale, lit],
        [asSent, INK.green, recent.some((e) => e.both && e.right)],
        [opposite, INK.rose, recent.some((e) => e.both && !e.right)],
      ]
      for (const [[x, y], colour, on] of detectors) {
        pen.fillStyle = on ? colour : "rgba(248, 234, 246, 0.25)"
        pen.beginPath()
        pen.arc(x, y, 6, 0, 2 * Math.PI)
        pen.fill()
      }
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      pen.fillText("photon 1", one[0] + 14, one[1] + 20)
      pen.fillText("pair 2 and 3", pair[0], pair[1] + 22)
      pen.fillText("both click?", clicks[0][0], clicks[0][1] + 22)
      pen.textAlign = "left"
      pen.fillText("as sent", asSent[0] - 18, asSent[1] + 22)
      pen.fillText("opposite", opposite[0] + 12, opposite[1] + 4)

      // Photons in flight. Photon 2 comes later when it is delayed.
      for (const event of events) {
        const t = (seconds - event.born) / FLIGHT
        if (t < 1) {
          dot(one, mirror, t, INK.amber)
          dot(pair, mirror, late ? t - 0.35 : t, INK.pale)
          dot(pair, split, t, INK.pale)
        } else if (event.both) {
          dot(
            split,
            event.right ? asSent : opposite,
            t - 1,
            event.right ? INK.green : INK.rose
          )
        }
      }

      // How often photon 3 is found each way when both click, as a share of a quarter of all.
      const full = tally.events / 4 || 1
      const rows: [string, number, string][] = [
        ["as sent", tally.right / full, INK.green],
        ["opposite", tally.wrong / full, INK.rose],
      ]
      pen.fillStyle = INK.pale
      pen.fillText("photon 3, if both click", bars.x, bars.y)
      rows.forEach(([label, share, colour], i) => {
        const y = bars.y + 26 + i * 34
        pen.fillStyle = INK.muted
        pen.fillText(label, bars.x, y)
        pen.fillStyle = INK.faint
        pen.fillRect(bars.x, y + 6, barWidth, 8)
        pen.fillStyle = colour
        pen.fillRect(bars.x, y + 6, Math.min(1, share) * barWidth, 8)
      })
      // What was measured at the dip, for this way to shake.
      const x = bars.x + measured * barWidth
      pen.strokeStyle = INK.pale
      pen.setLineDash([2, 3])
      pen.beginPath()
      pen.moveTo(x, bars.y + 60)
      pen.lineTo(x, bars.y + 78)
      pen.stroke()
      pen.setLineDash([])
      pen.fillStyle = INK.pale
      const words = `${width < 420 ? "" : "measured in "}1997: ${measured.toFixed(2)}`
      const room = width - 12 - pen.measureText(words).width
      pen.fillText(words, Math.max(bars.x, Math.min(x - 4, room)), bars.y + 92)
      setCounts({ ...tally })
    }

    if (stillOnly()) {
      for (let i = 0; i < EVENTS; i++) happen(-10)
      return draw(0)
    }
    let made = 0
    return animate((seconds) => {
      // Two a second at first, then ever more.
      const due = seconds < 6 ? seconds * 2 : 12 + (seconds - 6) ** 2 * 40
      for (; made < Math.min(EVENTS, due); made++) happen(seconds)
      draw(seconds)
      return made < EVENTS || events.length > 0
    })
  }, `${kind} ${late}`)

  return (
    <Stage
      canvas={canvas}
      label={`Photon 1 is sent shaking ${name}. ${late ? "Photon 2 comes later, so" : "When photons 1 and 2 leave the mirror on different sides,"} photon 3 is found as sent ${counts.right} times and the opposite way ${counts.wrong} times.`}
      controls={
        <>
          <span className="flex items-center gap-3 text-sm">
            <span className="text-muted-foreground">Photon 1 shakes</span>
            <Button
              size="lg"
              variant="outline"
              aria-label={`Photon 1 shakes ${name}. Change it`}
              onClick={() => setKind((kind + 1) % KINDS.length)}
            >
              {name}
            </Button>
          </span>
          <Button
            size="lg"
            variant={late ? "default" : "outline"}
            aria-pressed={late}
            onClick={() => setLate(!late)}
          >
            {late ? "Photon 2 is late" : "Make photon 2 late"}
          </Button>
        </>
      }
      readout={`photon 3: ${counts.right} as sent, ${counts.wrong} opposite`}
    />
  )
}
