import { useState } from "react"

import {
  animate,
  INK,
  Slider,
  Stage,
  stillOnly,
  tint,
  useCanvas,
} from "../stage"

// As in the program: 10,000 silver atoms from the oven, each with a spin of one half.
const ATOMS = 10000

/** What the first way out of a magnet at this angle is called. */
function names(angle: number): [string, string] {
  if (angle === 0) return ["up", "down"]
  if (angle === 90) return ["right", "left"]
  if (angle === 180) return ["down", "up"]
  return [`${angle}°`, "back"]
}

/**
 * The chance that a spin which surely points along one axis is found along another, at an angle
 * between them. It is the square of the cosine of half the angle, as `spin.measure` gives it.
 */
const along = (degrees: number) => Math.cos((degrees * Math.PI) / 360) ** 2

type Atom = { path: [number, number][]; end: number; born: number }

/** Silver atoms through three magnets: upright, turned as you like, and upright again. */
export default function SternGerlach() {
  const [angle, setAngle] = useState(90)
  const [counts, setCounts] = useState([0, 0, 0, 0])
  const [first, second] = names(angle)

  const canvas = useCanvas(({ pen, width, height }) => {
    const box = Math.max(30, width * 0.09)
    const rise = height * 0.17
    // Room on the right for the counts on the screen.
    const screen = width - 82
    const magnets = [
      { x: screen * 0.27, y: height * 0.68, angle: 0 },
      { x: screen * 0.54, y: height * 0.68 - rise, angle },
      { x: screen * 0.8, y: height * 0.68 - 2 * rise, angle: 0 },
    ]
    const oven = [Math.max(16, width * 0.04), magnets[0].y]
    const into = (m: (typeof magnets)[number]): [number, number] => [
      m.x - box / 2,
      m.y,
    ]
    const out = (m: (typeof magnets)[number]): [number, number] => [
      m.x + box / 2,
      m.y,
    ]
    // Where each way out ends: 0 the stop after magnet 1, 1 the stop after magnet 2, 2 and 3 the
    // two spots on the screen. Up leads on to the next magnet, the other way to a stop.
    const stop = (
      m: (typeof magnets)[number],
      next: number
    ): [number, number] => [next - box / 2, m.y + rise]
    const ends: [number, number][][] = [
      [out(magnets[0]), stop(magnets[0], magnets[1].x)],
      [out(magnets[1]), stop(magnets[1], magnets[2].x)],
      [out(magnets[2]), [screen, magnets[2].y - rise * 0.8]],
      [out(magnets[2]), [screen, magnets[2].y + rise * 0.8]],
    ]
    const start: [number, number][] = [
      oven as [number, number],
      into(magnets[0]),
      out(magnets[0]),
    ]
    const toTwo: [number, number][] = [into(magnets[1]), out(magnets[1])]
    const toThree: [number, number][] = [into(magnets[2]), out(magnets[2])]
    const tally = [0, 0, 0, 0]
    const flying: Atom[] = []
    const speed = width / 1.4

    function send(born: number) {
      let path = start
      let end = 0
      if (Math.random() < 0.5) {
        path = [...start, ...toTwo]
        end = 1
        if (Math.random() < along(angle)) {
          path = [...path, ...toThree]
          end = Math.random() < along(angle) ? 2 : 3
        }
      }
      path = [...path, ends[end][1]]
      flying.push({ path, end, born })
    }

    function where(atom: Atom, seconds: number): [number, number] | undefined {
      let left = (seconds - atom.born) * speed
      for (let i = 1; i < atom.path.length; i++) {
        const [a, b] = [atom.path[i - 1], atom.path[i]]
        const length = Math.hypot(b[0] - a[0], b[1] - a[1])
        if (left <= length)
          return [
            a[0] + ((b[0] - a[0]) * left) / length,
            a[1] + ((b[1] - a[1]) * left) / length,
          ]
        left -= length
      }
    }

    function draw(seconds: number) {
      const spots = flying.map((atom) => where(atom, seconds))
      for (let k = flying.length - 1; k >= 0; k--)
        if (!spots[k]) {
          tally[flying[k].end]++
          flying.splice(k, 1)
          spots.splice(k, 1)
        }
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.lineWidth = 1
      pen.strokeStyle = INK.faint
      for (const line of [
        start,
        toTwo,
        toThree,
        ...ends.map(([, b], i) => [
          i < 2 ? out(magnets[i]) : out(magnets[2]),
          b,
        ]),
      ]) {
        pen.beginPath()
        line.forEach(([x, y]) => pen.lineTo(x, y))
        pen.stroke()
      }
      pen.beginPath()
      pen.moveTo(...out(magnets[0]))
      pen.lineTo(...into(magnets[1]))
      pen.moveTo(...out(magnets[1]))
      pen.lineTo(...into(magnets[2]))
      pen.stroke()

      pen.fillStyle = INK.muted
      pen.textAlign = "left"
      pen.fillText("Each magnet sends an atom one way or the other,", 12, 22)
      pen.fillText("and never in between.", 12, 38)
      pen.fillRect(oven[0] - 6, oven[1] - 12, 12, 24)
      pen.textAlign = "center"
      pen.fillText("oven", oven[0] + 6, oven[1] + 28)
      magnets.forEach((m, i) => {
        pen.fillStyle = tint(INK.blue, 0.16)
        pen.fillRect(m.x - box / 2, m.y - 17, box, 34)
        pen.strokeStyle = INK.blue
        pen.strokeRect(m.x - box / 2, m.y - 17, box, 34)
        // The axis of the magnet, as an arrow: up is upright, and it turns clockwise from there.
        const turn = (m.angle * Math.PI) / 180
        const [dx, dy] = [Math.sin(turn) * 11, -Math.cos(turn) * 11]
        pen.beginPath()
        pen.moveTo(m.x - dx, m.y - dy)
        pen.lineTo(m.x + dx, m.y + dy)
        pen.stroke()
        pen.beginPath()
        pen.arc(m.x + dx, m.y + dy, 2.5, 0, 2 * Math.PI)
        pen.fillStyle = INK.blue
        pen.fill()
        pen.fillStyle = INK.muted
        pen.fillText(i === 1 ? `${m.angle}°` : "upright", m.x, m.y - 24)
      })
      pen.textAlign = "left"
      pen.fillStyle = INK.muted
      for (const [m, [one, other]] of [
        [magnets[0], ["up", "down"]],
        [magnets[1], [first, second]],
      ] as const) {
        pen.fillText(one, out(m)[0] + 4, out(m)[1] - 8)
        pen.fillText(other, out(m)[0] + 4, out(m)[1] + 18)
      }

      ends.forEach(([, [x, y]], i) => {
        pen.fillStyle = i < 2 ? INK.muted : INK.pale
        pen.fillRect(x - 1, y - 8, 3, 16)
        pen.textAlign = i < 2 ? "center" : "left"
        const words =
          tally[i].toLocaleString("en") +
          (i < 2 ? " stopped" : i === 2 ? " up" : " down")
        pen.fillText(words, i < 2 ? x : x + 7, i < 2 ? y + 22 : y + 4)
      })

      pen.fillStyle = INK.pale
      for (const spot of spots)
        if (spot) pen.fillRect(spot[0] - 1.2, spot[1] - 1.2, 2.4, 2.4)
      setCounts([...tally])
    }

    if (stillOnly()) {
      for (let i = 0; i < ATOMS; i++) send(-1e3)
      return draw(0)
    }
    let sent = 0
    return animate((seconds) => {
      // One by one at first, then ever faster.
      const more = Math.min(ATOMS - sent, 1 + Math.floor(sent / 80))
      if (seconds * 6 > sent || sent > 30)
        for (let i = 0; i < more; i++, sent++) send(seconds)
      draw(seconds)
      return flying.length > 0 || sent < ATOMS
    })
  }, angle)

  const [, , up, down] = counts
  return (
    <Stage
      canvas={canvas}
      label={`Silver atoms go through an upright magnet, then one turned to ${angle} degrees, then an upright one again. Of those that reach the screen, ${up} go up and ${down} go down.`}
      controls={
        <Slider
          label="Magnet 2"
          value={angle}
          min={0}
          max={180}
          step={15}
          onChange={setAngle}
          shown={
            angle === 0 ? "upright" : angle === 90 ? "sideways" : `${angle}°`
          }
        />
      }
      readout={`${first} at magnet 2, then ${up.toLocaleString("en")} up and ${down.toLocaleString("en")} down`}
    />
  )
}
