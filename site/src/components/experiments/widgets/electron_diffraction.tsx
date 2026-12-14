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

// The crystal and the electrons, as in the program. Nickel repeats every 352.4 pm, as X-rays show.
const H = 6.62607015e-34
const MASS = 9.1093837e-31
const C = 299792458
const VOLT = 1.602176634e-19
const EDGE = 352.4e-12
const ROWS = (EDGE * Math.sqrt(6)) / 4
const DEEP = EDGE / Math.sqrt(3)
const PULLED_IN = 13 // volts more inside the metal, set by hand in the program
const LEFT_OVER = 0.6 // the amplitude that comes back from one layer deeper
const ANGLES = Array.from({ length: 121 }, (_, i) => 28 + i / 2)
const ELECTRONS = 700

/** The wavelength of electrons that fell through this voltage, from their momentum. */
function wavelength(volts: number): number {
  const energy = volts * VOLT
  return H / (Math.sqrt(energy ** 2 + 2 * energy * MASS * C ** 2) / C)
}

/** The chance of a sum of turns, each with this weight and this many turns more than the last. */
function chance(count: number, turns: number, weight = 1): number {
  let [re, im] = [0, 0]
  for (let k = 0; k < count; k++) {
    re += weight ** k * Math.cos(2 * Math.PI * k * turns)
    im += weight ** k * Math.sin(2 * Math.PI * k * turns)
  }
  return re ** 2 + im ** 2
}

/** What the detector finds at this angle from the beam: the program's `strength`, on one side. */
function strength(volts: number, degrees: number): number {
  const outside = wavelength(volts)
  const inside = wavelength(volts + PULLED_IN)
  const slant = Math.sin((degrees * Math.PI) / 180)
  const fromRows = chance(20, (ROWS * slant) / outside) / 400
  const steep = Math.sqrt(1 - ((slant * inside) / outside) ** 2)
  const extra = (DEEP * (1 + steep)) / inside - (ROWS * slant) / outside / 3
  return fromRows * chance(6, extra, LEFT_OVER)
}

const LARGEST = Math.max(
  ...Array.from({ length: 61 }, (_, v) =>
    Math.max(...ANGLES.map((angle) => strength(30 + v, angle)))
  )
)

/** Electrons fired one by one at a crystal of nickel, and the angles at which they come off. */
export default function ElectronDiffraction() {
  const [volts, setVolts] = useState(54)
  const [landed, setLanded] = useState(0)
  const pattern = ANGLES.map((angle) => strength(volts, angle))
  const top = ANGLES[pattern.indexOf(Math.max(...pattern))]
  const sharp = Math.max(...pattern) > LARGEST / 3

  const canvas = useCanvas(({ pen, width, height }) => {
    const base = height - 34
    const radius = Math.min(height - 64, width * 0.62)
    const ix = Math.min(width * 0.3, width - radius - 24)
    const total = pattern.reduce((a, b) => a + b)
    const at = (degrees: number, r: number): [number, number] => {
      const turn = (degrees * Math.PI) / 180
      return [ix + r * Math.sin(turn), base - r * Math.cos(turn)]
    }
    const pick = () => {
      let left = Math.random() * total
      for (let i = 0; i < ANGLES.length; i++)
        if ((left -= pattern[i]) <= 0) return ANGLES[i] + Math.random() / 2
      return ANGLES[ANGLES.length - 1]
    }
    const hits: [number, number][] = []
    const flying: { angle: number; born: number }[] = []

    function draw(now: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // The crystal: rows of atoms on its surface, and layers beneath.
      for (let layer = 0; layer < 3; layer++)
        for (let x = (layer * 14) / 3; x < width; x += 14) {
          pen.fillStyle = layer ? INK.faint : INK.muted
          pen.beginPath()
          pen.arc(x, base + 6 + layer * 9, 2.5, 0, 2 * Math.PI)
          pen.fill()
        }
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.moveTo(ix, 28)
      pen.lineTo(ix, base)
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.fillRect(ix - 7, 8, 14, 20)
      pen.fillText("gun", ix + 12, 22)
      // The detector's path, every 10 degrees, and where they saw the beam.
      pen.strokeStyle = INK.faint
      pen.beginPath()
      pen.arc(ix, base, radius, -Math.PI / 2 + 0.47, 0)
      pen.stroke()
      for (let degrees = 30; degrees <= 90; degrees += 10) {
        const [x, y] = at(degrees, radius + 14)
        pen.fillText(`${degrees}°`, x - 8, y + 4)
      }
      const [sx, sy] = at(50, radius + 28)
      const [tx, ty] = at(50, radius + 40)
      pen.strokeStyle = INK.amber
      pen.beginPath()
      pen.moveTo(sx, sy)
      pen.lineTo(tx, ty)
      pen.stroke()
      pen.fillStyle = INK.amber
      const fits = tx + 8 + pen.measureText("seen at 54 V").width < width
      pen.textAlign = fits ? "left" : "right"
      pen.fillText("seen at 54 V", fits ? tx + 4 : tx, fits ? ty - 2 : ty - 8)
      pen.textAlign = "left"
      // How strongly the crystal sends electrons each way.
      pen.fillStyle = tint(INK.violet, 0.28)
      pen.strokeStyle = INK.violet
      pen.beginPath()
      pen.moveTo(ix, base)
      ANGLES.forEach((angle, i) =>
        pen.lineTo(...at(angle, (pattern[i] / LARGEST) * radius * 0.9))
      )
      pen.closePath()
      pen.fill()
      pen.stroke()
      pen.fillStyle = tint(INK.pale, 0.6)
      for (const [angle, jitter] of hits)
        pen.fillRect(...at(angle, radius - 3 - jitter * 16), 1.6, 1.6)
      // Electrons on their way: down to the crystal, then out to the detector.
      pen.fillStyle = INK.pale
      for (const { angle, born } of flying) {
        const t = (now - born) / 0.8
        const [x, y] =
          t < 0.4
            ? [ix, 28 + (base - 28) * (t / 0.4)]
            : at(angle, radius * ((t - 0.4) / 0.6))
        pen.beginPath()
        pen.arc(x, y, 2.5, 0, 2 * Math.PI)
        pen.fill()
      }
    }

    if (stillOnly()) {
      for (let i = 0; i < ELECTRONS; i++) hits.push([pick(), Math.random()])
      setLanded(ELECTRONS)
      return draw(0)
    }
    let fired = 0
    return animate((now) => {
      // One by one at first, then ever faster.
      const due = Math.min(ELECTRONS, Math.floor(now * 3 + (now * now) / 0.15))
      for (; fired < due; fired++) flying.push({ angle: pick(), born: now })
      while (flying.length && now - flying[0].born >= 0.8)
        hits.push([flying.shift()!.angle, Math.random()])
      setLanded(hits.length)
      draw(now)
      return hits.length < ELECTRONS
    })
  }, volts)

  const picometres = (wavelength(volts) * 1e12).toFixed(0)
  return (
    <Stage
      canvas={canvas}
      label={
        sharp
          ? `At ${volts} volts, electrons leave the crystal in a sharp beam at ${top} degrees`
          : `At ${volts} volts, electrons leave the crystal spread out, without a sharp beam`
      }
      controls={
        <Slider
          label="Voltage"
          value={volts}
          min={30}
          max={90}
          step={1}
          onChange={setVolts}
          shown={`${volts} V`}
        />
      }
      readout={`${picometres} pm · ${sharp ? `beam at ${top}°` : "no beam"} · ${landed} electrons`}
    />
  )
}
