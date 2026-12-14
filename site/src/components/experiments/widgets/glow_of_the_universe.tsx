import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

const H = 6.62607015e-34
const K = 1.380649e-23
const C = 299792458
const UNIT = 1e-20 // a megajansky per steradian
const WARM = 2.725

// As in the program: waves per centimetre, what the sky gave more than the black body at 2.725 K,
// and the standard error of that, in kilojanskys per steradian. Fixsen et al., ApJ 473, 576
// (1996), table 4.
const TABLE =
  "2.27 5 14; 2.72 9 19; 3.18 15 25; 3.63 4 23; 4.08 19 22; 4.54 -30 21; 4.99 -30 18; " +
  "5.45 -10 18; 5.90 32 16; 6.35 4 14; 6.81 -2 13; 7.26 13 12; 7.71 -22 11; 8.17 8 10; " +
  "8.62 8 11; 9.08 -21 12; 9.53 9 14; 9.98 12 16; 10.44 11 18; 10.89 -29 22; 11.34 -46 22; " +
  "11.80 58 23; 12.25 6 23; 12.71 -6 23; 13.16 6 22; 13.61 -17 21; 14.07 6 20; 14.52 26 19; " +
  "14.97 -12 19; 15.43 -19 19; 15.88 8 21; 16.34 7 23; 16.79 14 26; 17.24 -33 28; 17.70 6 30; " +
  "18.15 26 32; 18.61 -26 33; 19.06 -6 35; 19.51 8 41; 19.97 26 55; 20.42 57 88; " +
  "20.87 -116 155; 21.33 -432 282"

const LAWS = {
  Planck: { color: "violet", name: "Planck's law" },
  Wien: { color: "amber", name: "Wien's law" },
  "Rayleigh–Jeans": { color: "rose", name: "light without quanta" },
} as const
type Law = keyof typeof LAWS

/** Brightness at a number of waves per centimetre, in megajanskys per steradian. */
function bright(law: Law, waves: number, kelvin: number): number {
  const often = waves * 100 * C
  const cube = (2 * H * often ** 3) / C ** 2
  const x = (H * often) / (K * kelvin)
  if (law === "Planck") return cube / Math.expm1(x) / UNIT
  if (law === "Wien") return (cube * Math.exp(-x)) / UNIT
  return (2 * often ** 2 * K * kelvin) / C ** 2 / UNIT
}

// The sky put together again, as the program does: the black body, and what the sky gave more.
const SKY = TABLE.split("; ").map((row) => {
  const [waves, more, error] = row.split(" ").map(Number)
  return {
    waves,
    seen: bright("Planck", waves, WARM) + more / 1000,
    error: error / 1000,
  }
})

/** The sum of squares, in errors, and the strength the curve was stretched by to fit best. */
function left(law: Law, kelvin: number): { sum: number; factor: number } {
  const curve = SKY.map(({ waves }) => bright(law, waves, kelvin))
  // Planck's law at its temperature is held as it is; the older laws may choose their strength.
  let factor = 1
  if (law !== "Planck") {
    let top = 0
    let bottom = 0
    curve.forEach((x, i) => {
      top += (x * SKY[i].seen) / SKY[i].error ** 2
      bottom += (x / SKY[i].error) ** 2
    })
    factor = top / bottom
  }
  const sum = curve.reduce(
    (total, x, i) => total + ((SKY[i].seen - factor * x) / SKY[i].error) ** 2,
    0
  )
  return { sum, factor }
}

function said(sum: number): string {
  if (sum < 10_000) return sum.toFixed(0)
  return `${(sum / 1e6).toLocaleString("en", { maximumSignificantDigits: 3 })} million`
}

/** The sky measured by COBE at 43 frequencies, and a law to hold against it. */
export default function GlowOfTheUniverse() {
  const [law, setLaw] = useState<Law>("Planck")
  const [kelvin, setKelvin] = useState(WARM)
  const fit = left(law, kelvin)

  const canvas = useCanvas(({ pen, width, height }) => {
    const box = { left: 40, right: width - 12, top: 26, bottom: height - 34 }
    const x = (waves: number) =>
      box.left + (waves / 22) * (box.right - box.left)
    const y = (value: number) =>
      box.bottom - (value / 450) * (box.bottom - box.top)

    function draw(share: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.strokeStyle = INK.faint
      pen.textAlign = "center"
      for (let waves = 5; waves <= 20; waves += 5) {
        pen.fillText(`${waves}`, x(waves), box.bottom + 16)
      }
      pen.fillText(
        "waves per centimetre",
        (box.left + box.right) / 2,
        height - 4
      )
      pen.textAlign = "right"
      for (let value = 100; value <= 400; value += 100) {
        pen.fillText(`${value}`, box.left - 6, y(value) + 4)
        pen.beginPath()
        pen.moveTo(box.left, y(value))
        pen.lineTo(box.right, y(value))
        pen.stroke()
      }
      pen.textAlign = "left"
      pen.fillText("MJy/sr", 4, 14)
      pen.beginPath()
      pen.moveTo(box.left, box.bottom)
      pen.lineTo(box.right, box.bottom)
      pen.stroke()

      // The law, traced from low frequencies up to `share` of the way.
      pen.save()
      pen.beginPath()
      pen.rect(
        box.left,
        box.top - 20,
        box.right - box.left,
        box.bottom - box.top + 20
      )
      pen.clip()
      pen.strokeStyle = INK[LAWS[law].color]
      pen.lineWidth = 2
      pen.beginPath()
      for (let waves = 0.2; waves <= 0.2 + share * 21.8; waves += 0.05) {
        const value = fit.factor * bright(law, waves, kelvin)
        pen.lineTo(x(waves), Math.max(y(value), -10))
      }
      pen.stroke()
      pen.restore()

      // The sky, as measured. Its errors are far smaller than the dots.
      pen.fillStyle = INK.pale
      for (const { waves, seen } of SKY) {
        pen.beginPath()
        pen.arc(x(waves), y(seen), 2.6, 0, 2 * Math.PI)
        pen.fill()
      }
      pen.textAlign = "right"
      pen.fillText("● the sky, measured by FIRAS", box.right, box.top - 8)
      pen.fillStyle = INK[LAWS[law].color]
      pen.fillText(`— ${LAWS[law].name}`, box.right, box.top + 10)
    }

    if (stillOnly()) return draw(1)
    return animate((seconds) => {
      draw(Math.min(1, seconds / 0.9))
      return seconds < 0.9
    })
  }, `${law} ${kelvin}`)

  return (
    <Stage
      canvas={canvas}
      label={`The sky at 43 frequencies, measured by COBE, against ${LAWS[law].name} at ${kelvin.toFixed(3)} K. What is left over adds up to ${said(fit.sum)}`}
      controls={
        <>
          <span className="flex gap-2">
            {(Object.keys(LAWS) as Law[]).map((name) => (
              <Button
                key={name}
                size="lg"
                variant={law === name ? "default" : "outline"}
                aria-pressed={law === name}
                onClick={() => setLaw(name)}
              >
                {name}
              </Button>
            ))}
          </span>
          <Slider
            label="T"
            value={kelvin}
            min={2}
            max={3.5}
            step={0.005}
            onChange={setKelvin}
            shown={`${kelvin.toFixed(3)} K`}
          />
        </>
      }
      readout={`left over: ${said(fit.sum)} (40 is a fit)`}
    />
  )
}
