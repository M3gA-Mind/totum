import { useRef, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// Exact SI constants, and Wien's constant from CODATA 2022, as in `statistical_mechanics`.
const H = 6.62607015e-34
const C = 299792458
const K = 1.380649e-23
const WIEN = 2.897771955e-3
// The range that the program adds up, and the colours that eyes see.
const SHORTEST = 100e-9
const LONGEST = 100e-6
const SEEN = [380e-9, 750e-9]
// The three things that the program heats; the Sun's temperature is from `orbits`.
const THINGS = [
  ["a person", 306],
  ["glowing iron", 1200],
  ["the Sun", 5772],
] as const

/** Power per area and per wavelength of a black surface (Planck). */
function planck(wavelength: number, temperature: number): number {
  const x = (H * C) / (wavelength * K * temperature)
  return (2 * Math.PI * H * C * C) / wavelength ** 5 / Math.expm1(x)
}

/** What theory said before Planck: every wave holds kT. */
function old(wavelength: number, temperature: number): number {
  return (2 * Math.PI * C * K * temperature) / wavelength ** 4
}

/** The power between two wavelengths, in 120 slices that each grow by the same factor. */
function glow(shortest: number, longest: number, temperature: number): number {
  const step = Math.log(longest / shortest) / 120
  let sum = 0
  for (let i = 0; i < 120; i++) {
    const wavelength = shortest * Math.exp((i + 0.5) * step)
    sum += planck(wavelength, temperature) * wavelength * step
  }
  return sum
}

const rainbow = (share: number) => `hsl(${270 - 270 * share}, 85%, 62%)`

/** The glow of a hot thing at each wavelength, now and before Planck. */
export default function BlackbodyRadiation() {
  // The slider moves along the logarithm of the temperature, from 200 K to 12000 K.
  const [step, setStep] = useState(Math.log(5772))
  const [before, setBefore] = useState(false)
  const temperature = Math.round(Math.exp(step))
  // Sliding redraws at once; the curve is swept in only when first seen, or with the old theory.
  const swept = useRef<boolean>(undefined)
  const peak = WIEN / temperature
  const share =
    glow(SEEN[0], SEEN[1], temperature) / glow(SHORTEST, LONGEST, temperature)

  const canvas = useCanvas(({ pen, width, height }) => {
    const left = 16
    const right = width - 16
    const floor = height - 34
    const roof = 30
    const decades = Math.log10(LONGEST / SHORTEST)
    const x = (wavelength: number) =>
      left + (Math.log10(wavelength / SHORTEST) / decades) * (right - left)
    // Each temperature is drawn so that its own peak is near the top.
    const most = planck(peak, temperature)
    const y = (power: number) => floor - (power / most) * (floor - roof) * 0.9

    function curve(of: (w: number) => number, colour: string, upTo: number) {
      pen.strokeStyle = colour
      pen.lineWidth = 2
      pen.beginPath()
      for (let px = right; px >= Math.max(left, upTo); px -= 1.5) {
        const wavelength =
          SHORTEST * 10 ** (((px - left) / (right - left)) * decades)
        pen.lineTo(px, Math.max(y(of(wavelength)), roof - 8))
      }
      pen.stroke()
    }

    function draw(upTo: number) {
      pen.clearRect(0, 0, width, height)
      // The band that eyes see, with the glow inside it filled in its colours.
      for (let px = x(SEEN[0]); px < x(SEEN[1]); px++) {
        const wavelength =
          SHORTEST * 10 ** (((px - left) / (right - left)) * decades)
        pen.fillStyle = rainbow((wavelength - SEEN[0]) / (SEEN[1] - SEEN[0]))
        pen.fillRect(px, floor + 4, 1.2, 5)
        if (px < upTo) continue
        pen.globalAlpha = 0.55
        const top = y(planck(wavelength, temperature))
        pen.fillRect(px, top, 1.2, floor - top)
        pen.globalAlpha = 1
      }
      pen.fillStyle = INK.faint
      pen.fillRect(left, floor, right - left, 1)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      for (const [wavelength, name] of [
        [100e-9, "100 nm"],
        [1e-6, "1 µm"],
        [10e-6, "10 µm"],
        [100e-6, "100 µm"],
      ] as const) {
        pen.textAlign =
          wavelength === SHORTEST
            ? "left"
            : wavelength === LONGEST
              ? "right"
              : "center"
        pen.fillText(name, x(wavelength), floor + 26)
      }
      if (before) curve((w) => old(w, temperature), INK.rose, upTo)
      curve((w) => planck(w, temperature), INK.pale, upTo)
      // Wien's peak.
      if (upTo <= x(peak)) {
        pen.fillStyle = INK.amber
        pen.fillRect(x(peak) - 0.5, roof, 1, floor - roof)
        pen.textAlign = x(peak) > width / 2 ? "right" : "left"
        const name = `brightest at ${peak < 1e-6 ? Math.round(peak * 1e9) + " nm" : (peak * 1e6).toFixed(1) + " µm"}`
        pen.fillText(name, x(peak) + (x(peak) > width / 2 ? -6 : 6), roof + 10)
      }
      if (before) {
        pen.fillStyle = INK.rose
        pen.textAlign = "left"
        pen.fillText("before Planck: without limit", left, roof - 12)
      }
    }

    const sweep = swept.current !== before && !stillOnly()
    swept.current = before
    if (!sweep) return draw(left)
    // The glow is drawn from long waves to short, where the old theory runs away.
    return animate((seconds) => {
      const upTo = right - (seconds / 1.2) * (right - left)
      draw(upTo)
      return upTo > left
    })
  }, `${temperature} ${before}`)

  return (
    <Stage
      canvas={canvas}
      label={`At ${temperature} K a black surface glows most at ${Math.round(peak * 1e9)} nm, and ${Math.round(share * 100)}% of its glow is visible${before ? ". The theory before Planck rises without limit at short wavelengths" : ""}`}
      controls={
        <>
          <Slider
            label="Temperature"
            value={step}
            min={Math.log(200)}
            max={Math.log(12000)}
            step={0.01}
            onChange={setStep}
            shown={`${temperature.toLocaleString("en")} K`}
          />
          {THINGS.map(([name, kelvin]) => (
            <button
              key={name}
              className="link text-sm"
              onClick={() => setStep(Math.log(kelvin))}
            >
              {name}
            </button>
          ))}
          <Button
            size="lg"
            variant={before ? "default" : "outline"}
            aria-pressed={before}
            onClick={() => setBefore(!before)}
          >
            {before ? "Hide the old theory" : "Show the old theory"}
          </Button>
        </>
      }
      readout={`${Math.round(share * 100)}% visible`}
    />
  )
}
