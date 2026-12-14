import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The Rydberg constant (CODATA 2022), made smaller because the electron and the proton circle
// each other: the electron weighs 1/1836.15 of the proton. The program works it out from the mass
// and charge of the electron, as `hydrogen` does.
const RYDBERG = 10973731.568157 / (1 + 1 / 1836.152673)
const TOP = 7 // the highest level drawn

// Measured in a vacuum, rounded to 0.01 nm (NIST Atomic Spectra Database), as in the program.
const MEASURED: Record<number, number> = {
  3: 656.46,
  4: 486.27,
  5: 434.17,
  6: 410.29,
}

/** The wavelength of a jump, in nanometres. */
function wavelength(upper: number, lower: number): number {
  return 1e9 / (RYDBERG * (1 / lower ** 2 - 1 / upper ** 2))
}

/** The colour of light that people can see, roughly as it looks; grey if they cannot. */
function colour(nm: number, alpha: number): string {
  if (nm < 380 || nm > 750) return `rgba(185, 168, 196, ${alpha})`
  const stops: [number, number][] = [
    [380, 275],
    [440, 245],
    [490, 190],
    [510, 130],
    [580, 60],
    [645, 0],
    [750, 0],
  ]
  const i = stops.findIndex(([edge]) => edge >= nm)
  const [a, hueA] = stops[Math.max(0, i - 1)]
  const [b, hueB] = stops[i]
  const hue = b === a ? hueB : hueA + ((nm - a) / (b - a)) * (hueB - hueA)
  return `hsla(${hue}, 100%, 62%, ${alpha})`
}

type Jump = { upper: number; at: number; x: number }

/** Electrons fall down the ladder of hydrogen's energies, and each fall is one colour. */
export default function HydrogenSpectrum() {
  const [lower, setLower] = useState(2)
  const [round, setRound] = useState(0)
  const [last, setLast] = useState<{ upper: number; lower: number }>()

  const canvas = useCanvas(({ pen, width, height }) => {
    const ladder = {
      left: 40,
      right: width - 12,
      top: 22,
      bottom: height - 92,
    }
    const strip = { top: height - 66, bottom: height - 30 }
    const level = (n: number) =>
      ladder.top + (ladder.bottom - ladder.top) / n ** 2
    // Wavelengths from 90 nm to 2000 nm, spread evenly by their logarithm.
    const along = (nm: number) =>
      12 + ((Math.log(nm) - Math.log(90)) / Math.log(2000 / 90)) * (width - 24)

    const uppers = Array.from({ length: TOP - lower }, (_, i) => lower + 1 + i)
    const jumps: Jump[] = []
    const glow = new Map<number, number>()

    function draw(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.textBaseline = "middle"
      for (let n = 1; n <= TOP; n++) {
        pen.strokeStyle = n === lower ? INK.muted : INK.faint
        pen.beginPath()
        pen.moveTo(ladder.left, level(n))
        pen.lineTo(ladder.right, level(n))
        pen.stroke()
        if (n <= 3) {
          pen.fillStyle = INK.muted
          pen.fillText(`n = ${n}`, 4, level(n))
          // The energy of the level: zero would be a free electron.
          const volts = (-1239.841984 * RYDBERG * 1e-9) / n ** 2
          pen.textAlign = "right"
          pen.fillText(`${volts.toFixed(1)} eV`, ladder.right, level(n) - 9)
          pen.textAlign = "left"
        }
      }

      // Each fall: an arrow down the ladder that fades, then its line in the spectrum.
      for (const jump of jumps) {
        const age = seconds - jump.at
        if (age > 1.6) continue
        const nm = wavelength(jump.upper, lower)
        const fall = Math.min(1, age / 0.35)
        const from = level(jump.upper)
        const to = from + fall * (level(lower) - from)
        pen.strokeStyle = colour(nm, Math.max(0, 1 - age / 1.6))
        pen.lineWidth = 2
        pen.beginPath()
        pen.moveTo(jump.x, from)
        pen.lineTo(jump.x, to)
        pen.stroke()
        pen.lineWidth = 1
      }

      // The spectrum: visible light in its colours, and the rest beside it.
      for (let px = 12; px < width - 12; px++) {
        const nm = 90 * (2000 / 90) ** ((px - 12) / (width - 24))
        pen.fillStyle =
          nm < 380 || nm > 750 ? "rgba(248, 234, 246, 0.04)" : colour(nm, 0.12)
        pen.fillRect(px, strip.top, 1, strip.bottom - strip.top)
      }
      for (const [upper, bright] of glow) {
        const nm = wavelength(upper, lower)
        pen.fillStyle = colour(nm, Math.min(1, 0.3 + bright / 4))
        pen.fillRect(along(nm) - 1.5, strip.top, 3, strip.bottom - strip.top)
      }
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      for (const [nm, name] of [
        [160, "ultraviolet"],
        [530, "visible"],
        [1300, "infrared"],
      ] as const) {
        pen.fillText(name, along(nm), strip.bottom + 12)
      }
      pen.textAlign = "left"
    }

    function fall(upper: number, at: number) {
      jumps.push({
        upper,
        at,
        x: ladder.left + 20 + Math.random() * (ladder.right - ladder.left - 90),
      })
      glow.set(upper, (glow.get(upper) ?? 0) + 1)
      setLast({ upper, lower })
    }

    if (stillOnly()) {
      uppers.forEach((upper) => fall(upper, 0))
      return draw(0.4)
    }
    // An electron falls every so often, more often from the near levels, for 40 falls.
    let next = 0.3
    return animate((seconds) => {
      if (seconds > next && jumps.length < 40) {
        const pick = uppers[Math.floor(Math.random() ** 1.6 * uppers.length)]
        fall(pick, seconds)
        next = seconds + 0.45
      }
      draw(seconds)
      return jumps.length < 40 || seconds < next + 1.6
    })
  }, `${lower} ${round}`)

  const shown = last?.lower === lower ? last.upper : undefined
  const nm = shown ? wavelength(shown, lower) : undefined
  const measured = shown && lower === 2 ? MEASURED[shown] : undefined
  const where =
    nm === undefined
      ? ""
      : nm < 380
        ? ", ultraviolet"
        : nm > 750
          ? ", infrared"
          : ""

  return (
    <Stage
      canvas={canvas}
      label={`Electrons in hydrogen fall to level ${lower}. ${
        lower === 2
          ? "Their light is red, blue-green, blue and violet"
          : lower === 1
            ? "All of their light is ultraviolet"
            : "All of their light is infrared"
      }`}
      controls={
        <span className="flex items-center gap-2 text-sm">
          <span className="text-muted-foreground">Fall to level</span>
          {[1, 2, 3].map((n) => (
            <Button
              key={n}
              size="lg"
              variant={lower === n ? "default" : "outline"}
              aria-pressed={lower === n}
              onClick={() => (lower === n ? setRound(round + 1) : setLower(n))}
            >
              {n}
            </Button>
          ))}
        </span>
      }
      readout={
        nm &&
        `${shown} → ${lower}: ${nm.toFixed(2)} nm${where}${
          measured ? `, measured ${measured.toFixed(2)}` : ""
        }`
      }
    />
  )
}
