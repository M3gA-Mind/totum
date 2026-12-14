import { useEffect, useRef, useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The amplitudes of the program, after Walborn and others, Phys. Rev. A 65, 033818 (2002). A pair
// shakes along a and b, or along b and a. Plate 1 delays light along a by a quarter of a wave, and
// plate 2 light along b. The partner meets a filter turned by `filter` (in whole turns) from a.
const HALF = Math.SQRT1_2
const DELAYS = { 1: { a: 0.25, b: 0 }, 2: { a: 0, b: 0.25 } } as const
const PHOTONS = 6000
const STRIPES = 4
const BINS = 96

/** The chance to find the first photon at `place`, counted in stripes, with the partner passing. */
function clicks(place: number, plates: boolean, filter: number): number {
  let total = 0
  for (const kind of ["a", "b"] as const) {
    // The partner shakes the other way, so it passes the filter by cos or sin of its angle.
    const through =
      kind === "b"
        ? Math.cos(2 * Math.PI * filter)
        : Math.sin(2 * Math.PI * filter)
    let re = 0
    let im = 0
    for (const [slit, way] of [
      [1, 0],
      [2, place],
    ] as const) {
      const phase = 2 * Math.PI * (way + (plates ? DELAYS[slit][kind] : 0))
      re += HALF * HALF * through * Math.cos(phase)
      im += HALF * HALF * through * Math.sin(phase)
    }
    total += re * re + im * im
  }
  return total
}

/** A random number from 0 to 1 that comes out the same for the same seed. */
function dice(seed: number) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed)
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
}

/** Photons that land one by one, each with a partner far away that met one of two filters. */
export default function QuantumEraser() {
  const [plates, setPlates] = useState(true)
  const [sorted, setSorted] = useState(false)
  const [round, setRound] = useState(0)
  const [landed, setLanded] = useState(0)
  const sorting = useRef(sorted)
  useEffect(() => {
    sorting.current = sorted
  })

  const canvas = useCanvas(
    ({ pen, width, height }) => {
      const screen = height * 0.55
      const legend = screen + 18
      const random = dice(round * 7 + (plates ? 1 : 2))
      const dots: { x: number; y: number; first: boolean }[] = []
      const counts = [
        new Array<number>(BINS).fill(0),
        new Array<number>(BINS).fill(0),
      ]

      function land() {
        for (;;) {
          const place = random() * STRIPES
          const first = clicks(place, plates, 0)
          const both = first + clicks(place, plates, 0.25)
          // The two filters are at a right angle, so the partner passes one or the other.
          if (2 * random() < both)
            return { place, first: random() * both < first }
        }
      }

      function fire(number: number) {
        for (let i = 0; i < number; i++) {
          const { place, first } = land()
          dots.push({
            x: (place / STRIPES) * width,
            y: random() * (screen - 4) + 2,
            first,
          })
          counts[first ? 0 : 1][Math.floor((place / STRIPES) * BINS)]++
        }
        setLanded(dots.length)
      }

      function draw() {
        const sorted = sorting.current
        pen.clearRect(0, 0, width, height)
        pen.fillStyle = "rgba(248, 234, 246, 0.75)"
        for (const dot of dots) {
          // Sorted, the photons whose partner passed along a go above, and the others below.
          if (sorted) pen.fillStyle = dot.first ? INK.green : INK.rose
          const y = sorted ? (dot.y + (dot.first ? 0 : screen)) / 2 : dot.y
          pen.fillRect(dot.x, y, 1.4, 1.4)
        }
        pen.font = "12px system-ui, sans-serif"
        pen.textBaseline = "middle"
        if (sorted) {
          pen.fillStyle = INK.green
          pen.fillText("above: partner passed along a", 12, legend)
          pen.fillStyle = INK.rose
          pen.textAlign = "right"
          pen.fillText("below: along b", width - 12, legend)
          pen.textAlign = "left"
        } else {
          pen.fillStyle = INK.muted
          pen.fillText("all photons, whatever their partners did", 12, legend)
        }
        const bar = width / BINS
        const room = height - legend - 14
        // Room for stripes, whose brightest places get twice the mean, so that even light looks
        // even.
        const most = Math.max(
          8,
          (2.3 * dots.length) / BINS,
          ...counts[0].map((n, i) => n + counts[1][i])
        )
        const bars = (heights: number[], colour: string) => {
          pen.fillStyle = colour
          heights.forEach((count, i) => {
            const size = (count / most) * room
            pen.fillRect(i * bar, height - size, bar - 0.5, size)
          })
        }
        if (!sorted)
          return bars(
            counts[0].map((n, i) => n + counts[1][i]),
            INK.violet
          )
        pen.globalAlpha = 0.75
        bars(counts[0], INK.green)
        bars(counts[1], INK.rose)
        pen.globalAlpha = 1
      }

      if (stillOnly()) {
        fire(PHOTONS)
        return draw()
      }
      return animate(() => {
        if (dots.length < PHOTONS)
          fire(
            Math.min(PHOTONS - dots.length, 1 + Math.floor(dots.length / 60))
          )
        draw()
      })
    },
    `${plates} ${round} ${stillOnly() && sorted}`
  )

  return (
    <Stage
      canvas={canvas}
      label={
        !plates
          ? "Without plates, photons land in stripes"
          : sorted
            ? "With plates, the photons sorted by their partners make two sets of stripes, each in the gaps of the other"
            : "With plates, photons land evenly, without stripes"
      }
      controls={
        <>
          <Button
            size="lg"
            variant={plates ? "default" : "outline"}
            aria-pressed={plates}
            onClick={() => setPlates(!plates)}
          >
            {plates ? "Remove the plates" : "Mark the slits"}
          </Button>
          <Button
            size="lg"
            variant={sorted ? "default" : "outline"}
            aria-pressed={sorted}
            onClick={() => setSorted(!sorted)}
          >
            Sort by partner
          </Button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Fire again
          </button>
        </>
      }
      readout={`${landed.toLocaleString("en")} photons`}
    />
  )
}
