import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The same machine as in the program: Bach and others, New J. Phys. 15, 033018 (2013).
const WAVELENGTH = 50.07e-12
const SLIT = 62.3e-9
const GAP = 272.6e-9
const SCREEN = 0.24
const VIEW = 160e-6
const ELECTRONS = 12000
const BINS = 160

/** How likely an electron is to land here, as a share of the likeliest spot. */
function chance(spot: number, recorded: boolean): number {
  const turn = (Math.PI * spot) / (WAVELENGTH * SCREEN)
  const one = turn === 0 ? 1 : Math.sin(turn * SLIT) / (turn * SLIT)
  // The two ways add up before squaring, unless something knows which one it was.
  return one ** 2 * (recorded ? 0.5 : Math.cos(turn * GAP) ** 2)
}

function land(recorded: boolean): number {
  for (;;) {
    const spot = (Math.random() * 2 - 1) * VIEW
    if (Math.random() < chance(spot, recorded)) return spot
  }
}

/** Electrons that arrive one at a time, and what they add up to. */
export default function DoubleSlit() {
  const [recorded, setRecorded] = useState(false)
  const [round, setRound] = useState(0)
  const [landed, setLanded] = useState(0)

  const canvas = useCanvas(({ pen, width, height }) => {
    const screen = height * 0.6
    const counts = new Array<number>(BINS).fill(0)
    let total = 0

    function fire(number: number) {
      pen.fillStyle = "rgba(248, 234, 246, 0.75)"
      for (let i = 0; i < number; i++) {
        const spot = (land(recorded) / VIEW + 1) / 2
        counts[Math.min(BINS - 1, Math.floor(spot * BINS))]++
        pen.fillRect(spot * width, Math.random() * screen, 1.4, 1.4)
      }
      total += number
      pen.clearRect(0, screen, width, height - screen)
      pen.fillStyle = INK.violet
      const most = Math.max(...counts, 8)
      const bar = width / BINS
      counts.forEach((count, i) => {
        const size = (count / most) * (height - screen - 12)
        pen.fillRect(i * bar, height - size, bar - 0.5, size)
      })
      setLanded(total)
    }

    if (stillOnly()) return fire(ELECTRONS)
    // One by one at first, then ever faster, until the pattern is plain.
    return animate(() => {
      fire(Math.min(ELECTRONS - total, 1 + Math.floor(total / 60)))
      return total < ELECTRONS
    })
  }, `${recorded} ${round}`)

  return (
    <Stage
      canvas={canvas}
      label={
        recorded
          ? "Electrons land in one broad band, without stripes"
          : "Electrons land in bright stripes with dark gaps between them"
      }
      controls={
        <>
          <Button
            size="lg"
            variant={recorded ? "default" : "outline"}
            aria-pressed={recorded}
            onClick={() => setRecorded(!recorded)}
          >
            {recorded ? "Stop recording" : "Record which slit"}
          </Button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Fire again
          </button>
        </>
      }
      readout={`${landed.toLocaleString("en")} electrons`}
    />
  )
}
