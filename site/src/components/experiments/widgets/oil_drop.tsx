import { useEffect, useRef, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// Millikan's drop number 6, as in the program: Phys. Rev. 2, 109 (1913).
const GAP = 16 // mm between the plates
const LINES = 10.21 // mm between the two lines he timed it across
const TESTED = 5085 // volts on the plates while it rose
const mean = (row: string) => {
  const times = row.trim().split(/\s+/).map(Number)
  return times.reduce((sum, time) => sum + time, 0) / times.length
}
// His 23 times for the fall without a field, in seconds.
const FALL = mean(
  "11.848 11.890 11.908 11.904 11.882 11.906 11.838 11.816 11.776 11.840 11.904 11.870 " +
    "11.952 11.860 11.846 11.912 11.910 11.918 11.870 11.888 11.894 11.878 11.880"
)
const FALLING = LINES / FALL // mm/s
// His times to rise, one entry for each charge the drop had in turn, and how many units the
// program counts in each.
const RISES = (
  "80.708; 22.366 22.390 22.368; 140.565; 79.600; 34.748 34.762 34.846; 29.286 29.236; " +
  "137.308; 34.638; 22.104 22.268; 500.1; 19.704 19.668; 77.630 77.806; 42.302"
)
  .split(";")
  .map(mean)
const COUNTS = [18, 24, 17, 18, 21, 22, 17, 21, 24, 16, 25, 18, 20]
// Charge goes as the speed up plus the speed down, so the unit is their sum over all counted.
const UNIT =
  RISES.reduce((sum, rise) => sum + FALLING + LINES / rise, 0) /
  COUNTS.reduce((sum, count) => sum + count, 0)
const FAST = 4 // the clock of the picture runs four times as fast as his

/** How fast the drop rises, in mm/s, with `count` units of charge: negative if it falls. */
function rising(count: number, volts: number): number {
  return (volts / TESTED) * count * UNIT - FALLING
}

/** The voltage at which a drop with `count` units hangs still. */
function hanging(count: number): number {
  return (TESTED * FALLING) / (count * UNIT)
}

/** A drop of oil between two plates, held up by a voltage and pulled down by its weight. */
export default function OilDrop() {
  const [volts, setVolts] = useState(TESTED)
  const [turn, setTurn] = useState(0)
  const count = COUNTS[turn % COUNTS.length]
  const now = useRef({ volts, count })
  useEffect(() => {
    now.current = { volts, count }
  })
  const speed = rising(count, volts)

  const canvas = useCanvas(
    ({ pen, width, height }) => {
      const scale = width < 480 ? 0.5 : 0.62
      const left = 16
      const right = width * scale
      const top = 28
      const bottom = height - 28
      const mm = (bottom - top) / GAP
      // The scale of voltages on the right, with a mark where each count of charges hangs.
      const lowest = 2900
      const highest = 5400
      const axis = right + (width - right) * 0.42
      const at = (v: number) =>
        bottom -
        ((Math.min(highest, Math.max(lowest, v)) - lowest) /
          (highest - lowest)) *
          (bottom - top)
      let place = GAP / 2

      function draw() {
        const { volts, count } = now.current
        pen.clearRect(0, 0, width, height)
        pen.font = "12px system-ui, sans-serif"
        pen.textBaseline = "middle"
        pen.fillStyle = INK.blue
        pen.fillRect(left, top - 6, right - left, 6)
        pen.fillRect(left, bottom, right - left, 6)
        pen.fillStyle = INK.muted
        pen.fillText(`+${Math.round(volts)} V`, left, top - 16)
        pen.fillText("0 V", left, bottom + 18)
        pen.setLineDash([3, 5])
        pen.strokeStyle = INK.faint
        for (const line of [(GAP - LINES) / 2, (GAP + LINES) / 2]) {
          pen.beginPath()
          pen.moveTo(left, bottom - line * mm)
          pen.lineTo(right, bottom - line * mm)
          pen.stroke()
        }
        pen.setLineDash([])
        const x = (left + right) / 2
        const y = bottom - place * mm
        pen.fillStyle = INK.amber
        pen.beginPath()
        pen.arc(x, y, 5, 0, 2 * Math.PI)
        pen.fill()
        const speed = rising(count, volts)
        if (Math.abs(speed) > 0.01) {
          const arrow =
            Math.sign(speed) * Math.min(60, 10 + 40 * Math.abs(speed))
          pen.strokeStyle = INK.amber
          pen.beginPath()
          pen.moveTo(x + 14, y)
          pen.lineTo(x + 14, y - arrow)
          pen.lineTo(x + 10, y - arrow + Math.sign(speed) * 5)
          pen.moveTo(x + 14, y - arrow)
          pen.lineTo(x + 18, y - arrow + Math.sign(speed) * 5)
          pen.stroke()
        }
        pen.strokeStyle = INK.faint
        pen.beginPath()
        pen.moveTo(axis, top)
        pen.lineTo(axis, bottom)
        pen.stroke()
        for (let n = 16; n <= 26; n++) {
          const mark = at(hanging(n))
          pen.fillStyle = n === count ? INK.green : INK.muted
          pen.fillRect(axis - 6, mark - 0.5, 12, 1.5)
          pen.fillText(String(n), axis + 12, mark)
        }
        pen.fillStyle = INK.muted
        pen.textAlign = "center"
        pen.fillText("hangs with", axis, top - 16)
        pen.fillText("units", axis, bottom + 18)
        pen.textAlign = "right"
        for (const v of [3000, 4000, 5000])
          pen.fillText(`${v} V`, axis - 20, at(v))
        pen.textAlign = "left"
        pen.fillStyle = INK.violet
        const pointer = at(volts)
        pen.beginPath()
        pen.moveTo(axis - 8, pointer)
        pen.lineTo(axis - 16, pointer - 5)
        pen.lineTo(axis - 16, pointer + 5)
        pen.fill()
      }

      if (stillOnly()) return draw()
      let before = 0
      return animate((seconds) => {
        const { volts, count } = now.current
        place += rising(count, volts) * (seconds - before) * FAST
        place = Math.min(GAP - 0.2, Math.max(0.2, place))
        before = seconds
        draw()
      })
    },
    stillOnly() ? `${volts} ${count}` : "moving"
  )

  const still = Math.abs(speed) < 0.005
  return (
    <Stage
      canvas={canvas}
      label={`A drop with ${count} units of charge, at ${volts} volts, ${
        still ? "hangs still" : speed > 0 ? "rises" : "falls"
      }`}
      controls={
        <>
          <Slider
            label="Voltage"
            value={volts}
            min={0}
            max={6000}
            step={5}
            onChange={setVolts}
            shown={`${volts} V`}
          />
          <Button size="lg" variant="outline" onClick={() => setTurn(turn + 1)}>
            Catch or lose charges
          </Button>
        </>
      }
      readout={`${count} units · ${
        still
          ? "hangs still"
          : `${speed > 0 ? "rises" : "falls"} ${Math.abs(speed).toFixed(2)} mm/s`
      }`}
    />
  )
}
