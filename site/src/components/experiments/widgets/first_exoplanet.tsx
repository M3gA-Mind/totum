import { useEffect, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// The 37 nights of 51 Pegasi by 6 October 1995, as in the program: Julian date less 2,400,000,
// speed away from us in m/s (less 33,000), and its standard error (Naef et al., A&A 414, 351,
// 2004, in the NASA Exoplanet Archive, file UID_0113357_RVC_003).
const NIGHTS =
  `49610.5268 -258 9 49612.4657 -225 9 49655.3067 -272 7 49728.2289 -310 7
  49729.2266 -248 7 49730.2367 -196 8 49739.2682 -221 8 49750.2491 -249 8 49751.2471 -233 9
  49753.2480 -313 8 49755.2534 -187 7 49765.2616 -283 8 49766.2602 -314 8 49766.2690 -318 8
  49767.2594 -233 8 49903.5400 -185 8 49903.5488 -190 7 49904.5722 -227 7 49906.5974 -256 7
  49906.6036 -258 7 49907.5560 -167 7 49908.5876 -213 7 49909.5704 -299 7 49910.5872 -270 9
  49910.5984 -266 7 49969.3782 -294 7 49969.5823 -290 7 49970.4281 -215 7 49970.6222 -209 7
  49971.4353 -189 7 49971.6131 -212 8 49972.3454 -262 7 49972.3521 -269 7 49974.3930 -245 8
  49975.4237 -200 7 49976.4366 -250 7 49976.5922 -276 7`
    .trim()
    .split(/\s+/)
    .map(Number)
    .flatMap((_, i, all) => (i % 3 ? [] : [all.slice(i, i + 3)]))
const FIRST = NIGHTS[0][0]
const [SHORTEST, LONGEST, STEP] = [2, 8, 0.002]
const PERIODS = Array.from(
  { length: (LONGEST - SHORTEST) / STEP + 1 },
  (_, k) => Number((SHORTEST + k * STEP).toFixed(3))
)

/** The best wave of this period, by weighted least squares: how high, its shift, and what is left. */
function fit(period: number) {
  const sums = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
  for (const [when, speed, error] of NIGHTS) {
    const turn = (2 * Math.PI * (when - FIRST)) / period
    const row = [Math.cos(turn), Math.sin(turn), 1]
    const weight = 1 / error ** 2
    for (let i = 0; i < 3; i++) {
      for (let j = 0; j < 3; j++) sums[3 * i + j] += weight * row[i] * row[j]
      sums[9 + i] += weight * row[i] * speed
    }
  }
  // Cramer's rule for the three numbers, as in the program.
  const det = (m: number[]) =>
    m[0] * (m[4] * m[8] - m[5] * m[7]) -
    m[1] * (m[3] * m[8] - m[5] * m[6]) +
    m[2] * (m[3] * m[7] - m[4] * m[6])
  const whole = det(sums)
  const [a, b, steady] = [0, 1, 2].map((k) => {
    const swapped = sums.slice(0, 9)
    for (let i = 0; i < 3; i++) swapped[3 * i + k] = sums[9 + i]
    return det(swapped) / whole
  })
  let left = 0
  for (const [when, speed, error] of NIGHTS) {
    const turn = (2 * Math.PI * (when - FIRST)) / period
    left +=
      ((speed - a * Math.cos(turn) - b * Math.sin(turn) - steady) / error) ** 2
  }
  return { a, b, steady, left }
}

const LEFT = PERIODS.map((period) => fit(period).left)
const BEST = PERIODS[LEFT.indexOf(Math.min(...LEFT))]
const WORST = Math.max(...LEFT)

/** The speeds of one star over a year, folded over a period that the visitor chooses. */
export default function FirstExoplanet() {
  const [period, setPeriod] = useState(3)
  const [searching, setSearching] = useState(false)
  const { a, b, steady, left } = fit(period)
  const swing = Math.hypot(a, b)

  useEffect(() => {
    if (!searching) return
    return animate((seconds) => {
      const done = seconds >= 4
      setPeriod(
        done ? BEST : PERIODS[Math.floor((seconds / 4) * (PERIODS.length - 1))]
      )
      if (done) setSearching(false)
      return !done
    })
  }, [searching])

  const canvas = useCanvas(({ pen, width, height }) => {
    const strip = 64
    const plot = { x: 40, y: 12, w: width - 52, h: height - strip - 44 }
    const low = { x: 40, y: height - strip, w: width - 52, h: strip - 20 }
    const across = (turn: number) => plot.x + turn * plot.w
    const up = (speed: number) =>
      plot.y + plot.h / 2 - (speed / 100) * (plot.h / 2)
    const wave = (turn: number) =>
      a * Math.cos(2 * Math.PI * turn) + b * Math.sin(2 * Math.PI * turn)

    function draw(cursor: number | null) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.textAlign = "right"
      for (const speed of [-60, 0, 60])
        pen.fillText(`${speed}`, plot.x - 6, up(speed) + 4)
      pen.textAlign = "left"
      pen.fillText("m/s away from us, over one turn", plot.x + 4, plot.y + 4)
      pen.strokeStyle = INK.faint
      pen.strokeRect(plot.x, plot.y - 6, plot.w, plot.h + 12)
      // The best wave of this period, and the nights folded over it.
      pen.strokeStyle = INK.violet
      pen.lineWidth = 2
      pen.beginPath()
      for (let turn = 0; turn <= 1; turn += 0.005)
        pen.lineTo(across(turn), up(wave(turn)))
      pen.stroke()
      pen.lineWidth = 1
      pen.strokeStyle = INK.green
      pen.fillStyle = INK.green
      for (const [when, speed, error] of NIGHTS) {
        const turn = ((when - FIRST) / period) % 1
        const [x, y] = [across(turn), up(speed - steady)]
        pen.beginPath()
        pen.moveTo(x, up(speed - steady - error))
        pen.lineTo(x, up(speed - steady + error))
        pen.stroke()
        pen.beginPath()
        pen.arc(x, y, 2.5, 0, 2 * Math.PI)
        pen.fill()
      }
      pen.fillText("37 nights, measured", plot.x + 4, plot.y + plot.h)
      pen.fillStyle = INK.violet
      pen.fillText(
        "best wave",
        plot.x + 16 + pen.measureText("37 nights, measured").width,
        plot.y + plot.h
      )
      if (cursor !== null) {
        pen.fillStyle = INK.pale
        pen.beginPath()
        pen.arc(across(cursor), up(wave(cursor)), 4, 0, 2 * Math.PI)
        pen.fill()
      }
      // How much each period leaves unexplained, drawn upside down: the higher, the better it fits.
      pen.strokeStyle = INK.muted
      pen.beginPath()
      LEFT.forEach((rest, k) =>
        pen.lineTo(
          low.x + (k / (LEFT.length - 1)) * low.w,
          low.y + (rest / WORST) * low.h
        )
      )
      pen.stroke()
      const marker =
        low.x + ((period - SHORTEST) / (LONGEST - SHORTEST)) * low.w
      pen.strokeStyle = INK.amber
      pen.beginPath()
      pen.moveTo(marker, low.y - 4)
      pen.lineTo(marker, low.y + low.h + 2)
      pen.stroke()
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      for (let day = SHORTEST; day <= LONGEST; day++)
        pen.fillText(
          `${day}`,
          low.x + ((day - SHORTEST) / 6) * low.w,
          height - 4
        )
      pen.textAlign = "right"
      pen.fillText(
        "how well a wave fits, at each period in days",
        low.x + low.w,
        low.y - 6
      )
      pen.textAlign = "left"
    }

    if (stillOnly() || searching) return draw(null)
    return animate((seconds) => {
      draw((seconds / 4) % 1)
    })
  }, `${period} ${searching}`)

  return (
    <Stage
      canvas={canvas}
      label={`37 speeds of the star 51 Pegasi, folded over ${period.toFixed(3)} days. ${left < 3 * Math.min(...LEFT) ? "They fall on one wave" : "They scatter, without a wave"}.`}
      controls={
        <>
          <Slider
            label="Period"
            value={period}
            min={SHORTEST}
            max={LONGEST}
            step={STEP}
            onChange={setPeriod}
            shown={`${period.toFixed(3)} d`}
          />
          <button
            className="link text-sm"
            disabled={searching}
            onClick={() => (stillOnly() ? setPeriod(BEST) : setSearching(true))}
          >
            Search every period
          </button>
        </>
      }
      readout={`left over ${left.toFixed(0)} · wave of ${swing.toFixed(0)} m/s`}
    />
  )
}
