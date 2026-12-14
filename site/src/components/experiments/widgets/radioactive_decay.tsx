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

// Carbon-14, as in the program: its half-life is 5700(30) years (NUBASE2020).
const HALF_LIFE = 5700
const END = 20000
const SIZES = [100, 500, 1000, 5000]
const SECONDS = 10

/** How long each nucleus lasts. Each decides alone, with the same chance every year. */
function lifetimes(nuclei: number): number[] {
  const found = Array.from(
    { length: nuclei },
    () => -HALF_LIFE * Math.log2(1 - Math.random())
  )
  return found.sort((a, b) => a - b)
}

/** How many of the sorted lifetimes are longer than `years`. */
function left(lives: number[], years: number): number {
  let low = 0
  let high = lives.length
  while (low < high) {
    const middle = (low + high) >> 1
    if (lives[middle] <= years) low = middle + 1
    else high = middle
  }
  return lives.length - low
}

const plain = (n: number) => Math.round(n).toLocaleString("en")

/** A crowd of carbon-14 nuclei that decay one by one, and the curve that their count follows. */
export default function RadioactiveDecay() {
  const [size, setSize] = useState(3)
  const [round, setRound] = useState(0)
  const [now, setNow] = useState({ years: 0, count: SIZES[3] })
  const nuclei = SIZES[size]

  const canvas = useCanvas(({ pen, width, height }) => {
    const order = Array.from({ length: nuclei }, () => Math.random())
    const lives = lifetimes(nuclei)
    // Shuffle the places in the grid, so that the first to go are scattered.
    const places = lives
      .map((life, i) => ({ life, at: order[i] }))
      .sort((a, b) => a.at - b.at)

    const wide = width >= 520
    const pad = 14
    const grid = wide
      ? {
          x: pad,
          y: pad,
          w: Math.min(height - 2 * pad, width * 0.42),
          h: height - 2 * pad,
        }
      : { x: pad, y: pad, w: width - 2 * pad, h: height * 0.36 }
    const plot = wide
      ? {
          x: grid.x + grid.w + 48,
          y: pad + 6,
          w: width - grid.w - 48 - 2 * pad,
          h: height - 2 * pad - 26,
        }
      : {
          x: pad + 30,
          y: grid.y + grid.h + 18,
          w: width - 2 * pad - 30,
          h: height - grid.h - 2 * pad - 44,
        }
    const columns = Math.ceil(Math.sqrt((nuclei * grid.w) / grid.h))
    const rows = Math.ceil(nuclei / columns)
    const cell = Math.min(grid.w / columns, grid.h / rows)
    const dot = Math.max(1, cell * 0.72)
    const across = (years: number) => plot.x + (years / END) * plot.w
    const up = (share: number) => plot.y + (1 - share) * plot.h

    function axes() {
      pen.font = "12px system-ui, sans-serif"
      pen.lineWidth = 1
      let lastLabel = -Infinity
      for (let k = 0; k * HALF_LIFE <= END; k++) {
        const x = across(k * HALF_LIFE)
        const y = up(2 ** -k)
        pen.strokeStyle = INK.faint
        pen.beginPath()
        pen.moveTo(x, plot.y)
        pen.lineTo(x, plot.y + plot.h)
        pen.moveTo(plot.x, y)
        pen.lineTo(plot.x + plot.w, y)
        pen.stroke()
        pen.fillStyle = INK.muted
        pen.textAlign = "right"
        if (y - lastLabel >= 14) {
          pen.fillText(k === 0 ? "all" : `1/${2 ** k}`, plot.x - 6, y + 4)
          lastLabel = y
        }
        pen.textAlign = "center"
        pen.fillText(
          k === 0 ? "0" : `${plain(k * HALF_LIFE)} yr`,
          x,
          plot.y + plot.h + 16
        )
      }
    }

    function draw(years: number) {
      pen.clearRect(0, 0, width, height)
      places.forEach(({ life }, i) => {
        const x = grid.x + (i % columns) * cell
        const y = grid.y + Math.floor(i / columns) * cell
        pen.fillStyle =
          life > years
            ? INK.green
            : years - life < 500
              ? INK.amber
              : tint(INK.pale, 0.08)
        pen.fillRect(x, y, dot, dot)
      })
      axes()
      // The program allows each count four spreads from the average: this band.
      pen.fillStyle = tint(INK.violet, 0.16)
      pen.beginPath()
      const steps = 120
      for (let i = 0; i <= 2 * steps; i++) {
        const t = (Math.abs(i - steps) / steps) * END
        const p = 2 ** (-t / HALF_LIFE)
        const spread = (4 * Math.sqrt(nuclei * p * (1 - p))) / nuclei
        pen.lineTo(
          across(t),
          up(Math.min(1, p + (i < steps ? -spread : spread)))
        )
      }
      pen.fill()
      pen.strokeStyle = INK.violet
      pen.setLineDash([4, 4])
      pen.beginPath()
      for (let i = 0; i <= steps; i++) {
        const t = (i / steps) * END
        pen.lineTo(across(t), up(2 ** (-t / HALF_LIFE)))
      }
      pen.stroke()
      pen.setLineDash([])
      pen.strokeStyle = INK.pale
      pen.lineWidth = 1.5
      pen.beginPath()
      for (let t = 0; t <= years; t += END / 400)
        pen.lineTo(across(t), up(left(lives, t) / nuclei))
      pen.lineTo(across(years), up(left(lives, years) / nuclei))
      pen.stroke()
      pen.textAlign = "right"
      pen.fillStyle = INK.pale
      pen.fillText("counted", plot.x + plot.w, plot.y + 14)
      pen.fillStyle = INK.violet
      pen.fillText("half every 5,700 years", plot.x + plot.w, plot.y + 30)
      setNow({ years, count: left(lives, years) })
    }

    if (stillOnly()) return draw(END)
    return animate((seconds) => {
      draw(Math.min(END, (seconds / SECONDS) * END))
      return seconds < SECONDS
    })
  }, `${nuclei} ${round}`)

  const age = now.count > 0 ? -HALF_LIFE * Math.log2(now.count / nuclei) : NaN
  return (
    <Stage
      canvas={canvas}
      label={`${plain(nuclei)} carbon-14 nuclei, of which ${plain(now.count)} are left after ${plain(now.years)} years. Their count follows the halving curve${nuclei < 1000 ? ", with visible wobbles" : " closely"}.`}
      controls={
        <>
          <Slider
            label="Nuclei"
            value={size}
            min={0}
            max={SIZES.length - 1}
            step={1}
            onChange={setSize}
            shown={plain(nuclei)}
          />
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Start again
          </button>
        </>
      }
      readout={
        `${plain(Math.round(now.years / 100) * 100)} yr: ${plain(now.count)} left` +
        (now.years > 0 && Number.isFinite(age)
          ? `, so it looks ${plain(Math.round(age / 100) * 100)} yr old`
          : "")
      }
    />
  )
}
