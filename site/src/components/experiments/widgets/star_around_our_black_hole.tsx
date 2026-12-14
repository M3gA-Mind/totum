import { useEffect, useRef, useState } from "react"

import {
  animate,
  INK,
  Slider,
  Stage,
  stillOnly,
  tint,
  useCanvas,
} from "../stage"
import { Button } from "@/components/ui/button"

// The orbit of S2 as the program has it, from the fit of the GRAVITY Collaboration, A&A 636, L5
// (2020), table E.1: size in arcseconds, shape, period in years, the moment it came closest, and
// three angles that turn the orbit in the sky.
const LONG = 0.125058
const SHAPE = 0.884649
const PERIOD = 16.0455
const CLOSEST = 2018.379
const DEGREE = Math.PI / 180
const [TILT, NODE, PERICENTRE] = [134.567, 228.171, 66.263].map(
  (x) => x * DEGREE
)
// 8246.7 parsecs away, so an arcsecond is 8246.7 au across.
const AU_PER_ARCSECOND = 8246.7
const AU = LONG * AU_PER_ARCSECOND
const KM_S = 4.74047 // one au a year
const [FIRST, LAST] = [2002, 2020]

/** How far around the ellipse the star is (Kepler's equation, by Newton's way to a root). */
function around(year: number): number {
  const share = ((((year - CLOSEST) / PERIOD) % 1) + 1) % 1
  const mean = 2 * Math.PI * share
  let angle = mean + SHAPE * Math.sin(mean)
  for (let i = 0; i < 12; i++)
    angle -=
      (angle - SHAPE * Math.sin(angle) - mean) / (1 - SHAPE * Math.cos(angle))
  return angle
}

/** Where the star is in the sky, in arcseconds to the north and east of the hole. */
function place(angle: number): [number, number] {
  const along = LONG * (Math.cos(angle) - SHAPE)
  const aside = LONG * Math.sqrt(1 - SHAPE ** 2) * Math.sin(angle)
  const x = along * Math.cos(PERICENTRE) - aside * Math.sin(PERICENTRE)
  const y =
    (along * Math.sin(PERICENTRE) + aside * Math.cos(PERICENTRE)) *
    Math.cos(TILT)
  return [
    x * Math.cos(NODE) - y * Math.sin(NODE),
    x * Math.sin(NODE) + y * Math.cos(NODE),
  ]
}

/** How far the star is from the hole, in au, and how fast it goes, in km/s (Kepler and Newton). */
function state(year: number) {
  const distance = AU * (1 - SHAPE * Math.cos(around(year)))
  const pull = (4 * Math.PI ** 2 * AU ** 3) / PERIOD ** 2
  return { distance, speed: Math.sqrt(pull * (2 / distance - 1 / AU)) * KM_S }
}

/** The star S2, going around the dark mass in the middle of our galaxy as it was seen to. */
export default function StarAroundOurBlackHole() {
  const [year, setYear] = useState(2010)
  const [playing, setPlaying] = useState(() => !stillOnly())
  const shown = useRef({ year, playing })
  useEffect(() => {
    shown.current.playing = playing
  }, [playing])

  const canvas = useCanvas(({ pen, width, height }) => {
    const path = Array.from({ length: 721 }, (_, i) =>
      place((i / 720) * 2 * Math.PI)
    )
    const norths = path.map(([north]) => north)
    const easts = path.map(([, east]) => east)
    const [top, bottom] = [Math.max(...norths), Math.min(...norths)]
    const [left, right] = [Math.max(...easts), Math.min(...easts)]
    const scale = Math.min(
      (width - 60) / (left - right),
      (height - 60) / (top - bottom)
    )
    // North is up and east is to the left, as on the sky.
    const middle = [
      width / 2 + ((left + right) / 2) * scale,
      height / 2 + ((top + bottom) / 2) * scale,
    ]
    const at = ([north, east]: [number, number]) => [
      middle[0] - east * scale,
      middle[1] - north * scale,
    ]
    let drawn = NaN
    let last = 0

    function draw(now: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.strokeStyle = INK.faint
      pen.lineWidth = 1
      pen.beginPath()
      path.forEach((point) => pen.lineTo(...(at(point) as [number, number])))
      pen.stroke()
      // One time around, from 2003 to 2018, so that no year sits on another.
      for (let y = 2003; y <= 2018; y++) {
        const [x, z] = at(place(around(y)))
        pen.fillStyle = INK.muted
        pen.fillRect(x - 1.5, z - 1.5, 3, 3)
        // Each year's name goes on the outside of the ellipse.
        const outside = x < width / 2
        pen.textAlign = outside ? "right" : "left"
        if (y % 2 === 0) pen.fillText(String(y), x + (outside ? -6 : 6), z + 4)
      }
      // The last year of the path, brighter where it is newer.
      for (let k = 0; k < 60; k++) {
        const [x, z] = at(place(around(now - (k / 60) * 1)))
        pen.fillStyle = tint(INK.amber, 0.6 * (1 - k / 60))
        pen.fillRect(x - 1, z - 1, 2, 2)
      }
      const [hx, hz] = at([0, 0])
      pen.fillStyle = INK.violet
      pen.beginPath()
      pen.arc(hx, hz, 4, 0, 2 * Math.PI)
      pen.fill()
      pen.fillStyle = INK.muted
      pen.textAlign = "right"
      pen.fillText("4.26 million suns,", hx - 10, hz - 4)
      pen.fillText("and nearly no light", hx - 10, hz + 12)
      pen.textAlign = "left"
      const [sx, sz] = at(place(around(now)))
      pen.fillStyle = INK.amber
      pen.beginPath()
      pen.arc(sx, sz, 5, 0, 2 * Math.PI)
      pen.fill()
      pen.fillText("S2", sx + 8, sz - 6)
      const bar = (1000 / AU_PER_ARCSECOND) * scale
      pen.fillStyle = INK.muted
      pen.fillRect(12, height - 14, bar, 2)
      pen.fillText("1,000 au", 12, height - 20)
      pen.textAlign = "right"
      pen.fillText("north ↑   east ←", width - 12, 20)
      pen.textAlign = "left"
      drawn = now
    }

    return animate((seconds) => {
      const step = seconds - last
      last = seconds
      const current = shown.current
      if (current.playing) {
        current.year += step * 1.2
        if (current.year > LAST) current.year = FIRST
        setYear(Math.round(current.year * 100) / 100)
      }
      if (current.year !== drawn) draw(current.year)
    })
  }, 0)

  const { distance, speed } = state(year)
  return (
    <Stage
      canvas={canvas}
      label={`The star S2 in ${Math.floor(year)}, ${Math.round(distance).toLocaleString("en")} au from the dark mass at the middle of the galaxy, moving at ${Math.round(speed).toLocaleString("en")} km/s on a long thin ellipse.`}
      controls={
        <>
          <Button
            size="lg"
            variant={playing ? "outline" : "default"}
            aria-pressed={playing}
            onClick={() => setPlaying(!playing)}
          >
            {playing ? "Pause" : "Play"}
          </Button>
          <Slider
            label="Year"
            value={year}
            min={FIRST}
            max={LAST}
            step={0.05}
            onChange={(value) => {
              shown.current = { year: value, playing: false }
              setPlaying(false)
              setYear(value)
            }}
            shown={year.toFixed(1)}
          />
        </>
      }
      readout={`${Math.round(distance).toLocaleString("en")} au away, ${Math.round(speed).toLocaleString("en")} km/s`}
    />
  )
}
