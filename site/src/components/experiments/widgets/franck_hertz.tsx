import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// The tube of the program: 40 mm of mercury vapour, about 0.5 mm between two atoms, and 1 hit in 5
// that makes an atom take its step once an electron has enough energy. The plate holds back half a
// volt. The step is that of the ultraviolet line at 253.6 nm: hc / (253.6 nm), in electronvolts.
const HOPS = 40 / 0.5
const TAKES_IT = 0.2
const NEED = 1239.84198 / 253.6
const HELD_BACK = 0.5
const SETTINGS = Array.from({ length: 161 }, (_, tenth) => tenth / 10)
const ELECTRONS = 400

type Trip = { hops: [number, number][]; lit: number[]; end: number }

/** One electron through the tube: where it is after each flight, with its energy, and where it gave. */
function send(volts: number): Trip {
  let [way, energy] = [0, Math.random() / 4] // the hot wire gives it a little at first
  const hops: [number, number][] = [[0, energy]]
  const lit: number[] = []
  for (;;) {
    const further = -Math.log(1 - Math.random()) / HOPS
    if (way + further >= 1) {
      const end = energy + volts * (1 - way)
      hops.push([1, end])
      return { hops, lit, end }
    }
    way += further
    energy += volts * further
    if (energy >= NEED && Math.random() < TAKES_IT) {
      energy -= NEED
      lit.push(way)
    }
    hops.push([way, energy])
  }
}

/** The share of the electrons that can still climb half a volt and reach the plate. */
const CURVE = SETTINGS.map(
  (volts) =>
    Array.from({ length: ELECTRONS }, () => send(volts)).filter(
      ({ end }) => end > HELD_BACK
    ).length / ELECTRONS
)

/** Electrons through mercury vapour: below 4.9 volts nothing is lost, and above it atoms glow. */
export default function FranckHertz() {
  const [volts, setVolts] = useState(7)
  const share = CURVE[Math.round(volts * 10)]

  const canvas = useCanvas(({ pen, width, height }) => {
    const tube = { x: 28, y: 22, w: width - 80, h: height * 0.38 }
    const plotTop = tube.y + tube.h + 36
    const plot = { x: 44, y: plotTop, w: width - 60, h: height - plotTop - 26 }
    const glow = new Array<number>(100).fill(0)
    const flying: { trip: Trip; lane: number; born: number; next: number }[] =
      []
    const flashes: { x: number; y: number; born: number }[] = []

    function draw(now: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      // Where atoms took energy so far: the glow, in bands across the tube.
      const most = Math.max(...glow, 6)
      glow.forEach((count, i) => {
        pen.fillStyle = `rgba(224, 140, 245, ${(0.5 * count) / most})`
        pen.fillRect(
          tube.x + (i / 100) * tube.w,
          tube.y,
          tube.w / 100 + 0.5,
          tube.h
        )
      })
      pen.strokeStyle = INK.faint
      pen.strokeRect(tube.x, tube.y, tube.w, tube.h)
      pen.fillStyle = INK.amber
      pen.fillRect(tube.x - 6, tube.y + 4, 4, tube.h - 8)
      pen.setLineDash([2, 3])
      pen.strokeStyle = INK.muted
      pen.beginPath()
      pen.moveTo(tube.x + tube.w, tube.y)
      pen.lineTo(tube.x + tube.w, tube.y + tube.h)
      pen.stroke()
      pen.setLineDash([])
      pen.fillStyle = INK.green
      pen.fillRect(tube.x + tube.w + 22, tube.y + 4, 4, tube.h - 8)
      pen.fillStyle = INK.muted
      pen.fillText("hot wire", tube.x - 6, tube.y - 7)
      pen.textAlign = "right"
      pen.fillText("mesh, plate", tube.x + tube.w + 30, tube.y - 7)
      pen.textAlign = "left"
      for (const { x, y, born } of flashes) {
        const age = now - born
        pen.fillStyle = `rgba(224, 140, 245, ${Math.max(0, 0.9 - age * 1.5)})`
        pen.beginPath()
        pen.arc(x, y, 3 + age * 14, 0, 2 * Math.PI)
        pen.fill()
      }
      for (const { trip, lane, born } of flying) {
        const t = (now - born) / 2.2
        const way = Math.min(t, 1)
        const [, energy] =
          trip.hops.findLast(([at]) => at <= way) ?? trip.hops[0]
        const back = t > 1 && trip.end <= HELD_BACK
        const x =
          tube.x + tube.w * way + (t > 1 ? (back ? -1 : 1) * (t - 1) * 60 : 0)
        pen.fillStyle = energy >= NEED ? INK.amber : INK.blue
        pen.beginPath()
        pen.arc(x, tube.y + 6 + lane * (tube.h - 12), 2.5, 0, 2 * Math.PI)
        pen.fill()
      }

      // The current to the plate, as the voltage is raised.
      const across = (v: number) => plot.x + (v / 16) * plot.w
      const up = (part: number) => plot.y + plot.h - (part * plot.h) / 1.15
      pen.fillStyle = INK.muted
      pen.fillText("share that reaches the plate", plot.x + 4, plot.y + 4)
      pen.textAlign = "right"
      pen.fillText("all", plot.x - 6, up(1) + 4)
      pen.fillText("none", plot.x - 6, up(0) + 4)
      pen.textAlign = "center"
      for (let v = 0; v <= 16; v += 2)
        pen.fillText(`${v} V`, across(v), plot.y + plot.h + 16)
      pen.textAlign = "left"
      pen.strokeStyle = INK.violet
      pen.beginPath()
      CURVE.forEach((part, i) => pen.lineTo(across(SETTINGS[i]), up(part)))
      pen.stroke()
      // What they measured: one step of 4.9 volts, good to 0.1 V.
      pen.fillStyle = "rgba(255, 176, 112, 0.25)"
      pen.fillRect(across(4.8), plot.y, across(5) - across(4.8), plot.h)
      pen.fillStyle = INK.amber
      pen.fillText("4.9 V, measured", across(5) + 4, up(0.08))
      pen.fillStyle = INK.pale
      pen.beginPath()
      pen.arc(across(volts), up(share), 4, 0, 2 * Math.PI)
      pen.fill()
    }

    const light = (way: number) => glow[Math.min(99, Math.floor(way * 100))]++
    if (stillOnly()) {
      for (let i = 0; i < 300; i++) send(volts).lit.forEach(light)
      return draw(0)
    }
    let fired = 0
    return animate((now) => {
      for (; fired < now * 7; fired++)
        flying.push({
          trip: send(volts),
          lane: Math.random(),
          born: now,
          next: 0,
        })
      for (const electron of flying) {
        const { trip, lane, born } = electron
        for (; trip.lit[electron.next] <= (now - born) / 2.2; electron.next++) {
          const way = trip.lit[electron.next]
          light(way)
          const y = tube.y + 6 + lane * (tube.h - 12)
          flashes.push({ x: tube.x + way * tube.w, y, born: now })
        }
      }
      while (flying.length && now - flying[0].born > 2.8) flying.shift()
      while (flashes.length && now - flashes[0].born > 0.6) flashes.shift()
      draw(now)
    })
  }, volts)

  return (
    <Stage
      canvas={canvas}
      label={`At ${volts.toFixed(1)} volts, ${Math.round(share * 100)} percent of the electrons reach the plate${volts < NEED ? ", and the vapour does not glow" : ", and the vapour glows where they give up 4.9 volts"}.`}
      controls={
        <Slider
          label="Voltage"
          value={volts}
          min={0}
          max={16}
          step={0.1}
          onChange={setVolts}
          shown={`${volts.toFixed(1)} V`}
        />
      }
      readout={`${Math.round(share * 100)}% reach the plate`}
    />
  )
}
