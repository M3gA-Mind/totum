import { useEffect, useRef, useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"

// Planck's constant times the speed of light, over the charge of the electron: eV nm. Exact in SI.
const PLANCK_LIGHT = (6.62607015e-34 * 299792458) / 1.602176634e-19 / 1e-9
// What it takes to free an electron from caesium, as in `light` (Wikipedia, "Work function").
const HOLD = 1.95 // eV
const ELECTRON = 9.1093837e-31 // kg
const CHARGE = 1.602176634e-19 // C per eV

type Photon = { x: number; y: number; to: number; age: number }
type Electron = { x: number; y: number; dx: number; dy: number }

/** The colour of light of this wavelength, roughly as the eye sees it. */
function colour(nm: number): string {
  const [r, g, b] =
    nm < 440
      ? [(440 - nm) / 60, 0, 1]
      : nm < 490
        ? [0, (nm - 440) / 50, 1]
        : nm < 510
          ? [0, 1, (510 - nm) / 20]
          : nm < 580
            ? [(nm - 510) / 70, 1, 0]
            : nm < 645
              ? [1, (645 - nm) / 65, 0]
              : [1, 0, 0]
  const fade =
    nm < 420
      ? 0.4 + (0.6 * (nm - 380)) / 40
      : nm > 700
        ? 0.4 + (0.6 * (750 - nm)) / 50
        : 1
  const shade = (x: number) => Math.round(255 * (0.25 + 0.75 * x) * fade)
  return `rgb(${shade(r)}, ${shade(g)}, ${shade(b)})`
}

/** Light on a plate of caesium: each photon frees one electron, or none if it carries too little. */
export default function PhotoelectricEffect() {
  const [wavelength, setWavelength] = useState(450)
  const [brightness, setBrightness] = useState(3)
  const now = useRef({ wavelength, brightness })
  useEffect(() => {
    now.current = { wavelength, brightness }
  })
  const photon = PLANCK_LIGHT / wavelength
  const left = photon - HOLD

  const canvas = useCanvas(
    ({ pen, width, height }) => {
      const plate = width * 0.14
      const top = height * 0.22
      const bottom = height * 0.78
      const lamp = { x: width * 0.62, y: 0 }
      const photons: Photon[] = []
      const electrons: Electron[] = []
      let owed = 0

      function step(dt: number) {
        const { wavelength, brightness } = now.current
        const energy = PLANCK_LIGHT / wavelength - HOLD
        owed += brightness * 4 * dt
        for (; owed >= 1; owed--)
          photons.push({
            x: lamp.x,
            y: lamp.y,
            to: top + Math.random() * (bottom - top),
            age: 0,
          })
        for (const p of photons) p.age += dt
        while (photons.length && photons[0].age >= 0.7) {
          const hit = photons.shift()!
          if (energy <= 0) continue
          // The fastest electrons carry all that is left. Their speed is drawn to scale.
          const speed = Math.sqrt((2 * energy * CHARGE) / ELECTRON)
          const pixels = (speed / 1e6) * width * 0.6
          const angle = (Math.random() - 0.5) * 1.6
          electrons.push({
            x: plate,
            y: hit.to,
            dx: pixels * Math.cos(angle),
            dy: pixels * Math.sin(angle),
          })
        }
        for (const e of electrons) {
          e.x += e.dx * dt
          e.y += e.dy * dt
        }
        const inside = electrons.filter(
          (e) => e.x < width + 10 && e.y > -10 && e.y < height + 10
        )
        electrons.splice(0, electrons.length, ...inside)
      }

      function draw() {
        const { wavelength } = now.current
        const light = colour(wavelength)
        pen.clearRect(0, 0, width, height)
        pen.globalAlpha = 0.12
        pen.fillStyle = light
        pen.beginPath()
        pen.moveTo(lamp.x - 6, lamp.y)
        pen.lineTo(plate, top)
        pen.lineTo(plate, bottom)
        pen.lineTo(lamp.x + 6, lamp.y)
        pen.fill()
        pen.globalAlpha = 1
        pen.fillStyle = INK.muted
        pen.fillRect(plate - 10, top - 10, 10, bottom - top + 20)
        pen.font = "12px system-ui, sans-serif"
        pen.textAlign = "center"
        pen.fillText("caesium", plate - 5, bottom + 26)
        pen.textAlign = "left"
        pen.fillStyle = light
        for (const p of photons) {
          const share = p.age / 0.7
          pen.beginPath()
          pen.arc(
            lamp.x + (plate - lamp.x) * share,
            lamp.y + (p.to - lamp.y) * share,
            3,
            0,
            2 * Math.PI
          )
          pen.fill()
        }
        pen.fillStyle = INK.green
        for (const e of electrons) {
          pen.beginPath()
          pen.arc(e.x, e.y, 2.5, 0, 2 * Math.PI)
          pen.fill()
        }
        // What one photon brings, against what the metal holds back.
        const eV = (height * 0.55) / 3.5
        const bar = width - 44
        const base = height - 30
        const brings = PLANCK_LIGHT / wavelength
        pen.fillStyle = light
        pen.fillRect(
          bar,
          base - Math.min(brings, HOLD) * eV,
          16,
          Math.min(brings, HOLD) * eV
        )
        if (brings > HOLD) {
          pen.fillStyle = INK.green
          pen.fillRect(bar, base - brings * eV, 16, (brings - HOLD) * eV)
        }
        pen.strokeStyle = INK.pale
        pen.beginPath()
        pen.moveTo(bar - 8, base - HOLD * eV)
        pen.lineTo(bar + 24, base - HOLD * eV)
        pen.stroke()
        pen.fillStyle = INK.muted
        pen.textAlign = "right"
        pen.textBaseline = "middle"
        pen.fillText("held by caesium", bar - 12, base - HOLD * eV)
        if (brings > HOLD) {
          pen.fillStyle = INK.green
          pen.fillText("left to the electron", bar - 12, base - brings * eV + 6)
          pen.fillStyle = INK.muted
        }
        pen.fillText(`one photon ${brings.toFixed(2)} eV`, bar + 24, base + 16)
        pen.textAlign = "left"
        pen.textBaseline = "alphabetic"
      }

      if (stillOnly()) {
        for (let i = 0; i < 120; i++) step(1 / 60)
        return draw()
      }
      let before = 0
      return animate((seconds) => {
        step(Math.min(0.05, seconds - before))
        before = seconds
        draw()
      })
    },
    stillOnly() ? `${wavelength} ${brightness}` : "shining"
  )

  const speed = left > 0 ? Math.sqrt((2 * left * CHARGE) / ELECTRON) / 1000 : 0
  return (
    <Stage
      canvas={canvas}
      label={
        left > 0
          ? `Light of ${wavelength} nm frees electrons from caesium, with ${left.toFixed(2)} eV each`
          : `Light of ${wavelength} nm frees no electrons from caesium, however bright`
      }
      controls={
        <>
          <Slider
            label="Colour"
            value={wavelength}
            min={380}
            max={750}
            step={5}
            onChange={setWavelength}
            shown={`${wavelength} nm`}
          />
          <Slider
            label="Power"
            value={brightness}
            min={1}
            max={10}
            step={1}
            onChange={setBrightness}
            shown={`${brightness}×`}
          />
        </>
      }
      readout={
        left > 0
          ? `fastest ${left.toFixed(2)} eV · ${Math.round(speed)} km/s`
          : "no electrons"
      }
    />
  )
}
