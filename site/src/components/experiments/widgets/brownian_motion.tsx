import { useState } from "react"

import { animate, INK, Slider, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The first series of Chaudesaigues: specks of resin 0.212 µm across in water at 17 degrees,
// 1.1 mPa s thick, noted every 30 seconds (Perrin, Brownian Movement and Molecular Reality, 1910).
const R = 8.31446261815324 // The gas constant, known from pumps and thermometers.
const TEMPERATURE = 290.15
const FRICTION = 6 * Math.PI * 1.1e-3 * 0.212e-6 // Stokes: the drag for each unit of speed.
const EVERY = 30 // Seconds between two notes.
const MEASURED = 50.2 // The mean square along one line after 30 s that he found, in µm².
const AVOGADRO = 6.02214076e23
const SPECKS = 12
const NOTES = 8
const TREMBLES = 24 // Steps between two notes, drawn faintly while the speck moves.

function scatter(): number {
  return (
    Math.sqrt(-2 * Math.log(1 - Math.random())) *
    Math.cos(2 * Math.PI * Math.random())
  )
}

/** Specks of resin under a microscope, kicked by molecules, noted every 30 seconds. */
export default function BrownianMotion() {
  // The slider moves along the logarithm of the number of molecules in a mole.
  const [step, setStep] = useState(Math.log(AVOGADRO))
  const [round, setRound] = useState(0)
  const [found, setFound] = useState({ square: 0, count: 0 })
  const molecules = Math.exp(step)
  // Einstein: fewer, heavier molecules kick harder, and specks spread further.
  const square = (2 * R * TEMPERATURE * EVERY) / (molecules * FRICTION) // m² along one line.

  const canvas = useCanvas(({ pen, width, height }) => {
    const scale = height / 90 // Pixels for each micrometre: the field is 90 µm high.
    const usual = Math.sqrt(square / TREMBLES) * 1e6 * scale // One trembling step, along one line.
    const specks = Array.from({ length: SPECKS }, (_, i) => {
      const x = width * (0.15 + 0.7 * ((i * 0.618) % 1))
      const y = height * (0.25 + 0.5 * (((i * 5) % SPECKS) / SPECKS))
      return { notes: [[x, y]], x, y, path: [[x, y]] }
    })
    let squares = 0
    let counted = 0

    function tremble() {
      for (const speck of specks) {
        speck.x += usual * scatter()
        speck.y += usual * scatter()
        speck.path.push([speck.x, speck.y])
      }
    }

    function note() {
      for (const speck of specks) {
        const [x, y] = speck.notes[speck.notes.length - 1]
        squares += ((speck.x - x) / scale) ** 2 + ((speck.y - y) / scale) ** 2
        counted += 2
        speck.notes.push([speck.x, speck.y])
        speck.path = [[speck.x, speck.y]]
      }
      const mean = squares / counted // µm², along one line.
      setFound({
        square: mean,
        count: (2 * R * TEMPERATURE * EVERY) / (FRICTION * mean * 1e-12),
      })
    }

    function draw() {
      pen.clearRect(0, 0, width, height)
      // The squares of the eyepiece, 10 µm apart.
      pen.fillStyle = INK.faint
      for (let x = 0; x < width; x += 10 * scale)
        pen.fillRect(x, 0, 0.5, height)
      for (let y = 0; y < height; y += 10 * scale)
        pen.fillRect(0, y, width, 0.5)
      for (const speck of specks) {
        pen.strokeStyle = INK.violet
        pen.lineWidth = 1.5
        pen.beginPath()
        for (const [x, y] of speck.notes) pen.lineTo(x, y)
        pen.stroke()
        pen.fillStyle = INK.violet
        for (const [x, y] of speck.notes) pen.fillRect(x - 2, y - 2, 4, 4)
        pen.strokeStyle = INK.muted
        pen.lineWidth = 0.6
        pen.beginPath()
        for (const [x, y] of speck.path) pen.lineTo(x, y)
        pen.stroke()
        pen.fillStyle = INK.pale
        pen.beginPath()
        pen.arc(speck.x, speck.y, 3, 0, 2 * Math.PI)
        pen.fill()
      }
      pen.fillStyle = INK.background
      pen.fillRect(8, height - 30, 10 * scale + 64, 24)
      pen.fillStyle = INK.pale
      pen.fillRect(14, height - 16, 10 * scale, 2)
      pen.font = "12px system-ui, sans-serif"
      pen.fillStyle = INK.muted
      pen.fillText("10 µm", 20 + 10 * scale, height - 11)
    }

    if (stillOnly()) {
      for (let n = 0; n < NOTES; n++) {
        for (let t = 0; t < TREMBLES; t++) tremble()
        note()
      }
      return draw()
    }
    // Each 30 seconds goes by in half a second.
    let done = 0
    return animate((seconds) => {
      const due = Math.min(
        NOTES * TREMBLES,
        Math.floor((seconds / 0.5) * TREMBLES)
      )
      for (; done < due; done++) {
        tremble()
        if ((done + 1) % TREMBLES === 0) note()
      }
      draw()
      return done < NOTES * TREMBLES
    })
  }, `${step} ${round}`)

  const big = (n: number) => `${(n / 1e23).toFixed(1)}e23`
  return (
    <Stage
      canvas={canvas}
      label={`${SPECKS} specks tremble in water, noted every 30 seconds, in a world with ${big(molecules)} molecules in a mole. They spread ${found.square.toFixed(0)} µm² along a line in 30 s, which counts ${big(found.count)}`}
      controls={
        <>
          <Slider
            label="Molecules in a mole"
            value={step}
            min={Math.log(2e23)}
            max={Math.log(2e24)}
            step={0.01}
            onChange={setStep}
            shown={big(molecules)}
          />
          <Button
            size="lg"
            variant="outline"
            onClick={() => setStep(Math.log(AVOGADRO))}
          >
            Our world
          </Button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Watch again
          </button>
        </>
      }
      readout={
        found.count
          ? `${found.square.toFixed(0)} µm² in 30 s, so ${big(found.count)} counted (he saw ${MEASURED} µm²)`
          : "watching"
      }
    />
  )
}
