import { useState } from "react"

import { animate, INK, Stage, stillOnly, tint, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

const HC = 1239.841984 // keV times picometres
const DALTON = 931494.10372 // keV, CODATA 2022

// As in the program. Wavelengths of the flashes in picometres: Dewey et al., Phys. Rev. C 73,
// 044303 (2006), table 7. Masses of the atoms after catching, in daltons, for the kick: AME2020.
// What was weighed, in daltons: the same paper, table 9, from Rainville et al., Nature 438, 1096
// (2005). It is the mass of the atom and heavy hydrogen, less that of the heavier atom and
// ordinary hydrogen.
const HYDROGEN = { waves: [0.557671328], after: 2.014101778 }
const ATOMS = {
  silicon: {
    symbol: "Si",
    waves: [0.35034013, 0.25128808],
    after: 28.97649466,
    weighed: 0.00670861569,
  },
  sulfur: {
    symbol: "S",
    waves: [1.47429265, 0.52103883, 0.228730944],
    after: 32.97145891,
    weighed: 0.00688901053,
  },
}
type Atom = keyof typeof ATOMS
const SHADES = ["blue", "green", "amber"] as const

/** The energy of each flash, and of the kick that it gives the atom, which is E^2 / 2Mc^2. */
function flashes({ waves, after }: { waves: number[]; after: number }) {
  return waves.map((pm) => {
    const energy = HC / pm
    return energy + energy ** 2 / (2 * after * DALTON)
  })
}

/** Two nuclei catch a neutron and flash; then the light is held against the weighed masses. */
export default function MassAndEnergy() {
  const [atom, setAtom] = useState<Atom>("silicon")
  const [round, setRound] = useState(0)
  const [done, setDone] = useState(false)
  const heavy = flashes(ATOMS[atom])
  const light = flashes(HYDROGEN)
  const total = (list: number[]) => list.reduce((a, b) => a + b, 0)
  const difference = total(heavy) - total(light)
  const weighed = ATOMS[atom].weighed * DALTON

  const canvas = useCanvas(({ pen, width, height }) => {
    const nuclei = [
      { name: ATOMS[atom].symbol, x: width * 0.3, size: 16, list: heavy },
      { name: "H", x: width * 0.7, size: 10, list: light },
    ]
    const ground = height * 0.27
    const bars = { left: 12, right: width - 12, top: height * 0.6 }
    const scale = (bars.right - bars.left) / total(heavy)
    const ways = nuclei.map((n) =>
      n.list.map(() => Math.random() * 2 * Math.PI)
    )

    function draw(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.textBaseline = "middle"
      pen.textAlign = "center"
      const given = nuclei.map(({ name, x, size, list }, which) => {
        // A neutron comes in, and is caught at one second.
        const arrive = Math.min(1, seconds)
        if (arrive < 1) {
          pen.fillStyle = INK.muted
          pen.beginPath()
          pen.arc(x - (1 - arrive) * width * 0.25, ground, 4, 0, 2 * Math.PI)
          pen.fill()
          if (which === 0)
            pen.fillText(
              "neutron",
              x - (1 - arrive) * width * 0.25,
              ground - 14
            )
        }
        pen.fillStyle = arrive < 1 ? INK.faint : tint(INK.violet, 0.35)
        pen.beginPath()
        pen.arc(x, ground, size, 0, 2 * Math.PI)
        pen.fill()
        pen.fillStyle = INK.pale
        pen.fillText(name, x, ground)
        // Then one flash after another, each in its own direction.
        let out = 0
        list.forEach((_, i) => {
          const age = seconds - 1.2 - i * 0.8
          if (age < 0) return
          out = i + 1
          const reach = Math.min(1, age / 0.9) * (height * 0.22 - size)
          const way = ways[which][i]
          pen.strokeStyle = INK[SHADES[i]]
          pen.lineWidth = 2
          pen.beginPath()
          for (let r = size + 2; r < size + reach; r += 2) {
            const wiggle = 3 * Math.sin(r / 2.5)
            pen.lineTo(
              x + r * Math.cos(way) - wiggle * Math.sin(way),
              ground + r * Math.sin(way) + wiggle * Math.cos(way)
            )
          }
          pen.stroke()
          pen.lineWidth = 1
        })
        return out
      })

      // The light, in keV, as it leaves: the heavy atom's, hydrogen's below it, and the rest.
      pen.textAlign = "left"
      const row = (y: number, parts: number[], start: number) => {
        let x = start
        parts.forEach((part, i) => {
          pen.fillStyle = INK[SHADES[i]]
          pen.fillRect(x, y, part * scale - 1, 10)
          x += part * scale
        })
        return x
      }
      const lines = [bars.top, bars.top + 34, bars.top + 68]
      row(lines[0], heavy.slice(0, given[0]), bars.left)
      row(lines[1], light.slice(0, given[1]), bars.left)
      pen.fillStyle = INK.muted
      pen.fillText(
        `light of ${atom}: ${total(heavy).toFixed(1)} keV`,
        bars.left,
        lines[0] - 9
      )
      pen.fillText(
        `light of hydrogen: ${total(light).toFixed(1)} keV`,
        bars.left,
        lines[1] - 9
      )
      const finished = given[0] === heavy.length && given[1] === light.length
      if (finished) {
        pen.fillStyle = INK.violet
        pen.fillRect(
          bars.left + total(light) * scale,
          lines[1] + 12,
          difference * scale,
          4
        )
        pen.fillStyle = INK.rose
        pen.fillRect(
          bars.left + total(light) * scale,
          lines[2],
          weighed * scale,
          10
        )
        pen.textAlign = "right"
        pen.fillText(
          `weighed: ${weighed.toFixed(1)} keV/c², measured`,
          bars.right,
          lines[2] - 9
        )
        pen.textAlign = "left"
      }
      return finished
    }

    if (stillOnly()) {
      draw(10)
      return setDone(true)
    }
    setDone(false)
    return animate((seconds) => {
      const finished = draw(seconds)
      if (finished) setDone(true)
      return !finished || seconds < 4.6
    })
  }, `${atom} ${round}`)

  return (
    <Stage
      canvas={canvas}
      label={`${atom[0].toUpperCase() + atom.slice(1)} and hydrogen each catch a neutron and give off light. ${
        done
          ? `The difference of their light, ${difference.toFixed(1)} keV, matches the ${weighed.toFixed(1)} keV/c² by which the atoms were weighed lighter`
          : ""
      }`}
      controls={
        <>
          <span className="flex gap-2">
            {(Object.keys(ATOMS) as Atom[]).map((name) => (
              <Button
                key={name}
                size="lg"
                variant={atom === name ? "default" : "outline"}
                aria-pressed={atom === name}
                onClick={() => setAtom(name)}
              >
                {name[0].toUpperCase() + name.slice(1)}
              </Button>
            ))}
          </span>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Catch again
          </button>
        </>
      }
      readout={
        done
          ? `light ${difference.toFixed(1)} keV, mass ${weighed.toFixed(1)} keV/c²`
          : "catching…"
      }
    />
  )
}
