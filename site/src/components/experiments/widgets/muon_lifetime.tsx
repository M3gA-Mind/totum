import { useState } from "react"

import { animate, INK, Stage, stillOnly, useCanvas } from "../stage"
import { Button } from "@/components/ui/button"

// The numbers of the program: Frisch and Smith, Am. J. Phys. 31, 342 (1963).
const HEIGHT = 1917 // metres, Mount Washington
const SPEED = 0.9952 * 299792458 // metres a second
const STARTED = 563 // counted on the mountain in an hour
const COUNTED = 412 // counted at sea level in an hour, measured
// The average life of a muon at rest, from its width (`particles`, from the PDG).
const LIFE = 2.196981e-6

const FALL = HEIGHT / SPEED // 6.4 microseconds, as seen from the ground
const STRETCH = 1 / Math.sqrt(1 - (SPEED / 299792458) ** 2) // 10.2

// On the screen the fall takes this long, and the muons of the hour come in over this time.
const FALL_SECONDS = 2.4
const HOUR_SECONDS = 6

type Muon = { x: number; start: number; dies: number }

/** Muons rain down a mountain, and most decay on the way unless their clocks run slow. */
export default function MuonLifetime() {
  const [slow, setSlow] = useState(false)
  const [round, setRound] = useState(0)
  const [arrived, setArrived] = useState(0)

  const canvas = useCanvas(({ pen, width, height }) => {
    const top = 34
    const sea = height - 34
    const thick = Math.min(46, width * 0.1)
    const bar = { x: width - 16 - thick, width: thick }
    const left = width * 0.3
    const right = bar.x - 72

    // Each muon gets its own luck: a life drawn from the decay law, in its own time.
    const life = slow ? LIFE * STRETCH : LIFE
    const muons: Muon[] = Array.from({ length: STARTED }, () => ({
      x: left + Math.random() * (right - left),
      start: Math.random() * HOUR_SECONDS,
      dies: (-Math.log(1 - Math.random()) * life) / FALL,
    }))

    function scene(seconds: number) {
      pen.clearRect(0, 0, width, height)
      pen.font = "12px system-ui, sans-serif"
      pen.textBaseline = "middle"

      // The mountain, and the two places where muons were counted.
      pen.fillStyle = "rgba(185, 168, 196, 0.16)"
      pen.beginPath()
      pen.moveTo(0, sea)
      pen.lineTo(width * 0.04, sea - (sea - top) * 0.35)
      pen.lineTo(width * 0.13, top)
      pen.lineTo(width * 0.27, sea)
      pen.fill()
      pen.strokeStyle = INK.faint
      pen.setLineDash([3, 4])
      for (const y of [top, sea]) {
        pen.beginPath()
        pen.moveTo(width * 0.13, y)
        pen.lineTo(right, y)
        pen.stroke()
      }
      pen.setLineDash([])
      pen.fillStyle = INK.muted
      pen.fillText("1917 m", 6, top - 14)
      pen.fillText("sea level", 6, sea + 16)

      let landed = 0
      for (const muon of muons) {
        const fallen = (seconds - muon.start) / FALL_SECONDS
        if (fallen < 0) continue
        const y = top + Math.min(fallen, muon.dies, 1) * (sea - top)
        if (muon.dies < Math.min(fallen, 1)) {
          // It decayed here: a faint mark stays where it happened.
          pen.fillStyle = "rgba(255, 154, 174, 0.45)"
          pen.fillRect(muon.x - 1, y - 1, 2, 2)
        } else if (fallen >= 1) {
          landed++
          pen.fillStyle = INK.green
          pen.fillRect(muon.x - 1, sea + 3, 2, 4)
        } else {
          pen.strokeStyle = "rgba(147, 187, 255, 0.4)"
          pen.beginPath()
          pen.moveTo(muon.x, Math.max(top, y - 14))
          pen.lineTo(muon.x, y)
          pen.stroke()
          pen.fillStyle = INK.blue
          pen.beginPath()
          pen.arc(muon.x, y, 2, 0, 2 * Math.PI)
          pen.fill()
        }
      }

      // How many reached the sea, against what was measured, on a scale of the 563 that started.
      const scale = (count: number) => sea - (count / STARTED) * (sea - top)
      pen.strokeStyle = INK.faint
      pen.strokeRect(bar.x, top, bar.width, sea - top)
      pen.fillStyle = INK.green
      pen.fillRect(bar.x, scale(landed), bar.width, sea - scale(landed))
      pen.fillStyle = INK.rose
      pen.fillRect(bar.x - 4, scale(COUNTED) - 1, bar.width + 8, 2)
      pen.fillStyle = INK.muted
      pen.textAlign = "center"
      pen.fillText(`${STARTED} start`, bar.x + bar.width / 2, top - 14)
      pen.fillText(`${landed} land`, bar.x + bar.width / 2, sea + 16)
      pen.textAlign = "right"
      pen.fillStyle = INK.rose
      pen.fillText("412", bar.x - 8, scale(COUNTED) - 8)
      pen.fillText("measured", bar.x - 8, scale(COUNTED) + 8)
      pen.textAlign = "left"
      setArrived(landed)
    }

    const end = HOUR_SECONDS + FALL_SECONDS
    if (stillOnly()) return scene(end)
    return animate((seconds) => {
      scene(Math.min(seconds, end))
      return seconds < end
    })
  }, `${slow} ${round}`)

  return (
    <Stage
      canvas={canvas}
      label={
        slow
          ? `Moving clocks run slow, and ${arrived} of 563 muons reach the sea, near the 412 measured`
          : `Clocks keep time, and only ${arrived} of 563 muons reach the sea, far below the 412 measured`
      }
      controls={
        <>
          <Button
            size="lg"
            variant={slow ? "default" : "outline"}
            aria-pressed={slow}
            onClick={() => setSlow(!slow)}
          >
            {slow ? "Let clocks keep time" : "Let moving clocks run slow"}
          </Button>
          <button className="link text-sm" onClick={() => setRound(round + 1)}>
            Send again
          </button>
        </>
      }
      readout={`${arrived} of ${STARTED} reach the sea`}
    />
  )
}
