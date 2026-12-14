/**
 * What every experiment's picture is drawn on: a dark canvas that starts when it comes into view,
 * the controls under it, and a readout of what has happened so far.
 *
 * Each picture is in `widgets/`, one file per experiment, named as the experiment's program is.
 */
import { type ReactNode, useEffect, useRef } from "react"

import { THEME_CHANGED } from "@/components/theme"

/** The colours a picture draws with in the dark, each of which reads on its background. */
const DARK = {
  background: "#1e1027",
  pale: "#f8eaf6",
  violet: "#e08cf5",
  green: "#7fd6b3",
  rose: "#ff9aae",
  amber: "#ffb070",
  blue: "#93bbff",
  muted: "#b9a8c4",
  faint: "rgba(248, 234, 246, 0.18)",
}

/** The same colours in the light. `pale` is what stands out most, which here is the darkest. */
const LIGHT: typeof DARK = {
  background: "#f7f1fa",
  pale: "#1e1027",
  violet: "#8a2fb0",
  green: "#17694d",
  rose: "#b3123b",
  amber: "#b0530c",
  blue: "#1f4fb5",
  muted: "#62536c",
  faint: "rgba(30, 16, 39, 0.16)",
}

export type Colour = keyof typeof DARK

/** The dark colours in either theme, for a picture of what is dark itself, such as the sky. */
export const NIGHT: Readonly<typeof DARK> = DARK

function palette(): typeof DARK {
  // Pages are written ahead of time in the dark, as they start in it.
  if (typeof document === "undefined") return DARK
  return document.documentElement.dataset.theme === "light" ? LIGHT : DARK
}

/**
 * The colours a picture draws with, for the theme it is drawn in. Each is read when it is used,
 * and a picture is drawn again from scratch when the theme changes, so none is kept from before.
 */
export const INK = Object.defineProperties(
  {},
  Object.fromEntries(
    Object.keys(DARK).map((name) => [
      name,
      { enumerable: true, get: () => palette()[name as Colour] },
    ])
  )
) as Readonly<typeof DARK>

/** One of the colours of `INK`, see-through by `alpha`, from 0 to 1. */
export function tint(colour: string, alpha: number): string {
  const [r, g, b] = [1, 3, 5].map((at) =>
    parseInt(colour.slice(at, at + 2), 16)
  )
  return `rgba(${r}, ${g}, ${b}, ${alpha})`
}

/** The canvas, measured in CSS pixels: what `setup` draws on. */
export type Canvas = {
  pen: CanvasRenderingContext2D
  width: number
  height: number
}

/** Whether the visitor has asked for less motion, so that a picture shows its end at once. */
export function stillOnly(): boolean {
  return matchMedia("(prefers-reduced-motion: reduce)").matches
}

/**
 * Calls `step` once a frame with the seconds since it started, until it returns false or the
 * picture is put away. Gives back a function that stops it.
 */
export function animate(step: (seconds: number) => boolean | void): () => void {
  let frame = 0
  const start = performance.now()
  const next = (now: number) => {
    if (step((now - start) / 1000) !== false)
      frame = requestAnimationFrame(next)
  }
  frame = requestAnimationFrame(next)
  return () => cancelAnimationFrame(frame)
}

/**
 * A canvas that `setup` draws on once it is first seen, and again from scratch whenever `key`
 * changes. `setup` may give back a function that stops what it started, such as `animate`.
 */
export function useCanvas(
  setup: (canvas: Canvas) => (() => void) | void,
  key: unknown
) {
  const canvas = useRef<HTMLCanvasElement>(null)
  const latest = useRef(setup)

  useEffect(() => {
    latest.current = setup
  })

  useEffect(() => {
    const element = canvas.current!
    const pen = element.getContext("2d")!
    let stop: (() => void) | void
    let seen = false
    let drawn = { width: 0, height: 0 }

    // The size is read from the layout, not from `getBoundingClientRect`, which counts
    // transforms: a picture on a card that is turning would be measured edge-on.
    function start() {
      const scale = Math.min(window.devicePixelRatio, 2)
      const width = element.clientWidth
      const height = element.clientHeight
      drawn = { width, height }
      element.width = width * scale
      element.height = height * scale
      pen.setTransform(scale, 0, 0, scale, 0, 0)
      pen.clearRect(0, 0, width, height)
      stop = latest.current({ pen, width, height })
    }

    const seeing = new IntersectionObserver(([entry]) => {
      if (!entry.isIntersecting || seen) return
      seen = true
      start()
    })
    // A canvas that changes size is drawn again from scratch, as stretching the old drawing
    // would turn its circles into ovals.
    const sizing = new ResizeObserver(() => {
      if (!seen) return
      if (
        element.clientWidth === drawn.width &&
        element.clientHeight === drawn.height
      )
        return
      stop?.()
      start()
    })
    // A picture drawn in one theme is drawn again in the other.
    const recolour = () => {
      if (!seen) return
      stop?.()
      start()
    }
    seeing.observe(element)
    sizing.observe(element)
    window.addEventListener(THEME_CHANGED, recolour)
    return () => {
      seeing.disconnect()
      sizing.disconnect()
      window.removeEventListener(THEME_CHANGED, recolour)
      stop?.()
    }
  }, [key])

  return canvas
}

/** A picture of an experiment, with its controls and its readout beneath. */
export function Stage({
  canvas,
  label,
  controls,
  readout,
}: {
  canvas: React.RefObject<HTMLCanvasElement | null>
  /** What the picture shows now, for those who cannot see it. */
  label: string
  controls?: ReactNode
  readout?: ReactNode
}) {
  return (
    <figure>
      <canvas
        ref={canvas}
        className="block h-80 w-full rounded-lg"
        style={{ background: "var(--picture)" }}
        role="img"
        aria-label={label}
      />
      <figcaption className="mt-4 flex min-h-10 flex-wrap items-center gap-x-5 gap-y-3">
        {controls}
        {readout && (
          <span className="ml-auto text-sm text-muted-foreground">
            {readout}
          </span>
        )}
      </figcaption>
    </figure>
  )
}

/** A number to choose by sliding, with its name and its value beside it. */
export function Slider({
  label,
  value,
  min,
  max,
  step,
  onChange,
  shown,
}: {
  label: string
  value: number
  min: number
  max: number
  step: number
  onChange(value: number): void
  /** The value as it should be read, with its unit. */
  shown: string
}) {
  return (
    <label className="flex items-center gap-3 text-sm">
      <span className="whitespace-nowrap text-muted-foreground">{label}</span>
      <input
        type="range"
        className="w-36 accent-[var(--violet)]"
        value={value}
        min={min}
        max={max}
        step={step}
        onChange={(event) => onChange(Number(event.target.value))}
      />
      <span className="w-24 font-mono tabular-nums">{shown}</span>
    </label>
  )
}
