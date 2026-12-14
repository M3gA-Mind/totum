/**
 * The pictures of the experiments: one you can play with for each, and a deck that turns over
 * from one to the next.
 *
 * A picture is `widgets/<name>.tsx`, named as `examples/experiments/<name>.totum.py` is, and what
 * the page says beside it is `widgets/<name>.meta.ts`. Each is found by its file name, so a new
 * experiment needs only those two files.
 */
import { type ComponentType, useEffect, useRef, useState } from "react"
import repository from "virtual:repository"

import type { Meta } from "./meta"
import { stillOnly } from "./stage"
import { addressOf } from "@/lib/site"
import { cn } from "@/lib/utils"

const pictures = import.meta.glob<{ default: ComponentType }>("./widgets/*.tsx")
const metas = import.meta.glob<Meta>("./widgets/*.meta.ts", {
  eager: true,
  import: "default",
})

const nameOf = (path: string) => path.replace(/^.*\/|\..*$/g, "")
const loaders = new Map(
  Object.entries(pictures).map(([path, load]) => [nameOf(path), load])
)
const abouts = new Map(
  Object.entries(metas).map(([path, meta]) => [nameOf(path), meta])
)

/** Every experiment that has a picture, in the order of the list of experiments. */
export const PICTURED = repository.examples
  .filter(({ file }) => file.startsWith("examples/experiments/"))
  .map(({ name }) => name)
  .filter((name) => loaders.has(name) && abouts.has(name))

export function hasPicture(name: string): boolean {
  return PICTURED.includes(name)
}

function experiment(name: string) {
  return repository.examples.find(
    (program) =>
      program.name === name && program.file.startsWith("examples/experiments/")
  )!
}

/** The picture of one experiment. It is fetched once it is needed, as each brings its own code. */
export function ExperimentPicture({ name }: { name: string }) {
  const [loaded, setLoaded] = useState<{
    name: string
    Picture: ComponentType
  }>()

  useEffect(() => {
    let current = true
    loaders.get(name)!().then(
      (module) => current && setLoaded({ name, Picture: module.default })
    )
    return () => {
      current = false
    }
  }, [name])

  if (loaded?.name !== name)
    // As tall as a picture with its controls, so that nothing jumps when it arrives.
    return <div className="h-94 rounded-lg bg-[#1e1027]" aria-busy="true" />
  return <loaded.Picture key={name} />
}

/** What the page says beside a picture: what to do with it, and how it is made. */
export function ExperimentAbout({ name }: { name: string }) {
  const meta = abouts.get(name)!
  const { title, file } = experiment(name)
  return (
    <div aria-live="polite">
      <h3 className="text-xl font-semibold">{title}</h3>
      <p className="mt-3">{meta.try}</p>
      <p className="mt-3">
        {meta.picture}{" "}
        <a className="link" href={addressOf(file)}>
          Read the program
        </a>
        .
      </p>
    </div>
  )
}

type Turn = "still" | "away" | "back"

/**
 * Which experiment is shown, and the way to show another: the picture turns away like a card,
 * and comes back as the new one.
 */
export function useDeck(initial: string) {
  const [shown, setShown] = useState(initial)
  const [turn, setTurn] = useState<Turn>("still")
  const timer = useRef(0)

  useEffect(() => () => clearTimeout(timer.current), [])

  function choose(next: string) {
    if (next === shown) return
    clearTimeout(timer.current)
    if (stillOnly()) return setShown(next)
    setTurn("away")
    timer.current = window.setTimeout(() => {
      setShown(next)
      setTurn("back")
      timer.current = window.setTimeout(() => setTurn("still"), 20)
    }, 220)
  }

  return { shown, turn, choose }
}

/** The picture, on a card that turns over when another experiment is chosen. */
export function Card({ name, turn }: { name: string; turn: Turn }) {
  return (
    <div className="[perspective:1600px]">
      <div
        className={cn(
          "transition-transform duration-[220ms] [transform-style:preserve-3d]",
          turn === "away" && "[transform:rotateY(90deg)] ease-in",
          turn === "back" && "[transform:rotateY(-90deg)] duration-0",
          turn === "still" && "[transform:rotateY(0deg)] ease-out"
        )}
      >
        <ExperimentPicture name={name} />
      </div>
    </div>
  )
}

/** A button for each experiment, which turns the card over to it. */
export function Choices({
  names,
  shown,
  choose,
}: {
  names: string[]
  shown: string
  choose(name: string): void
}) {
  return (
    <ul className="flex flex-wrap gap-2">
      {names.map((name) => (
        <li key={name}>
          <button
            className={cn(
              "rounded-full border px-3 py-1 text-sm transition-colors",
              name === shown
                ? "border-primary bg-primary text-primary-foreground"
                : "text-muted-foreground hover:border-foreground/40 hover:text-foreground"
            )}
            aria-pressed={name === shown}
            onClick={() => choose(name)}
          >
            {experiment(name).title}
          </button>
        </li>
      ))}
    </ul>
  )
}
