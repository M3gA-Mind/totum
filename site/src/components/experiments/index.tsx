/**
 * The pictures of the experiments: one you can play with for each, and buttons to choose which.
 *
 * A picture is `widgets/<name>.tsx`, named as `examples/experiments/<name>.totum.py` is, and what
 * the page says beside it is `widgets/<name>.meta.ts`. Each is found by its file name, so a new
 * experiment needs only those two files.
 */
import { type ComponentType, useEffect, useState } from "react"
import repository from "virtual:repository"

import type { Meta } from "./meta"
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

/** A button for each experiment, which shows its picture in place of the one before. */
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
    // A grid rather than a row, so that the buttons line up in columns however many there are.
    <ul className="grid grid-cols-[repeat(auto-fill,minmax(12.5rem,1fr))] gap-2">
      {names.map((name) => (
        <li key={name}>
          <button
            className={cn(
              "w-full rounded-full border px-3.5 py-1.5 text-left text-sm transition-colors",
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
