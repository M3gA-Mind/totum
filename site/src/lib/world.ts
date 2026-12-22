/** The map of the world in `docs/specs/`, read from its tables. */

import checked from "../../../docs/specs/ranges.md?raw"
import source from "../../../docs/specs/world.md?raw"

export type Theory = {
  name: string
  state: string
  laws: string
  holds: string
  deeper: string[]
}
export type Layer = { title: string; theories: Theory[] }

const names = (cell: string) => [...cell.matchAll(/`(\w+)`/g)].map((m) => m[1])
const plain = (cell: string) => cell.replaceAll("`", "")

/** The cells of each row in a section, without the heading and the ruler. */
function rows(section: string): string[][] {
  return section
    .split("\n")
    .filter((line) => line.startsWith("| "))
    .slice(2)
    .map((line) =>
      line
        .slice(1, line.lastIndexOf("|"))
        .split("|")
        .map((cell) => cell.trim())
    )
}

const layerPages = import.meta.glob<string>("../../../docs/specs/world/*.md", {
  eager: true,
  import: "default",
  query: "?raw",
})

/** The page of each layer, in the order of the list in `world.md`. */
const layerSources = [
  ...source
    .split("## Layers\n")[1]
    .split(/^## /m)[0]
    .matchAll(/^- \[[^\]]+\]\((world\/\w+\.md)\)$/gm),
].map(([, link]) => {
  const page = layerPages[`../../../docs/specs/${link}`]
  if (!page) throw new Error(`docs/specs/world.md lists ${link}, which does not exist`)
  return page
})

const sections = [source, ...layerSources].flatMap((text) =>
  text.split(/^## /m).slice(1)
)
const all = [...sections, ...checked.split(/^## /m).slice(1)]
const titled = (title: string) => {
  const section = all.find((s) => s.startsWith(`${title}\n`))
  if (!section) throw new Error(`docs/specs has no section '${title}'`)
  return section
}

/** From the foundations to the cosmos. */
export const layers: Layer[] = sections
  .filter((section) => section.includes("\n| Program | Things and state"))
  .map((section) => ({
    title: section.slice(0, section.indexOf("\n")),
    theories: rows(section).map(([name, state, laws, holds, deeper]) => ({
      name: plain(name),
      state: plain(state),
      laws: plain(laws),
      holds: plain(holds),
      deeper: names(deeper),
    })),
  }))

export const theories = new Map(
  layers.flatMap((layer) => layer.theories.map((t) => [t.name, t] as const))
)

/** The theories below one, all the way down. */
export function beneath(name: string, seen = new Set<string>()): Set<string> {
  for (const deeper of theories.get(name)?.deeper ?? [])
    if (!seen.has(deeper)) beneath(deeper, seen.add(deeper))
  return seen
}

/** The theories that count on one directly. */
export function above(name: string): string[] {
  return [...theories.values()]
    .filter((theory) => theory.deeper.includes(name))
    .map((theory) => theory.name)
}

const rangePages = import.meta.glob<string>("../../../docs/specs/ranges/*.md", {
  eager: true,
  import: "default",
  query: "?raw",
})

/** Where each law that computes its own range can be used. */
export const ranges = new Map(
  [titled("Ranges that are checked"), ...Object.values(rangePages)]
    .flatMap(rows)
    .map(([law, , holds]) => [plain(law), plain(holds)])
)

/** What each reduction stands in for. */
export const reductions = new Map(
  rows(titled("Shortcuts that were compared")).map(
    ([name, , raw, within, holds]) => [plain(name), { raw, within, holds }]
  )
)

/** The programs that each experiment builds on, by its name as a file. */
export const experiments = new Map(
  rows(titled("Experiments")).map(([name, needs]) => [
    name.toLowerCase().replace(/\W/g, "_"),
    names(needs),
  ])
)

/** What the map says about its own limits. */
export const limits = [
  "What is still missing",
  "What nobody knows",
  "What cannot be computed",
  "Outside this map",
]
  .map((title) => `## ${titled(title)}`)
  .join("")
