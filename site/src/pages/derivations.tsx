import { useMemo, useState } from "react"
import lawGraph, { type Standing } from "virtual:law-graph"
import { to } from "@/lib/site"

const standings: Standing[] = ["unclassified", "core", "empirical", "derived"]
const labels: Record<Standing, string> = {
  unclassified: "Unclassified",
  core: "Core",
  empirical: "Empirical",
  derived: "Derived",
}

function programLink(name: string) {
  const [program, law] = name.split(".")
  return to(`/library/${program}/#${law}`)
}

/** Search laws by name and inspect their premises and direct dependants. */
export default function Derivations() {
  const [query, setQuery] = useState("")
  const [filter, setFilter] = useState<Standing | "all">("all")
  const entries = useMemo(() => {
    const reverse = new Map<string, string[]>()
    for (const [name, law] of Object.entries(lawGraph)) {
      for (const premise of law.uses) {
        const dependants = reverse.get(premise) ?? []
        dependants.push(name)
        reverse.set(premise, dependants)
      }
    }
    const needle = query.trim().toLowerCase()
    return Object.entries(lawGraph)
      .sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0))
      .filter(
        ([name, law]) =>
          (filter === "all" || law.standing === filter) &&
          (!needle || name.toLowerCase().includes(needle))
      )
      .map(([name, law]) => ({
        name,
        law,
        dependants: (reverse.get(name) ?? []).sort((a, b) =>
          a < b ? -1 : a > b ? 1 : 0
        ),
      }))
  }, [filter, query])
  const counts = useMemo(() => {
    const all = Object.values(lawGraph)
    return Object.fromEntries(
      standings.map((standing) => [
        standing,
        all.filter((law) => law.standing === standing).length,
      ])
    ) as Record<Standing, number>
  }, [])

  return (
    <div className="mx-auto w-full max-w-6xl px-5 pt-12 sm:px-8">
      <h1 className="text-4xl font-bold tracking-tight">Law derivations</h1>
      <p className="mt-4 max-w-[44rem] text-lg leading-relaxed">
        A core law names its source. A derived law has a checked proof from the
        laws and theorems it lists. An empirical law names the data it was fitted to.
        Unclassified laws still need a standing.
      </p>
      <div className="mt-8 grid gap-5 sm:grid-cols-[minmax(16rem,1fr)_2fr]">
        <label className="grid gap-2 font-medium" htmlFor="law-search">
          Search laws
          <input
            id="law-search"
            type="search"
            value={query}
            onChange={(event) => setQuery(event.target.value)}
            className="rounded-md border bg-background px-3 py-2 font-normal"
            placeholder="Program or law name"
          />
        </label>
        <fieldset className="grid gap-2">
          <legend className="font-medium">Standing</legend>
          <div className="flex flex-wrap gap-2">
            <button
              type="button"
              aria-pressed={filter === "all"}
              onClick={() => setFilter("all")}
              className="rounded-md border px-3 py-2 aria-pressed:bg-foreground aria-pressed:text-background"
            >
              All ({Object.keys(lawGraph).length})
            </button>
            {standings.map((standing) => (
              <button
                key={standing}
                type="button"
                aria-pressed={filter === standing}
                onClick={() => setFilter(standing)}
                className="rounded-md border px-3 py-2 aria-pressed:bg-foreground aria-pressed:text-background"
              >
                {labels[standing]} ({counts[standing]})
              </button>
            ))}
          </div>
        </fieldset>
      </div>
      <p className="mt-6 text-sm text-muted-foreground" aria-live="polite">
        {entries.length} {entries.length === 1 ? "law" : "laws"} shown
      </p>
      {entries.length ? (
        <ul className="mt-3 divide-y border-y">
          {entries.map(({ name, law, dependants }) => (
            <li id={name} key={name} className="scroll-mt-24 py-5">
              <h2 className="text-lg font-semibold [overflow-wrap:anywhere]">
                <a className="link" href={programLink(name)}>
                  {name}
                </a>
              </h2>
              <p className="mt-1 text-sm text-muted-foreground">
                {labels[law.standing]}
              </p>
              {law.source && (
                <p className="mt-2 text-sm [overflow-wrap:anywhere]">
                  {law.source}
                </p>
              )}
              {law.uses.length > 0 && (
                <p className="mt-3 [overflow-wrap:anywhere]">
                  <strong>Derived from </strong>{" "}
                  {law.uses.length
                    ? law.uses.map((premise, index) => (
                        <span key={premise}>
                          {index > 0 ? ", " : ""}
                          <a className="link" href={programLink(premise)}>
                            {premise}
                          </a>
                        </span>
                      ))
                    : "None"}
                </p>
              )}
              {dependants.length > 0 && (
                <p className="mt-2 [overflow-wrap:anywhere]">
                  <strong>Used by </strong>{" "}
                  {dependants.length
                    ? dependants.map((dependent, index) => (
                        <span key={dependent}>
                          {index > 0 ? ", " : ""}
                          <a className="link" href={programLink(dependent)}>
                            {dependent}
                          </a>
                        </span>
                      ))
                    : "None"}
                </p>
              )}
            </li>
          ))}
        </ul>
      ) : (
        <p className="mt-4 rounded-md border p-5">
          No laws match this search. Try a different name or standing.
        </p>
      )}
    </div>
  )
}
