import { type ReactNode, useState } from "react"
import index from "virtual:claims"
import lawGraph from "virtual:law-graph"
import repository from "virtual:repository"

import { highlight } from "@/components/code"
import { ExperimentPicture, hasPicture } from "@/components/experiments"
import { Docs } from "@/components/docs"
import { Workbench } from "@/components/workbench"
import { type Claim, docstring, sentence } from "@/lib/claims"
import type { Heading } from "@/lib/markdown"
import { addressOf, GITHUB, opening, to } from "@/lib/site"
import { cn } from "@/lib/utils"
import { layers, ranges, reductions, theories } from "@/lib/world"

const words = (name: string) => name.replaceAll("_", " ")
const capital = (text: string) => text[0].toUpperCase() + text.slice(1)

/** A docstring: paragraphs, with names in backticks. */
function Prose({ text, className }: { text: string; className?: string }) {
  return (
    <div className={cn("space-y-3 leading-relaxed", className)}>
      {text.split(/\n\s*\n/).map((paragraph, i) => (
        <p key={i}>
          {paragraph.split("`").map((part, k) =>
            k % 2 ? (
              <code
                key={k}
                className="rounded bg-muted px-1 py-0.5 font-mono text-[0.88em]"
              >
                {part}
              </code>
            ) : (
              part
            )
          )}
        </p>
      ))}
    </div>
  )
}

function Programs({ names }: { names: string[] }) {
  return (
    <span className="flex flex-wrap gap-x-4 gap-y-1">
      {names.map((name) => (
        <a key={name} className="link" href={to(`/library/${name}/`)}>
          {words(name)}
        </a>
      ))}
    </span>
  )
}

function Facts({ facts }: { facts: [string, ReactNode][] }) {
  return (
    <dl className="mt-8 grid gap-x-6 gap-y-3 border-y py-5 leading-relaxed sm:grid-cols-[8.5rem_minmax(0,1fr)]">
      {facts.map(([name, value]) => (
        <div key={name} className="contents">
          <dt className="text-muted-foreground">{name}</dt>
          <dd className="max-sm:mb-2">{value}</dd>
        </div>
      ))}
    </dl>
  )
}

function Stated({ claim, file }: { claim: Claim; file: string }) {
  const id = file.split("/").at(-1)?.replace(".totum.py", "") + "." + claim.name
  const law =
    file.startsWith("src/lib/") && claim.kind === "law"
      ? lawGraph[id]
      : undefined
  const reduction = reductions.get(claim.name)
  const range = reduction?.holds ?? ranges.get(claim.name)
  return (
    <li id={claim.name} className="border-t py-5 target:bg-muted">
      <h3 className="flex items-baseline justify-between gap-4">
        {claim.kind === "theorem" ? (
          <span className="font-medium">{capital(sentence(claim.name))}</span>
        ) : (
          <code className="font-mono text-[0.9375rem] [overflow-wrap:anywhere]">
            <strong>{claim.name}</strong>({claim.parameters})
          </code>
        )}
        <a
          className="link shrink-0 text-sm"
          href={`${GITHUB}/blob/main/${file}#L${claim.line}`}
          {...opening(GITHUB)}
          aria-label={`Source of ${claim.name}`}
        >
          Source
        </a>
      </h3>
      {claim.about && (
        <Prose
          text={claim.about}
          className={cn(
            "mt-1.5",
            claim.kind === "theorem" && "text-[0.9375rem] text-muted-foreground"
          )}
        />
      )}
      {law && (
        <p className="mt-2 text-sm">
          <a className="link" href={to(`/derivations/#${id}`)}>
            {capital(law.standing)} · View derivations
          </a>
        </p>
      )}
      {reduction && (
        <p className="mt-2 leading-relaxed">
          {reduction.raw}{" "}
          {claim.declaresErrorProof
            ? `The formula has a proved error bound of ${Number(reduction.within) * 100}% against the exact model in its range.`
            : `The error is at most ${Number(reduction.within) * 100}% in the cases tried.`}
        </p>
      )}
      {range && range !== "Always." && (
        <p className="mt-2 leading-relaxed">
          <span className="text-muted-foreground">Refused unless:</span> {range}
        </p>
      )}
    </li>
  )
}

const KINDS = [
  { kind: "law", title: "Laws" },
  { kind: "rule", title: "Rules for a world that moves" },
  { kind: "reduction", title: "Shortcuts held against a simulation" },
  { kind: "question", title: "Questions that a search asks" },
  { kind: "theorem", title: "Theorems" },
] as const

function LibraryLinks({ path }: { path: string }) {
  return (
    <nav aria-label="Library">
      <a className="link" href={to("/library/")}>
        Map of the library
      </a>
      {layers.map(({ title, theories }) => (
        <details
          key={title}
          className="mt-3"
          open={theories.some((t) => to(`/library/${t.name}/`) === path)}
        >
          <summary className="font-semibold">{title}</summary>
          <ul className="mt-1.5 space-y-1.5 pl-4">
            {theories.map(({ name }) => (
              <li key={name}>
                <a
                  href={to(`/library/${name}/`)}
                  aria-current={
                    to(`/library/${name}/`) === path ? "page" : undefined
                  }
                  className="rounded-sm text-muted-foreground hover:text-foreground aria-[current=page]:font-medium aria-[current=page]:text-foreground"
                >
                  {words(name)}
                </a>
              </li>
            ))}
          </ul>
        </details>
      ))}
    </nav>
  )
}

function ExperimentLinks({ path }: { path: string }) {
  return (
    <nav aria-label="Experiments">
      <a className="link" href={to("/experiments/")}>
        All experiments
      </a>
      <ul className="mt-3 space-y-1.5">
        {repository.examples
          .filter(({ file }) => file.startsWith("examples/experiments/"))
          .map(({ file, name, title }) => (
            <li key={name}>
              <a
                href={addressOf(file)}
                aria-current={addressOf(file) === path ? "page" : undefined}
                className="rounded-sm text-muted-foreground hover:text-foreground aria-[current=page]:font-medium aria-[current=page]:text-foreground"
              >
                {title}
              </a>
            </li>
          ))}
      </ul>
    </nav>
  )
}

/** The program as it is written. Long ones take a while to draw, so it waits to be asked. */
function Source({ source, name }: { source: string; name: string }) {
  const [shown, show] = useState(false)
  return (
    <section>
      <h2 id="program" className="mt-14 mb-4 text-2xl font-bold tracking-tight">
        The program
      </h2>
      {shown ? (
        <pre
          tabIndex={0}
          className="program max-h-[40rem] overflow-auto rounded-lg border bg-card"
        >
          <code>{highlight(source.trimEnd())}</code>
        </pre>
      ) : (
        <p className="flex flex-wrap gap-x-6 gap-y-2">
          <button className="link" onClick={() => show(true)}>
            Show all {source.trimEnd().split("\n").length} lines
          </button>
          <a className="link" href={to(`/play/?program=${name}`)}>
            Change it in the playground
          </a>
        </p>
      )}
    </section>
  )
}

/** One program of the library or one experiment: what it claims, and how to run it. */
export default function ProgramPage({
  path,
  name,
  title,
  file,
  source,
}: {
  path: string
  name: string
  title: string
  file: string
  source: string
}) {
  const { claims, uses } = index.programs[file]
  const theory = file.startsWith("src/lib/") ? theories.get(name) : undefined
  const usedBy = [...repository.library, ...repository.examples].filter(
    (other) => index.programs[other.file].uses.includes(name)
  )
  const facts: [string, ReactNode][] = []
  if (theory) {
    facts.push(["Holds when", theory.holds])
    if (theory.deeper.length)
      facts.push(["Deeper theory", <Programs names={theory.deeper} />])
  }
  if (uses.length) facts.push(["Builds on", <Programs names={uses} />])
  if (theory && usedBy.length)
    facts.push([
      "Used by",
      <span className="flex flex-wrap gap-x-4 gap-y-1">
        {usedBy.map((other) => (
          <a key={other.file} className="link" href={addressOf(other.file)}>
            {other.title}
          </a>
        ))}
      </span>,
    ])
  if (theory)
    facts.push([
      "Bring it in",
      <code className="font-mono text-[0.9375rem]">{`${name} = use("${name}")`}</code>,
    ])

  const groups = KINDS.map(({ kind, title }) => ({
    title,
    id: kind === "reduction" ? "shortcuts" : `${kind}s`,
    claims: claims.filter((claim) => claim.kind === kind),
  })).filter((group) => group.claims.length)
  const headings: Heading[] = [
    ...(!theory && hasPicture(name)
      ? [{ id: "try", title: "Try it", level: 2 }]
      : []),
    ...(theory ? [] : [{ id: "run", title: "Run it", level: 2 }]),
    ...groups.map(({ id, title }) => ({ id, title, level: 2 })),
    ...(theory ? [{ id: "program", title: "The program", level: 2 }] : []),
  ]

  return (
    <Docs
      path={path}
      title={title}
      headings={headings}
      aside={
        theory ? <LibraryLinks path={path} /> : <ExperimentLinks path={path} />
      }
      source={`${GITHUB}/edit/main/${file}`}
    >
      <Prose text={docstring(source)} className="text-lg" />
      <Facts facts={facts} />
      {!theory && hasPicture(name) && (
        <section>
          <h2 id="try" className="mt-14 mb-4 text-2xl font-bold tracking-tight">
            Try it
          </h2>
          <ExperimentPicture name={name} />
        </section>
      )}
      {!theory && (
        <section>
          <h2 id="run" className="mt-14 mb-4 text-2xl font-bold tracking-tight">
            Run it
          </h2>
          <p className="mb-5 leading-relaxed">
            The longest of these programs take over a minute in a browser, and
            about half as long on your own machine.
          </p>
          <Workbench program={source} />
        </section>
      )}
      {groups.map(({ id, title, claims }) => (
        <section key={id}>
          <h2 id={id} className="mt-14 mb-4 text-2xl font-bold tracking-tight">
            {title}
          </h2>
          <ul>
            {claims.map((claim) => (
              <Stated key={claim.name} claim={claim} file={file} />
            ))}
          </ul>
        </section>
      ))}
      {theory && <Source source={source} name={name} />}
    </Docs>
  )
}
